"""
colrfinder.core
================
Core pipeline logic for ColRfinder.

Workflow per sample:
  Step 0  -> Run AMRFinderPlus on the assembly, producing BOTH
             the full report                                -> annotation/<sample>_AMR.txt   (-o)
             and the all-positions mutation report           -> annotation/<sample>_MUT.txt   (--mutation_all)
             (long mode only) Run ISfinder BLAST             -> annotation/<sample>_IS.txt
  Step 1  -> Filter synonymous mutations                  -> <sample>/non_synonymous_mut.txt
  Step 2  -> Gene-level coverage summary                  -> <sample>/cov_mut.txt
  Step 3  -> Merge Step 1 + Step 2                         -> <sample>/merged_results.txt
  Step 3b -> Add acquired-resistance genes from _AMR.txt   -> <sample>/merged_results.txt (updated, deduped)
  Step 3c -> mgrB upstream disruption check                -> <sample>/mgrB_upstream_check.txt
  Step 3d -> Fold flagged mgrB upstream hits into
             merged_results.txt                              -> <sample>/merged_results.txt (updated)
  Step 4  -> Apply drug-specific exclusion filter          -> <sample>/filtered_mut.txt
  Step 5  -> Extract colistin genes                        -> <sample>/col_filtered_mut.txt
  Step 6  -> Fold flagged mgrB upstream hits into the
             colistin report                                -> <sample>/col_filtered_mut.txt (updated)

Column scope:
  - Steps 1 and 2 retain all their natural columns.
  - From Step 3 through Step 5 every file contains exactly four columns:
      Element_symbol | Pct_coverage | Gene | Drug
  - Step 6 (and everything downstream of it, including the concatenated
    all_samples_col_filtered.txt) extends this to the COLISTIN_REPORT_COLUMNS
    schema, so that flagged mgrB upstream-check hits can be folded in without
    losing their supporting detail (contig/coordinates/why flagged).

Coverage == 100 exclusion:
  - Step 2  : 100% rows dropped before writing cov_mut.txt
  - Step 3+ : slim_to_report_columns() enforces uniform schema

mgrB upstream check (only triggered when the mgrB_disruption row in
cov_mut.txt has Pct_coverage == 100, i.e. mgrB looks intact at the
sequence level):
  - short-read assemblies : flags whether a contig break falls within
    200 bp upstream of mgrB (fragmented assemblies can hide an IS
    insertion or truncation right at a contig boundary).
  - long-read assemblies  : flags whether an ISfinder BLAST hit falls
    within 200 bp upstream of mgrB (contiguous assemblies won't show a
    contig break, so IS elements must be detected directly by BLAST).

check_mgrb_upstream() already drops every "checked and clean" result
(NO_BREAK_WITHIN_WINDOW / NO_IS_WITHIN_WINDOW / NO_IS_ON_CONTIG /
NO_IS_HITS) before writing mgrB_upstream_check.txt, so every row in that
per-sample file is already a genuine hit worth surfacing.

Duplicate-gene handling (Step 3b):
  Acquired-resistance genes pulled from the full *_AMR.txt report (i.e.
  rows that are NOT point mutations) are only appended to merged_results.txt
  if that gene is not already present (case-insensitive) from the
  MUT-derived Step 3 data, to avoid double-counting.

NOTE ON ASSUMPTIONS (please sanity-check against your AMRFinderPlus version):
  - --mutation_all requires an organism (-O) to be specified, since the
    point-mutation database is organism-specific; --amrfinder_organism is
    therefore required (not optional).
  - --mutation_all reports EVERY known mutation position for the organism,
    including wild-type/synonymous ones, so cov_mut.txt's "gene_absent"
    branch only triggers for genes genuinely missing from the results.
  - mgrB gene coordinates (Contig_id/Start/Stop/Strand) are read from the
    first matching row for "mgrB" in the full *_AMR.txt report, falling
    back to *_MUT.txt.
"""

from __future__ import annotations

import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

from .data import normalize_symbol

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

COLUMN_NAMES = [
    "Protein_id", "Contig_id", "Start", "Stop", "Strand",
    "Element_symbol", "Element_name", "Scope", "Type", "Subtype",
    "Class", "Subclass", "Method", "Target_length", "Reference_seq_length",
    "Pct_coverage", "Pct_identity", "Alignment_length",
    "Closest_ref_accession", "Closest_ref_name", "HMM_accession", "HMM_description",
]

REPORT_COLUMNS = ["Element_symbol", "Pct_coverage", "Gene", "Drug"]

# Extended schema used from Step 6 onward for the colistin report, once
# flagged mgrB upstream-check hits (which carry contig/coordinate/reason
# detail that doesn't fit REPORT_COLUMNS) are folded in.
MGRB_EXTRA_COLUMNS = ["Contig_id", "Start", "Stop", "Strand", "Check", "Result", "Details"]
COLISTIN_REPORT_COLUMNS = REPORT_COLUMNS + MGRB_EXTRA_COLUMNS

BLAST_OUTFMT6_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
]

FASTA_EXTENSIONS = ("*.fasta", "*.fa", "*.fna")

MGRB_GENE_NAME = "mgrB"
MGRB_UPSTREAM_WINDOW = 200


# ---------------------------------------------------------------------------
# AMRFinderPlus / ISfinder execution
# ---------------------------------------------------------------------------

def collect_fasta_files(input_dir: Path) -> list[Path]:
    files: list[Path] = []
    for pattern in FASTA_EXTENSIONS:
        files.extend(input_dir.glob(pattern))
    files = sorted(set(files))
    if not files:
        sys.exit(
            f"[ERROR] No FASTA assembly files ({', '.join(FASTA_EXTENSIONS)}) "
            f"found in: {input_dir}"
        )
    return files


def run_amrfinderplus(fasta_files: list[Path], annotation_dir: Path,
                       amrfinder_organism: str, threads: int) -> None:
    """
    Run AMRFinderPlus on every assembly FASTA, writing BOTH:
      -o             annotation/<sample>_AMR.txt   (standard full report)
      --mutation_all annotation/<sample>_MUT.txt   (every known mutation
                                                     position for the
                                                     organism, incl. wild-type)

    --mutation_all requires -O, so amrfinder_organism must be set.
    --skip_stxtyper is added automatically for Escherichia/Shigella.
    """
    for fp in fasta_files:
        sample = fp.stem
        amr_out = annotation_dir / f"{sample}_AMR.txt"
        mut_out = annotation_dir / f"{sample}_MUT.txt"
        cmd = [
            "amrfinder", "--nucleotide", str(fp),
            "-o", str(amr_out),
            "--mutation_all", str(mut_out),
            "-O", amrfinder_organism,
            "--plus", "--threads", str(threads),
        ]
        if "Escherichia" in amrfinder_organism or "Shigella" in amrfinder_organism:
            cmd.append("--skip_stxtyper")
        print(f"  [amrfinder] {fp.name} -> {amr_out.name}  (+ {mut_out.name} via --mutation_all)")
        subprocess.run(cmd, check=True)


def run_isfinder_blast(fasta_files: list[Path], annotation_dir: Path,
                        is_db: str, threads: int) -> None:
    """
    BLAST every assembly against the ISfinder nucleotide DB, writing
    annotation/<sample>_IS.txt in outfmt 6.
    """
    for fp in fasta_files:
        sample = fp.stem
        out_path = annotation_dir / f"{sample}_IS.txt"
        cmd = [
            "blastn", "-query", str(fp), "-db", is_db, "-outfmt", "6",
            "-num_threads", str(threads), "-out", str(out_path),
        ]
        print(f"  [blastn]   {fp.name} -> {out_path.name}")
        subprocess.run(cmd, check=True)


def load_amr_report(amr_path: Path) -> pd.DataFrame:
    """
    Load a full AMRFinderPlus report (*_AMR.txt), overriding whatever header
    is present with our normalized COLUMN_NAMES (column order is identical
    between AMRFinderPlus's *_AMR.txt and *_MUT.txt outputs).
    """
    if not amr_path.exists():
        sys.exit(f"[ERROR] Expected AMRFinderPlus output not found: {amr_path}")
    return pd.read_csv(amr_path, sep="\t", header=0, names=COLUMN_NAMES, low_memory=False)


# ---------------------------------------------------------------------------
# File I/O helpers
# ---------------------------------------------------------------------------

def load_mut_file(filepath: Path) -> pd.DataFrame:
    df = pd.read_csv(filepath, sep="\t", header=0, names=COLUMN_NAMES, low_memory=False)
    df["Sample"] = filepath.stem.replace("_MUT", "")
    return df


def sample_output_dir(output_dir: Path, sample: str) -> Path:
    d = output_dir / sample
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------------------
# Synonymous mutation detection
# ---------------------------------------------------------------------------

def is_synonymous(element_symbol: str) -> bool:
    """
    Return True if the mutation tag has identical amino-acid letters on both
    sides of the numeric position.

    Examples:
        envZ_I412I     -> prefix='I',  suffix='I'  -> True  (synonymous)
        blaSHV_A288C   -> prefix='A',  suffix='C'  -> False (non-synonymous)
        ompK36_HN349RR -> prefix='HN', suffix='RR' -> True  (synonymous)

    Tags that don't match LETTERS+DIGITS+LETTERS (e.g. _disrupted, complex
    indels, _STOP) are treated as non-synonymous and kept.
    """
    if "_" not in element_symbol:
        return False
    mutation_tag = element_symbol.split("_", 1)[1]
    match = re.match(r'^([A-Za-z]+)\d+([A-Za-z]+)$', mutation_tag)
    if not match:
        return False
    return match.group(1) == match.group(2)


# ---------------------------------------------------------------------------
# Shared: slim to report columns
# ---------------------------------------------------------------------------

def slim_to_report_columns(df: pd.DataFrame) -> pd.DataFrame:
    """
    Retain only REPORT_COLUMNS. Any absent column is added as NaN so the
    schema is uniform across all files from Step 3 onward.
    The 100% coverage exclusion is NOT applied here -- it only applies to
    gene_disruption rows in Step 2.
    """
    for col in REPORT_COLUMNS:
        if col not in df.columns:
            df[col] = pd.NA
    return df[REPORT_COLUMNS].copy()


# ---------------------------------------------------------------------------
# Step 1 -- Non-synonymous mutation filter  (per sample)
# ---------------------------------------------------------------------------

def step1_nonsynonymous(df: pd.DataFrame, sample_dir: Path) -> pd.DataFrame:
    """
    Remove synonymous mutations. Retains all original AMRFinderPlus columns.
    Writes non_synonymous_mut.txt.
    """
    non_syn = df[~df["Element_symbol"].apply(is_synonymous)].copy()
    out_path = sample_dir / "non_synonymous_mut.txt"
    non_syn.to_csv(out_path, sep="\t", index=False)
    return non_syn


# ---------------------------------------------------------------------------
# Step 2 -- Gene-level coverage summary  (per sample)
# ---------------------------------------------------------------------------

def step2_coverage(df: pd.DataFrame,
                    drug_to_genes: dict[str, list[str]],
                    all_genes: list[str],
                    sample_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    For each gene in the drug-gene list, produce exactly ONE summary row:

      Gene present in MUT file  ->  Element_symbol = gene_disruption
                                    Pct_coverage   = coverage of first match
      Gene absent from MUT file ->  Element_symbol = gene_absent
                                    Pct_coverage   = 0

    Rows where Pct_coverage == 100 are dropped before writing cov_mut.txt.
    Writes cov_mut.txt (columns: Gene, Drug, Element_symbol, Pct_coverage).

    Returns (result, result_full):
      result      - the written/filtered table (100%-coverage disruption
                    rows dropped), used downstream by step3_merge exactly
                    as before.
      result_full - the SAME table before that drop. Needed by the mgrB
                    upstream check, which specifically looks for a
                    100%-coverage mgrB_disruption row and would never find
                    one in the filtered table.
    """
    gene_to_drugs: dict[str, list[str]] = defaultdict(list)
    for drug, genes in drug_to_genes.items():
        for gene in genes:
            gene_to_drugs[gene].append(drug)

    records = []
    for gene in all_genes:
        gene_rows = df[df["Element_symbol"].str.startswith(gene + "_", na=False)]
        drugs_str = "; ".join(gene_to_drugs[gene])

        if not gene_rows.empty:
            coverage = gene_rows.iloc[0]["Pct_coverage"]
            records.append({
                "Gene": gene,
                "Drug": drugs_str,
                "Element_symbol": f"{gene}_disruption",
                "Pct_coverage": coverage,
            })
        else:
            records.append({
                "Gene": gene,
                "Drug": drugs_str,
                "Element_symbol": f"{gene}_absent",
                "Pct_coverage": 0.0,
            })

    result_full = pd.DataFrame(records)

    # Drop fully-intact genes (disruption rows with 100% coverage) for the
    # normal cov_mut.txt output. gene_absent rows (coverage 0) are kept.
    disruption_mask = result_full["Element_symbol"].str.endswith("_disruption", na=False)
    fully_covered = pd.to_numeric(result_full["Pct_coverage"], errors="coerce") == 100.0
    result = result_full[~(disruption_mask & fully_covered)].copy()

    out_path = sample_dir / "cov_mut.txt"
    result.to_csv(out_path, sep="\t", index=False)
    return result, result_full


# ---------------------------------------------------------------------------
# Step 3 -- Merge non-synonymous + coverage  (per sample)
# ---------------------------------------------------------------------------

def step3_merge(non_syn_df: pd.DataFrame,
                 cov_df: pd.DataFrame,
                 drug_to_genes: dict[str, list[str]],
                 sample_dir: Path) -> pd.DataFrame:
    """
    Outer-join the non-synonymous mutations with the gene-level coverage
    summary, then back-fill Gene and Drug for every non-syn row using a
    gene-prefix lookup against drug_to_genes.
    Output columns: Element_symbol | Pct_coverage | Gene | Drug
    """
    gene_to_drugs: dict[str, list[str]] = defaultdict(list)
    for drug, genes in drug_to_genes.items():
        for gene in genes:
            gene_to_drugs[gene].append(drug)

    cov_slim = cov_df[["Element_symbol", "Gene", "Drug", "Pct_coverage"]].copy()
    cov_slim = cov_slim.rename(columns={"Pct_coverage": "Pct_coverage_cov"})

    merged = pd.merge(non_syn_df, cov_slim, on="Element_symbol", how="outer")

    merged["Pct_coverage"] = merged["Pct_coverage"].combine_first(merged["Pct_coverage_cov"])
    merged.drop(columns=["Pct_coverage_cov"], inplace=True)

    def _gene_from_sym(sym: str) -> str:
        return sym.split("_")[0] if "_" in sym else sym

    def fill_gene(row):
        val = row.get("Gene", "")
        if pd.notna(val) and str(val).strip():
            return val
        return _gene_from_sym(str(row.get("Element_symbol", "")))

    def fill_drug(row):
        val = row.get("Drug", "")
        if pd.notna(val) and str(val).strip():
            return val
        gene = _gene_from_sym(str(row.get("Element_symbol", "")))
        return "; ".join(gene_to_drugs.get(gene, []))

    merged["Gene"] = merged.apply(fill_gene, axis=1)
    merged["Drug"] = merged.apply(fill_drug, axis=1)
    merged = slim_to_report_columns(merged)

    out_path = sample_dir / "merged_results.txt"
    merged.to_csv(out_path, sep="\t", index=False)
    return merged


# ---------------------------------------------------------------------------
# Step 3b -- Add acquired-resistance genes from the full _AMR.txt  (per sample)
# ---------------------------------------------------------------------------

def step3b_merge_acquired_genes(merged_df: pd.DataFrame,
                                 amr_full_df: pd.DataFrame,
                                 sample_dir: Path) -> pd.DataFrame:
    """
    Supplement merged_df with acquired-resistance genes from the full
    AMRFinderPlus report (rows where Subtype != "POINT", e.g. mcr-1,
    blaKPC-3, etc. -- genes that are not chromosomal point mutations).

    A gene is skipped if it is already present in merged_df["Gene"]
    (case-insensitive) from the MUT-derived Step 3 data, so nothing is
    duplicated. Re-writes merged_results.txt with any new rows appended.
    """
    if amr_full_df is None or amr_full_df.empty:
        return merged_df

    acquired = amr_full_df[amr_full_df["Subtype"] != "POINT"].copy()
    if acquired.empty:
        return merged_df

    existing_genes = {str(g).strip().lower() for g in merged_df["Gene"].dropna().unique()}

    new_rows = []
    seen_new: set[str] = set()
    for _, row in acquired.iterrows():
        gene_name = str(row.get("Element_symbol", "")).strip()
        key = gene_name.lower()
        if not gene_name or key in existing_genes or key in seen_new:
            continue
        seen_new.add(key)
        drug = row.get("Subclass") or row.get("Class") or ""
        new_rows.append({
            "Element_symbol": gene_name,
            "Pct_coverage": row.get("Pct_coverage"),
            "Gene": gene_name,
            "Drug": drug,
        })

    if not new_rows:
        return merged_df

    merged_out = pd.concat([merged_df, pd.DataFrame(new_rows)], ignore_index=True)
    out_path = sample_dir / "merged_results.txt"
    merged_out.to_csv(out_path, sep="\t", index=False)
    return merged_out


# ---------------------------------------------------------------------------
# Step 3c -- mgrB upstream disruption check  (per sample)
# ---------------------------------------------------------------------------

def get_contig_lengths(fasta_path: Path) -> dict[str, int]:
    """Simple FASTA parser returning {contig_id: length}."""
    lengths: dict[str, int] = {}
    name = None
    length = 0
    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
        if name is not None:
            lengths[name] = length
    return lengths


def _first_gene_row(df: pd.DataFrame, gene_name: str) -> pd.Series | None:
    """Return the first row in df whose Element_symbol's gene prefix matches gene_name."""
    if df is None or df.empty or "Element_symbol" not in df.columns:
        return None
    symbols = df["Element_symbol"].astype(str)
    gene_prefix = symbols.str.split("_").str[0]
    candidates = df[gene_prefix == gene_name]
    if candidates.empty:
        return None
    return candidates.iloc[0]


def get_gene_locus_row(amr_full_df: pd.DataFrame, gene_name: str,
                        mut_df: pd.DataFrame | None = None) -> pd.Series | None:
    """
    Return a row giving gene_name's Contig_id / Start / Stop / Strand.

    Checks the full AMRFinderPlus report (*_AMR.txt) first, then falls back
    to the *_MUT.txt (--mutation_all) table. This matters because
    point-mutation genes such as mgrB are only listed in the standard AMR
    report when a curated resistant variant is called -- a wild-type/intact
    mgrB will often appear ONLY in the --mutation_all output, which reports
    every known position regardless of resistance status.
    """
    row = _first_gene_row(amr_full_df, gene_name)
    if row is not None:
        return row
    return _first_gene_row(mut_df, gene_name)


def check_contig_break_upstream(gene_row: pd.Series,
                                 contig_lengths: dict[str, int],
                                 window: int = MGRB_UPSTREAM_WINDOW) -> dict[str, str]:
    """Short-read mode: is a contig boundary within `window` bp upstream of the gene?"""
    contig = str(gene_row.get("Contig_id"))
    strand = str(gene_row.get("Strand"))
    start = int(gene_row.get("Start"))
    stop = int(gene_row.get("Stop"))

    contig_len = contig_lengths.get(contig)
    if contig_len is None:
        return {"result": "UNKNOWN", "details": f"contig '{contig}' not found in assembly FASTA"}

    if strand == "+":
        bp_available = start - 1
        edge = "contig start"
    else:
        bp_available = contig_len - stop
        edge = "contig end"

    within_window = bp_available < window
    return {
        "result": "CONTIG_BREAK_WITHIN_WINDOW" if within_window else "NO_BREAK_WITHIN_WINDOW",
        "details": f"{bp_available} bp available upstream before {edge} (window={window} bp)",
    }


def check_is_upstream(gene_row: pd.Series, is_blast_path: Path,
                       window: int = MGRB_UPSTREAM_WINDOW) -> dict[str, str]:
    """Long-read mode: does an ISfinder BLAST hit fall within `window` bp upstream of the gene?"""
    if is_blast_path is None or not is_blast_path.exists() or is_blast_path.stat().st_size == 0:
        return {"result": "NO_IS_HITS", "details": "IS blast file missing or empty"}

    is_df = pd.read_csv(is_blast_path, sep="\t", header=None, names=BLAST_OUTFMT6_COLUMNS)

    contig = str(gene_row.get("Contig_id"))
    strand = str(gene_row.get("Strand"))
    start = int(gene_row.get("Start"))
    stop = int(gene_row.get("Stop"))

    same_contig = is_df[is_df["qseqid"].astype(str) == contig].copy()
    if same_contig.empty:
        return {"result": "NO_IS_ON_CONTIG", "details": "no IS hits on this contig"}

    same_contig["hit_min"] = same_contig[["qstart", "qend"]].min(axis=1)
    same_contig["hit_max"] = same_contig[["qstart", "qend"]].max(axis=1)

    if strand == "+":
        window_lo, window_hi = max(1, start - window), start - 1
    else:
        window_lo, window_hi = stop + 1, stop + window

    hits = same_contig[
        (same_contig["hit_max"] >= window_lo) & (same_contig["hit_min"] <= window_hi)
    ]
    if hits.empty:
        return {"result": "NO_IS_WITHIN_WINDOW",
                "details": f"checked window {window_lo}-{window_hi} on {contig}"}

    hit_names = "; ".join(sorted(hits["sseqid"].astype(str).unique()))
    return {"result": "IS_WITHIN_WINDOW",
            "details": f"IS hit(s) [{hit_names}] within window {window_lo}-{window_hi} on {contig}"}


def check_mgrb_upstream(cov_df_full: pd.DataFrame,
                         amr_full_df: pd.DataFrame,
                         mut_df: pd.DataFrame,
                         assembly_type: str,
                         fasta_path: Path,
                         is_blast_path: Path | None,
                         sample_dir: Path) -> pd.DataFrame:
    """
    Only runs if mgrB_disruption has Pct_coverage == 100 (i.e. mgrB looks
    intact at the sequence level). Checks for a contig break (short reads)
    or an IS element (long reads) within MGRB_UPSTREAM_WINDOW bp upstream,
    which could still silence mgrB without showing up as a sequence-level
    disruption.

    IMPORTANT: cov_df_full must be the UNFILTERED gene-coverage table from
    step2_coverage() (its second return value), not the cov_mut.txt table --
    that one has 100%-coverage disruption rows dropped by design, which
    would make this check never fire.

    Only rows that actually flag something (a contig break / IS hit within
    the window, or an inability to determine coordinates at all) are kept.
    "Checked and clean" results are dropped so the report only shows
    samples that need a closer look.

    Writes mgrB_upstream_check.txt (always, even if empty because nothing
    was flagged).
    """
    FLAGGED_RESULTS = {
        "CONTIG_BREAK_WITHIN_WINDOW", "IS_WITHIN_WINDOW", "NO_COORDINATES", "UNKNOWN",
    }

    records = []

    mgrb_rows = cov_df_full[cov_df_full["Element_symbol"] == f"{MGRB_GENE_NAME}_disruption"]
    mgrb_rows = mgrb_rows[pd.to_numeric(mgrb_rows["Pct_coverage"], errors="coerce") == 100.0]

    if not mgrb_rows.empty:
        gene_row = get_gene_locus_row(amr_full_df, MGRB_GENE_NAME, mut_df)
        if gene_row is None:
            records.append({
                "Gene": MGRB_GENE_NAME, "Pct_coverage": 100.0,
                "Contig_id": "", "Start": "", "Stop": "", "Strand": "",
                "Check": assembly_type,
                "Result": "NO_COORDINATES",
                "Details": "mgrB not found in either the full AMR report or the "
                           "MUT report; cannot locate coordinates",
            })
        else:
            if assembly_type == "short":
                contig_lengths = get_contig_lengths(fasta_path)
                res = check_contig_break_upstream(gene_row, contig_lengths)
                check_label = "contig_break_upstream_200bp"
            else:
                res = check_is_upstream(gene_row, is_blast_path)
                check_label = "IS_element_upstream_200bp"

            records.append({
                "Gene": MGRB_GENE_NAME, "Pct_coverage": 100.0,
                "Contig_id": gene_row.get("Contig_id"),
                "Start": gene_row.get("Start"),
                "Stop": gene_row.get("Stop"),
                "Strand": gene_row.get("Strand"),
                "Check": check_label,
                "Result": res["result"],
                "Details": res["details"],
            })

    records = [r for r in records if r["Result"] in FLAGGED_RESULTS]

    result_df = pd.DataFrame(records, columns=[
        "Gene", "Pct_coverage", "Contig_id", "Start", "Stop", "Strand",
        "Check", "Result", "Details",
    ])
    out_path = sample_dir / "mgrB_upstream_check.txt"
    result_df.to_csv(out_path, sep="\t", index=False)
    return result_df


# ---------------------------------------------------------------------------
# Shared helper: fold flagged mgrB upstream hits into a REPORT_COLUMNS-shaped
# file. Used by both Step 3d (merged_results.txt) and Step 6
# (col_filtered_mut.txt) so the two stay in sync and never duplicate logic.
# ---------------------------------------------------------------------------

def _mgrb_hits_as_extended_rows(mgrb_df: pd.DataFrame) -> pd.DataFrame:
    """
    Convert the per-sample mgrB_upstream_check.txt table (flagged hits only)
    into rows matching COLISTIN_REPORT_COLUMNS, ready to append to another
    report. Returns an empty (correctly-columned) frame if mgrb_df is empty.
    """
    if mgrb_df is None or mgrb_df.empty:
        return pd.DataFrame(columns=COLISTIN_REPORT_COLUMNS)

    rows = []
    for _, row in mgrb_df.iterrows():
        rows.append({
            "Element_symbol": f"{row.get('Gene', MGRB_GENE_NAME)}_upstream_risk",
            "Pct_coverage": row.get("Pct_coverage"),
            "Gene": row.get("Gene", MGRB_GENE_NAME),
            "Drug": "COLISTIN",
            "Contig_id": row.get("Contig_id"),
            "Start": row.get("Start"),
            "Stop": row.get("Stop"),
            "Strand": row.get("Strand"),
            "Check": row.get("Check"),
            "Result": row.get("Result"),
            "Details": row.get("Details"),
        })
    return pd.DataFrame(rows, columns=COLISTIN_REPORT_COLUMNS)


def _fold_mgrb_hits_and_write(base_df: pd.DataFrame, mgrb_df: pd.DataFrame,
                               out_path: Path) -> pd.DataFrame:
    """
    Extend base_df's schema to COLISTIN_REPORT_COLUMNS (blank extra columns
    for rows that didn't come from the mgrB check), append any flagged mgrB
    hit rows, write the result to out_path, and return it.
    """
    base = base_df.copy()
    for col in COLISTIN_REPORT_COLUMNS:
        if col not in base.columns:
            base[col] = pd.NA
    base = base[COLISTIN_REPORT_COLUMNS]

    mgrb_rows = _mgrb_hits_as_extended_rows(mgrb_df)
    combined = pd.concat([base, mgrb_rows], ignore_index=True) if not mgrb_rows.empty else base

    combined.to_csv(out_path, sep="\t", index=False)
    return combined


# ---------------------------------------------------------------------------
# Step 3d -- Fold flagged mgrB upstream hits into merged_results.txt  (per sample)
# ---------------------------------------------------------------------------

def step3d_add_mgrb_to_merged(merged_df: pd.DataFrame,
                               mgrb_df: pd.DataFrame,
                               sample_dir: Path) -> pd.DataFrame:
    """
    Re-writes merged_results.txt with any flagged mgrB upstream hits folded
    in, extending its schema from REPORT_COLUMNS to COLISTIN_REPORT_COLUMNS.

    IMPORTANT: this writes an updated file to disk but deliberately does NOT
    feed back into merged_df used downstream by step4_filter/step5_colistin
    -- those still work off the original 4-column merged_df, so the mgrB
    upstream-risk row isn't accidentally run through exclusion filtering
    twice (it's independently folded into col_filtered_mut.txt by Step 6).
    """
    return _fold_mgrb_hits_and_write(merged_df, mgrb_df, sample_dir / "merged_results.txt")


# ---------------------------------------------------------------------------
# Step 4 -- Drug-specific exclusion filter  (per sample)
# ---------------------------------------------------------------------------

def step4_filter(merged_df: pd.DataFrame,
                  exclude_terms: set[str],
                  cov_threshold: float,
                  sample_dir: Path) -> pd.DataFrame:
    """
    Input is already slimmed to REPORT_COLUMNS.

    The exclusion set corresponds to the drug chosen via --drug, so only
    that drug's exclusion list is applied here.

    Exclude a row if ANY of these conditions holds:
      1. normalize_symbol(Element_symbol) is in the exclusion set.
      2. Pct_coverage < cov_threshold.

    Note: 100% coverage is NOT a blanket exclusion here -- that only applies
    to gene_disruption rows in Step 2. Real mutations with 100% reference
    coverage (e.g. pmrB_T157P) must pass through.
    """
    def should_exclude(row) -> bool:
        if normalize_symbol(str(row.get("Element_symbol", ""))) in exclude_terms:
            return True
        try:
            if float(row.get("Pct_coverage", 0)) < cov_threshold:
                return True
        except (ValueError, TypeError):
            pass
        return False

    mask = merged_df.apply(should_exclude, axis=1)
    filtered = merged_df[~mask].copy()

    out_path = sample_dir / "filtered_mut.txt"
    filtered.to_csv(out_path, sep="\t", index=False)
    return filtered


# ---------------------------------------------------------------------------
# Step 5 -- Colistin gene extraction  (per sample)
# ---------------------------------------------------------------------------

def step5_colistin(filtered_df: pd.DataFrame,
                    drug_to_genes: dict[str, list[str]],
                    sample_dir: Path) -> pd.DataFrame:
    """
    Extract rows belonging to COLISTIN genes using the drug-gene list as the
    primary source, with the Drug column as a fallback.
    Input and output share the same four REPORT_COLUMNS.
    """
    colistin_genes = {
        gene
        for drug, genes in drug_to_genes.items()
        if "COLISTIN" in drug.upper()
        for gene in genes
    }

    def is_colistin_row(row) -> bool:
        gene_col = str(row.get("Gene", ""))
        if gene_col and gene_col in colistin_genes:
            return True
        symbol = str(row.get("Element_symbol", ""))
        gene_from_symbol = symbol.split("_")[0] if "_" in symbol else symbol
        if gene_from_symbol in colistin_genes:
            return True
        if any(kw in str(row.get("Drug", "")).upper() for kw in ["COLISTIN", "POLYMYXIN"]):
            return True
        return False

    colistin_df = filtered_df[filtered_df.apply(is_colistin_row, axis=1)].copy()
    out_path = sample_dir / "col_filtered_mut.txt"
    colistin_df.to_csv(out_path, sep="\t", index=False)
    return colistin_df


# ---------------------------------------------------------------------------
# Step 6 -- Fold flagged mgrB upstream hits into the colistin report  (per sample)
# ---------------------------------------------------------------------------

def step6_add_mgrb_upstream_hits(colistin_df: pd.DataFrame,
                                  mgrb_df: pd.DataFrame,
                                  sample_dir: Path) -> pd.DataFrame:
    """
    Fold the flagged rows of mgrB_upstream_check.txt into col_filtered_mut.txt
    so the final colistin report captures both:
      - sequence-level mutations/disruptions (Steps 1-5), and
      - upstream risk to mgrB that wouldn't otherwise show up as a
        sequence-level disruption (contig break or IS element near mgrB).

    mgrb_df is the PER-SAMPLE table returned by check_mgrb_upstream(), which
    already contains only genuine hits (never the "N/A" placeholder rows --
    those are only introduced later, in the concatenated
    all_samples_mgrB_upstream_check.txt, for samples with zero hits). So
    every row here, if any, is folded in as-is.

    Output schema is COLISTIN_REPORT_COLUMNS: the original four
    REPORT_COLUMNS plus MGRB_EXTRA_COLUMNS (Contig_id/Start/Stop/Strand/
    Check/Result/Details). Rows coming from Steps 1-5 leave the extra
    columns blank; rows coming from the mgrB check leave Drug fixed to
    "COLISTIN" (mgrB is only ever a colistin-resistance gene in the panel).
    Re-writes col_filtered_mut.txt with the combined result.
    """
    return _fold_mgrb_hits_and_write(colistin_df, mgrb_df, sample_dir / "col_filtered_mut.txt")


# ---------------------------------------------------------------------------
# Per-sample orchestration
# ---------------------------------------------------------------------------

def process_sample(mut_fp: Path,
                    drug_to_genes: dict[str, list[str]],
                    all_genes: list[str],
                    exclude_terms: set[str],
                    cov_threshold: float,
                    output_dir: Path,
                    amr_full_df: pd.DataFrame,
                    assembly_type: str,
                    fasta_path: Path,
                    is_blast_path: Path | None) -> tuple[str, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Run the full pipeline for one sample.
    Returns the sample name, its filtered DataFrame, its colistin DataFrame
    (including any folded-in flagged mgrB upstream hits), and its mgrB
    upstream-check DataFrame.
    """
    sample = mut_fp.stem.replace("_MUT", "")
    smp_dir = sample_output_dir(output_dir, sample)

    df = load_mut_file(mut_fp)

    non_syn_df = step1_nonsynonymous(df, smp_dir)
    cov_df, cov_df_full = step2_coverage(df, drug_to_genes, all_genes, smp_dir)
    merged_df = step3_merge(non_syn_df, cov_df, drug_to_genes, smp_dir)
    merged_df = step3b_merge_acquired_genes(merged_df, amr_full_df, smp_dir)
    mgrb_df = check_mgrb_upstream(cov_df_full, amr_full_df, df, assembly_type,
                                   fasta_path, is_blast_path, smp_dir)
    # Fold flagged mgrB upstream hits into merged_results.txt. Note this
    # writes an updated file but intentionally does not change merged_df
    # itself -- step4_filter/step5_colistin below still run on the original
    # 4-column merged_df, so the mgrB row isn't run through the exclusion
    # filter a second time (it's added to col_filtered_mut.txt separately,
    # by Step 6, right after colistin extraction).
    step3d_add_mgrb_to_merged(merged_df, mgrb_df, smp_dir)
    filtered_df = step4_filter(merged_df, exclude_terms, cov_threshold, smp_dir)
    colistin_df = step5_colistin(filtered_df, drug_to_genes, smp_dir)
    colistin_df = step6_add_mgrb_upstream_hits(colistin_df, mgrb_df, smp_dir)

    outputs = ["non_synonymous_mut.txt", "cov_mut.txt", "merged_results.txt",
               "mgrB_upstream_check.txt", "filtered_mut.txt", "col_filtered_mut.txt"]
    statuses = ["OK" if (smp_dir / f).exists() else "MISSING" for f in outputs]
    print(f"  [{sample}]  " + "  ".join(f"{f}:{s}" for f, s in zip(outputs, statuses)))

    return sample, filtered_df, colistin_df, mgrb_df


# ---------------------------------------------------------------------------
# Concatenated output across all samples
# ---------------------------------------------------------------------------

def write_concatenated_filtered(sample_results: list[tuple[str, pd.DataFrame]],
                                 output_dir: Path) -> None:
    out_path = output_dir / "all_samples_filtered.txt"
    all_cols = ["Sample"] + REPORT_COLUMNS
    frames = []

    for sample, filtered_df in sample_results:
        if filtered_df.empty:
            frames.append(pd.DataFrame(
                [[sample] + ["N/A"] * len(REPORT_COLUMNS)], columns=all_cols
            ))
        else:
            df = filtered_df[REPORT_COLUMNS].copy()
            df.insert(0, "Sample", sample)
            frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(out_path, sep="\t", index=False)

    n_empty = sum(1 for _, df in sample_results if df.empty)
    print(f"\n[Concat] All-sample filtered output -> {out_path}")
    print(f"         {len(sample_results)} samples  |  {n_empty} empty (written as N/A)")


def write_concatenated_col_filtered(col_results: list[tuple[str, pd.DataFrame]],
                                     output_dir: Path) -> None:
    """
    Writes all_samples_col_filtered.txt using COLISTIN_REPORT_COLUMNS, so the
    concatenated report includes the same mgrB-upstream-hit rows that Step 6
    folded into each sample's col_filtered_mut.txt.
    """
    out_path = output_dir / "all_samples_col_filtered.txt"
    all_cols = ["Sample"] + COLISTIN_REPORT_COLUMNS
    frames = []

    for sample, col_df in col_results:
        if col_df.empty:
            frames.append(pd.DataFrame(
                [[sample] + ["N/A"] * len(COLISTIN_REPORT_COLUMNS)], columns=all_cols
            ))
        else:
            df = col_df.copy()
            for col in COLISTIN_REPORT_COLUMNS:
                if col not in df.columns:
                    df[col] = pd.NA
            df = df[COLISTIN_REPORT_COLUMNS]
            df.insert(0, "Sample", sample)
            frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(out_path, sep="\t", index=False)

    n_empty = sum(1 for _, df in col_results if df.empty)
    print(f"[Concat] All-sample colistin filtered output -> {out_path}")
    print(f"         {len(col_results)} samples  |  {n_empty} empty (written as N/A)")


def write_concatenated_mgrb_check(mgrb_results: list[tuple[str, pd.DataFrame]],
                                   output_dir: Path) -> None:
    out_path = output_dir / "all_samples_mgrB_upstream_check.txt"
    cols = ["Gene", "Pct_coverage", "Contig_id", "Start", "Stop", "Strand",
            "Check", "Result", "Details"]
    all_cols = ["Sample"] + cols
    frames = []

    for sample, mgrb_df in mgrb_results:
        if mgrb_df.empty:
            frames.append(pd.DataFrame(
                [[sample] + ["N/A"] * len(cols)], columns=all_cols
            ))
        else:
            df = mgrb_df[cols].copy()
            df.insert(0, "Sample", sample)
            frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(out_path, sep="\t", index=False)
    print(f"[Concat] All-sample mgrB upstream check -> {out_path}")


# ---------------------------------------------------------------------------
# Top-level pipeline runner
# ---------------------------------------------------------------------------

def run_pipeline(args) -> None:
    """Run the full ColRfinder pipeline from a parsed argparse.Namespace."""
    from .data import parse_exclude_list, parse_gene_list  # local import avoids cycle

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)

    if not input_dir.exists():
        sys.exit(f"[ERROR] input_dir not found: {input_dir}")

    output_dir.mkdir(parents=True, exist_ok=True)
    annotation_dir = output_dir / "annotation"
    annotation_dir.mkdir(parents=True, exist_ok=True)

    fasta_files = collect_fasta_files(input_dir)
    print(f"\nFound {len(fasta_files)} assembly FASTA file(s) in {input_dir}")
    print(f"Organism      : {args.organism}")
    print(f"Drug          : {args.drug.upper()}")
    print(f"Assembly type : {args.assembly_type}")

    # ---- Step 0: run AMRFinderPlus (+ ISfinder for long reads) ----
    print("\nRunning AMRFinderPlus:")
    run_amrfinderplus(fasta_files, annotation_dir, args.amrfinder_organism, args.threads)

    if args.assembly_type == "long":
        print("\nRunning ISfinder BLAST:")
        run_isfinder_blast(fasta_files, annotation_dir, args.is_db, args.threads)

    # ---- Load the *_AMR.txt / *_MUT.txt outputs amrfinder just wrote ----
    mut_files: list[Path] = []
    amr_full_dfs: dict[str, pd.DataFrame] = {}
    fasta_by_sample: dict[str, Path] = {fp.stem: fp for fp in fasta_files}

    print("\nLoading AMRFinderPlus outputs:")
    for fp in fasta_files:
        sample = fp.stem
        amr_path = annotation_dir / f"{sample}_AMR.txt"
        mut_path = annotation_dir / f"{sample}_MUT.txt"
        if not mut_path.exists():
            sys.exit(f"[ERROR] Expected --mutation_all output not found: {mut_path}")
        amr_full_dfs[sample] = load_amr_report(amr_path)
        print(f"  [{sample}] AMR: {amr_path.name}  MUT: {mut_path.name}")
        mut_files.append(mut_path)

    drug_to_genes, all_genes = parse_gene_list(args.organism)
    print(f"\nGene list: {len(drug_to_genes)} drug classes, {len(all_genes)} unique genes")

    exclude_terms = parse_exclude_list(args.organism, args.drug)
    print(f"Exclusion list ({args.drug.upper()}): {len(exclude_terms)} entries")
    print(f"Coverage threshold: {args.cov_threshold}%\n")

    print("Processing samples:")
    sample_results: list[tuple[str, pd.DataFrame]] = []
    col_results: list[tuple[str, pd.DataFrame]] = []
    mgrb_results: list[tuple[str, pd.DataFrame]] = []

    for mut_fp in mut_files:
        sample = mut_fp.stem.replace("_MUT", "")
        fasta_path = fasta_by_sample[sample]
        amr_full_df = amr_full_dfs[sample]
        is_blast_path = (annotation_dir / f"{sample}_IS.txt") if args.assembly_type == "long" else None

        sample_name, filtered_df, colistin_df, mgrb_df = process_sample(
            mut_fp, drug_to_genes, all_genes, exclude_terms,
            args.cov_threshold, output_dir,
            amr_full_df, args.assembly_type, fasta_path, is_blast_path,
        )
        sample_results.append((sample_name, filtered_df))
        col_results.append((sample_name, colistin_df))
        mgrb_results.append((sample_name, mgrb_df))

    write_concatenated_filtered(sample_results, output_dir)
    write_concatenated_col_filtered(col_results, output_dir)
    write_concatenated_mgrb_check(mgrb_results, output_dir)
    print(f"\nDone. Per-sample results written to: {output_dir}/<sample>/")
    print(f"Annotation files (AMR/MUT/IS) written to: {annotation_dir}/")
