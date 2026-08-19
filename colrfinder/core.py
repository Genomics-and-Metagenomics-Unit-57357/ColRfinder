"""
colrfinder.core
================
Core pipeline logic for ColRfinder (colistin-resistance only).

Every step works from the embedded colistin gene panel from the start --
there is no generic all-drug merge/filter stage and no merged_results.txt /
filtered_mut.txt files. The only per-sample resistance report produced is
col_filtered_mut.txt.

Workflow per sample:
  Step 0  -> Run AMRFinderPlus on the assembly, producing BOTH
             the full report                                -> annotation/<sample>_AMR.txt   (-o)
             and the all-positions mutation report           -> annotation/<sample>_MUT.txt   (--mutation_all)
             (long mode only) Run ISfinder BLAST             -> annotation/<sample>_IS.txt
  Step 1  -> Filter to colistin genes + drop synonymous muts -> <sample>/non_synonymous_mut.txt
  Step 2  -> Gene-level coverage summary (colistin genes)    -> <sample>/cov_mut.txt
  Step 3  -> Merge Step 1 + Step 2                           -> (in-memory only)
  Step 3b -> Add acquired colistin-resistance genes from
             _AMR.txt (e.g. mcr-like acquired genes)          -> (in-memory only)
  Step 3c -> mgrB upstream disruption check                  -> <sample>/mgrB_upstream_check.txt
  Step 4  -> Apply colistin exclusion filter                 -> (in-memory only)
  Step 5  -> Fold flagged mgrB upstream hits in and write     -> <sample>/col_filtered_mut.txt

Column scope:
  - Steps 1 and 2 retain all their natural columns.
  - The in-memory colistin table built by Steps 3-4 uses exactly four
    columns: Element_symbol | Pct_coverage | Gene | Drug (Drug is always
    "COLISTIN").
  - Step 5 (and everything downstream of it, including the concatenated
    all_samples_col_filtered.txt) extends this to the COLISTIN_REPORT_COLUMNS
    schema, so that flagged mgrB upstream-check hits can be folded in without
    losing their supporting detail (contig/coordinates/why flagged). This is
    the only per-sample file written for the resistance report.

Coverage == 100 exclusion:
  - Step 2 : 100% rows dropped before writing cov_mut.txt
  - Step 3+: slim_to_report_columns() enforces uniform schema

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
  Acquired colistin-resistance genes pulled from the full *_AMR.txt report
  (i.e. rows that are NOT point mutations, filtered to Class/Subclass
  mentioning COLISTIN/POLYMYXIN) are only added if that gene is not already
  present (case-insensitive) from the MUT-derived Step 3 data, to avoid
  double-counting.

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

DRUG_LABEL = "COLISTIN"

REPORT_COLUMNS = ["Element_symbol", "Pct_coverage", "Gene", "Drug"]

# Extended schema used for the final colistin report, once flagged mgrB
# upstream-check hits (which carry contig/coordinate/reason detail that
# doesn't fit REPORT_COLUMNS) are folded in.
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


def _gene_prefix(element_symbol: str) -> str:
    s = str(element_symbol)
    return s.split("_")[0] if "_" in s else s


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
    schema is uniform.
    The 100% coverage exclusion is NOT applied here -- it only applies to
    gene_disruption rows in Step 2.
    """
    for col in REPORT_COLUMNS:
        if col not in df.columns:
            df[col] = pd.NA
    return df[REPORT_COLUMNS].copy()


# ---------------------------------------------------------------------------
# Step 1 -- Restrict to colistin genes + non-synonymous filter  (per sample)
# ---------------------------------------------------------------------------

def step1_colistin_nonsynonymous(df: pd.DataFrame, colistin_genes: list[str],
                                  sample_dir: Path) -> pd.DataFrame:
    """
    Restrict to rows whose gene (the Element_symbol prefix before "_") is in
    the colistin gene panel, then remove synonymous mutations. Retains all
    original AMRFinderPlus columns. Writes non_synonymous_mut.txt.
    """
    gene_set = set(colistin_genes)
    in_panel = df["Element_symbol"].apply(lambda s: _gene_prefix(s) in gene_set)
    non_syn = df[in_panel & ~df["Element_symbol"].apply(is_synonymous)].copy()

    out_path = sample_dir / "non_synonymous_mut.txt"
    non_syn.to_csv(out_path, sep="\t", index=False)
    return non_syn


# ---------------------------------------------------------------------------
# Step 2 -- Gene-level coverage summary (colistin genes only)  (per sample)
# ---------------------------------------------------------------------------

def step2_coverage(df: pd.DataFrame,
                    colistin_genes: list[str],
                    sample_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    For each colistin gene, produce exactly ONE summary row:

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
    records = []
    for gene in colistin_genes:
        gene_rows = df[df["Element_symbol"].str.startswith(gene + "_", na=False)]

        if not gene_rows.empty:
            coverage = gene_rows.iloc[0]["Pct_coverage"]
            records.append({
                "Gene": gene,
                "Drug": DRUG_LABEL,
                "Element_symbol": f"{gene}_disruption",
                "Pct_coverage": coverage,
            })
        else:
            records.append({
                "Gene": gene,
                "Drug": DRUG_LABEL,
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
# Step 3 -- Merge non-synonymous + coverage (in-memory only, no file write)
# ---------------------------------------------------------------------------

def step3_merge(non_syn_df: pd.DataFrame, cov_df: pd.DataFrame) -> pd.DataFrame:
    """
    Outer-join the non-synonymous mutations with the gene-level coverage
    summary, then back-fill Gene/Drug for every non-syn row.
    Output columns: Element_symbol | Pct_coverage | Gene | Drug

    This result feeds directly into Step 3b/4/5 -- it is never written to
    disk as an intermediate "merged_results.txt" file.
    """
    cov_slim = cov_df[["Element_symbol", "Gene", "Drug", "Pct_coverage"]].copy()
    cov_slim = cov_slim.rename(columns={"Pct_coverage": "Pct_coverage_cov"})

    merged = pd.merge(non_syn_df, cov_slim, on="Element_symbol", how="outer")

    merged["Pct_coverage"] = merged["Pct_coverage"].combine_first(merged["Pct_coverage_cov"])
    merged.drop(columns=["Pct_coverage_cov"], inplace=True)

    def fill_gene(row):
        val = row.get("Gene", "")
        if pd.notna(val) and str(val).strip():
            return val
        return _gene_prefix(str(row.get("Element_symbol", "")))

    def fill_drug(row):
        val = row.get("Drug", "")
        if pd.notna(val) and str(val).strip():
            return val
        return DRUG_LABEL

    merged["Gene"] = merged.apply(fill_gene, axis=1)
    merged["Drug"] = merged.apply(fill_drug, axis=1)
    merged = slim_to_report_columns(merged)

    return merged


# ---------------------------------------------------------------------------
# Step 3b -- Add acquired colistin-resistance genes from the full _AMR.txt
#            (in-memory only, no file write)  (per sample)
# ---------------------------------------------------------------------------

def step3b_add_acquired_colistin_genes(base_df: pd.DataFrame,
                                        amr_full_df: pd.DataFrame) -> pd.DataFrame:
    """
    Supplement base_df with acquired colistin-resistance genes from the
    full AMRFinderPlus report (rows where Subtype != "POINT" AND
    Class/Subclass mentions COLISTIN or POLYMYXIN -- e.g. mcr-like genes,
    which are acquired elements rather than chromosomal point mutations and
    therefore never appear in the colistin gene panel).

    A gene is skipped if it is already present in base_df["Gene"]
    (case-insensitive) from the MUT-derived Step 3 data, so nothing is
    duplicated.
    """
    if amr_full_df is None or amr_full_df.empty:
        return base_df

    is_acquired = amr_full_df["Subtype"] != "POINT"
    is_colistin = (
        amr_full_df["Class"].astype(str).str.upper().str.contains("COLISTIN|POLYMYXIN", regex=True, na=False)
        | amr_full_df["Subclass"].astype(str).str.upper().str.contains("COLISTIN|POLYMYXIN", regex=True, na=False)
    )
    acquired = amr_full_df[is_acquired & is_colistin].copy()
    if acquired.empty:
        return base_df

    existing_genes = {str(g).strip().lower() for g in base_df["Gene"].dropna().unique()}

    new_rows = []
    seen_new: set[str] = set()
    for _, row in acquired.iterrows():
        gene_name = str(row.get("Element_symbol", "")).strip()
        key = gene_name.lower()
        if not gene_name or key in existing_genes or key in seen_new:
            continue
        seen_new.add(key)
        new_rows.append({
            "Element_symbol": gene_name,
            "Pct_coverage": row.get("Pct_coverage"),
            "Gene": gene_name,
            "Drug": DRUG_LABEL,
        })

    if not new_rows:
        return base_df

    return pd.concat([base_df, pd.DataFrame(new_rows)], ignore_index=True)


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
# Step 4 -- Colistin exclusion filter (in-memory only, no file write)
# ---------------------------------------------------------------------------

def step4_filter(base_df: pd.DataFrame,
                  exclude_terms: set[str],
                  cov_threshold: float) -> pd.DataFrame:
    """
    Input is already restricted to colistin genes (REPORT_COLUMNS schema).

    Exclude a row if ANY of these conditions holds:
      1. normalize_symbol(Element_symbol) is in the colistin exclusion set.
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

    mask = base_df.apply(should_exclude, axis=1)
    return base_df[~mask].copy()


# ---------------------------------------------------------------------------
# Step 5 -- Fold flagged mgrB upstream hits into the colistin report and
#           write col_filtered_mut.txt  (per sample)
# ---------------------------------------------------------------------------

def _mgrb_hits_as_extended_rows(mgrb_df: pd.DataFrame) -> pd.DataFrame:
    """
    Convert the per-sample mgrB_upstream_check.txt table (flagged hits only)
    into rows matching COLISTIN_REPORT_COLUMNS, ready to append to the
    colistin report. Returns an empty (correctly-columned) frame if mgrb_df
    is empty.
    """
    if mgrb_df is None or mgrb_df.empty:
        return pd.DataFrame(columns=COLISTIN_REPORT_COLUMNS)

    rows = []
    for _, row in mgrb_df.iterrows():
        rows.append({
            "Element_symbol": f"{row.get('Gene', MGRB_GENE_NAME)}_upstream_risk",
            "Pct_coverage": row.get("Pct_coverage"),
            "Gene": row.get("Gene", MGRB_GENE_NAME),
            "Drug": DRUG_LABEL,
            "Contig_id": row.get("Contig_id"),
            "Start": row.get("Start"),
            "Stop": row.get("Stop"),
            "Strand": row.get("Strand"),
            "Check": row.get("Check"),
            "Result": row.get("Result"),
            "Details": row.get("Details"),
        })
    return pd.DataFrame(rows, columns=COLISTIN_REPORT_COLUMNS)


def step5_add_mgrb_upstream_hits(colistin_df: pd.DataFrame,
                                  mgrb_df: pd.DataFrame,
                                  sample_dir: Path) -> pd.DataFrame:
    """
    Fold the flagged rows of mgrB_upstream_check.txt into the colistin table
    so the final report captures both:
      - sequence-level mutations/disruptions (Steps 1-4), and
      - upstream risk to mgrB that wouldn't otherwise show up as a
        sequence-level disruption (contig break or IS element near mgrB).

    mgrb_df is the PER-SAMPLE table returned by check_mgrb_upstream(), which
    already contains only genuine hits (never the "N/A" placeholder rows --
    those are only introduced later, in the concatenated
    all_samples_mgrB_upstream_check.txt, for samples with zero hits). So
    every row here, if any, is folded in as-is.

    Output schema is COLISTIN_REPORT_COLUMNS: the original four
    REPORT_COLUMNS plus MGRB_EXTRA_COLUMNS (Contig_id/Start/Stop/Strand/
    Check/Result/Details). Rows coming from Steps 1-4 leave the extra
    columns blank; rows coming from the mgrB check leave Drug fixed to
    "COLISTIN". This is the single write of col_filtered_mut.txt.
    """
    base = colistin_df.copy()
    for col in COLISTIN_REPORT_COLUMNS:
        if col not in base.columns:
            base[col] = pd.NA
    base = base[COLISTIN_REPORT_COLUMNS]

    mgrb_rows = _mgrb_hits_as_extended_rows(mgrb_df)
    combined = pd.concat([base, mgrb_rows], ignore_index=True) if not mgrb_rows.empty else base

    out_path = sample_dir / "col_filtered_mut.txt"
    combined.to_csv(out_path, sep="\t", index=False)
    return combined


# ---------------------------------------------------------------------------
# Per-sample orchestration
# ---------------------------------------------------------------------------

def process_sample(mut_fp: Path,
                    colistin_genes: list[str],
                    exclude_terms: set[str],
                    cov_threshold: float,
                    output_dir: Path,
                    amr_full_df: pd.DataFrame,
                    assembly_type: str,
                    fasta_path: Path,
                    is_blast_path: Path | None) -> tuple[str, pd.DataFrame, pd.DataFrame]:
    """
    Run the full colistin pipeline for one sample.
    Returns the sample name, its colistin DataFrame (including any
    folded-in flagged mgrB upstream hits), and its mgrB upstream-check
    DataFrame.
    """
    sample = mut_fp.stem.replace("_MUT", "")
    smp_dir = sample_output_dir(output_dir, sample)

    df = load_mut_file(mut_fp)

    non_syn_df = step1_colistin_nonsynonymous(df, colistin_genes, smp_dir)
    cov_df, cov_df_full = step2_coverage(df, colistin_genes, smp_dir)
    base_df = step3_merge(non_syn_df, cov_df)
    base_df = step3b_add_acquired_colistin_genes(base_df, amr_full_df)
    mgrb_df = check_mgrb_upstream(cov_df_full, amr_full_df, df, assembly_type,
                                   fasta_path, is_blast_path, smp_dir)
    colistin_df = step4_filter(base_df, exclude_terms, cov_threshold)
    colistin_df = step5_add_mgrb_upstream_hits(colistin_df, mgrb_df, smp_dir)

    outputs = ["non_synonymous_mut.txt", "cov_mut.txt",
               "mgrB_upstream_check.txt", "col_filtered_mut.txt"]
    statuses = ["OK" if (smp_dir / f).exists() else "MISSING" for f in outputs]
    print(f"  [{sample}]  " + "  ".join(f"{f}:{s}" for f, s in zip(outputs, statuses)))

    return sample, colistin_df, mgrb_df


# ---------------------------------------------------------------------------
# Concatenated output across all samples
# ---------------------------------------------------------------------------

def write_concatenated_col_filtered(col_results: list[tuple[str, pd.DataFrame]],
                                     output_dir: Path) -> None:
    """
    Writes all_samples_col_filtered.txt using COLISTIN_REPORT_COLUMNS, so the
    concatenated report includes the same mgrB-upstream-hit rows that Step 5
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


def write_col_type_summary(col_results: list[tuple[str, pd.DataFrame]],
                            output_dir: Path) -> None:
    """
    Derive a new, separate cohort-level report from the SAME per-sample
    colistin DataFrames used by write_concatenated_col_filtered() --
    does NOT read from or modify all_samples_col_filtered.txt or any
    per-sample file.

    One row per sample, three columns:
      Sample    -- sample name
      Col_Type  -- "ColS" if the sample has no genuine colistin mechanism
                   hit (i.e. col_df is empty, meaning col_filtered_mut.txt
                   is the N/A placeholder), "ColR" otherwise.
      Mechanism -- every Element_symbol found for that sample (e.g. from
                   multiple mechanisms/rows in col_filtered_mut.txt),
                   de-duplicated in order and joined with " , ".
                   "N/A" for ColS samples.

    Writes all_samples_col_type_summary.txt.
    """
    out_path = output_dir / "all_samples_col_type_summary.txt"
    records = []

    for sample, col_df in col_results:
        symbols: list[str] = []
        if col_df is not None and not col_df.empty and "Element_symbol" in col_df.columns:
            for s in col_df["Element_symbol"].tolist():
                if pd.isna(s):
                    continue
                s = str(s).strip()
                if not s or s.upper() == "N/A":
                    continue
                symbols.append(s)

        # de-duplicate while preserving first-seen order
        seen: set[str] = set()
        ordered: list[str] = []
        for s in symbols:
            if s not in seen:
                seen.add(s)
                ordered.append(s)

        if ordered:
            records.append({"Sample": sample, "Col_Type": "ColR", "Mechanism": " , ".join(ordered)})
        else:
            records.append({"Sample": sample, "Col_Type": "ColS", "Mechanism": "N/A"})

    result_df = pd.DataFrame(records, columns=["Sample", "Col_Type", "Mechanism"])
    result_df.to_csv(out_path, sep="\t", index=False)

    n_colr = sum(1 for r in records if r["Col_Type"] == "ColR")
    print(f"[Concat] All-sample colistin type summary -> {out_path}")
    print(f"         {len(records)} samples  |  {n_colr} ColR  |  {len(records) - n_colr} ColS")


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
    """Run the full ColRfinder (colistin-only) pipeline from a parsed argparse.Namespace."""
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
    print(f"Drug          : {DRUG_LABEL} (colistin-only pipeline)")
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

    colistin_genes = parse_gene_list(args.organism)
    print(f"\nColistin gene panel: {len(colistin_genes)} genes")

    exclude_terms = parse_exclude_list(args.organism)
    print(f"Colistin exclusion list: {len(exclude_terms)} entries")
    print(f"Coverage threshold: {args.cov_threshold}%\n")

    print("Processing samples:")
    col_results: list[tuple[str, pd.DataFrame]] = []
    mgrb_results: list[tuple[str, pd.DataFrame]] = []

    for mut_fp in mut_files:
        sample = mut_fp.stem.replace("_MUT", "")
        fasta_path = fasta_by_sample[sample]
        amr_full_df = amr_full_dfs[sample]
        is_blast_path = (annotation_dir / f"{sample}_IS.txt") if args.assembly_type == "long" else None

        sample_name, colistin_df, mgrb_df = process_sample(
            mut_fp, colistin_genes, exclude_terms,
            args.cov_threshold, output_dir,
            amr_full_df, args.assembly_type, fasta_path, is_blast_path,
        )
        col_results.append((sample_name, colistin_df))
        mgrb_results.append((sample_name, mgrb_df))

    write_concatenated_col_filtered(col_results, output_dir)
    write_col_type_summary(col_results, output_dir)
    write_concatenated_mgrb_check(mgrb_results, output_dir)
    print(f"\nDone. Per-sample results written to: {output_dir}/<sample>/")
    print(f"Annotation files (AMR/MUT/IS) written to: {annotation_dir}/")
