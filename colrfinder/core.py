"""
colrfinder.core
===============
Core pipeline logic.

Workflow per sample
-------------------
  Step 0  AMRFinderPlus (skipped with --annotation_dir)
            full report      -> annotation/<sample>_AMR.txt  (-o)
            all positions    -> annotation/<sample>_MUT.txt  (--mutation_all)
  Step 1  panel genes, synonymous dropped  -> <sample>/non_synonymous_mut.txt
  Step 2  gene-level coverage summary      -> <sample>/cov_mut.txt
  Step 3  merge steps 1 + 2                -> (in memory)
  Step 3b acquired colistin genes (mcr) from _AMR.txt   -> (in memory)
  Step 3c mgrB locus check                 -> <sample>/mgrB_locus_check.txt
  Step 4  fold the locus result in: promoter difference features (mgrBprom_*),
          promoter lesion rows, mgrB disruption  -> the raw feature set
  Step 5  classify (see classify.py)       -> <sample>/col_filtered_mut.txt

Steps 1-4 collect features; they never decide anything. Every decision -- the
exclusion list, the evidence filter, the ColS-list override -- happens once, in
step 5, through colrfinder.classify. That is the same code path as
build_cv_lists.py, so a sample's call here is the call it gets in
cross-validation.

Why the exclusion list is no longer applied in step 4: a ColS-list feature must
be able to cancel an mgrB lesion even when it is itself lineage background
(phoQ_V446G, say). Filtering it out early would silently switch the override
off. The exclusion list is therefore applied inside classify(), to the evidence
set only.

mgrB promoter window
--------------------
Only PROMOTER_WINDOW bp upstream of the transcription start are regulatory. A
promoter difference further upstream is reported but is not evidence
(classify.PROMOTER_EVIDENCE_WINDOW).

A promoter *lesion* (an insertion or truncation) is treated differently: by
default it counts wherever it falls, which is what build_cv_lists.py does --
its annotation carries no position for the categorical call. Set
--gate_promoter_lesion to require the break to fall inside the window too.
That is biologically tighter but can disagree with a CV run on the same cohort,
so check first how many isolates it would move:

    awk -F'\\t' 'NR>1 && $12=="False"' all_samples_mgrB_locus_check.txt | wc -l

Column scope
------------
  * Steps 1 and 2 keep their natural AMRFinderPlus columns.
  * Steps 3-4 build a table with COLISTIN_REPORT_COLUMNS.
  * Step 5 adds Verdict: why each feature did or did not drive the call.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from glob import glob
from pathlib import Path

import pandas as pd

from . import classify as C
from .data import (
    load_cols_list_file, load_exclude_file, normalize_symbol, parse_cols_list_data,
    parse_exclude_list, parse_gene_list,
)
from .mgrb_locus import (
    DISRUPTED, INTACT, MGRB_LOCUS_COLUMNS, NOT_FOUND, PROMOTER_WINDOW, TRUNCATED,
    promoter_features, run_mgrb_locus_check,
)

COLUMN_NAMES = [
    "Protein_id", "Contig_id", "Start", "Stop", "Strand",
    "Element_symbol", "Element_name", "Scope", "Type", "Subtype",
    "Class", "Subclass", "Method", "Target_length", "Reference_seq_length",
    "Pct_coverage", "Pct_identity", "Alignment_length",
    "Closest_ref_accession", "Closest_ref_name", "HMM_accession", "HMM_description",
]

DRUG_LABEL = "COLISTIN"
FASTA_EXTENSIONS = ("*.fasta", "*.fa", "*.fna")
MGRB_GENE_NAME = "mgrB"

REPORT_COLUMNS = ["Element_symbol", "Pct_coverage", "Gene", "Drug"]
MGRB_EXTRA_COLUMNS = ["Contig_id", "Start", "Stop", "Strand", "Check", "Result", "Details"]
COLISTIN_REPORT_COLUMNS = REPORT_COLUMNS + MGRB_EXTRA_COLUMNS

MGRB_LOCUS_RESTORES_GENE_ROW = True
MGRB_PROMOTER_TRUNCATION_IS_FEATURE = True


# ---------------------------------------------------------------------------
# Dependency checks
# ---------------------------------------------------------------------------

def check_dependencies(is_db: str | None, needs_blast: bool,
                       needs_amrfinder: bool = True) -> None:
    required = (["amrfinder"] if needs_amrfinder else []) + (["blastn"] if needs_blast else [])
    missing = [tool for tool in required if shutil.which(tool) is None]
    if missing:
        sys.exit(f"[ERROR] Required tool(s) not found on PATH: {', '.join(missing)}")
    if is_db and not glob(f"{is_db}.n*"):
        sys.exit(f"[ERROR] --is_db does not look like a BLAST nucleotide database: {is_db}\n"
                 f"        (expected files such as {is_db}.nhr / {is_db}.nin / {is_db}.nsq)")


# ---------------------------------------------------------------------------
# AMRFinderPlus execution and loading
# ---------------------------------------------------------------------------

def collect_fasta_files(input_dir: Path) -> list[Path]:
    files: list[Path] = []
    for pattern in FASTA_EXTENSIONS:
        files.extend(input_dir.glob(pattern))
    files = sorted(set(files))
    if not files:
        sys.exit(f"[ERROR] No FASTA assembly files ({', '.join(FASTA_EXTENSIONS)}) "
                 f"found in: {input_dir}")
    return files


def run_amrfinderplus(fasta_files: list[Path], annotation_dir: Path,
                      amrfinder_organism: str, threads: int) -> None:
    """--mutation_all requires -O, hence --amrfinder_organism is mandatory."""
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
        print(f"  [amrfinder] {fp.name} -> {amr_out.name}  (+ {mut_out.name})")
        subprocess.run(cmd, check=True)


def _read_amrfinder_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=0, names=COLUMN_NAMES, low_memory=False)


def load_amr_report(amr_path: Path) -> pd.DataFrame:
    if not amr_path.exists():
        print(f"  [WARN] no {amr_path.name}; acquired colistin genes (mcr) will be missed")
        return pd.DataFrame(columns=COLUMN_NAMES)
    return _read_amrfinder_table(amr_path)


def load_mut_file(filepath: Path) -> pd.DataFrame:
    df = _read_amrfinder_table(filepath)
    df["Sample"] = filepath.stem.removesuffix("_MUT")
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
    True when the amino-acid letters either side of the position are identical.

        envZ_I412I     -> True
        ompK36_HN349RR -> False

    Tags that don't match LETTERS+DIGITS+LETTERS (_disrupted, complex indels,
    _STOP) are treated as non-synonymous and kept.
    """
    if "_" not in element_symbol:
        return False
    tag = element_symbol.split("_", 1)[1]
    match = re.match(r"^([A-Za-z]+)\d+([A-Za-z]+)$", tag)
    return bool(match) and match.group(1) == match.group(2)


def slim_to_report_columns(df: pd.DataFrame) -> pd.DataFrame:
    for col in REPORT_COLUMNS:
        if col not in df.columns:
            df[col] = pd.NA
    return df[REPORT_COLUMNS].copy()


# ---------------------------------------------------------------------------
# Step 1 -- panel genes, non-synonymous
# ---------------------------------------------------------------------------

def step1_colistin_nonsynonymous(df: pd.DataFrame, colistin_genes: list[str],
                                 sample_dir: Path) -> pd.DataFrame:
    gene_set = set(colistin_genes)
    symbols = df["Element_symbol"]
    in_panel = symbols.apply(lambda s: _gene_prefix(s) in gene_set)
    non_syn = df[in_panel & ~symbols.apply(is_synonymous)].copy()
    non_syn.to_csv(sample_dir / "non_synonymous_mut.txt", sep="\t", index=False)
    return non_syn


# ---------------------------------------------------------------------------
# Step 2 -- gene-level coverage summary
# ---------------------------------------------------------------------------

def step2_coverage(df: pd.DataFrame, colistin_genes: list[str],
                   sample_dir: Path) -> pd.DataFrame:
    """
      gene present in the MUT file  -> <gene>_disruption, coverage of first match
      gene absent from the MUT file -> <gene>_absent, coverage 0

    Fully-intact genes (a disruption row at 100% coverage) are dropped.
    """
    records = []
    for gene in colistin_genes:
        rows = df[df["Element_symbol"].str.startswith(gene + "_", na=False)]
        if rows.empty:
            symbol, coverage = f"{gene}_absent", 0.0
        else:
            symbol, coverage = f"{gene}_disruption", rows.iloc[0]["Pct_coverage"]
        records.append({"Gene": gene, "Drug": DRUG_LABEL,
                        "Element_symbol": symbol, "Pct_coverage": coverage})

    full = pd.DataFrame(records)
    is_disruption = full["Element_symbol"].str.endswith("_disruption", na=False)
    fully_covered = pd.to_numeric(full["Pct_coverage"], errors="coerce") == 100.0
    result = full[~(is_disruption & fully_covered)].copy()
    result.to_csv(sample_dir / "cov_mut.txt", sep="\t", index=False)
    return result


# ---------------------------------------------------------------------------
# Step 3 -- merge
# ---------------------------------------------------------------------------

def step3_merge(non_syn_df: pd.DataFrame, cov_df: pd.DataFrame) -> pd.DataFrame:
    cov_slim = cov_df[["Element_symbol", "Gene", "Drug", "Pct_coverage"]]
    cov_slim = cov_slim.rename(columns={"Pct_coverage": "Pct_coverage_cov"})

    merged = pd.merge(non_syn_df, cov_slim, on="Element_symbol", how="outer")
    merged["Pct_coverage"] = merged["Pct_coverage"].combine_first(merged["Pct_coverage_cov"])
    merged = merged.drop(columns=["Pct_coverage_cov"])

    def _blank(value) -> bool:
        return pd.isna(value) or not str(value).strip()

    merged["Gene"] = merged.apply(
        lambda r: _gene_prefix(r["Element_symbol"]) if _blank(r.get("Gene")) else r["Gene"], axis=1)
    merged["Drug"] = merged.apply(
        lambda r: DRUG_LABEL if _blank(r.get("Drug")) else r["Drug"], axis=1)
    return slim_to_report_columns(merged)


# ---------------------------------------------------------------------------
# Step 3b -- acquired colistin genes from the full _AMR.txt
# ---------------------------------------------------------------------------

def step3b_add_acquired_colistin_genes(base_df: pd.DataFrame,
                                       amr_full_df: pd.DataFrame) -> pd.DataFrame:
    """Non-POINT rows whose Class/Subclass mention COLISTIN or POLYMYXIN."""
    if amr_full_df is None or amr_full_df.empty:
        return base_df

    pattern = "COLISTIN|POLYMYXIN"
    is_colistin_class = (
        amr_full_df["Class"].astype(str).str.upper().str.contains(pattern, regex=True, na=False)
        | amr_full_df["Subclass"].astype(str).str.upper().str.contains(pattern, regex=True, na=False)
    )
    acquired = amr_full_df[(amr_full_df["Subtype"] != "POINT") & is_colistin_class]
    if acquired.empty:
        return base_df

    known = {str(g).strip().lower() for g in base_df["Gene"].dropna().unique()}
    new_rows = []
    for _, row in acquired.iterrows():
        gene = str(row.get("Element_symbol", "")).strip()
        if not gene or gene.lower() in known:
            continue
        known.add(gene.lower())
        new_rows.append({"Element_symbol": gene, "Pct_coverage": row.get("Pct_coverage"),
                         "Gene": gene, "Drug": DRUG_LABEL})

    if not new_rows:
        return base_df
    return pd.concat([base_df, pd.DataFrame(new_rows)], ignore_index=True)


# ---------------------------------------------------------------------------
# Step 3c -- mgrB locus check
# ---------------------------------------------------------------------------

def step3c_mgrb_locus(fasta_path: Path, is_db: str | None,
                      gfa_path: Path | None, sample_dir: Path) -> pd.DataFrame:
    return run_mgrb_locus_check(fasta_path, sample_dir, is_db=is_db, gfa_path=gfa_path)


def _locus_details(r: pd.Series) -> str:
    parts = []
    if r["Insertion_site"] != "-":
        parts.append(str(r["Insertion_site"]))
    if r["TSD"] not in ("-", "none"):
        parts.append(f"TSD {r['TSD']} = {r['TSD_region']} (from {r['TSD_source']})")
    if r["IS_call"] != "-":
        parts.append(f"IS {r['IS_call']}")
    if r["IS_evidence"] != "-":
        parts.append(str(r["IS_evidence"]))
    return "; ".join(parts)


# ---------------------------------------------------------------------------
# Step 4 -- fold the mgrB locus result into the feature table
# ---------------------------------------------------------------------------

def _locus_row(element_symbol: str, result: str, r: pd.Series,
               details: str | None = None) -> pd.DataFrame:
    return pd.DataFrame([{
        "Element_symbol": element_symbol, "Pct_coverage": pd.NA,
        "Gene": C.gene_of(element_symbol), "Drug": DRUG_LABEL,
        "Contig_id": r["Contig_id"], "Check": "mgrB_locus_blast",
        "Result": result, "Details": _locus_details(r) if details is None else details,
    }], columns=COLISTIN_REPORT_COLUMNS)


def _annotate(base: pd.DataFrame, mask: pd.Series, **values) -> None:
    for column, value in values.items():
        base.loc[mask, column] = value


def step4_add_mgrb_locus(colistin_df: pd.DataFrame, locus_df: pd.DataFrame | None,
                         gate_promoter_lesion: bool = False) -> pd.DataFrame:
    """
    Add every feature the locus check found:

      gene disrupted/truncated -> existing mgrB row(s) annotated; if there are
                                  none, an mgrB_disruption row is restored
      promoter differences     -> one mgrBprom_* row each
      promoter disrupted       -> mgrB_promoter_disruption
      promoter truncated       -> mgrB_promoter_truncated
      locus intact/not found   -> no new row; any mgrB row is annotated for review

    With gate_promoter_lesion, a promoter lesion whose break lies further
    upstream than PROMOTER_WINDOW bp is written with Result
    PROMOTER_*_OUTSIDE_WINDOW and does not become a feature.
    """
    base = colistin_df.copy()
    for col in COLISTIN_REPORT_COLUMNS:
        if col not in base.columns:
            base[col] = pd.NA
    base = base[COLISTIN_REPORT_COLUMNS].astype(object)

    if locus_df is None or locus_df.empty:
        return base

    r = locus_df.iloc[0]
    promoter, gene = r["Promoter_status"], r["mgrB_status"]
    is_mgrb = base["Gene"].astype(str) == MGRB_GENE_NAME

    # ---- gene ----
    if gene in (DISRUPTED, TRUNCATED):
        result = "GENE_DISRUPTED" if gene == DISRUPTED else "GENE_TRUNCATED"
        if is_mgrb.any():
            _annotate(base, is_mgrb, Contig_id=r["Contig_id"], Check="mgrB_locus_blast",
                      Result=result, Details=_locus_details(r))
        elif MGRB_LOCUS_RESTORES_GENE_ROW:
            base = pd.concat([base, _locus_row(f"{MGRB_GENE_NAME}_disruption", result, r)],
                             ignore_index=True)
    elif is_mgrb.any():
        note = "LOCUS_NOT_FOUND" if gene == NOT_FOUND else "LOCUS_INTACT_BY_BLAST"
        _annotate(base, is_mgrb, Check="mgrB_locus_blast", Result=note,
                  Details=f"mgrB differences: {r['mgrB_differences']}")

    # ---- promoter differences ----
    present = set(base["Element_symbol"].astype(str))
    for f in promoter_features(r["Promoter_differences"]):
        if f in present:
            continue
        off = C.promoter_offset(f)
        inside = off is None or off <= PROMOTER_WINDOW
        base = pd.concat([base, _locus_row(
            f, "PROMOTER_DIFFERENCE" if inside else "PROMOTER_DIFFERENCE_OUTSIDE_WINDOW", r,
            details=f"{off} bp upstream of the transcription start"
                    f"{'' if inside else f'; outside the {PROMOTER_WINDOW} bp window'}",
        )], ignore_index=True)

    # ---- promoter lesion ----
    lesion = None
    if promoter == DISRUPTED:
        lesion = (f"{MGRB_GENE_NAME}_promoter_disruption", "PROMOTER_DISRUPTED")
    elif promoter == TRUNCATED and MGRB_PROMOTER_TRUNCATION_IS_FEATURE:
        lesion = (f"{MGRB_GENE_NAME}_promoter_truncated", "PROMOTER_TRUNCATED")

    if lesion:
        symbol, result = lesion
        in_window = str(r.get("Promoter_in_window", "-"))
        if gate_promoter_lesion and in_window == "False":
            base = pd.concat([base, _locus_row(
                f"{symbol}_out_of_window", f"{result}_OUTSIDE_WINDOW", r,
                details=f"break {r['Promoter_lesion_offset']} bp upstream of the "
                        f"transcription start, outside the {PROMOTER_WINDOW} bp window; "
                        f"not counted as a feature",
            )], ignore_index=True)
        else:
            base = pd.concat([base, _locus_row(symbol, result, r)], ignore_index=True)
    return base


# ---------------------------------------------------------------------------
# Step 5 -- classify
# ---------------------------------------------------------------------------

def raw_features(base: pd.DataFrame) -> frozenset[str]:
    """The sample's normalised colistin feature set, before any filtering."""
    return frozenset(
        f for f in (normalize_symbol(str(s).strip()) for s in base["Element_symbol"].dropna())
        if f and f.upper() != "N/A" and C.is_colistin(f)
        and not f.endswith("_out_of_window")
    )


def step5_classify(base: pd.DataFrame, exclusion: set[str], singles: set[str],
                   and_rules: dict, sample_dir: Path,
                   promoter_window: int) -> tuple[pd.DataFrame, dict, frozenset[str]]:
    """Classify the sample and write col_filtered_mut.txt with a Verdict column."""
    feats = raw_features(base)
    result = C.classify(feats, exclusion, singles, and_rules, promoter_window)

    out = base.copy()
    out["Verdict"] = [
        "NOT_COLISTIN_GENE" if not C.is_colistin(normalize_symbol(str(s)))
        else "OUT_OF_WINDOW_NOT_COUNTED" if str(s).endswith("_out_of_window")
        else C.verdict_of(normalize_symbol(str(s)), result, promoter_window)
        for s in out["Element_symbol"].astype(str)
    ]
    out = out[COLISTIN_REPORT_COLUMNS + ["Verdict"]]
    out.to_csv(sample_dir / "col_filtered_mut.txt", sep="\t", index=False)
    return out, result, feats


# ---------------------------------------------------------------------------
# Per-sample orchestration
# ---------------------------------------------------------------------------

def process_sample(mut_fp: Path, colistin_genes: list[str], exclusion: set[str],
                   singles: set[str], and_rules: dict, output_dir: Path,
                   amr_full_df: pd.DataFrame, fasta_path: Path | None,
                   is_db: str | None = None, gfa_path: Path | None = None,
                   locus_row: pd.DataFrame | None = None,
                   gate_promoter_lesion: bool = False,
                   promoter_window: int = C.PROMOTER_EVIDENCE_WINDOW):
    """Returns (sample, report DataFrame, locus DataFrame|None, result dict, features)."""
    sample = mut_fp.stem.removesuffix("_MUT")
    smp_dir = sample_output_dir(output_dir, sample)
    df = load_mut_file(mut_fp)

    non_syn_df = step1_colistin_nonsynonymous(df, colistin_genes, smp_dir)
    cov_df = step2_coverage(df, colistin_genes, smp_dir)
    base_df = step3_merge(non_syn_df, cov_df)
    base_df = step3b_add_acquired_colistin_genes(base_df, amr_full_df)

    run_locus = MGRB_GENE_NAME in colistin_genes
    if locus_row is not None:
        locus_df = locus_row
        locus_df.to_csv(smp_dir / "mgrB_locus_check.txt", sep="\t", index=False)
    elif run_locus and fasta_path is not None:
        locus_df = step3c_mgrb_locus(fasta_path, is_db, gfa_path, smp_dir)
    else:
        locus_df = None

    base_df = step4_add_mgrb_locus(base_df, locus_df, gate_promoter_lesion)
    report, result, feats = step5_classify(base_df, exclusion, singles, and_rules,
                                           smp_dir, promoter_window)

    note = ""
    if locus_df is not None and len(locus_df):
        r = locus_df.iloc[0]
        note = f"  | mgrB promoter {r['Promoter_status']}, gene {r['mgrB_status']}"
        if str(r["IS_call"]) != "-":
            note += f", IS {str(r['IS_call']).split(' ')[0]}"
    ev = " , ".join(result["evidence"]) or "-"
    print(f"  [{sample}]  {result['call']:<4}  {ev}"
          + ("  (mgrB cancelled by " + ", ".join(result["cols_list_features"]) + ")"
             if result["override"] else "")
          + note)

    return sample, report, locus_df, result, feats


# ---------------------------------------------------------------------------
# Cohort-level outputs
# ---------------------------------------------------------------------------

def write_concatenated_col_filtered(col_results, output_dir: Path) -> None:
    out_path = output_dir / "all_samples_col_filtered.txt"
    cols = COLISTIN_REPORT_COLUMNS + ["Verdict"]
    all_cols = ["Sample"] + cols
    frames = []
    for sample, col_df in col_results:
        if col_df.empty:
            frames.append(pd.DataFrame([[sample] + ["N/A"] * len(cols)], columns=all_cols))
        else:
            df = col_df.reindex(columns=cols)
            df.insert(0, "Sample", sample)
            frames.append(df)
    pd.concat(frames, ignore_index=True).to_csv(out_path, sep="\t", index=False)
    print(f"[Concat] Per-feature detail -> {out_path}")


def write_col_type_summary(results, output_dir: Path) -> None:
    """
    all_samples_col_type_summary.txt -- the main output. Mechanism is the
    evidence that drove the call, so a ColR row says why it is ColR.
    """
    out_path = output_dir / "all_samples_col_type_summary.txt"
    records = []
    for sample, result in results:
        records.append({
            "Sample": sample,
            "Col_Type": result["call"],
            "Mechanism": " , ".join(result["evidence"]) or "N/A",
            "mgrB_cancelled_by": " , ".join(result["cols_list_features"]) if result["override"] else "-",
        })
    df = pd.DataFrame(records, columns=["Sample", "Col_Type", "Mechanism", "mgrB_cancelled_by"])
    df.to_csv(out_path, sep="\t", index=False)
    n_colr = int((df["Col_Type"] == "ColR").sum())
    n_ovr = int((df["mgrB_cancelled_by"] != "-").sum())
    print(f"[Concat] Colistin type summary -> {out_path}")
    print(f"         {len(df)} samples  |  {n_colr} ColR  |  {len(df) - n_colr} ColS"
          f"  |  {n_ovr} mgrB lesion(s) cancelled by the ColS list")


def write_annotation(features, output_dir: Path) -> None:
    """
    all_samples_Col_annotation.txt -- every raw colistin feature per sample,
    before the exclusion list and before the evidence filter. This is the input
    build_cv_lists.py expects, so a new cohort can go straight into
    cross-validation with no intermediate step.
    """
    out_path = output_dir / "all_samples_Col_annotation.txt"
    records = [{"Sample": s,
                "Col_Type": call,
                "Mechanism": '"' + " , ".join(sorted(fs)) + '"' if fs else "N/A"}
               for s, call, fs in features]
    pd.DataFrame(records, columns=["Sample", "Col_Type", "Mechanism"]).to_csv(
        out_path, sep="\t", index=False)
    print(f"[Concat] Raw feature annotation -> {out_path}")
    print(f"         feeds build_cv_lists.py directly: "
          f"python build_cv_lists.py --annot {out_path.name}")


def write_concatenated_mgrb_locus(locus_results, output_dir: Path) -> None:
    if not locus_results:
        return
    out_path = output_dir / "all_samples_mgrB_locus_check.txt"
    frames = []
    for sample, locus_df in locus_results:
        df = locus_df.reindex(columns=MGRB_LOCUS_COLUMNS).copy()
        df.insert(0, "Sample", sample)
        frames.append(df)
    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(out_path, sep="\t", index=False)

    not_intact = combined[(combined["Promoter_status"] != INTACT)
                          | (combined["mgrB_status"] != INTACT)]
    outside = combined[combined["Promoter_in_window"].astype(str) == "False"]
    print(f"[Concat] mgrB locus check -> {out_path}")
    print(f"         {len(combined)} samples  |  {len(not_intact)} with promoter/gene "
          f"not intact  |  {len(outside)} promoter lesion(s) outside the "
          f"{PROMOTER_WINDOW} bp window")


# ---------------------------------------------------------------------------
# Top-level pipeline runner
# ---------------------------------------------------------------------------

def _resolve_gfa(gfa_dir: Path | None, sample: str) -> Path | None:
    if gfa_dir is None:
        return None
    gfa_path = gfa_dir / f"{sample}.gfa"
    if gfa_path.exists():
        return gfa_path
    print(f"  [{sample}] no {gfa_path.name} in --gfa_dir; graph-based IS naming skipped")
    return None


def _load_locus_table(path: Path) -> dict[str, pd.DataFrame]:
    """Pre-computed all_samples_mgrB_locus_check.txt, one DataFrame per sample."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df = df[df["Sample"] != "Sample"]
    missing = [c for c in MGRB_LOCUS_COLUMNS if c not in df.columns]
    if missing:
        print(f"[WARN] {path.name} is missing column(s) {', '.join(missing)}; "
              f"filled with '-'. Re-run the locus check to get them.")
        for c in missing:
            df[c] = "-"
    df = df.drop_duplicates("Sample")
    return {r["Sample"]: pd.DataFrame([r])[MGRB_LOCUS_COLUMNS] for _, r in df.iterrows()}


def run_pipeline(args) -> None:
    output_dir = Path(args.output_dir)

    colistin_genes = parse_gene_list(args.organism)

    # both lists are on unless switched off; --no_lists switches off both
    no_lists = bool(getattr(args, "no_lists", False))
    no_exclusion = no_lists or bool(getattr(args, "no_exclusion_list", False))
    no_cols_list = no_lists or bool(getattr(args, "no_cols_list", False))

    exclusion_file = getattr(args, "exclusion_file", None)
    cols_list_file = getattr(args, "cols_list_file", None)
    if (no_exclusion and exclusion_file) or (no_cols_list and cols_list_file):
        sys.exit("[ERROR] a list was supplied and switched off in the same run")

    if no_exclusion:
        exclusion, exclusion_source = set(), "DISABLED"
    elif exclusion_file:
        exclusion = load_exclude_file(exclusion_file, args.organism)
        exclusion_source = exclusion_file
    else:
        exclusion = parse_exclude_list(args.organism)
        exclusion_source = "embedded list (colrfinder/data.py)"

    if no_cols_list:
        cols_entries, cols_source = [], "DISABLED"
    elif cols_list_file:
        cols_entries = load_cols_list_file(cols_list_file, args.organism)
        cols_source = cols_list_file
    else:
        cols_entries = parse_cols_list_data(args.organism)
        cols_source = "embedded list (colrfinder/data.py)"
    singles, and_rules = C.parse_cols_list(cols_entries)

    promoter_window = getattr(args, "promoter_window", None)
    promoter_window = C.PROMOTER_EVIDENCE_WINDOW if promoter_window is None else promoter_window
    gate_promoter_lesion = bool(getattr(args, "gate_promoter_lesion", False))

    is_db = getattr(args, "is_db", None)
    gfa_dir = Path(args.gfa_dir) if getattr(args, "gfa_dir", None) else None
    if gfa_dir is not None and not gfa_dir.exists():
        sys.exit(f"[ERROR] --gfa_dir not found: {gfa_dir}")

    # ---- where the AMRFinderPlus tables come from ----
    reuse = Path(args.annotation_dir) if getattr(args, "annotation_dir", None) else None
    input_dir = Path(args.input_dir) if getattr(args, "input_dir", None) else None
    if input_dir is not None and not input_dir.exists():
        sys.exit(f"[ERROR] --input_dir not found: {input_dir}")
    if reuse is not None and not reuse.exists():
        sys.exit(f"[ERROR] --annotation_dir not found: {reuse}")
    if reuse is None and input_dir is None:
        sys.exit("[ERROR] give --input_dir (run AMRFinderPlus) or --annotation_dir "
                 "(reuse existing _AMR.txt/_MUT.txt)")

    locus_table = None
    locus_file = getattr(args, "locus_file", None)
    if locus_file:
        locus_table = _load_locus_table(Path(locus_file))

    needs_blast = MGRB_GENE_NAME in colistin_genes and input_dir is not None \
        and locus_table is None
    check_dependencies(is_db, needs_blast, needs_amrfinder=reuse is None)

    output_dir.mkdir(parents=True, exist_ok=True)
    annotation_dir = reuse if reuse is not None else output_dir / "annotation"
    annotation_dir.mkdir(parents=True, exist_ok=True)

    (output_dir / "exclusion_list_used.txt").write_text(
        f"# source: {exclusion_source}\n" + "\n".join(sorted(exclusion)) + "\n")
    (output_dir / "cols_list_used.txt").write_text(
        f"# source: {cols_source}\n" + "\n".join(cols_entries) + "\n")

    fasta_by_sample: dict[str, Path] = {}
    if input_dir is not None:
        fasta_files = collect_fasta_files(input_dir)
        fasta_by_sample = {fp.stem: fp for fp in fasta_files}

    print(f"\nOrganism            : {args.organism}")
    print(f"Drug                : {DRUG_LABEL}")
    print(f"Gene panel          : {len(colistin_genes)} genes "
          f"({', '.join(colistin_genes)}) + acquired mcr from _AMR.txt")
    print(f"Exclusion list      : "
          + ("OFF -- lineage background is not removed" if no_exclusion
             else f"{len(exclusion)} entries  [{exclusion_source}]"))
    print(f"ColS list           : "
          + ("OFF -- an mgrB lesion is never cancelled" if no_cols_list
             else f"{len(singles)} singles, {len(and_rules)} AND-rule(s)  [{cols_source}]"))
    if no_exclusion or no_cols_list:
        print("                      calls from this run are NOT the cross-validated "
              "classifier; expect lower specificity")
    print(f"Promoter window     : {promoter_window} bp upstream"
          f"{' (also gates promoter lesions)' if gate_promoter_lesion else ''}")

    # ---- Step 0 ----
    if reuse is None:
        print("\nRunning AMRFinderPlus:")
        run_amrfinderplus(fasta_files, annotation_dir, args.amrfinder_organism, args.threads)
    else:
        print(f"\nReusing AMRFinderPlus output in {annotation_dir} "
              f"(AMRFinderPlus not run)")

    mut_files = sorted(annotation_dir.glob("*_MUT.txt"))
    if not mut_files:
        sys.exit(f"[ERROR] No *_MUT.txt found in {annotation_dir}")
    if input_dir is not None:
        wanted = set(fasta_by_sample)
        mut_files = [p for p in mut_files if p.stem.removesuffix("_MUT") in wanted] or mut_files
    print(f"{len(mut_files)} sample(s) to process")

    if locus_table is not None:
        print(f"mgrB locus check    : reused from {Path(locus_file).name} "
              f"({len(locus_table)} samples)")
    elif MGRB_GENE_NAME in colistin_genes and input_dir is None:
        print("mgrB locus check    : SKIPPED -- needs --input_dir (assemblies) or "
              "--locus_file. Promoter features and BLAST-confirmed mgrB disruptions "
              "will be missing.")

    # ---- Per-sample ----
    print("\nProcessing samples:")
    col_results, locus_results, call_results, feature_rows = [], [], [], []

    for mut_fp in mut_files:
        sample = mut_fp.stem.removesuffix("_MUT")
        amr_full_df = load_amr_report(annotation_dir / f"{sample}_AMR.txt")
        fasta_path = fasta_by_sample.get(sample)
        if input_dir is not None and fasta_path is None:
            print(f"  [{sample}] no assembly in --input_dir; mgrB locus check skipped")
        gfa_path = _resolve_gfa(gfa_dir, sample) if fasta_path is not None else None
        locus_row = None
        if locus_table is not None:
            locus_row = locus_table.get(sample)
            if locus_row is None:
                print(f"  [{sample}] no row in --locus_file; locus features missing")

        _, report, locus_df, result, feats = process_sample(
            mut_fp, colistin_genes, exclusion, singles, and_rules, output_dir,
            amr_full_df, fasta_path, is_db=is_db, gfa_path=gfa_path,
            locus_row=locus_row, gate_promoter_lesion=gate_promoter_lesion,
            promoter_window=promoter_window,
        )
        col_results.append((sample, report))
        call_results.append((sample, result))
        feature_rows.append((sample, result["call"], feats))
        if locus_df is not None and len(locus_df):
            locus_results.append((sample, locus_df))

    # ---- Cohort ----
    print()
    write_concatenated_col_filtered(col_results, output_dir)
    write_col_type_summary(call_results, output_dir)
    write_annotation(feature_rows, output_dir)
    write_concatenated_mgrb_locus(locus_results, output_dir)
    print(f"\nDone. Per-sample results -> {output_dir}/<sample>/")
