"""
colrfinder.data
===============
Embedded reference data.

  GENE_LIST_DATA      organism -> [gene, ...]            point-mutation panel
  EXCLUSION_COLISTIN  organism -> [element_symbol, ...]   lineage background
  COLS_LIST_COLISTIN  organism -> [entry, ...]            cancels an mgrB lesion

The K. pneumoniae lists are the `final/` lists of build_cv_lists.py, built on
the whole 1,761-isolate cohort. A line in the ColS list containing ' + ' is an
AND-rule: every feature in it must be present for the rule to fire.

The panel holds only genes AMRFinderPlus reports point mutations for. Acquired
colistin genes (mcr) are not listed: core.step3b_add_acquired_colistin_genes
picks them out of the full _AMR.txt report by drug class, so putting mcr here
would make every sample carry an uninformative mcr_absent row.

The mgrB locus check (mgrb_locus.py) runs for any organism whose panel contains
"mgrB"; its reference sequence is from K. pneumoniae.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

GENE_LIST_DATA: dict[str, list[str]] = {
    "Acinetobacter_baumannii": [
        "lpxA",
        "lpxC",
        "pmrA",
        "pmrB",
        "pmrC",
    ],
    "Klebsiella_pneumoniae": [
        "mgrB",
        "phoP",
        "phoQ",
        "pmrA",
        "pmrB",
    ],
}

EXCLUSION_COLISTIN: dict[str, list[str]] = {
    "Klebsiella_pneumoniae": [
        "mcr-9.2",
        "mgrBprom_C-134A", "mgrBprom_G-129T",
        "phoP_D145N", "phoP_M112I", "phoP_Q133L", "phoP_S72L", "phoP_T211I",
        "phoQ_G150D", "phoQ_H339D", "phoQ_H410Y", "phoQ_I207F", "phoQ_M307I",
        "phoQ_R480H",
        "pmrA_A217V", "pmrA_A37T", "pmrA_A41T", "pmrA_D149E", "pmrA_D86E",
        "pmrA_E57G", "pmrA_G144D", "pmrA_M66I", "pmrA_N131D", "pmrA_N219H",
        "pmrA_S64T",
        "pmrB_A170S", "pmrB_A228T", "pmrB_A282S", "pmrB_A5V", "pmrB_G345E",
        "pmrB_L213M", "pmrB_M175V", "pmrB_M285L", "pmrB_N105S", "pmrB_P344L",
        "pmrB_R236W", "pmrB_R256G", "pmrB_T240M", "pmrB_T246A", "pmrB_V257A",
        "pmrB_V280L", "pmrB_V59M",
    ],
    "Acinetobacter_baumannii": [],
}

COLS_LIST_COLISTIN: dict[str, list[str]] = {
    "Klebsiella_pneumoniae": [
        "phoP_A110S",
        "phoP_A48P",
        "phoP_D28Y",
        "phoP_G217R",
        "phoP_G217S",
        "phoP_Q216Ter",
        "phoP_disruption",
        "phoQ_E121K",
        "phoQ_P340L",
        "phoQ_P369Q",
        "phoQ_R291C",
        "phoQ_V446G",
        "phoQ_W113Ter",
        "phoQ_disruption",
        "phoP_disruption + phoQ_disruption",
    ],
    "Acinetobacter_baumannii": [],
}

_DISRUPTION_SUFFIXES = ("_disrupted", "_absent", "_disruption")


def normalize_symbol(symbol: str) -> str:
    """Collapse _disrupted / _absent onto the canonical _disruption."""
    for suffix in ("_disrupted", "_absent"):
        if symbol.endswith(suffix):
            return symbol[: -len(suffix)] + "_disruption"
    return symbol


def parse_gene_list(organism: str) -> list[str]:
    entries = GENE_LIST_DATA.get(organism.strip())
    if entries is None:
        available = ", ".join(sorted(GENE_LIST_DATA))
        sys.exit(
            f"[ERROR] Organism '{organism}' not found in the embedded gene list.\n"
            f"        Available: {available}"
        )
    seen: set[str] = set()
    genes: list[str] = []
    for gene in entries:
        gene = gene.strip()
        if gene and gene not in seen:
            seen.add(gene)
            genes.append(gene)
    return genes


def parse_exclude_list(organism: str) -> set[str]:
    entries = EXCLUSION_COLISTIN.get(organism.strip(), [])
    if not entries:
        print(f"[WARNING] No colistin exclusions defined for organism "
              f"'{organism}'; no exclusions applied.")
    return {normalize_symbol(str(e).strip()) for e in entries}


def parse_cols_list_data(organism: str) -> list[str]:
    entries = COLS_LIST_COLISTIN.get(organism.strip(), [])
    if not entries:
        print(f"[WARNING] No ColS list defined for organism '{organism}'; "
              f"mgrB lesions will never be cancelled.")
    return [str(e).strip() for e in entries if str(e).strip()]


def _read_symbol_file(path: str, organism: str | None, what: str) -> list[str]:
    p = Path(path)
    if not p.is_file():
        sys.exit(f"[ERROR] {what} not found: {path}")
    lines = [ln for ln in p.read_text().splitlines()
             if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        print(f"[WARNING] {what} is empty: {path}")
        return []

    delim = "\t" if "\t" in lines[0] else ","
    rows = list(csv.reader(lines, delimiter=delim))
    header = [c.strip().strip('"').lower() for c in rows[0]]

    if "element_symbol" in header:
        sym_i = header.index("element_symbol")
        org_i = header.index("organism") if "organism" in header else None
        out = []
        for row in rows[1:]:
            if len(row) <= sym_i:
                continue
            if org_i is not None and organism and len(row) > org_i:
                row_org = row[org_i].strip()
                if row_org and row_org != organism.strip():
                    continue
            out.append(row[sym_i])
        return [s.strip().strip('"') for s in out if s.strip()]
    # plain text: keep the whole line so ' + ' AND-rules survive
    return [ln.strip().strip('"') for ln in lines if ln.strip()]


def load_exclude_file(path: str, organism: str | None = None) -> set[str]:
    """Load an exclusion list from a file; REPLACES the embedded one."""
    return {normalize_symbol(s) for s in
            _read_symbol_file(path, organism, "--exclusion_file")}


def load_cols_list_file(path: str, organism: str | None = None) -> list[str]:
    """Load a ColS list from a file; REPLACES the embedded one."""
    return _read_symbol_file(path, organism, "--cols_list_file")


def list_organisms() -> None:
    all_orgs = sorted(set(GENE_LIST_DATA) | set(EXCLUSION_COLISTIN)
                      | set(COLS_LIST_COLISTIN))
    print("\nAvailable organisms (colistin):")
    print(f"  {'organism':<30}  {'panel':>5}  {'exclusions':>10}  {'ColS list':>9}")
    for org in all_orgs:
        print(f"  {org:<30}  {len(GENE_LIST_DATA.get(org, [])):>5}  "
              f"{len(EXCLUSION_COLISTIN.get(org, [])):>10}  "
              f"{len(COLS_LIST_COLISTIN.get(org, [])):>9}")
    sys.exit(0)
