"""
colrfinder.classify
===================
The frozen ColRfinder decision rule -- the classifier of build_cv_lists.py,
moved into the package unchanged.

Given a sample's colistin features, an exclusion list and a ColS list, the call
is made in four steps:

  1. normalise      <gene>_absent / <gene>_disrupted -> <gene>_disruption
  2. evidence       drop features that cannot be evidence of resistance:
                      - loss of function, except in mgrB (LOF_EVIDENCE_GENES).
                        mgrB is the negative regulator whose loss activates the
                        pathway; losing a positive effector cannot confer
                        resistance.
                      - an mgrB promoter difference further upstream than
                        PROMOTER_EVIDENCE_WINDOW bp, i.e. outside the -35/-10
                        elements and the 5' UTR.
                    then drop the exclusion list (lineage background).
  3. ColS override  if the sample carries an mgrB change AND a ColS-list single
                    or AND-rule, the mgrB change is cancelled: the lesion cannot
                    signal through a broken PhoPQ. ColS-list features are
                    matched on ALL features, including excluded ones, so a
                    lineage-background PhoQ variant can still cancel.
  4. call           ColR if anything is left, ColS otherwise.

Changing anything in this module changes the published performance.
"""

from __future__ import annotations

import fnmatch
import re

# colistin features; prefix match, so "mgrB" covers mgrBprom/mgrBnt/mgrBIS
COLISTIN_GENES = ("mgrB", "phoP", "phoQ", "pmrA", "pmrB", "mcr")

# loss of function is evidence of resistance only in mgrB
LOF_EVIDENCE_GENES = ("mgrB",)

# mgrB lesions: never removed by the exclusion list (the ColS list handles them)
ANCHORS = ("mgrB_disruption", "mgrB_*Ter*", "mgrB_*fs*", "mgrB_promoter_*")
NEVER_EXCLUDE = ANCHORS

# True = any mgrB change can be cancelled by the ColS list; False = only ANCHORS
COLS_LIST_ANY_MGRB = True

# an mgrB promoter difference counts as evidence only within this many bp of the
# transcription start. Applies to substitutions and indels (for an indel, the
# end nearest the start is used). Set to 0 to switch off.
PROMOTER_EVIDENCE_WINDOW = 60

PROMOTER_FEATURE_PREFIX = "mgrBprom_"


def normalize(sym: str) -> str:
    for suf in ("_disrupted", "_absent"):
        if sym.endswith(suf):
            return sym[: -len(suf)] + "_disruption"
    return sym


def gene_of(sym: str) -> str:
    return sym.split("_")[0] if "_" in sym else sym


def is_lof(f: str) -> bool:
    """Loss of function: a disruption call, a stop, or a frameshift."""
    return f.endswith("_disruption") or "Ter" in f or "fs" in f


def promoter_offset(f: str) -> int | None:
    """
    Distance from the transcription start of an mgrBprom_ feature, or None.

        mgrBprom_T-32A      -> 32
        mgrBprom_del-20_-6  -> 6
        mgrBprom_ins-14AC   -> 14
    """
    if not gene_of(f).startswith(PROMOTER_FEATURE_PREFIX.rstrip("_")):
        return None
    pos = [int(x) for x in re.findall(r"-(\d+)", f)]
    return min(pos) if pos else None


def is_evidence(f: str, promoter_window: int = PROMOTER_EVIDENCE_WINDOW) -> bool:
    if promoter_window:
        off = promoter_offset(f)
        if off is not None and off > promoter_window:
            return False
    return not is_lof(f) or gene_of(f).startswith(LOF_EVIDENCE_GENES)


def is_colistin(f: str) -> bool:
    return gene_of(f).startswith(COLISTIN_GENES)


def is_mgrb_gene(f: str) -> bool:
    """mgrB itself or an mgrB locus feature (mgrBprom/mgrBnt/mgrBIS)."""
    return gene_of(f).startswith("mgrB")


def is_anchor(f: str) -> bool:
    return any(fnmatch.fnmatchcase(f, p) for p in ANCHORS)


def is_protected(f: str) -> bool:
    return any(fnmatch.fnmatchcase(f, p) for p in NEVER_EXCLUDE)


def is_mgrb_target(f: str) -> bool:
    """An mgrB change the ColS list can cancel."""
    if COLS_LIST_ANY_MGRB:
        return is_anchor(f) or is_mgrb_gene(f)
    return is_anchor(f)


def parse_mechanism(x: str) -> frozenset[str]:
    """Parse a comma-separated Mechanism string into normalised colistin features."""
    x = str(x).strip().strip('"')
    if x.upper() in ("", "N/A", "NA", "NONE", "-"):
        return frozenset()
    return frozenset(f for f in (normalize(t.strip()) for t in x.split(",") if t.strip())
                     if is_colistin(f))


def parse_cols_list(lines) -> tuple[set[str], dict[frozenset[str], int]]:
    """
    Read cols_list.txt. A line with ' + ' is an AND-rule (every feature must be
    present); any other line is a single.
    """
    singles: set[str] = set()
    and_rules: dict[frozenset[str], int] = {}
    for raw in lines:
        line = str(raw).split("#")[0].strip()
        if not line:
            continue
        if " + " in line:
            g = frozenset(normalize(p.strip()) for p in line.split(" + ") if p.strip())
            if g:
                and_rules[g] = and_rules.get(g, 0) + 1
        else:
            singles.add(normalize(line))
    return singles, and_rules


def classify(features, exclusion: set[str], singles: set[str],
             and_rules: dict[frozenset[str], int],
             promoter_window: int = PROMOTER_EVIDENCE_WINDOW) -> dict:
    """
    Classify one sample. ``features`` are normalised colistin features.

    Returns call, the features that drove it, and the audit trail: which
    features were excluded, which could not be evidence, and which ColS-list
    entries matched.
    """
    fs = set(features)

    not_evidence = {f for f in fs if not is_evidence(f, promoter_window)}
    excluded = {f for f in fs - not_evidence if f in exclusion}
    remaining = fs - not_evidence - excluded

    # matched on ALL features, not just the surviving ones: an excluded
    # background variant must still be able to cancel an mgrB lesion
    matched_singles = fs & singles
    matched_and = [g for g in and_rules if g <= fs]
    matched_and_features = set().union(*matched_and) if matched_and else set()
    cols_feats = matched_singles | matched_and_features

    override = bool(cols_feats) and any(is_mgrb_target(f) for f in remaining)

    cancelled = remaining & cols_feats
    remaining -= cols_feats
    if override:
        cancelled |= {f for f in remaining if is_mgrb_target(f)}
        remaining = {f for f in remaining if not is_mgrb_target(f)}

    return {
        "call": "ColR" if remaining else "ColS",
        "evidence": sorted(remaining),
        "override": override,
        "cols_list_features": sorted(cols_feats),
        "cancelled": sorted(cancelled),
        "excluded": sorted(excluded),
        "not_evidence": sorted(not_evidence),
        "and_rules_matched": [" + ".join(sorted(g)) for g in matched_and],
    }


def verdict_of(f: str, result: dict,
               promoter_window: int = PROMOTER_EVIDENCE_WINDOW) -> str:
    """Per-feature label for the report."""
    if f in result["evidence"]:
        return "EVIDENCE"
    if f in result["cancelled"]:
        return "CANCELLED_BY_COLS_LIST"
    if f in result["cols_list_features"]:
        return "COLS_LIST"
    if f in result["excluded"]:
        return "EXCLUDED"
    off = promoter_offset(f)
    if off is not None and promoter_window and off > promoter_window:
        return f"OUTSIDE_{promoter_window}BP_WINDOW"
    if is_lof(f):
        return "LOF_NOT_EVIDENCE"
    return "NOT_EVIDENCE"
