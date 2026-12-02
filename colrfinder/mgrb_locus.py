"""
colrfinder.mgrb_locus
=====================
mgrB promoter + gene disruption check (port of mgrB_check v7).

Called by core.process_sample() for every sample of an organism whose gene
panel contains mgrB. Works from the assembly FASTA alone; an assembly graph
(GFA) and an ISfinder database are both optional and only improve how much
detail is reported about an insertion.

Method
------
1. BLAST a fixed 344 bp query (200 bp promoter + 144 bp mgrB,
   K. pneumoniae HS11286 NC_016845.1:3337154-3337497, minus strand) against
   the assembly.
2. Interpret the hits:
     one hit covering everything  -> promoter and gene intact
     two complementary hits       -> locus split by an insertion
     one partial hit              -> TRUNCATED (the rest is not found)
     no hit                       -> NOT_FOUND (check species / assembly)
3. Alignment overhang into the insert is trimmed (only inside the region
   both pieces cover), so IS bases are never reported as mgrB mutations.
3b. Promoter differences become features (``mgrBprom_T-32A``,
   ``mgrBprom_del-20_-6``, ``mgrBprom_ins-14AC``), and the distance from the
   transcription start of any promoter lesion is reported, so the classifier
   can tell a difference inside the regulatory region (PROMOTER_WINDOW bp:
   the -35 and -10 elements and the 5' UTR) from one further upstream.
4. IS identification, strongest evidence first:
     a. both pieces on one contig (long-read / hybrid assemblies): BLAST the
        insert; the IS ends then define the junction and TSD exactly
     b. GFA path linking the two break-ends: BLAST the full-length segment(s)
     c. GFA neighbour of a single break-end (one-sided evidence)
5. The TSD length is compared with the expected TSD of the IS family.

Requirements
------------
blastn on PATH. IS naming additionally needs an ISfinder BLAST database
(``is_db``); GFA-based IS naming for fragmented assemblies needs ``gfa_path``.
Both are optional -- without them the disruption is still detected, the IS
just isn't named.
"""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator

import pandas as pd

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

PROM_LEN = 200

# Only this many bp upstream of the transcription start are regulatory: the -35
# and -10 elements and the 5' UTR lie inside ~60 bp. Promoter differences and
# promoter lesions further upstream are reported but flagged out of window.
# The BLAST query keeps all 200 bp -- the extra sequence anchors the alignment
# and is what lets an insertion be localised at all.
PROMOTER_WINDOW = 60

PROMOTER_FEATURE_PREFIX = "mgrBprom_"

MGRB_LOCUS_REF = "K. pneumoniae HS11286 NC_016845.1:3337154-3337497 (minus strand)"
MGRB_LOCUS_SEQ = (
    "AAGATAGCCACCAAGATAATAGTACGAATGATTAATCGCATTGATGCCTCATTATTTGTATGATCCCTGG"
    "CGTGATTTTGACACGAACACGTTTTGAAACAAGTCGATGATTCCTAAACTTACCTTTCGTAATACAGTTA"
    "GCCGCGGTTTAAGAAGGCCGTGCTATCCTGGCGACATTGCGTACTGATGCGGAGAGTGGAGTGAAAAAAT"
    "TACGGTGGGTTTTACTGATAGTCATCATAGCAGGCTGCCTGTTGCTGTGGACTCAGATGCTTAACGTAAT"
    "GTGCGACCAGGATGTTCAGTTTTTCAGCGGCATTTGCACTATTAATAAATTTATTCCGTGGTAA"
)

INTACT = "intact"
DISRUPTED = "DISRUPTED"
TRUNCATED = "TRUNCATED/MISSING"
NOT_FOUND = "NOT_FOUND"

MGRB_LOCUS_COLUMNS = [
    "Promoter_status", "mgrB_status", "Insertion_site", "TSD", "TSD_region",
    "TSD_source", "Layout", "Promoter_differences", "Promoter_features",
    "Promoter_lesion_offset", "Promoter_in_window", "mgrB_differences",
    "IS_call", "IS_runner_up", "IS_evidence", "TSD_check", "Contig_id",
]

# Assembly-graph search limits
MAX_PATH_NODES = 4
MAX_PATH_LEN = 12_000
MAX_NEIGHBOUR_LEN = 20_000
BREAKEND_WARN_DIST = 20          # warn if a break-end is further than this from a contig end

# IS boundary refinement
IS_FLANK = 30
MAX_TSD = 20

# Expected TSD length (bp) by (family, group); group None = any group
TSD_EXPECT = {
    ("IS1", None): (8, 9),
    ("IS5", "IS903"): (9, 9),
    ("IS5", "IS5"): (4, 4),
    ("IS6", None): (8, 8),
}

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq: str) -> str:
    """Reverse complement."""
    return seq.translate(_COMPLEMENT)[::-1]


def _flip(orientation: str) -> str:
    return "-" if orientation == "+" else "+"


# ---------------------------------------------------------------------------
# Position labels (query coordinates, gene orientation)
# ---------------------------------------------------------------------------

def lab(pos: int) -> str:
    """Human-readable label for a 1-based query position."""
    return f"promoter -{PROM_LEN - pos + 1}" if pos <= PROM_LEN else f"mgrB nt {pos - PROM_LEN}"


def region(pos: int) -> str:
    return "promoter" if pos <= PROM_LEN else "mgrB"


def span(a: int, b: int) -> str:
    """Human-readable label for a query interval."""
    a, b = min(a, b), max(a, b)
    if a == b:
        return lab(a)
    if a > PROM_LEN:
        return f"mgrB nt {a - PROM_LEN}-{b - PROM_LEN}"
    if b <= PROM_LEN:
        return f"promoter {lab(a).split()[1]} to {lab(b).split()[1]}"
    return f"{lab(a)} to {lab(b)}"


def tss_offset(pos: int) -> int | None:
    """Distance from the transcription start of a promoter query position."""
    return PROM_LEN - pos + 1 if pos <= PROM_LEN else None


# ---------------------------------------------------------------------------
# Promoter differences -> features
# ---------------------------------------------------------------------------

_SNV = re.compile(r"^promoter (-?\d+) ([ACGTN]+)>([ACGTN]+)$")
_DEL = re.compile(r"^promoter (-?\d+) del ([ACGTN]+)$")
_INS = re.compile(r"^promoter (-?\d+) ins ([ACGTN]+)$")


def _runs(xs: list[int]) -> list[tuple[int, int]]:
    if not xs:
        return []
    out, start, prev = [], xs[0], xs[0]
    for x in xs[1:]:
        if x != prev + 1:
            out.append((start, prev))
            start = x
        prev = x
    out.append((start, prev))
    return out


def promoter_features(text: str, prefix: str = PROMOTER_FEATURE_PREFIX) -> list[str]:
    """
    Turn a Promoter_differences string into features.

        promoter -32 T>A                 -> mgrBprom_T-32A
        promoter -20 del G ... -6 del A  -> mgrBprom_del-20_-6
        promoter -14 ins AC              -> mgrBprom_ins-14AC

    Consecutive deleted positions are merged into one run. The prefix is
    deliberately not "mgrB_promoter_": that pattern is an anchor (an mgrB
    lesion, never excluded), which would stop background SNVs such as -129 G>T
    from ever reaching the exclusion list.
    """
    text = str(text).strip()
    if text in ("", "-", "none", "NA", "N/A"):
        return []
    feats, dels, unknown = [], [], []
    for tok in (t.strip() for t in text.split(";")):
        if not tok:
            continue
        if m := _SNV.match(tok):
            feats.append(f"{prefix}{m.group(2)}{m.group(1)}{m.group(3)}")
        elif m := _DEL.match(tok):
            dels.append(int(m.group(1)))
        elif m := _INS.match(tok):
            feats.append(f"{prefix}ins{m.group(1)}{m.group(2)}")
        else:
            unknown.append(tok)
    for lo, hi in _runs(sorted(dels)):
        feats.append(f"{prefix}del{lo}" if lo == hi else f"{prefix}del{lo}_{hi}")
    if unknown:
        print(f"    [WARN] unparsed promoter token(s): {unknown}")
    return sorted(feats)


def describe_junction(e1: int, s2: int, q_first: int, q_last: int) -> dict:
    """
    Describe an insertion junction.

    ``e1``  last query base of the upstream piece
    ``s2``  first query base of the downstream piece
    The locus therefore reads q_first..e1, <insert>, s2..q_last.
    """
    info = {
        "site": f"after {lab(e1)}",
        "layout": f"[{lab(q_first)} ... {lab(e1)}] - IS - [{lab(s2)} ... {lab(q_last)}]",
    }
    if s2 <= e1:  # overlap -> target-site duplication
        k = e1 - s2 + 1
        info.update(tsd=f"{MGRB_LOCUS_SEQ[s2 - 1:e1]} ({k} bp)", tsd_len=k, region=span(s2, e1))
    elif s2 == e1 + 1:
        info.update(tsd="none", tsd_len=0, region="-")
    else:  # gap -> some locus sequence deleted
        info.update(tsd="none", tsd_len=0, region=f"{span(e1 + 1, s2 - 1)} deleted")
    return info


# ---------------------------------------------------------------------------
# I/O and BLAST helpers
# ---------------------------------------------------------------------------

def read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA file into {first-word-of-header: sequence}."""
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


@contextmanager
def _temp_fasta(records: list[tuple[str, str]]) -> Iterator[str]:
    """Write records to a temporary FASTA file that is removed afterwards."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")
        path = fh.name
    try:
        yield path
    finally:
        os.unlink(path)


def _run_blastn(cmd: list[str], what: str) -> str:
    """Run blastn, turning failures into a readable RuntimeError."""
    try:
        return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    except FileNotFoundError as exc:
        raise RuntimeError("blastn was not found on PATH (install BLAST+).") from exc
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"{what} failed: {exc.stderr.strip()}") from exc


def blast_locus(fasta_path: Path) -> list[dict]:
    """BLAST the promoter+gene query against one assembly; returns hit dicts."""
    fields = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
              "evalue bitscore slen qseq sseq")
    with _temp_fasta([("mgrB_locus", MGRB_LOCUS_SEQ)]) as query:
        out = _run_blastn(
            ["blastn", "-task", "blastn", "-query", query, "-subject", str(fasta_path),
             "-evalue", "1e-3", "-outfmt", f"6 {fields}"],
            f"BLAST of the mgrB locus against {Path(fasta_path).name}",
        )

    hits = []
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 15:
            continue
        hit = dict(contig=f[1], pid=float(f[2]), qs=int(f[6]), qe=int(f[7]),
                   ss=int(f[8]), se=int(f[9]), bits=float(f[11]), slen=int(f[12]),
                   qseq=f[13], sseq=f[14])
        hit["cov"] = hit["qe"] - hit["qs"] + 1
        hit["lo"], hit["hi"] = min(hit["ss"], hit["se"]), max(hit["ss"], hit["se"])
        hits.append(hit)
    return hits


def blast_is(records: list[tuple[str, str]], is_db: str, task: str) -> list[list[str]]:
    """BLAST sequences against the ISfinder DB; returns raw outfmt-6 rows."""
    records = [(name, seq) for name, seq in records if len(seq) >= 20]
    if not records or not is_db:
        return []
    with _temp_fasta(records) as query:
        out = _run_blastn(
            ["blastn", "-task", task, "-query", query, "-db", is_db,
             "-evalue", "1e-5", "-max_target_seqs", "20",
             "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore slen qlen"],
            "BLAST against the ISfinder database",
        )
    return [line.split("\t") for line in out.splitlines() if line]


# ---------------------------------------------------------------------------
# Alignment handling
# ---------------------------------------------------------------------------

def _differences(hit: dict) -> list[tuple[int, str]]:
    """List (query_pos, description) for every mismatch/indel in an alignment."""
    out, pos = [], hit["qs"]
    for q_base, s_base in zip(hit["qseq"], hit["sseq"]):
        if q_base == "-":
            out.append((pos, f"ins {s_base}"))
            continue
        if q_base != s_base:
            out.append((pos, f"{q_base}>{s_base}" if s_base != "-" else f"del {q_base}"))
        pos += 1
    return out


def _qpos_list(hit: dict) -> list[float]:
    """Query position of every alignment column (insertions get x.5)."""
    out, pos = [], hit["qs"]
    for q_base in hit["qseq"]:
        if q_base == "-":
            out.append(pos - 0.5)
        else:
            out.append(pos)
            pos += 1
    return out


def _exact(a: str, b: str) -> bool:
    return a == b and a != "-"


def _apply_cut(hit: dict, keep_from: int, keep_to: int) -> int:
    """Trim an alignment to columns keep_from..keep_to; returns query bases removed."""
    q, s = hit["qseq"], hit["sseq"]
    sign = 1 if hit["se"] >= hit["ss"] else -1
    bases = lambda seq: sum(c != "-" for c in seq)  # noqa: E731
    head_q, head_s = bases(q[:keep_from]), bases(s[:keep_from])
    tail_q, tail_s = bases(q[keep_to + 1:]), bases(s[keep_to + 1:])

    hit["qs"] += head_q
    hit["qe"] -= tail_q
    hit["ss"] += sign * head_s
    hit["se"] -= sign * tail_s
    hit["qseq"], hit["sseq"] = q[keep_from:keep_to + 1], s[keep_from:keep_to + 1]
    hit["lo"], hit["hi"] = min(hit["ss"], hit["se"]), max(hit["ss"], hit["se"])
    hit["cov"] = hit["qe"] - hit["qs"] + 1
    return head_q + tail_q


def trim_break_side(hit: dict, side: str, shared_lo: int, shared_hi: int) -> int:
    """
    Remove a spurious extension of an mgrB alignment into the insert.

    Only the region covered by BOTH pieces is examined (the other piece
    supplies the true sequence there); the alignment is cut at the first
    mismatch/gap moving into the insert. Variants outside the shared region
    are never touched. Returns the number of query bases removed.
    """
    q, s = hit["qseq"], hit["sseq"]
    qpos = _qpos_list(hit)
    shared = [i for i in range(len(q)) if shared_lo <= qpos[i] <= shared_hi]
    bad = [i for i in shared if not _exact(q[i], s[i])]
    if not bad:
        return 0
    if side == "end" and bad[0] > 0:
        return _apply_cut(hit, 0, bad[0] - 1)
    if side == "start" and bad[-1] < len(q) - 1:
        return _apply_cut(hit, bad[-1] + 1, len(q) - 1)
    return 0


def _break_end(hit: dict, break_qpos: int) -> dict:
    """Describe which contig end the alignment break is closest to."""
    pos = hit["se"] if break_qpos == hit["qe"] else hit["ss"]
    end = "R" if (hit["slen"] - pos) <= (pos - 1) else "L"
    dist = hit["slen"] - pos if end == "R" else pos - 1
    return dict(contig=hit["contig"], end=end, slen=hit["slen"], dist_to_end=dist)


def _best_complement(candidates: list[dict], covered: set[int]) -> dict | None:
    """The hit that adds the most query bases not already covered."""
    best, best_new = None, 0
    for hit in candidates:
        new = len(set(range(hit["qs"], hit["qe"] + 1)) - covered)
        if new > best_new:
            best, best_new = hit, new
    return best


def _resolve_split(res: dict, status: dict, hit_a: dict, hit_b: dict) -> None:
    """Two complementary pieces: locus interrupted by an insertion."""
    first, second = sorted([hit_a, hit_b], key=lambda h: h["qs"])
    shared_lo, shared_hi = second["qs"], first["qe"]
    trim_break_side(first, "end", shared_lo, shared_hi)
    trim_break_side(second, "start", shared_lo, shared_hi)

    e1, s2 = first["qe"], second["qs"]
    res["junction"] = dict(e1=e1, s2=s2, q1=first["qs"], qN=second["qe"])
    res["J"] = describe_junction(e1, s2, first["qs"], second["qe"])

    lo, hi = (s2, e1) if s2 <= e1 else (e1, s2)
    for r in {region(lo), region(hi)}:
        status[r] = DISRUPTED

    # distance from the transcription start of the break, counted the same way
    # as the Insertion_site label ("after promoter -129" -> 129)
    if e1 < PROM_LEN:
        res["prom_lesion_offset"] = PROM_LEN - e1 + 1

    if first["contig"] == second["contig"]:
        # both pieces on one contig: the insert is assembled in place
        ins_lo = min(first["hi"], second["hi"]) + 1
        ins_hi = max(first["lo"], second["lo"]) - 1
        if ins_hi >= ins_lo:
            res["insert"] = dict(contig=first["contig"], lo=ins_lo, hi=ins_hi)
            res["pieces"] = [{k: h[k] for k in ("qs", "qe", "ss", "se")} for h in (first, second)]
    else:
        res["paired"] = True
        res["breakends"] = [_break_end(first, first["qe"]), _break_end(second, second["qs"])]


def _resolve_truncated(res: dict, status: dict, hit: dict, covered: set[int], qlen: int) -> None:
    """One partial piece: part of the locus is missing (e.g. contig ends inside it)."""
    missing = sorted(set(range(1, qlen + 1)) - covered)
    res["missing"] = f"{span(missing[0], missing[-1])} not found"
    for r in {region(missing[0]), region(missing[-1])}:
        status[r] = TRUNCATED
    missing_prom = [p for p in missing if p <= PROM_LEN]
    if missing_prom:
        res["prom_lesion_offset"] = PROM_LEN - max(missing_prom) + 1
    if hit["qs"] > 1:
        res["breakends"].append(_break_end(hit, hit["qs"]))
    if hit["qe"] < qlen:
        res["breakends"].append(_break_end(hit, hit["qe"]))


def assess_locus(hits: list[dict]) -> dict:
    """Promoter/gene status, junction, differences, and where to look for the IS."""
    qlen = len(MGRB_LOCUS_SEQ)
    status = {"promoter": INTACT, "mgrB": INTACT}
    res = dict(junction=None, J=None, missing=None, insert=None, pieces=None,
               paired=False, breakends=[], contigs="", prom_lesion_offset=None)
    chosen: list[dict] = []

    if not hits:
        status = {"promoter": NOT_FOUND, "mgrB": NOT_FOUND}
    else:
        hits = sorted(hits, key=lambda h: (h["cov"], h["bits"]), reverse=True)
        best = hits[0]
        chosen = [best]
        covered = set(range(best["qs"], best["qe"] + 1))
        if len(covered) < qlen - 2:  # not (nearly) the full locus in one hit
            partner = _best_complement(hits[1:], covered)
            if partner:
                chosen.append(partner)
                _resolve_split(res, status, best, partner)
            else:
                _resolve_truncated(res, status, best, covered, qlen)

    # sequence differences (collected after trimming so IS bases are excluded)
    diffs: dict[str, list[tuple[int, str]]] = {"promoter": [], "mgrB": []}
    seen: set[tuple[int, str]] = set()
    for hit in chosen:
        for pos, desc in _differences(hit):
            if (pos, desc) not in seen:
                seen.add((pos, desc))
                diffs[region(pos)].append((pos, f"{lab(pos)} {desc}"))

    def fmt(reg: str) -> str:
        return "; ".join(text for _, text in sorted(diffs[reg])) or "none"

    res.update(
        promoter_status=status["promoter"], mgrb_status=status["mgrB"],
        promoter_differences=fmt("promoter"), mgrb_differences=fmt("mgrB"),
        contigs=";".join(dict.fromkeys(h["contig"] for h in chosen)),
    )
    return res


# ---------------------------------------------------------------------------
# Assembly graph (GFA) helpers
# ---------------------------------------------------------------------------

def _parse_gfa(path: Path, fasta: dict[str, str]):
    """
    Parse a GFA file.

    Returns (segments, depths, adjacency). Segment names must match the
    assembly FASTA headers for the break-end contigs to be found in the graph.
    """
    segs: dict[str, str] = {}
    depth: dict[str, float] = {}
    adj: dict[tuple[str, str], list[tuple[str, str, int]]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                segs[f[1]] = f[2] if f[2] != "*" else fasta.get(f[1], "")
                for tag in f[3:]:
                    if tag.lower().startswith("dp:"):
                        depth[f[1]] = float(tag.split(":")[-1])
            elif f[0] == "L":
                a, oa, b, ob = f[1], f[2], f[3], f[4]
                m = re.match(r"(\d+)M", f[5]) if len(f) > 5 else None
                overlap = int(m.group(1)) if m else 0
                adj.setdefault((a, oa), []).append((b, ob, overlap))
                adj.setdefault((b, _flip(ob)), []).append((a, _flip(oa), overlap))
    return segs, depth, adj


def _oseq(segs: dict[str, str], seg: str, orient: str) -> str:
    return segs[seg] if orient == "+" else rc(segs[seg])


def _find_paths(start, target, adj, segs) -> list[list[tuple[str, str, int]]]:
    """All short simple paths between two oriented segments (depth-first)."""
    found: list[list[tuple[str, str, int]]] = []

    def dfs(node, path, length):
        for b, ob, overlap in adj.get(node, []):
            if (b, ob) == target:
                found.append(list(path))
                continue
            if b in (start[0], target[0]) or any(b == p[0] for p in path):
                continue
            if len(path) >= MAX_PATH_NODES:
                continue
            new_len = length + len(segs.get(b, "")) - overlap
            if new_len > MAX_PATH_LEN:
                continue
            path.append((b, ob, overlap))
            dfs((b, ob), path, new_len)
            path.pop()

    dfs(start, [], 0)
    return found


# ---------------------------------------------------------------------------
# IS identification
# ---------------------------------------------------------------------------

def _union_len(intervals) -> int:
    """Total length of the union of 1-based inclusive intervals."""
    total, cur = 0, None
    for a, b in sorted(intervals):
        if cur is None or a > cur[1] + 1:
            if cur:
                total += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    if cur:
        total += cur[1] - cur[0] + 1
    return total


def _rank_full(rows: list[list[str]]) -> list[dict]:
    """Collapse BLAST rows per IS reference and rank by bitscore / IS coverage."""
    per: dict[str, dict] = {}
    for f in rows:
        name, pid, bits = f[1], float(f[2]), float(f[8])
        slen, qlen = int(f[9]), int(f[10])
        d = per.setdefault(name, dict(name=name, bits=0.0, pid=pid, siv=[], qiv=[],
                                      slen=slen, qlen=qlen))
        d["siv"].append(tuple(sorted((int(f[6]), int(f[7])))))
        d["qiv"].append((int(f[4]), int(f[5])))
        if bits > d["bits"]:
            d["bits"], d["pid"] = bits, pid
    ranked = []
    for d in per.values():
        d["scov"] = 100 * _union_len(d["siv"]) / d["slen"]
        d["qcov"] = 100 * _union_len(d["qiv"]) / d["qlen"]
        ranked.append(d)
    return sorted(ranked, key=lambda d: (d["bits"], d["scov"]), reverse=True)


def _describe_is(d: dict) -> str:
    return f"{d['name']} ({d['pid']:.1f}% id, {d['scov']:.0f}% of IS length)"


def tsd_check(is_name: str, tsd_len: int) -> str:
    """Compare the observed TSD length with the IS family's expected length."""
    if not tsd_len:
        return "no TSD (cannot check)"
    parts = is_name.rsplit("_", 2)  # ISfinder names look like IS<name>_<family>_<group>
    if len(parts) < 3:
        return "family unknown"
    family, group = parts[1], parts[2]
    rng = TSD_EXPECT.get((family, group)) or TSD_EXPECT.get((family, None))
    if not rng:
        return f"{family}/{group}: no reference TSD length"
    expected = f"{rng[0]}" if rng[0] == rng[1] else f"{rng[0]}-{rng[1]}"
    verdict = "consistent" if rng[0] <= tsd_len <= rng[1] else "INCONSISTENT"
    return f"{verdict} ({tsd_len} bp; {family}/{group} expects {expected} bp)"


def _refine_by_is_boundary(fasta, insert, is_name, pieces, is_db) -> dict | None:
    """
    Locate the IS ends by BLASTing the insert +/- flank against the IS
    database; the TSD is the longest exact direct repeat flanking those ends.
    """
    seq = fasta[insert["contig"]]
    w0, w1 = max(1, insert["lo"] - IS_FLANK), min(len(seq), insert["hi"] + IS_FLANK)
    rows = [f for f in blast_is([("win", seq[w0 - 1:w1])], is_db, "megablast") if f[1] == is_name]
    if not rows:
        return None

    left = min(rows, key=lambda f: int(f[4]))
    right = max(rows, key=lambda f: int(f[5]))
    slen = int(left[9])

    # IS bases not covered by the alignment at either end (extrapolated)
    ss, se = int(left[6]), int(left[7])
    missing_left = ss - 1 if ss <= se else slen - ss
    ss, se = int(right[6]), int(right[7])
    missing_right = slen - se if ss <= se else se - 1

    is_lo = w0 + int(left[4]) - 1 - missing_left
    is_hi = w0 + int(right[5]) - 1 + missing_right
    left_flank = seq[max(0, is_lo - 1 - MAX_TSD):is_lo - 1]
    right_flank = seq[is_hi:is_hi + MAX_TSD]
    k = next((n for n in range(min(len(left_flank), len(right_flank)), 0, -1)
              if left_flank[-n:] == right_flank[:n]), 0)

    out = dict(is_lo=is_lo, is_hi=is_hi, is_len=is_hi - is_lo + 1, tsd_len=k,
               extrapolated=(missing_left + missing_right) > 0)
    if k:
        # map the TSD (contig coordinates) back onto the mgrB query
        piece = min(pieces, key=lambda h: min(h["ss"], h["se"]))
        if piece["se"] >= piece["ss"]:
            qmap = lambda c: piece["qs"] + (c - piece["ss"])  # noqa: E731
        else:
            qmap = lambda c: piece["qs"] + (piece["ss"] - c)  # noqa: E731
        out["a"], out["b"] = sorted((qmap(is_lo - k), qmap(is_lo - 1)))
    return out


def _graph_candidates(loc: dict, gfa_path: Path, fasta: dict[str, str]) -> tuple[list, str]:
    """Candidate insert sequences from the assembly graph, plus warning notes."""
    breakends = loc["breakends"]
    segs, depth, adj = _parse_gfa(Path(gfa_path), fasta)
    starts = [(b["contig"], "+" if b["end"] == "R" else "-") for b in breakends]
    candidates: list[tuple[str, str]] = []
    note = ""
    if any(b["dist_to_end"] > BREAKEND_WARN_DIST for b in breakends):
        note = f"; WARNING break-end >{BREAKEND_WARN_DIST} bp from contig end"

    # (b) both break-ends known: look for a path linking them
    if loc["paired"] and len(breakends) == 2:
        target = (breakends[1]["contig"], "-" if breakends[1]["end"] == "R" else "+")
        paths = _find_paths(starts[0], target, adj, segs)
        if paths:
            paths.sort(key=lambda p: (len(p), sum(len(segs[s]) for s, _, _ in p)))
            path = paths[0]
            if not path:
                note += "; break-ends linked directly (no insert in graph)"
            else:
                seq = "".join(_oseq(segs, s, o)[overlap:] for s, o, overlap in path)
                nodes = ",".join(f"{s}{o}" for s, o, _ in path)
                depths = "/".join(f"{depth[s]:.1f}" for s, _, _ in path if s in depth) or "?"
                evidence = (f"graph: both break-ends ({breakends[0]['contig']}, "
                            f"{breakends[1]['contig']}) link via segment(s) {nodes} "
                            f"({len(seq)} bp, depth {depths}x)")
                if len(paths) > 1:
                    evidence += f"; {len(paths)} paths found, shortest used"
                candidates.append((seq, evidence))
        else:
            note += "; no graph path between break-ends"

    # (c) fall back to the neighbours of each break-end (one-sided evidence)
    if not candidates:
        for start, b in zip(starts, breakends):
            for seg, orient, _ in adj.get(start, []):
                if len(segs.get(seg, "")) <= MAX_NEIGHBOUR_LEN:
                    candidates.append((
                        _oseq(segs, seg, orient),
                        f"graph (one-sided): contig {b['contig']} {b['end']}-end links to "
                        f"segment {seg} ({len(segs[seg])} bp, depth {depth.get(seg, 0):.1f}x)",
                    ))
    return candidates, note


def identify_is(loc: dict, fasta: dict[str, str],
                gfa_path: Path | None, is_db: str | None) -> dict:
    """Name the inserted IS element using the best available evidence."""
    out = dict(call="-", alt="-", evidence="-", refined=None)
    if not is_db:
        out["evidence"] = "no ISfinder database given"
        return out

    insert, breakends = loc.get("insert"), loc.get("breakends") or []
    candidates: list[tuple[str, str]] = []
    note = ""

    if insert:  # (a) insert assembled in place
        candidates.append((fasta[insert["contig"]][insert["lo"] - 1:insert["hi"]],
                           f"insert assembled in place on contig {insert['contig']}"))
    elif breakends and gfa_path and Path(gfa_path).exists():
        candidates, note = _graph_candidates(loc, gfa_path, fasta)
    elif breakends:
        note = "; no assembly graph given (IS naming for fragmented assemblies needs --gfa_dir)"

    # BLAST each candidate; the first non-one-sided hit wins, else the best one-sided
    best = None
    for seq, evidence in candidates:
        task = "megablast" if len(seq) >= 200 else "blastn"
        ranked = _rank_full(blast_is([("cand", seq)], is_db, task))
        if ranked and (best is None or ranked[0]["bits"] > best[0][0]["bits"]):
            best = (ranked, evidence)
            if not evidence.startswith("graph (one-sided)"):
                break

    if best:
        ranked, evidence = best
        top = ranked[0]
        out["call"] = _describe_is(top)
        out["is_name"] = top["name"]
        if len(ranked) > 1:
            out["alt"] = _describe_is(ranked[1])
        if insert and loc.get("pieces"):
            refined = _refine_by_is_boundary(fasta, insert, top["name"], loc["pieces"], is_db)
            out["refined"] = refined
            if refined:
                evidence = (f"IS assembled in place on contig {insert['contig']} "
                            f"({refined['is_len']} bp at {refined['is_lo']}-{refined['is_hi']})")
        elif insert:
            evidence += f" ({insert['hi'] - insert['lo'] + 1} bp)"
        if top["qcov"] < 70:
            evidence += (f"; IS covers only {top['qcov']:.0f}% of the insert "
                         f"(composite/extra sequence?)")
        out["evidence"] = evidence + note
    elif candidates:
        out["evidence"] = "insert/neighbour found but no ISfinder hit" + note
    else:
        out["evidence"] = f"no IS evidence{note}"
    return out


# ---------------------------------------------------------------------------
# Per-sample entry point
# ---------------------------------------------------------------------------

def run_mgrb_locus_check(fasta_path: Path, sample_dir: Path,
                         is_db: str | None = None,
                         gfa_path: Path | None = None) -> pd.DataFrame:
    """Run the full locus check for one assembly; writes mgrB_locus_check.txt (one row)."""
    loc = assess_locus(blast_locus(fasta_path))
    offset = loc["prom_lesion_offset"]
    row = dict(
        Promoter_status=loc["promoter_status"], mgrB_status=loc["mgrb_status"],
        Insertion_site="-", TSD="-", TSD_region="-", TSD_source="-", Layout="-",
        Promoter_differences=loc["promoter_differences"],
        Promoter_features=";".join(promoter_features(loc["promoter_differences"])) or "-",
        Promoter_lesion_offset="-" if offset is None else offset,
        Promoter_in_window=("-" if offset is None
                            else str(offset <= PROMOTER_WINDOW)),
        mgrB_differences=loc["mgrb_differences"],
        IS_call="-", IS_runner_up="-", IS_evidence="-", TSD_check="-",
        Contig_id=loc["contigs"],
    )

    if loc["missing"]:
        row["Insertion_site"] = loc["missing"]
    if loc["promoter_status"] == NOT_FOUND:
        row["IS_evidence"] = "mgrB locus not found: check species identity and assembly completeness"

    disrupted = DISRUPTED in (loc["promoter_status"], loc["mgrb_status"]) or loc["missing"]
    if disrupted:
        fasta = read_fasta(fasta_path)
        is_result = identify_is(loc, fasta, gfa_path, is_db)

        junction, source = loc["J"], "mgrB alignment"
        refined = is_result.get("refined")
        if refined and refined.get("tsd_len") and loc["junction"]:
            jn = loc["junction"]
            junction = describe_junction(refined["b"], refined["a"], jn["q1"], jn["qN"])
            source = "IS ends" + (" (extrapolated)" if refined["extrapolated"] else "")
        if junction:
            row.update(Insertion_site=junction["site"], TSD=junction["tsd"],
                       TSD_region=junction["region"], TSD_source=source,
                       Layout=junction["layout"])

        row.update(IS_call=is_result["call"], IS_runner_up=is_result["alt"],
                   IS_evidence=is_result["evidence"])
        if is_result["call"] != "-":
            row["TSD_check"] = tsd_check(is_result["is_name"],
                                         junction["tsd_len"] if junction else 0)

    df = pd.DataFrame([row], columns=MGRB_LOCUS_COLUMNS)
    df.to_csv(Path(sample_dir) / "mgrB_locus_check.txt", sep="\t", index=False)
    return df
