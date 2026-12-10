#!/usr/bin/env python3
"""The Far and New ends subsets of the sealed look (analysis freeze v4, sections 11, 12.3 steps 2 and 3, and 12.4).

``far`` (step 2: ground truth and Cvi-0 files only, no call file)
    Cvi-0 points: every Cvi-0 truth site in scope (its interval), every set (a) row of the Cvi-0 row table (at bL), and the set (b) rows
    with check = 1 in scope (at bL; these are the L7b and L7c rows of section 4.2). A Sha or Kyo site is far when its interval distance to
    every Cvi-0 point is more than 500 bp (``lf_common.interval_gap``, 0 when the intervals overlap). A site counts only when it lies on a
    scored contig and inside the accession's ``MASK.bed``, which lists the SCORED windows (it is the ``scope_include`` file of the feature manifest,
    as for Cvi-0; despite its name it is not a mask). N = the far sites of no-TSD classes, Sha and Kyo together. N_cvi = the Cvi-0
    no-TSD sites in scope. q = min(1, N / N_cvi). n_rows = round(q x 316), halves up (exact integer arithmetic). A warning is printed when
    N < 100. The no-TSD classes come from ``notes/TSD_BY_CLASS_2026-12-10.md``: the rows whose "TSD expected" is exactly "none" and whose
    check status is "Verified" (Helitron, Crypton, DIRS). A class that is "variable", "unverified" or marked with "?" is not no-TSD.
    Output: ``far_sites.tsv``, ``cvi0_points.tsv`` (the call filter of ``sealed_score.py score`` uses the same points),
    ``far_counts.json`` and ``far.md``.

``newends`` (step 3: run outputs only, no truth file, no label)
    Members are the non-dup members as ``build_features.load_members`` reads them. The end sets come from ``build_features.site_extras``.
    Cvi-0 sample: the Cvi-0 clusters that hold at least one gate row, in order of scan (first, then second), run and cluster number. Each
    cluster's members are sorted by chromosome and bL. At most 200 members per cluster are drawn with one ``numpy.random.default_rng(20261218)``
    stream (``rng.choice(n, 200, replace=False)``, then sorted, only when n > 200). For each non-dup member of a Sha or Kyo cluster, the
    highest high end score (``lf_common.end_scores(...)[1]``, which holds the one-end rule) against all sampled Cvi-0 members. A member with no
    end gives no value. A cluster is "not matched" when the median of its values is below 0.5, "matched" otherwise, "not judged" when it has
    no value. Every cluster of both scans of both accessions is judged. Output: ``newends_clusters.tsv`` and ``newends.md``.
    Speed: a Cvi-0 member that shares no 8-mer with the member scores 0 on every pairing, so only the members that share a k-mer (found with
    an index) go through ``end_scores``. The maximum is the same.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import make_folds as MF  # noqa: E402
import objective as O  # noqa: E402

FAR_BP = 500
GATE_ROWS_CVI0 = 316
SEED_NEWENDS = 20261218
MAX_PER_CLUSTER = 200
MEDIAN_CUT = 0.5
WARN_N = 100
SCORED = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
FAR_COLS = ["accession", "site_id", "chrom", "start", "end", "class", "no_tsd"]
POINT_COLS = ["chrom", "start", "end", "source"]
NEW_COLS = ["accession", "run", "scan", "cluster", "members", "members_with_end", "median", "status"]


# ------------------------------------------------------------------------------------------------ classes
def no_tsd_names(note_text: str) -> set[str]:
    """Lower-case class tokens of the rows of the TSD note with TSD expected "none" and check status "Verified"."""
    names: set[str] = set()
    for line in note_text.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 4 or not line.lstrip().startswith("|"):
            continue
        cls, tsd, check = cells[0], cells[1].lower(), cells[-1].lower()
        if tsd == "none" and check.startswith("verified"):
            names |= {t for t in re.split(r"[^a-z0-9]+", cls.lower()) if t and t not in ("also",)}
    return names


def is_no_tsd(cls: str, names: set[str]) -> bool:
    if "?" in cls:
        return False
    return any(t in names for t in re.split(r"[^a-z0-9]+", cls.lower()) if t)


def n_rows_for(n: int, n_cvi: int, gate_rows: int = GATE_ROWS_CVI0) -> tuple[float, int]:
    """q = min(1, N / N_cvi) and round(q x gate_rows), halves up, in integer arithmetic."""
    if n_cvi <= 0:
        raise SystemExit("N_cvi is 0: the Cvi-0 truth holds no no-TSD site in scope")
    if n >= n_cvi:
        return 1.0, gate_rows
    num, den = n * gate_rows, n_cvi
    return n / n_cvi, (2 * num + den) // (2 * den)


# ------------------------------------------------------------------------------------------------ truth files
# ``TRUTH.tsv`` of a Sha or Kyo truth build (written by ``ath_truth_wga.py``) has the columns
#   truth_id src chr start end family LA TWD TWS RES REP DISP primary families asm_segments how
# and no class column. The class is looked up from ``family`` by the P2b rule of the Cvi-0 truth (below). ``end`` is start + 1 in that file; the
# Cvi-0 truth of the feature manifest is the point start = end = the truth position, so the sealed truth is read as that point.
COLUMN_NAMES = dict(chrom=("chrom", "chr", "contig", "seqname", "chromosome"), start=("start", "begin", "pos", "left"),
                    site_id=("site_id", "id", "truth_id", "name"), family=("family",), cls=("class", "te_class"))


def norm_class(cls, sub="", name=""):
    """Class of a TE from its structural class, subtype and family name. Copied unchanged from ``norm_class`` of ``p2b_tables.py`` (P2b: the rule
    behind the Cvi-0 truth classes of the feature manifest)."""
    c = (cls or "").strip(); s = (sub or "").strip(); n = (name or "").upper()
    full = (c + "/" + s).upper() if s and s.lower() not in ("unknown", "na", "") else c.upper()
    if "HELITRON" in full or "HELITRON" in n or n.startswith("ATREP"):
        return "Helitron"
    full = re.sub(r"(_LOWCONF|_LOWCOPY|\?)", "", full)
    if full.startswith("DIRS") or "CRYPTON" in full: return "other no-TSD (DIRS/Crypton)"
    if full.startswith("LTR"):
        if "COPIA" in full: return "LTR/Copia"
        if "GYPSY" in full or "TY3" in full: return "LTR/Ty3"
        return "LTR/other"
    if full.startswith("LINE") or full.startswith("NONLTR") or full in ("JOCKEY", "I"): return "LINE"
    if full.startswith("SINE"): return "SINE"
    if full.startswith("MITE"): return "MITE"
    if full.startswith("DNA") or full.startswith("TIR"):
        for k, v in (("HAT", "DNA/hAT"), ("MUDR", "DNA/MuDR"), ("MUTATOR", "DNA/MuDR"), ("MULE", "DNA/MuDR"), ("CACTA", "DNA/CACTA"),
                     ("ENSPM", "DNA/CACTA"), ("MARINER", "DNA/Mariner"), ("TCMAR", "DNA/Mariner"), ("TC1", "DNA/Mariner"),
                     ("HARBINGER", "DNA/Harbinger"), ("PIF", "DNA/Harbinger"), ("PIGGYBAC", "DNA/PiggyBac"), ("/P", "DNA/P")):
            if k in full: return v
        return "DNA/other"
    if full.startswith("UNCLASS") or full.startswith("UNKNOWN"): return "unclassified"
    return "unlabelled"


def read_family_map(path: str) -> dict[str, str]:
    """``FlyBase_Family`` -> class of ``ath_Cvi0_te_families.tsv``: ``norm_class(Structural_Class, Subtype, FlyBase_Family)`` (as ``ath_fammap`` of
    ``p2b_tables.py``)."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or not {"FlyBase_Family", "Structural_Class", "Subtype"} <= set(rows[0]):
        raise SystemExit(f"{path}: the family table needs the columns FlyBase_Family, Structural_Class and Subtype")
    return {r["FlyBase_Family"]: norm_class(r["Structural_Class"], r["Subtype"], r["FlyBase_Family"]) for r in rows}


def class_of_family(family: str, fam_map: dict[str, str]) -> str:
    """The P2b rule: ``fm.get(family, norm_class("", "", family))``."""
    return fam_map.get(family, norm_class("", "", family))


def pick(row: dict, key: str) -> str | None:
    for c in COLUMN_NAMES[key]:
        if c in row:
            return row[c]
    return None


def read_sealed_truth(path: str, accession: str, fam_map: dict[str, str] | None = None) -> list[dict]:
    """Sites of a Sha or Kyo truth build, as the point start = end = the truth position (``end`` of the file is ignored: it is start + 1).
    The class comes from the ``family`` column through ``fam_map`` (see ``class_of_family``). A file with no ``family`` column but a ``class``
    column keeps that class. The column names are looked up in ``COLUMN_NAMES``."""
    out = []
    for k, r in enumerate(O._read_tsv_rows(path)):
        chrom, start, sid = (pick(r, c) for c in ("chrom", "start", "site_id"))
        if chrom is None or start is None:
            raise SystemExit(f"{path}: no chromosome or start column (found {sorted(r)})")
        fam = pick(r, "family")
        if fam is not None:
            if fam_map is None:
                raise SystemExit(f"{path}: the class comes from the family column; give the family table (--family-table ath_Cvi0_te_families.tsv)")
            cls = class_of_family(fam, fam_map)
        else:
            cls = pick(r, "cls") or ""
        out.append(dict(accession=accession, site_id=sid or f"{accession}_{k}", chrom=chrom, start=int(start), end=int(start), cls=cls))
    return out


class Points:
    """Cvi-0 points (chrom, lo, hi), searchable by the gap to an interval."""

    def __init__(self, pts: list[tuple]):
        self.by: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for c, lo, hi in pts:
            self.by[c].append((lo, hi))
        self.span = {}
        for c, v in self.by.items():
            v.sort()
            self.span[c] = max(hi - lo for lo, hi in v)
        self.lo = {c: [x[0] for x in v] for c, v in self.by.items()}

    def min_gap_at_most(self, chrom: str, start: int, end: int, d: int) -> bool:
        """True when some point is within ``d`` bp of the interval [start, end]."""
        v = self.by.get(chrom)
        if not v:
            return False
        i = bisect.bisect_right(self.lo[chrom], end + d)
        j = bisect.bisect_left(self.lo[chrom], start - d - self.span[chrom])
        return any(L.interval_gap(start, end, lo, hi) <= d for lo, hi in v[j:i])


def cvi0_points(truth: list[dict], rows: list[dict], species: str = "A. thaliana", sample: str = "Cvi-0") -> list[tuple]:
    pts = []
    for r in truth:
        if r["species"] == species and r["sample"] == sample and r["in_scope"]:
            pts.append((r["chrom"], r["start"], r["end"], "truth"))
    for r in rows:
        if r["species"] != species or r["sample"] != sample:
            continue
        if r["set"] == "a":
            pts.append((r["chrom"], r["bL"], r["bL"], "set_a"))
        elif r["set"] == "b" and int(r.get("in_scope") or 0) == 1 and L.fnum(r.get("check")) == 1.0:
            pts.append((r["chrom"], r["bL"], r["bL"], "set_b_check1"))
    return pts


def far(sealed: dict[str, list[dict]], scored: dict[str, str | None], points: Points, names: set[str], contigs=SCORED) -> list[dict]:
    """The Sha and Kyo sites on scored contigs and inside the scored windows (``MASK.bed`` of the accession) that lie farther than 500 bp from every
    point, with the no-TSD flag. An accession with no file has no window limit."""
    out = []
    for acc, sites in sealed.items():
        sc = dict(contigs=set(contigs), include=L.read_bed(scored[acc]) if scored.get(acc) else None, mask=None)
        for s in sites:
            if not BF.in_scope(sc, s["chrom"], s["start"]):
                continue
            if points.min_gap_at_most(s["chrom"], s["start"], s["end"], FAR_BP):
                continue
            out.append(dict(accession=acc, site_id=s["site_id"], chrom=s["chrom"], start=s["start"], end=s["end"], **{"class": s["cls"]},
                            no_tsd=int(is_no_tsd(s["cls"], names))))
    return out


def run_far(a) -> dict:
    inp = R.Inputs()
    names = no_tsd_names(Path(inp.path(a.tsd_note)).read_text(encoding="utf-8"))
    truth = O.read_truth_scoped(inp.path(a.cvi_truth))
    rows = MF.read_rows(inp.paths(a.cvi_rows))
    for r in rows:
        r["in_scope"] = int(r.get("in_scope") or 0)
    pts = cvi0_points(truth, rows)
    fam_map = read_family_map(inp.path(a.family_table)) if a.family_table else None
    sealed = {}
    for kv in a.truth:
        acc, _, p = kv.partition("=")
        sealed[acc] = read_sealed_truth(inp.path(p), acc, fam_map)
    scored = {}
    for kv in a.mask:
        acc, _, p = kv.partition("=")
        scored[acc] = inp.path(p)
    far_rows = far(sealed, scored, Points([p[:3] for p in pts]), names, a.contigs)
    n = sum(r["no_tsd"] for r in far_rows)
    n_cvi = sum(1 for r in truth if r["species"] == "A. thaliana" and r["sample"] == "Cvi-0" and r["in_scope"] and is_no_tsd(r["class"], names))
    q, n_rows = n_rows_for(n, n_cvi, a.gate_rows)
    by_class: dict = defaultdict(lambda: defaultdict(int))
    for r in far_rows:
        by_class[r["accession"]][r["class"]] += 1
    counts = dict(N=n, N_cvi=n_cvi, q=q, n_rows=n_rows, gate_rows_cvi0=a.gate_rows, no_tsd_class_tokens=sorted(names),
                  far_sites={k: sum(v.values()) for k, v in by_class.items()}, counts_per_class={k: dict(sorted(v.items())) for k, v in by_class.items()})
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "far_sites.tsv", FAR_COLS, far_rows)
    R.write_tsv(out / "cvi0_points.tsv", POINT_COLS, [dict(chrom=c, start=s, end=e, source=src) for c, s, e, src in pts])
    (out / "far_counts.json").write_text(json.dumps(counts, indent=1, sort_keys=True) + "\n")
    lines = [f"N (far no-TSD sites, Sha and Kyo) = {n}, N_cvi = {n_cvi}, q = {q:.4f}, n_rows = {n_rows}.",
             f"Far sites in all classes: {len(far_rows)}. Cvi-0 points: {len(pts)}."]
    if n < WARN_N:
        lines.append(f"WARNING: N = {n} is below {WARN_N}. The Far report of the title rule rests on a small N.")
    R.write_md(out / "far.md", "Far subset of the sealed look", lines, inp)
    print("\n".join(lines))
    if n < WARN_N:
        print(f"WARNING: N = {n} < {WARN_N}", file=sys.stderr)
    return counts


# ------------------------------------------------------------------------------------------------ new ends
SCAN_RANK = {"first": 0, "second": 1}


def sample_members(clusters: list[tuple], seed: int = SEED_NEWENDS, cap: int = MAX_PER_CLUSTER) -> list[list]:
    """``clusters`` = [(cluster key, members)] in the fixed cluster order. Each cluster's members are sorted by (chrom, bL), then at most
    ``cap`` are drawn with one generator stream (a cluster with ``cap`` members or fewer is not sampled and draws nothing)."""
    rng = np.random.default_rng(seed)
    out = []
    for _, members in clusters:
        ms = sorted(members, key=lambda m: (m.chrom, m.bL))
        if len(ms) > cap:
            ms = [ms[i] for i in np.sort(rng.choice(len(ms), cap, replace=False))]
        out.append(ms)
    return out


class EndIndex:
    """The ends of the sampled Cvi-0 members, with an inverted index of their 8-mers."""

    def __init__(self, ends: list[tuple]):
        self.ends = [e for e in ends if e[0] or e[1]]
        self.inv: dict[str, set[int]] = defaultdict(set)
        for i, (a, b) in enumerate(self.ends):
            for s in (a, b):
                for k in (s or ()):
                    self.inv[k].add(i)

    def best_high(self, e) -> float | None:
        """Highest high end score of the site with ends ``e`` against all indexed members. None when the site has no end or there are no
        members with an end."""
        if not (e[0] or e[1]) or not self.ends:
            return None
        cand: set[int] = set()
        for s in e:
            for k in (s or ()):
                cand |= self.inv.get(k, set())
        best = 0.0
        for i in cand:
            sc = L.end_scores(e, self.ends[i])
            if sc is not None and sc[1] > best:
                best = sc[1]
        return best


def judge(values: list[float]) -> tuple[float | None, str]:
    if not values:
        return None, "not judged"
    med = float(np.median(values))
    return med, ("not matched" if med < MEDIAN_CUT else "matched")


def load_run_members(manifest: str, samples: set[str] | None = None) -> list[tuple]:
    """(Member, reference sequence by chrom) of every run of the manifest (optionally only some samples)."""
    out = []
    for species, cfg in BF.read_manifest(manifest).items():
        refs = L.read_fasta(cfg["reference"])
        for run in cfg["runs"]:
            if samples and run["sample"] not in samples:
                continue
            fam = BF.read_family_index(run["family_table"])
            for m in BF.load_members(run, species, fam):
                out.append((m, refs))
    return out


def run_newends(a) -> list[dict]:
    inp = R.Inputs()
    rows = MF.read_rows(inp.paths(a.cvi_rows))
    gate_clusters = {r["cluster_uid"] for r in rows if r["gate"] == 1 and r["sample"] == a.cvi_sample}
    cvi = [(m, refs) for m, refs in load_run_members(inp.path(a.cvi_manifest), {a.cvi_sample}) if m.uid in gate_clusters]
    by_cl: dict[tuple, list] = defaultdict(list)
    refs_of = {}
    for m, refs in cvi:
        by_cl[(SCAN_RANK[m.scan], m.run, int(m.cluster))].append(m)
        refs_of[id(m)] = refs
    order = sorted(by_cl)
    sampled = sample_members([(k, by_cl[k]) for k in order], a.seed)
    idx = EndIndex([BF.site_extras(m, refs_of[id(m)][m.chrom])["sets"] for ms in sampled for m in ms])
    sealed = load_run_members(inp.path(a.sealed_manifest))
    clusters: dict[tuple, list] = defaultdict(list)
    for m, refs in sealed:
        clusters[(m.sample, m.run, m.scan, m.cluster)].append((m, refs))
    out = []
    for key in sorted(clusters, key=lambda k: (k[0], k[1], SCAN_RANK[k[2]], int(k[3]))):
        vals = []
        for m, refs in clusters[key]:
            v = idx.best_high(BF.site_extras(m, refs[m.chrom])["sets"])
            if v is not None:
                vals.append(v)
        med, status = judge(vals)
        out.append(dict(accession=key[0], run=key[1], scan=key[2], cluster=key[3], members=len(clusters[key]), members_with_end=len(vals),
                        median=float("nan") if med is None else med, status=status))
    outd = Path(a.out)
    outd.mkdir(parents=True, exist_ok=True)
    R.write_tsv(outd / "newends_clusters.tsv", NEW_COLS, out)
    cnt: dict = defaultdict(lambda: defaultdict(int))
    for r in out:
        cnt[r["accession"]][r["status"]] += 1
    lines = [f"Cvi-0 clusters with a gate row: {len(order)}. Cvi-0 members drawn: {sum(len(s) for s in sampled)} (seed {a.seed}).", ""]
    lines += [f"- {acc}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())) for acc, c in sorted(cnt.items())]
    R.write_md(outd / "newends.md", "New ends clusters of the sealed look", lines, inp)
    print("\n".join(lines))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("far")
    f.add_argument("--truth", nargs="+", required=True, help="ACCESSION=TRUTH.tsv of the Sha and Kyo truth builds")
    f.add_argument("--mask", nargs="+", default=[], help="ACCESSION=MASK.bed (despite its name, the SCORED windows of the accession)")
    f.add_argument("--family-table", default=None, help="ath_Cvi0_te_families.tsv (class of a truth family by the P2b rule; needed when the truth has a family column)")
    f.add_argument("--contigs", nargs="+", default=SCORED)
    f.add_argument("--cvi-truth", required=True, help="truth_scoped.tsv.gz of objective.py layer (Cvi-0)")
    f.add_argument("--cvi-rows", nargs="+", required=True, help="the Cvi-0 *.rows.tsv.gz")
    f.add_argument("--tsd-note", required=True, help="notes/TSD_BY_CLASS_2026-12-10.md")
    f.add_argument("--gate-rows", type=int, default=GATE_ROWS_CVI0)
    f.add_argument("--out", required=True)
    n = sub.add_parser("newends")
    n.add_argument("--sealed-manifest", required=True, help="feature manifest of the Sha and Kyo 'off' runs")
    n.add_argument("--cvi-manifest", required=True, help="data/features_inputs/manifest.tsv")
    n.add_argument("--cvi-rows", nargs="+", required=True)
    n.add_argument("--cvi-sample", default="Cvi-0")
    n.add_argument("--seed", type=int, default=SEED_NEWENDS)
    n.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    run_far(a) if a.cmd == "far" else run_newends(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
