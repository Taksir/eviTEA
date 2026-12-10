#!/usr/bin/env python3
"""Feature tables and row tables of Part 2 (analysis freeze v4, sections 4 to 6). Fits nothing and reads no sealed data.

For each species it reads the saved places tables, the segment FASTAs, the family table and the reference of every run, and writes

    <out>/<species>.features.parquet   one row per site (section 4.1): keys, set, check, scope, label level, truth ids, and 54 features
    <out>/<species>.rows.tsv.gz        the same rows without the features (the row table with labels)
    <out>/<species>.qc.json            counts, c control against the family table, run time and peak memory (table T14)

A site is one non-dup member of a cluster of the first or the second scan (``stage = S4_pass``, ``dup != 1``, ``cluster`` set). Its key is
(sample, scan, chromosome, bL, cluster). Every cluster feature uses all members of its cluster in its own sample and run (section 6.1).

Run it with the manifest of ``README.md``::

    python3 build_features.py --manifest manifest.tsv --out features/ --workers 40

The job needs no msBWT index, no reads and no library. It never writes outside ``--out``.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import json
import math
import multiprocessing as mp
import os
import resource
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
from lf_common import NAN  # noqa: E402

CL, P = L.evitea_modules()
from evitea.library_free import assemble as AS  # noqa: E402  (_judged: the rule that sets the family table's c)
from evitea.library_free import priority as PR  # noqa: E402

NEAR_BP = 500            # a ground-truth site or an assembly insertion "within 500 bp" (section 4.3)
EXT_MAX = P.EXT_MAX      # 600, the cap of a segment
PAIRS_ALL_UP_TO = 100    # a cluster with more members than this samples pairs (section 6.1)
PAIRS_SAMPLED = 5000
SITE_OTHERS = 200        # S3 and the CNN: at most 200 other members
SITE_FEATURE_SET = set(L.SITE_FEATURES)

# ------------------------------------------------------------------------------------------------ manifest
MANIFEST_COLUMNS = ["species", "sample", "run", "reference", "places", "segments", "second_places", "second_segments", "family_table",
                    "truth", "assembly", "scope_include", "scope_mask", "scope_contigs", "setb_check"]
SPECIES_LEVEL = ["reference", "truth", "assembly", "setb_check"]
SCOPE_COLUMNS = ["scope_include", "scope_mask", "scope_contigs"]     # one value per run; see read_manifest


def read_manifest(path: str) -> dict[str, dict]:
    """species -> {'runs': [run dicts], <species-level paths>}. Relative paths are read against the manifest folder. An empty cell
    means "none". A species-level path (reference, truth, assembly, setb_check) is given on the first row of the species or repeated
    (it must then agree).

    The three scope columns are read per run (a strain can have its own scope). A run with an empty scope cell takes the value of the
    species when all the non-empty cells of the species agree (the earlier behaviour, one value for the species). When the species has
    several different values, an empty cell is an error. A cell with ``-`` means "no scope file" for that run."""
    base = Path(path).resolve().parent
    out: dict[str, dict] = {}
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        for col in ("species", "sample", "run", "reference", "places", "segments", "family_table"):
            if col not in head:
                raise ValueError(f"manifest lacks the column {col}")
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            r = dict(zip(head, f + [""] * (len(head) - len(f))))
            for k in MANIFEST_COLUMNS:
                r.setdefault(k, "")
            for k in ("reference", "places", "segments", "second_places", "second_segments", "family_table", "truth", "assembly",
                      "scope_include", "scope_mask", "scope_contigs", "setb_check"):
                if r[k] and r[k] != "-" and not os.path.isabs(r[k]):
                    r[k] = str(base / r[k])
            sp = out.setdefault(r["species"], {"runs": []})
            for k in SPECIES_LEVEL:
                if r[k]:
                    if sp.get(k) and sp[k] != r[k]:
                        raise ValueError(f"{r['species']}: two different values for {k}")
                    sp[k] = r[k]
            sp["runs"].append(r)
    for species, sp in out.items():
        names = [r["run"] for r in sp["runs"]]
        if len(set(names)) != len(names):
            raise ValueError(f"{species}: a run name is used twice")
        for k in SCOPE_COLUMNS:
            vals = {r[k] for r in sp["runs"] if r[k] and r[k] != "-"}
            for r in sp["runs"]:
                if r[k] == "-":
                    r[k] = ""
                elif not r[k]:
                    if len(vals) > 1:
                        raise ValueError(f"{species}: run {r['run']} has no {k} but the species has {len(vals)} different ones; "
                                         f"give one per run or '-' for none")
                    r[k] = next(iter(vals), "")
    return out


# ------------------------------------------------------------------------------------------------ members
class Member:
    __slots__ = ("species", "sample", "run", "scan", "chrom", "bL", "bR", "delta", "o", "two", "lseg", "rseg", "lseg_len",
                 "rseg_len", "rep", "seg_reject", "cluster", "uid", "track", "fam_pair", "fam_vtsd", "key", "meta", "feat", "prio")

    def __init__(self):
        self.meta: dict = {}
        self.feat: dict = {}


def load_members(run: dict, species: str, family_index: dict) -> list[Member]:
    """Sites of one run, first scan then second scan, in table order."""
    out: list[Member] = []
    for scan, pf, sf in (("first", run["places"], run["segments"]), ("second", run.get("second_places", ""), run.get("second_segments", ""))):
        if not pf:
            continue
        if not sf:
            raise ValueError(f"{run['run']}: {scan} places given without segments")
        rows = L.read_places(pf)
        segs = L.read_segments(sf)
        # the segments the run's own family-identity measure compares (first_pass_priority on): per cluster, in table order
        prio = PR.cluster_members(rows, segs, priority=True)
        seen: Counter = Counter()
        for r in rows:
            if not (r.get("stage") == "S4_pass" and r.get("dup") != "1" and r.get("cluster", "") != ""):
                continue
            d = segs.get((r["chrom"], r["bL"], r["cluster"]), {})
            ls, rs = d.get("lseg", ""), d.get("rseg", "")
            if len(ls) != int(r.get("lseg_len") or 0) or len(rs) != int(r.get("rseg_len") or 0):
                raise ValueError(f"segments do not match the places table at {r['chrom']}:{r['bL']} cl{r['cluster']} ({scan})")
            m = Member()
            m.prio = prio[r["cluster"]][seen[r["cluster"]]]
            seen[r["cluster"]] += 1
            m.species, m.sample, m.run, m.scan = species, run["sample"], run["run"], scan
            m.chrom, m.bL = r["chrom"], int(r["bL"])
            m.bR = L.fint(r.get("bR"))
            m.delta = L.fint(r.get("delta"))
            m.o = m.delta                       # the offset o = delta, set when the right walk broke
            m.two = int(r.get("two_sided") or 0)
            m.lseg, m.rseg = ls, rs
            m.lseg_len, m.rseg_len = len(ls), len(rs)
            m.rep = L.fnum(r.get("rep"))
            m.seg_reject = r.get("seg_reject", "")
            m.cluster = r["cluster"]
            m.uid = f"{run['run']}:{scan}:{r['cluster']}"
            m.track, m.fam_pair, m.fam_vtsd = r.get("track", ""), r.get("fam_pair", ""), r.get("fam_vtsd", "")
            m.key = (run["sample"], scan, m.chrom, m.bL, m.cluster)
            fam = family_index.get((scan, m.chrom, str(m.bL), m.cluster))
            m.meta = dict(species=species, sample=run["sample"], run=run["run"], scan=scan, chrom=m.chrom, bL=m.bL,
                          bR=-1 if m.bR is None else m.bR, cluster=m.cluster, cluster_uid=m.uid, track=m.track,
                          fam_status=(fam or {}).get("status", ""), c_stored=L.fnum((fam or {}).get("c")),
                          check_stored=(fam or {}).get("check", ""), e=L.fnum((fam or {}).get("e")))
            out.append(m)
    keys = Counter(m.key for m in out)
    dup = [k for k, v in keys.items() if v > 1]
    if dup:
        raise ValueError(f"{run['run']}: {len(dup)} site keys are not unique, e.g. {dup[0]}")
    return out


def read_family_index(path: str) -> dict:
    """(scan, chrom, bL, cluster) -> record fields of the family table (``scan`` defaults to first)."""
    idx = {}
    for r in L.read_places(path):
        k = (r.get("scan") or "first", r["chrom"], r["bL"], r["cluster"])
        if k in idx:
            raise ValueError(f"family table {path}: key {k} twice")
        idx[k] = r
    return idx


# ------------------------------------------------------------------------------------------------ one site
def clean_readings(m: Member, ref: str) -> list[tuple[str, str]]:
    """(B, E) of every clean reading of the junction (section 6.1). B is where the insert begins, E where it ends."""
    ls, rs = m.lseg, m.rseg
    if m.two:
        o = m.o
        if o is not None and 0 <= o <= 3 and m.bR is not None:
            ov = ref[m.bR:m.bL]
            return [(ov[j:] + ls, rs + ov[:j]) for j in range(o + 1)]
        return [(ls, rs)]
    out = [(ls, rs)]
    if m.bL >= 1:
        out.append((ref[m.bL - 1:m.bL] + ls, rs))
    return out


def helend_flag(readings) -> float:
    for B, E in readings:
        if B.startswith("TC") and len(E) >= 4 and E[-4:-2] == "CT" and E[-2] in "AG" and E[-1] in "AG":
            return 1.0
        if len(B) >= 4 and B[0] in "CT" and B[1] in "CT" and B[2:4] == "AG" and E.endswith("GA"):
            return 1.0
    return 0.0


def at_flag(m: Member, ref: str) -> float:
    """S2: 1 if some clean reading has ref[q-1] = A and ref[q] = T. NaN when the row is not two-sided."""
    if not m.two:
        return NAN
    o = m.o
    qs = [m.bR + j for j in range(o + 1)] if (o is not None and 0 <= o <= 3 and m.bR is not None) else [m.bR if m.bR is not None else m.bL]
    for q in qs:
        if q >= 1 and q < len(ref) and ref[q - 1] == "A" and ref[q] == "T":
            return 1.0
    return 0.0


def canon4(w: str):
    if len(w) != 4 or any(c not in "ACGT" for c in w):
        return None
    r = L.rc(w)
    return w if w <= r else r


def site_features(m: Member, ref: str) -> dict:
    """Features of one site that need only the site, its segments and the reference (the rest of S3, S16, S17 come later)."""
    f = {k: NAN for k in L.SITE_FEATURES}
    ls, rs = m.lseg, m.rseg
    f["S1_o"] = NAN if m.o is None else float(m.o)
    f["S2_at_flag"] = at_flag(m, ref)
    f["S4_tir"] = L.sw_score(ls[:50], L.rc(rs[-50:])) / 100.0 if len(ls) >= 50 and len(rs) >= 50 else NAN
    f["S5_dr"] = L.sw_score(ls[:100], rs[-100:]) / 200.0 if len(ls) >= 100 and len(rs) >= 100 else NAN
    f["S6_polya"] = float(("T" * P.LC_RUN) in ls[:P.K] or ("A" * P.LC_RUN) in rs[-P.K:])
    hp = []
    if rs:
        hp.append(L.hairpin(rs[-50:]))
    if ls:
        hp.append(L.hairpin(L.rc(ls[:50])))
    f["S7_hairpin"] = float(max(hp)) if hp else 0.0
    f["S8_helend"] = helend_flag(clean_readings(m, ref)) if (ls and rs) else NAN
    f["S9_lseg_len"] = float(m.lseg_len)
    f["S10_rseg_len"] = float(m.rseg_len)
    f["S11_closed"] = float(L.has_exact_kmer(ls, rs, 31))
    d = [v for v in (L.dust(ls[:64]), L.dust(rs[-64:])) if not math.isnan(v)]
    f["S12_dust_insert"] = max(d) if d else NAN
    left, right = ref[max(0, m.bL - 100):m.bL], ref[m.bL:m.bL + 100]
    d = [v for v in (L.dust(left), L.dust(right)) if not math.isnan(v)]
    f["S13_dust_flank"] = max(d) if d else NAN
    f["S14_tandem_flank"] = float(max(L.tandem_run(left), L.tandem_run(right)))
    f["S15_rep"] = m.rep
    f["S18_two_sided"] = float(m.two)
    return f


def site_extras(m: Member, ref: str) -> dict:
    """Per-site values that only the cluster features use."""
    tw = bool(m.two)
    ov = ref[m.bR:m.bL] if (tw and m.bR is not None and m.o is not None and m.o > 0) else ""
    dn = {k: 0 for k in L.DINUCS}
    for part in (m.lseg[:64], m.rseg[-64:] if m.rseg else ""):
        for k, v in L.dinuc_counts(part).items():
            dn[k] += v
    tot = sum(dn.values())
    return dict(
        sets=(L.canon_kmer_set(m.lseg[:30]) if len(m.lseg) >= 30 else None, L.canon_kmer_set(m.rseg[-30:]) if len(m.rseg) >= 30 else None),
        dinuc=[dn[k] / tot for k in L.DINUCS] if tot else None,
        t4=canon4(ref[m.bL - 2:m.bL + 2]) if (tw and m.bL >= 2) else None,
        ta=(1.0 if (m.o == 2 and ov == "TA") else 0.0) if tw else None,
    )


# ------------------------------------------------------------------------------------------------ one cluster
def _qualifying(segs: list[list[str]]) -> list[int]:
    return [i for i, s in enumerate(segs) if s]


def identity_features(uid: str, seglists: list[list[str]], c_members: list[list[str]] | None = None, c_min: int = 0) -> dict:
    """C22 (the code's c), C23 and C24. C23 and C24 use ``seglists``, the segments of all members.

    C22 is the c of the family table. With ``c_members`` given it follows the rule of the run (``assemble._judged``): the pair choice of
    ``calling.feat_c`` on ``c_members`` (the first-pass priority members of ``priority.cluster_members``), all of ``seglists`` when that
    gives fewer than ``c_min`` usable pairs, NaN when both give fewer. Without ``c_members`` it is ``feat_c`` on ``seglists``."""
    cache: dict[tuple[int, int], float | None] = {}

    def pid(i, j):
        v = cache.get((i, j), False)
        if v is False:
            v = CL.pair_identity(seglists[i], seglists[j])
            cache[(i, j)] = v
        return v

    n = len(seglists)
    total = n * (n - 1) // 2
    if total > CL.C_MAXPAIRS:                     # as calling.feat_c: a seeded choice of 3,000 of all pairs, taken in table order
        sel = np.sort(np.random.default_rng(CL.C_SEED).choice(total, CL.C_MAXPAIRS, replace=False))
        a, b = L.pair_from_index(n, sel)
        cpairs = list(zip(a.tolist(), b.tolist()))
    else:
        cpairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cvals = [v for i, j in cpairs if seglists[i] and seglists[j] for v in [pid(i, j)] if v is not None]
    q = _qualifying(seglists)
    rng = L.stable_rng(uid, "ident")
    sp = L.sample_pairs(len(q), PAIRS_ALL_UP_TO, PAIRS_SAMPLED, rng)
    vals = [v for i, j in sp for v in [pid(q[i], q[j])] if v is not None]
    c22 = (float(np.median(cvals)) if cvals else NAN, len(cpairs), len(cvals))
    if c_members is not None:
        if c_members == seglists:                       # the same segments: the measure above, with the minimum of the run
            if c_min and c22[2] < c_min:
                c22 = (NAN, c22[1], c22[2])
        else:
            c22 = AS._judged(c_members, seglists, c_min, None)
    out = dict(C22_c=c22[0], c_pairs=c22[1], c_used=c22[2],
               C24_align_share=(len(vals) / len(sp)) if sp else NAN,
               C23_ident_iqr=float(np.percentile(vals, 75) - np.percentile(vals, 25)) if vals else NAN)
    return out


def cluster_job(uid: str) -> tuple[str, list[dict], dict]:
    """Site features and cluster features of one cluster (a worker runs this). Reads the module state ``_ST``."""
    mem: list[Member] = _ST["clusters"][uid]
    refs = _ST["refs"]
    n = len(mem)
    sf = [site_features(m, refs[m.chrom]) for m in mem]
    ex = [site_extras(m, refs[m.chrom]) for m in mem]
    two = [i for i, m in enumerate(mem) if m.two]
    os_ = [mem[i].o for i in two if mem[i].o is not None]
    c: dict = {}
    c["C1_n_two"] = float(len(two))
    c["C2_n_one"] = float(n - len(two))
    c["C3_tsd_share"] = sum(1 for o in os_ if 2 <= o <= 20) / len(os_) if os_ else NAN
    c["C4_off01_share"] = sum(1 for o in os_ if o in (0, 1)) / len(os_) if os_ else NAN
    if os_:
        cnt = Counter(os_)
        mode = min(cnt, key=lambda o: (-cnt[o], abs(o - 1), o))
        c["C5_off_mode"], c["C6_off_mode_share"] = float(mode), cnt[mode] / len(os_)
    else:
        c["C5_off_mode"] = c["C6_off_mode_share"] = NAN
    # insert ends (C7, C8, S3)
    sets = [e["sets"] for e in ex]
    has_any = [i for i, s in enumerate(sets) if s[0] or s[1]]
    both = [i for i, s in enumerate(sets) if s[0] and s[1]]
    rng = L.stable_rng(uid, "ends")
    sp = L.sample_pairs(len(both), PAIRS_ALL_UP_TO, PAIRS_SAMPLED, rng)
    sc = [L.end_scores(sets[both[i]], sets[both[j]]) for i, j in sp]
    c["C7_end_low"] = L.median([s[0] for s in sc if s])
    c["C8_end_high"] = L.median([s[1] for s in sc if s])
    rng3 = L.stable_rng(uid, "s3")
    has_set = set(has_any)
    for i in range(n):
        if i not in has_set or len(has_any) < 2:
            continue
        others = [j for j in has_any if j != i]
        if len(others) > SITE_OTHERS:
            others = sorted(rng3.choice(others, SITE_OTHERS, replace=False).tolist())
        vals = [L.end_scores(sets[i], sets[j]) for j in others]
        sf[i]["S3_end_match"] = L.median([v[0] for v in vals if v])
    # dinucleotides
    dv = [e["dinuc"] for e in ex if e["dinuc"] is not None]
    for k, name in enumerate(L.DINUCS):
        c[f"C{9 + k}_di_{name}"] = float(np.mean([d[k] for d in dv])) if dv else NAN
    # target-site features
    flags = [sf[i]["S2_at_flag"] for i in two]
    c["C19_at_share"] = float(np.mean(flags)) if flags else NAN
    ta = [ex[i]["ta"] for i in two]
    c["C20_ta_tsd_share"] = float(np.mean(ta)) if ta else NAN
    t4 = [ex[i]["t4"] for i in two if ex[i]["t4"] is not None]
    if t4:
        cnt = Counter(t4)
        top = min(cnt, key=lambda w: (-cnt[w], w))
        c["C21_target_agree"] = cnt[top] / len(t4)
    else:
        c["C21_target_agree"] = NAN
    # identity
    seglists = [[s for s in (m.lseg, m.rseg) if len(s) >= CL.SEG_MIN] for m in mem]
    ident = identity_features(uid, seglists, [m.prio for m in mem] if _ST.get("c_priority", True) else None, _ST.get("c_min", 3))
    c.update({k: v for k, v in ident.items() if k.startswith("C")})
    c["C25_seglen_median"] = L.median([mem[i].lseg_len + mem[i].rseg_len for i in two])
    cl = [sf[i]["S11_closed"] for i in two]
    c["C26_closed_share"] = float(np.mean(cl)) if cl else NAN
    c["C27_cap_share"] = sum(1 for m in mem if m.lseg_len >= EXT_MAX or m.rseg_len >= EXT_MAX) / n
    c["C28_tir_median"] = L.median([f["S4_tir"] for f in sf])
    c["C29_dr_median"] = L.median([f["S5_dr"] for f in sf])
    c["C30_polya_share"] = float(np.mean([f["S6_polya"] for f in sf]))
    c["C31_hairpin_median"] = L.median([f["S7_hairpin"] for f in sf])
    he = [f["S8_helend"] for f in sf if not math.isnan(f["S8_helend"])]
    c["C32_helend_share"] = float(np.mean(he)) if he else NAN
    chrom_n = Counter(m.chrom for m in mem)
    c["C33_top_chrom_share"] = max(chrom_n.values()) / n
    # neighbours on the same chromosome (S16, C34)
    pos: dict[str, list[int]] = defaultdict(list)
    for m in mem:
        pos[m.chrom].append(m.bL)
    for v in pos.values():
        v.sort()
    near_local = 0
    for i, m in enumerate(mem):
        v = pos[m.chrom]
        k = bisect.bisect_left(v, m.bL)
        d = []
        if k > 0:
            d.append(m.bL - v[k - 1])
        if k + 1 < len(v):
            d.append(v[k + 1] - m.bL)               # an equal position gives 0
        dmin = min(d) if d else None
        sf[i]["S16_near_member"] = 8.0 if dmin is None else math.log10(1 + dmin)
        near_local += int(dmin is not None and dmin <= 10_000)
    c["C34_local_share"] = near_local / n
    c["C35_sdlocal_share"] = sum(1 for m in mem if any(t.split(":")[-1] in ("sd", "local") for t in m.seg_reject.split(",") if t)) / n
    return uid, sf, dict(c, **{k: v for k, v in ident.items() if k in ("c_pairs", "c_used")})


_ST: dict = {}


# ------------------------------------------------------------------------------------------------ reference 31-mers (S17, C36)
def ref31_pass(members: list[Member], refs: dict[str, str], chunk: int = 20_000_000) -> None:
    """S17 of every member: the share of the distinct canonical 31-mers of its lseg and rseg that occur in the reference on either
    strand. One pass over the reference marks the 31-mers that the inserts hold."""
    def codes(m: Member) -> np.ndarray:
        parts = []
        for s in (m.lseg, m.rseg):
            if len(s) >= P.K:
                c, v = P.kmer_codes(s, P.K)
                parts.append(c[v])
        return np.unique(np.concatenate(parts)) if parts else np.zeros(0, dtype=np.uint64)

    allc = [codes(m) for m in members]
    uni = np.unique(np.concatenate(allc)) if allc else np.zeros(0, dtype=np.uint64)
    present = np.zeros(len(uni), dtype=bool)
    if len(uni):
        for seq in refs.values():
            for s0 in range(0, len(seq), chunk):
                sub = seq[s0:s0 + chunk + P.K - 1]
                c, v = P.kmer_codes(sub, P.K)
                c = c[v]
                if not len(c):
                    continue
                ix = np.searchsorted(uni, c)
                ix[ix >= len(uni)] = len(uni) - 1
                hit = uni[ix] == c
                present[ix[hit]] = True
    for m, a in zip(members, allc):
        if not len(a):
            m.feat["S17_ref31"] = NAN
            continue
        ix = np.searchsorted(uni, a)
        m.feat["S17_ref31"] = float(present[ix].mean())


# ------------------------------------------------------------------------------------------------ labels, sets, scope
class Sites:
    """Ground-truth sites or assembly insertions of one sample: closed intervals per chromosome, sorted by start."""

    def __init__(self, rows: list[dict]):
        self.by: dict[str, dict] = {}
        tmp = defaultdict(list)
        for r in rows:
            tmp[r["chrom"]].append(r)
        for ch, v in tmp.items():
            v.sort(key=lambda r: (int(r["start"]), int(r["end"])))
            st = np.array([int(r["start"]) for r in v], dtype=np.int64)
            en = np.array([int(r["end"]) for r in v], dtype=np.int64)
            self.by[ch] = dict(rows=v, st=st, en=en, span=int((en - st).max()) if len(v) else 0)

    def near(self, chrom: str, x: int, d: int = NEAR_BP) -> list[dict]:
        b = self.by.get(chrom)
        if not b:
            return []
        lo = int(np.searchsorted(b["st"], x - d - b["span"], side="left"))
        hi = int(np.searchsorted(b["st"], x + d, side="right"))
        return [b["rows"][i] for i in range(lo, hi) if L.interval_distance(x, int(b["st"][i]), int(b["en"][i])) <= d]


def read_sites(path: str, sample_col: bool = True) -> dict[str, Sites]:
    """sample -> Sites from a TSV with the columns sample, chrom, start, end and, for ground truth, site_id, class, called."""
    rows = L.read_places(path)
    by = defaultdict(list)
    for r in rows:
        by[r["sample"]].append(r)
    return {s: Sites(v) for s, v in by.items()}


def in_scope(sc: dict, chrom: str, x: int) -> bool:
    """A row is out of scope when it lies in a masked window, is not inside the inclusion list, or is on an unscored contig."""
    if sc.get("contigs") is not None and chrom not in sc["contigs"]:
        return False
    for key, want in (("include", True), ("mask", False)):
        bed = sc.get(key)
        if bed is None:
            continue
        hit = False
        if chrom in bed:
            st, en = bed[chrom]
            k = int(np.searchsorted(st, x, side="right")) - 1
            hit = k >= 0 and x < en[k]
        if hit != want:
            return False
    return True


def label_levels(m: Member, truth: Sites | None, asm: Sites | None) -> dict:
    """The four levels of section 4.3. y1: a site within 500 bp that no current call matches. already_called: all sites within 500 bp
    are matched. middle: no site, but an assembly insertion that is not in the ground truth within 500 bp. y0: none."""
    near = truth.near(m.chrom, m.bL) if truth else []
    an = asm.near(m.chrom, m.bL) if asm else []
    if near:
        level = "y1" if any(s.get("called", "0") not in ("1", "yes", "true") for s in near) else "already_called"
    elif an:
        level = "middle"
    else:
        level = "y0"
    return dict(level=level, truth_ids=";".join(s["site_id"] for s in near), truth_classes=";".join(s.get("class", "") for s in near),
                truth_called=";".join(s.get("called", "") for s in near), assembly_near=len(an))


# ------------------------------------------------------------------------------------------------ species
def process_species(species: str, cfg: dict, out: Path, workers: int, log, c_priority: bool = True, c_min: int = 3) -> dict:
    t0 = time.time()
    refs = L.read_fasta(cfg["reference"])
    log(f"{species}: reference {len(refs)} contigs, {sum(map(len, refs.values())):,} bp")
    truth = read_sites(cfg["truth"]) if cfg.get("truth") else {}
    asm = read_sites(cfg["assembly"]) if cfg.get("assembly") else {}
    scope_cache: dict[tuple, dict] = {}
    scope_of: dict[str, dict] = {}                       # run -> scope, read once per distinct set of files

    def scope_for(run: dict) -> dict:
        key = tuple(run.get(k, "") for k in SCOPE_COLUMNS)
        if key not in scope_cache:
            sc = dict(contigs=None, include=None, mask=None)
            if key[2]:
                sc["contigs"] = {ln.strip() for ln in open(key[2]) if ln.strip()}
            if key[0]:
                sc["include"] = L.read_bed(key[0])
            if key[1]:
                sc["mask"] = L.read_bed(key[1])
            scope_cache[key] = sc
        return scope_cache[key]

    for run in cfg["runs"]:
        scope_of[run["run"]] = scope_for(run)
    setb = {}
    if cfg.get("setb_check"):
        for r in L.read_places(cfg["setb_check"]):
            setb[(r["sample"], r["scan"], r["chrom"], r["bL"], r["cluster"])] = r["check"]
    members: list[Member] = []
    for run in cfg["runs"]:
        fam = read_family_index(run["family_table"])
        got = load_members(run, species, fam)
        log(f"{species}/{run['run']}: {len(got):,} sites, {len({m.uid for m in got}):,} clusters")
        members += got
    if len({m.key for m in members}) != len(members):
        raise ValueError(f"{species}: site keys are not unique across runs")
    clusters: dict[str, list[Member]] = defaultdict(list)
    for m in members:
        clusters[m.uid].append(m)
    _ST.update(clusters=clusters, refs=refs, c_priority=c_priority, c_min=c_min)
    uids = sorted(clusters, key=lambda u: -len(clusters[u]))     # the largest first
    cres: dict[str, dict] = {}
    log(f"{species}: features of {len(uids):,} clusters on {workers} worker(s)")
    if workers > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            it = pool.imap_unordered(cluster_job, uids, chunksize=1)
            results = list(it)
    else:
        results = [cluster_job(u) for u in uids]
    for uid, sfs, c in results:
        for m, s in zip(clusters[uid], sfs):
            m.feat = s
        cres[uid] = c
    log(f"{species}: reference 31-mers")
    ref31_pass(members, refs)
    for uid, mem in clusters.items():
        v = L.median([m.feat["S17_ref31"] for m in mem])
        cres[uid]["C36_ref31_median"] = v

    rows, c_diff = [], []
    for m in members:
        c = cres[m.uid]
        meta = m.meta
        if m.meta["fam_status"] == "DROPPED_RULE_C":
            sset = "a"
        elif m.track == "family" and m.fam_vtsd == "0":
            sset = "b"
        else:
            sset = "other"
        if sset == "a":
            chk = L.fnum(meta["check_stored"])
            if not math.isnan(meta["c_stored"]) and not math.isnan(c["C22_c"]):
                c_diff.append(abs(meta["c_stored"] - c["C22_c"]))
        elif sset == "b":
            chk = L.fnum(setb.get((m.sample, m.scan, m.chrom, str(m.bL), m.cluster)))
        else:
            chk = NAN
        sc = in_scope(scope_of[m.run], m.chrom, m.bL)
        lab = label_levels(m, truth.get(m.sample), asm.get(m.sample))
        meta.update(set=sset, check=chk, in_scope=int(sc), gate=int(sset == "a" and chk == 1.0 and sc), n_members=len(clusters[m.uid]),
                    row_id="|".join(map(str, m.key)), **lab)
        feat = dict(m.feat)
        feat.update({k: v for k, v in c.items() if k in L.CLUSTER_FEATURES})
        feat["S18_two_sided"] = float(m.two)
        missing = [k for k in L.FEATURE_COLUMNS if k not in feat]
        if missing:
            raise RuntimeError(f"features not built: {missing}")
        rows.append((meta, feat))
    write_outputs(species, rows, out)
    qc = qc_report(species, rows, c_diff, cres, t0)
    qc["c22_rule"] = dict(first_pass_priority=c_priority, identity_min_comparisons=c_min)
    (out / f"{species.replace(' ', '_').replace('.', '')}.qc.json").write_text(json.dumps(qc, indent=1, sort_keys=True))
    return qc


META_COLUMNS = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set",
                "fam_status", "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_classes",
                "truth_called", "assembly_near"]


def write_outputs(species: str, rows: list, out: Path) -> None:
    tag = species.replace(" ", "_").replace(".", "")
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / f"{tag}.rows.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(META_COLUMNS) + "\n")
        for meta, _ in rows:
            fh.write("\t".join("" if (isinstance(meta[c], float) and math.isnan(meta[c])) else str(meta[c]) for c in META_COLUMNS) + "\n")
    import pyarrow as pa
    import pyarrow.parquet as pq

    cols = {}
    for c in META_COLUMNS:
        vals = [meta[c] for meta, _ in rows]
        cols[c] = pa.array(vals, type=pa.float64() if c in ("check", "e", "c_stored") else None)
    for c in L.FEATURE_COLUMNS:
        cols[c] = pa.array([f[c] for _, f in rows], type=pa.float64())
    pq.write_table(pa.table(cols), out / f"{tag}.features.parquet", compression="zstd")


def qc_report(species, rows, c_diff, cres, t0) -> dict:
    metas = [m for m, _ in rows]
    cnt = lambda pred: sum(1 for m in metas if pred(m))          # noqa: E731
    gate = [m for m in metas if m["gate"]]
    return dict(
        species=species, sites=len(metas), clusters=len(cres),
        set_a=cnt(lambda m: m["set"] == "a"), set_b=cnt(lambda m: m["set"] == "b"),
        set_a_check1=cnt(lambda m: m["set"] == "a" and m["check"] == 1.0), set_a_out_of_scope=cnt(lambda m: m["set"] == "a" and not m["in_scope"]),
        gate_rows=len(gate),
        gate_rows_by_run=dict(sorted(Counter(m["run"] for m in gate).items())),
        gate_levels=dict(Counter(m["level"] for m in gate)),
        set_b_check1_in_scope=cnt(lambda m: m["set"] == "b" and m["check"] == 1.0 and m["in_scope"]),
        set_b_check_missing=cnt(lambda m: m["set"] == "b" and (isinstance(m["check"], float) and math.isnan(m["check"]))),
        c_vs_family_table=dict(n=len(c_diff), max_abs_diff=max(c_diff) if c_diff else None, n_over_1e_9=sum(1 for d in c_diff if d > 1e-9)),
        seconds=round(time.time() - t0, 1),
        peak_rss_gb=round(max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1048576, 2),
        script_sha256=L.file_sha256(__file__), lf_common_sha256=L.file_sha256(L.__file__),
        evitea_src=str(Path(CL.__file__).resolve().parents[2]),
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--species", nargs="*", help="only these species (default: all in the manifest)")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--evitea-src", default=None)
    ap.add_argument("--c-priority", choices=("on", "off"), default="on",
                    help="C22 follows the run's first_pass_priority rule (default on, as Options): members keep their plain-extension segments")
    ap.add_argument("--c-min-comparisons", type=int, default=3, help="identity_min_comparisons of the run (default 3, as Options)")
    a = ap.parse_args(argv)
    if a.evitea_src:
        L.add_evitea_src(a.evitea_src)
    man = read_manifest(a.manifest)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    log = lambda s: print(time.strftime("%H:%M:%S"), s, flush=True)       # noqa: E731
    for sp, cfg in man.items():
        if a.species and sp not in a.species:
            continue
        qc = process_species(sp, cfg, out, a.workers, log, a.c_priority == "on", a.c_min_comparisons)
        log(f"{sp}: done in {qc['seconds']} s, peak {qc['peak_rss_gb']} GB, gate rows {qc['gate_rows']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
