"""Shared helpers of the Part 2 scripts (library-free step for insertions without a TSD).

Section numbers refer to ``plan/ANALYSIS_FREEZE_2026-12-10_v4_PREFREEZE.md`` (the analysis freeze).

This file changes no code of the library-free layer. It imports the layer (``evitea.library_free``) to use its own constants and its
own pair-identity function, so that ``c`` is the code's ``c``. ``evitea`` is found from ``EVITEA_SRC``, from ``--evitea-src``
(``add_evitea_src``) or from ``../../src`` of this file.
"""

from __future__ import annotations

import gzip
import math
import os
import sys
import zlib
from pathlib import Path

import numpy as np

__all__ = [
    "CLUSTER_FEATURES", "SITE_FEATURES", "FEATURE_COLUMNS", "DINUCS", "SEED_PAIRS", "NAN",
    "add_evitea_src", "evitea_modules", "open_text", "rc", "read_fasta", "read_places", "read_segments", "read_bed", "fnum", "fint",
    "stable_rng", "sample_pairs", "pair_from_index", "canon_kmer_set", "jaccard", "end_scores", "dinuc_counts", "dust", "tandem_run",
    "hairpin", "sw_score", "has_exact_kmer", "interval_distance", "median", "file_sha256",
]

NAN = float("nan")
SEED_PAIRS = 20261214          # section 6.1: pair sampling seed

# 36 cluster features (section 6.2) and 18 site features (section 6.3), in table order
DINUCS = ("AA", "AC", "AG", "AT", "CA", "CC", "CG", "GA", "GC", "TA")
CLUSTER_FEATURES = (
    ["C1_n_two", "C2_n_one", "C3_tsd_share", "C4_off01_share", "C5_off_mode", "C6_off_mode_share", "C7_end_low", "C8_end_high"]
    + [f"C{9 + i}_di_{d}" for i, d in enumerate(DINUCS)]
    + ["C19_at_share", "C20_ta_tsd_share", "C21_target_agree", "C22_c", "C23_ident_iqr", "C24_align_share", "C25_seglen_median",
       "C26_closed_share", "C27_cap_share", "C28_tir_median", "C29_dr_median", "C30_polya_share", "C31_hairpin_median",
       "C32_helend_share", "C33_top_chrom_share", "C34_local_share", "C35_sdlocal_share", "C36_ref31_median"]
)
SITE_FEATURES = [
    "S1_o", "S2_at_flag", "S3_end_match", "S4_tir", "S5_dr", "S6_polya", "S7_hairpin", "S8_helend", "S9_lseg_len", "S10_rseg_len",
    "S11_closed", "S12_dust_insert", "S13_dust_flank", "S14_tandem_flank", "S15_rep", "S16_near_member", "S17_ref31", "S18_two_sided",
]
FEATURE_COLUMNS = CLUSTER_FEATURES + SITE_FEATURES
assert len(CLUSTER_FEATURES) == 36 and len(SITE_FEATURES) == 18 and len(FEATURE_COLUMNS) == 54


# ---------------------------------------------------------------------------------------------- the layer
def add_evitea_src(path: str | os.PathLike | None = None) -> None:
    """Put the source folder of the layer on ``sys.path`` (``path``, else ``EVITEA_SRC``, else ``../../src`` of this file)."""
    for cand in (path, os.environ.get("EVITEA_SRC"), Path(__file__).resolve().parents[2] / "src"):
        if cand and (Path(cand) / "evitea").is_dir():
            if str(cand) not in sys.path:
                sys.path.insert(0, str(cand))
            return
    # leave it to the normal import; an installed package works too


def evitea_modules():
    """(calling, _p4_lib) of the library-free layer."""
    add_evitea_src()
    from evitea.library_free import _p4_lib as P
    from evitea.library_free import calling as CL

    return CL, P


# ---------------------------------------------------------------------------------------------- reading
def open_text(path):
    path = str(path)
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.endswith(".gz") else open(path, "rt", encoding="utf-8", newline="")


def file_sha256(path) -> str:
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rc(s: str) -> str:
    return s.translate(_RC)[::-1]


_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_fasta(path, upper: bool = True) -> dict[str, str]:
    """name (first word of the header) -> sequence."""
    out: dict[str, list[str]] = {}
    name = None
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in out:
                    raise ValueError(f"duplicate FASTA name {name}")
                out[name] = []
            elif name is not None and line:
                out[name].append(line)
    return {k: ("".join(v).upper() if upper else "".join(v)) for k, v in out.items()}


def read_places(path) -> list[dict[str, str]]:
    """Rows of a places table as text fields."""
    with open_text(path) as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        rows = []
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            f = line.split("\t")
            if len(f) < len(head):
                f += [""] * (len(head) - len(f))
            rows.append(dict(zip(head, f)))
    return rows


def read_segments(path) -> dict[tuple[str, str, str], dict[str, str]]:
    """(chrom, bL, cluster) -> {'lseg': ..., 'rseg': ...} from a segments FASTA with keys ``chrom:bL:side:cl<N>``."""
    out: dict[tuple[str, str, str], dict[str, str]] = {}
    name = None
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
            elif name is not None and line:
                chrom, bl, side, cl = name.rsplit(":", 3)
                if side not in ("lseg", "rseg") or not cl.startswith("cl"):
                    raise ValueError(f"unexpected segment name {name}")
                entry = out.setdefault((chrom, bl, cl[2:]), {})
                if side in entry:
                    raise ValueError(f"duplicate segment {name}")
                entry[side] = line.upper()
    return out


def read_bed(path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """chrom -> (starts, ends) of merged intervals, 0-based half-open."""
    tmp: dict[str, list[tuple[int, int]]] = {}
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            tmp.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out = {}
    for ch, v in tmp.items():
        v.sort()
        merged: list[list[int]] = []
        for s, e in v:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[ch] = (np.array([m[0] for m in merged], dtype=np.int64), np.array([m[1] for m in merged], dtype=np.int64))
    return out


def fnum(x) -> float:
    """Text field -> float, NaN when empty or not a number."""
    if x is None or x == "":
        return NAN
    try:
        v = float(x)
    except ValueError:
        return NAN
    return v if math.isfinite(v) else NAN


def fint(x):
    """Text field -> int or None."""
    v = fnum(x)
    return None if math.isnan(v) else int(v)


def median(vals) -> float:
    a = [v for v in vals if v is not None and not (isinstance(v, float) and math.isnan(v))]
    return float(np.median(a)) if a else NAN


def interval_distance(x: int, start: int, end: int) -> int:
    """Distance in bp from the position x to the closed interval [start, end]."""
    if start <= x <= end:
        return 0
    return start - x if x < start else x - end


# Species whose calls are matched as the interval [min(bL, bR), max(bL, bR)] (the G3 fly scorer reads a call as its own [start, end]).
# Other species keep the point bL. The prefixes are the ones of ``score_arms.SPECIES_PRESET`` for fly.
CALL_INTERVAL_SPECIES = ("d. mel", "drosophila")


def call_interval_species(species: str) -> bool:
    return str(species).lower().startswith(CALL_INTERVAL_SPECIES)


def call_span(bL, bR=None) -> tuple[int, int]:
    """Interval [min(bL, bR), max(bL, bR)] of a call. bR may be text, empty, None or negative (= missing): then the call is the point bL."""
    lo = int(bL)
    b = bR if isinstance(bR, (int, float)) and not isinstance(bR, bool) else fint(bR)
    if b is None or b < 0:
        return lo, lo
    b = int(b)
    return min(lo, b), max(lo, b)


def interval_gap(lo: int, hi: int, start: int, end: int) -> int:
    """Gap in bp between the closed intervals [lo, hi] and [start, end] (0 when they overlap)."""
    return max(0, start - hi, lo - end)


# ---------------------------------------------------------------------------------------------- random pairs
def stable_rng(uid: str, stream: str = "", seed: int = SEED_PAIRS) -> np.random.Generator:
    """A generator that depends only on the seed, the cluster id and the stream name (never on the processing order)."""
    return np.random.default_rng([seed, zlib.crc32(uid.encode()), zlib.crc32(stream.encode())])


def pair_from_index(n: int, idx: np.ndarray):
    """Linear index into the i < j pairs of n items in row-major order -> (i, j) arrays."""
    idx = np.asarray(idx, dtype=np.int64)
    # row i starts at i*n - i*(i+1)/2 - ... use the closed form on the count of pairs before row i
    i = np.floor((2 * n - 1 - np.sqrt((2 * n - 1) ** 2 - 8 * idx.astype(np.float64))) / 2).astype(np.int64)
    start = i * (2 * n - i - 1) // 2
    # repair rounding at the edges
    for _ in range(2):
        over = start > idx
        i = np.where(over, i - 1, i)
        start = i * (2 * n - i - 1) // 2
        nxt = (i + 1) * (2 * n - i - 2) // 2
        under = nxt <= idx
        i = np.where(under, i + 1, i)
        start = i * (2 * n - i - 1) // 2
    j = idx - start + i + 1
    return i, j


def sample_pairs(n: int, limit_all: int, k: int, rng: np.random.Generator) -> list[tuple[int, int]]:
    """All i < j pairs of n items when n <= limit_all, else k distinct random pairs."""
    total = n * (n - 1) // 2
    if n <= limit_all or total <= k:
        return [(i, j) for i in range(n) for j in range(i + 1, n)]
    if total < 50_000_000:
        sel = np.sort(rng.choice(total, k, replace=False))
        a, b = pair_from_index(n, sel)
        return list(zip(a.tolist(), b.tolist()))
    seen: set[tuple[int, int]] = set()
    while len(seen) < k:
        a = rng.integers(0, n, size=k)
        b = rng.integers(0, n, size=k)
        for x, y in zip(a.tolist(), b.tolist()):
            if x != y:
                seen.add((x, y) if x < y else (y, x))
            if len(seen) >= k:
                break
    return sorted(seen)


# ---------------------------------------------------------------------------------------------- insert ends (8-mer sets)
_ENC = {"A": 0, "C": 1, "G": 2, "T": 3}
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def canon_kmer_set(s: str, k: int = 8) -> frozenset | None:
    """Set of canonical k-mers of s (a k-mer with a letter other than ACGT is skipped). None when s has no k-mer."""
    out = set()
    for i in range(len(s) - k + 1):
        w = s[i:i + k]
        if any(c not in _ENC for c in w):
            continue
        r = "".join(_COMP[c] for c in reversed(w))
        out.add(w if w <= r else r)
    return frozenset(out) if out else None


def jaccard(a: frozenset, b: frozenset) -> float:
    u = len(a | b)
    return len(a & b) / u if u else 0.0


def end_scores(A, B):
    """Low and high end score of two sites. A and B are (I5 set or None, I3 set or None). None when one site has no end.

    Two ends each: pairing one is (s(I5, I5), s(I3, I3)), pairing two is (s(I5, I3), s(I3, I5)); the pairing with the larger mean is
    used (ties: pairing one); low is the smaller value and high the larger. When one site has only one end: the highest s between
    that end and the ends of the other site, as both the low and the high score (section 6.1)."""
    a5, a3 = A
    b5, b3 = B
    if a5 and a3 and b5 and b3:
        p1 = (jaccard(a5, b5), jaccard(a3, b3))
        p2 = (jaccard(a5, b3), jaccard(a3, b5))
        use = p2 if (p2[0] + p2[1]) > (p1[0] + p1[1]) else p1
        return min(use), max(use)
    ea = [x for x in (a5, a3) if x]
    eb = [x for x in (b5, b3) if x]
    if not ea or not eb:
        return None
    v = max(jaccard(x, y) for x in ea for y in eb)
    return v, v


# ---------------------------------------------------------------------------------------------- sequence measures
def dinuc_counts(s: str) -> dict[str, int]:
    """Counts of the 10 canonical dinucleotides inside s (a pair with a letter other than ACGT is skipped)."""
    out = dict.fromkeys(DINUCS, 0)
    for i in range(len(s) - 1):
        d = s[i:i + 2]
        if d[0] not in _ENC or d[1] not in _ENC:
            continue
        r = _COMP[d[1]] + _COMP[d[0]]
        out[d if d <= r else r] += 1
    return out


def dust(s: str) -> float:
    """DUST of a window: sum over triplets t of c_t (c_t - 1) / 2, divided by (n - 1), n = number of triplets. NaN under 2 triplets."""
    counts: dict[str, int] = {}
    n = 0
    for i in range(len(s) - 2):
        t = s[i:i + 3]
        if any(c not in _ENC for c in t):
            continue
        counts[t] = counts.get(t, 0) + 1
        n += 1
    if n < 2:
        return NAN
    return sum(c * (c - 1) / 2 for c in counts.values()) / (n - 1)


def tandem_run(s: str, pmax: int = 6, minlen: int = 12) -> int:
    """Length in bp of the longest exact tandem run of period 1 to pmax and at least minlen letters; 0 if none (N never repeats)."""
    best = 0
    for p in range(1, pmax + 1):
        run = 0
        for i in range(len(s) - p):
            if s[i] == s[i + p] and s[i] in _ENC:
                run += 1
                if run + p >= minlen and run + p > best:
                    best = run + p
            else:
                run = 0
    return best


def hairpin(s: str, stem_min: int = 4, stem_max: int = 15, loop_min: int = 3, loop_max: int = 12) -> int:
    """Longest stem (pairs) of a hairpin inside s: stem_min to stem_max pairs, at most one mismatch, only Watson-Crick pairs
    (no G-T), a loop of loop_min to loop_max letters. The innermost and the outermost pair must match. 0 if none."""
    n = len(s)
    best = 0
    for a in range(n):                      # a = last letter of the left arm
        for loop in range(loop_min, loop_max + 1):
            b = a + loop + 1                # first letter of the right arm
            if b >= n:
                break
            mism = 0
            last_match = 0
            for t in range(stem_max):
                x, y = a - t, b + t
                if x < 0 or y >= n:
                    break
                ok = s[x] in _ENC and s[y] in _ENC and _COMP[s[x]] == s[y]
                if ok:
                    last_match = t + 1
                else:
                    mism += 1
                    if mism > 1:
                        break
                if t == 0 and not ok:
                    break                   # innermost pair must match
                if last_match >= stem_min and last_match > best and ok:
                    best = last_match
    return best


_SW_MATRIX = None


def sw_score(q: str, t: str) -> float:
    """parasail local alignment score: match +2, mismatch -3, gap open 5, gap extend 2 (section 6.1). 0 for an empty string."""
    global _SW_MATRIX
    if not q or not t:
        return 0.0
    import parasail

    if _SW_MATRIX is None:
        _SW_MATRIX = parasail.matrix_create("ACGTNX", 2, -3)
    q = "".join(c if c in "ACGT" else "N" for c in q)
    t = "".join(c if c in "ACGT" else "X" for c in t)
    return float(parasail.sw_striped_16(q, t, 5, 2, _SW_MATRIX).score)


def has_exact_kmer(a: str, b: str, k: int = 31) -> bool:
    """True when a and b (same strand) share an exact k-mer."""
    if len(a) < k or len(b) < k:
        return False
    if len(a) > len(b):
        a, b = b, a
    seen = {a[i:i + k] for i in range(len(a) - k + 1)}
    return any(b[i:i + k] in seen for i in range(len(b) - k + 1))
