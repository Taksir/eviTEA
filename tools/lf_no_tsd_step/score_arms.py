#!/usr/bin/env python3
"""Scorer for the arms of Part 2 (analysis freeze v4, sections 5, 10 and 11): call sets, one-to-one matching, precision, recall, F1,
paired block bootstrap and tiers. Text and arithmetic only. It fits nothing.

Arms (section 5)
    current          the current calls of the unit (family-table records with status ADDED or NEAR_EVITEA, in scope)
    junction         current + every gate row of the unit's test rows, after the later steps (the baseline of the gates)
    hand, lgbm, cnn  current + the test rows the arm admits (``--decisions hand=... lgbm=... cnn=...``), after the later steps
  reference lines (units of kind ``full`` only: the whole sample of a species)
    admit_all        every set (a) record in scope becomes a call, no later step
    gate_ceiling     every gate row with y = 1, after the later steps;  gate_ceiling_desk: the same without later steps (desk value)
    junction_desk    every gate row, no later step (desk value)
    seta_ceiling     every set (a) record at a ground-truth site, no later step
    junction_ab      junction check only on (a) plus (b): gate rows and set (b) rows with check = 1 in scope, later steps run

Later steps = ``objective.Context.survivors``: the heterozygous-site guard and NEAR_FIRST_PASS (section 5, R15).

Units
    splitA, splitB   (``--pool``) one unit per species over all test rows of the split. Whole-sample current calls, whole-sample truth.
    loso             one unit per left-out species (a species with no gate row is marked ``no_candidates``).
    full             one unit per species over all its gate rows (reference lines; no learned arm).
The ``final`` split is not scored (its rows are training rows).

Bootstrap (section 11). Matching: interval distance <= 500 bp, most matches first, least total distance (``objective.match_one_to_one``)
within one sample. A ground-truth site goes in the block of its start. A matched call goes with its site. An unmatched call goes in the
block of its midpoint (for a point call this is bL; for a fly call, which is read as the interval [min(bL, bR), max(bL, bR)], the midpoint of
that interval, as the G3 fly scorer does). F1 of a draw = 2 TP / (calls + sites) over the weighted blocks.
Every arm of a unit uses the same draw (paired). Tier: Higher when the lower bound is above 0, Lower when the upper bound is below 0,
else Comparable.

The universe, the draw and the CI points follow the G3 scorer of the species (``PRESETS``: ``universe``, ``draw``, ``ci``):

    preset  universe                                  draw (G3 source)                                           CI points
    ath     every block of every scored contig        multinomial(nb, 1/nb), seed 20261210 (new in this paper)   np.percentile 2.5, 97.5
    brapa   as ath (keyed=False: one draw takes a block with the sites and calls of every accession of the species), seed 20261216
    bmori   as ath, seed 20261217 (held-out species of freeze sections 11 and 12.5; no extra comparison preset)
    fly     occupied blocks (see below)               default_rng(seed).integers(0, nb, (draws, nb))             sorted d[int(.025 n) - 1], d[int(.975 n) - 1]
                                                      (score_fly_freeze_lrcheck2.py line 87)                     (n = 2000: d[49], d[1949])
    mouse   occupied blocks                           default_rng(seed).multinomial(nb, 1/nb, draws)             np.percentile 2.5, 97.5
                                                      (fam_score.py line 85)
    ztri    occupied blocks (isolate x chromosome)    default_rng(seed).integers(0, nb, (draws, nb))             sorted d[int(.025 n)], d[int(.975 n) - 1]
                                                      (score_three_tools_chrblock.py line 122)
    yeast   strain x chromosome, every scored one     random.Random(20261111); see "Yeast stream" below          sorted v[int(.025 n)], v[int(.975 n) - 1]
                                                      (score_yeast_553_rerun.py lines 81 to 110)
    ath_chrom  one block per chromosome               random.Random(20261028), idx = [rng.choice(ids) for _ in ids]   np.percentile 2.5, 97.5
                                                      (score_ath.py lines 87 to 90; no per-strain loops)

Occupied blocks = the sorted blocks that hold a ground-truth site or an unmatched call of any arm of the unit (every call set that the
unit scores). A matched call lies in its site's block. Empty blocks are not in the universe, which is the G3 rule for fly, mouse and
Z. tritici, so the CI of one arm can depend on which other arms the unit holds. ``units.json`` records the block count per preset.
An integer draw matrix is turned into a count matrix W (row = draw, column = block) with ``W @ v == v[idx].sum(1)`` exactly, so every
arm and pair uses the G3 random numbers.

Yeast stream. The G3 scorer uses ONE ``random.Random(20261111)`` stream. First, for every strain in NAMES order, it makes 10,000
draws of ``[rng.choice(CHROMS) for _ in CHROMS]`` (per-strain CIs). Only then does it make the 10,000 pooled draws of
``[rng.choice(blocks) for _ in blocks]``, where ``blocks`` = NAMES x CHROMS (strain-major). So the pooled draw depends on the state after
the per-strain loops, on the number of strains and chromosomes, and on the order of NAMES and CHROMS. This scorer makes the same calls
(the per-strain picks are made and thrown away). NAMES and CHROMS come from ``--yeast-names`` and ``--yeast-chroms`` (the lists of the
G3 file, in its order). Without them the order is sorted strain names and sorted chromosome names, and ``units.json`` and stderr carry the
warning ``yeast_order_assumed``: the pooled yeast CI is then not the G3 draw. The yeast unit of this scorer is the pooled one.
Call interval (fly only). The G3 fly scorer reads a call as its own [start, end]. Here a fly call is [min(bL, bR), max(bL, bR)] (bR missing
or negative: the point bL), and the gap between two intervals is 0 when they overlap. ``objective.species_constants`` (TP0) reads fly calls
the same way. All other species keep the point bL. ``--call-interval PRESET=0|1`` overrides it.

Presets (section 11): see ``PRESETS``. ``--draws N`` overrides the number of draws (tests only).

Output (``--out``): arm_scores.tsv, pair_diffs.tsv, units.json (block counts, presets, seeds, warnings).
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
import objective as O  # noqa: E402

PRESETS = {
    "ath": dict(block=1_000_000, draws=5000, seed=20261210, keyed=False, universe="all", draw="multinomial", ci="percentile"),                                                       # A. thaliana, also Sha+Kyo pooled
    "brapa": dict(block=1_000_000, draws=5000, seed=20261216, keyed=False, universe="all", draw="multinomial", ci="percentile"),                                                   # B. rapa held-out species (sealed test), the ath rule with its own seed
    "bmori": dict(block=1_000_000, draws=5000, seed=20261217, keyed=False, universe="all", draw="multinomial", ci="percentile"),                                                   # B. mori (silkworm) held-out species, the ath rule with its own seed
    "ath_chrom": dict(block=None, draws=5000, seed=20261028, keyed=False, universe="all", draw="pyrandom", ci="percentile"),                                                 # comparison CI with the EviTEA paper
    "fly": dict(block=1_000_000, draws=2000, seed=20261004, keyed=True, universe="occupied", draw="integers", ci="sorted_lo_m1",
                truth_pad=1, call_interval=True),
    "mouse": dict(block=5_000_000, draws=2000, seed=20261028, keyed=True, universe="occupied", draw="multinomial", ci="percentile"),
    "yeast": dict(block=None, draws=10000, seed=20261111, keyed=True, universe="all", draw="pyrandom", ci="sorted", stream_order=True),
    "ztri": dict(block=None, draws=2000, seed=20261028, keyed=True, universe="occupied", draw="integers", ci="sorted"),
}
SPECIES_PRESET = [("a. thal", "ath"), ("arabidopsis", "ath"), ("d. mel", "fly"), ("drosophila", "fly"), ("mouse", "mouse"),
                  ("m. mus", "mouse"), ("mus ", "mouse"), ("s. cer", "yeast"), ("saccharomyces", "yeast"), ("z. tri", "ztri"), ("zymoseptoria", "ztri"),
                  ("b. rapa", "brapa"), ("brassica", "brapa"), ("b. mori", "bmori"), ("bombyx", "bmori"), ("silkworm", "bmori")]
EXTRA_PRESETS = {"ath": ["ath_chrom"]}
LEARNED = ("hand", "lgbm", "cnn")
PAD_DEFAULT = {"truth_pad": 0, "call_pad": 0, "call_interval": 0}
STREAM_ORDER: dict = {"names": None, "chroms": None}      # yeast only: NAMES and CHROMS of the G3 scorer (set by --yeast-names / --yeast-chroms)


def preset_for(species: str) -> str:
    s = species.lower()
    for pre, name in SPECIES_PRESET:
        if s.startswith(pre):
            return name
    raise KeyError(f"no bootstrap preset for species {species!r}; give one with --preset '{species}=<{'|'.join(PRESETS)}>'")


def tier(lo: float, hi: float) -> str:
    if math.isnan(lo) or math.isnan(hi):
        return "n/a"
    return "Higher" if lo > 0 else ("Lower" if hi < 0 else "Comparable")


# ------------------------------------------------------------------------------------------------ units
class Unit:
    """Fixed part of one scoring unit: whole-sample truth and current calls of the samples of one species."""

    def __init__(self, name: str, species: str, layer: list[dict], truth: list[dict], samples: set[str], test_rows: list[dict],
                 kind: str = "pooled", truth_pad: int = 0, call_pad: int = 0, call_interval: int = 0):
        self.name, self.species, self.kind = name, species, kind
        self.truth_pad, self.call_pad, self.call_interval = int(truth_pad), int(call_pad), int(call_interval)
        self.samples = sorted(samples)
        self.test_rows = test_rows
        self.sites: dict[str, list[tuple]] = {s: [] for s in self.samples}
        self.base: dict[str, list[tuple]] = {s: [] for s in self.samples}
        for r in truth:
            if r["species"] == species and r["sample"] in self.sites and r["in_scope"]:
                self.sites[r["sample"]].append((r["chrom"], r["start"], r["end"]))
        for r in layer:
            if r["species"] == species and r["sample"] in self.base and r["status"] in O.CALL_STATUSES and r["in_scope"]:
                self.base[r["sample"]].append(self.call_of(r))
        self.n_sites = sum(len(v) for v in self.sites.values())

    def count(self, extra_rows: list[dict]) -> dict:
        """Match the current calls plus the calls at the bL of ``extra_rows`` (already filtered by the later steps)."""
        add: dict[str, list[tuple]] = defaultdict(list)
        for r in extra_rows:
            add[r["sample"]].append(self.call_of(r))
        tp_pts, un_pts, n_calls = [], [], 0
        for s in self.samples:
            calls = self.base[s] + add.get(s, [])
            sites = self.sites[s]
            pairs, _ = O.match_one_to_one(calls, self.match_sites(sites))
            matched_c = {i for i, _ in pairs}
            tp_pts.extend((s, sites[j][0], sites[j][1]) for _, j in pairs)
            un_pts.extend((s, c[0], (c[1] + c[-1]) // 2) for i, c in enumerate(calls) if i not in matched_c)
            n_calls += len(calls)
        stray = set(add) - set(self.samples)
        if stray:
            raise KeyError(f"{self.name}: admitted rows of samples {sorted(stray)} that are not in the unit")
        return dict(tp=len(tp_pts), calls=n_calls, sites=self.n_sites, tp_pts=tp_pts, un_pts=un_pts)

    def call_of(self, r: dict) -> tuple:
        """A call for the matcher: (chrom, bL), or with ``call_interval`` (chrom, min(bL, bR), max(bL, bR)) (the G3 fly scorer reads a call as
        its own [start, end]). bR missing or negative: the point bL."""
        if self.call_interval:
            return (r["chrom"], *L.call_span(r["bL"], r.get("bR")))
        return (r["chrom"], r["bL"])

    def match_sites(self, sites: list[tuple]) -> list[tuple]:
        """Sites as the matcher sees them. ``truth_pad`` = the interval is at least [start, start + truth_pad] (the G3 fly scorer reads a
        point site P as (P, P + 1)). ``call_pad`` = a call is the interval [bL, bL + call_pad]; the distance of that interval to a site
        [s, e] is the distance of the point bL to [s - call_pad, e], so the site start moves left. Block and site counts are not changed."""
        if not (self.truth_pad or self.call_pad):
            return sites
        return [(c, a - self.call_pad, max(e, a + self.truth_pad)) for c, a, e in sites]

    def site_pts(self) -> list[tuple]:
        return [(s, c, a) for s in self.samples for c, a, _ in self.sites[s]]


def prf(tp: int, calls: int, sites: int) -> tuple[float, float, float]:
    p = tp / calls if calls else float("nan")
    r = tp / sites if sites else float("nan")
    f = 2 * tp / (calls + sites) if (calls + sites) else float("nan")
    return p, r, f


# ------------------------------------------------------------------------------------------------ blocks and draws
class Blocks:
    """The block universe of one unit under one preset, and the draws (same for every arm).

    ``counts``: arm -> ``Unit.count`` result. Needed when the universe is ``occupied`` (sites and unmatched calls of every arm)."""

    def __init__(self, unit: Unit, preset: dict, sizes: list[dict] | None, warnings: list[str], counts: dict | None = None):
        self.preset = preset
        self.unit_name = unit.name
        keys: set = set()
        if preset.get("universe", "all") == "occupied":
            if counts is None:
                raise ValueError(f"{unit.name}: this preset needs the call sets of the arms (occupied blocks)")
            for s, ch, pos in unit.site_pts():
                keys.add(self.key(s, ch, pos))
            for c in counts.values():
                keys.update(self.key(s, ch, pos) for s, ch, pos in c["un_pts"])
                keys.update(self.key(s, ch, pos) for s, ch, pos in c["tp_pts"])
        elif sizes:
            for r in sizes:
                if r["species"] == unit.species and r["sample"] in unit.samples and str(r["scored"]) in ("1", "True", "true"):
                    n = 1 if preset["block"] is None else max(1, math.ceil(int(r["length"]) / preset["block"]))
                    keys.update(self.key(r["sample"], r["chrom"], i * (preset["block"] or 0)) for i in range(n))
        else:
            warnings.append(f"{unit.name}: no chrom_sizes given; the block universe is the blocks that hold a site or a call "
                            f"(this makes the CI too narrow)")
            for s, ch, pos in unit.site_pts():
                keys.add(self.key(s, ch, pos))
            for s in unit.samples:
                keys.update(self.key(s, c, p) for c, p in unit.base[s])
            for r in unit.test_rows:
                keys.add(self.key(r["sample"], r["chrom"], r["bL"]))
        self.keys = sorted(keys)
        self.n_samples = len({k[0] for k in self.keys})
        self.n_chroms = len({k[1] for k in self.keys})
        if preset.get("draw") == "pyrandom" and preset.get("stream_order"):
            self.keys = self._stream_order(self.keys, warnings)
        self.ix = {k: i for i, k in enumerate(self.keys)}
        self.n = len(self.keys)
        if not self.n:
            raise ValueError(f"{unit.name}: empty block universe")
        self.sites_vec = self.vec(unit.site_pts())

    def _stream_order(self, keys: list, warnings: list[str]) -> list:
        """Yeast: blocks strain-major in the order of NAMES x CHROMS of the G3 scorer (the draw picks by index)."""
        names, chroms = STREAM_ORDER["names"], STREAM_ORDER["chroms"]
        have_n, have_c = sorted({k[0] for k in keys}), sorted({k[1] for k in keys})
        if names is None or chroms is None:
            warnings.append(f"{self.unit_name}: yeast_order_assumed: strains {'sorted' if names is None else 'as given'}, chromosomes "
                            f"{'sorted' if chroms is None else 'as given'}; the pooled yeast CI is the G3 draw only with --yeast-names and --yeast-chroms")
        names = list(names) if names is not None else have_n
        chroms = list(chroms) if chroms is not None else have_c
        if set(names) != set(have_n) or set(chroms) != set(have_c) or len(names) != len(set(names)) or len(chroms) != len(set(chroms)):
            raise ValueError(f"{self.unit_name}: --yeast-names/--yeast-chroms do not match the scored strains {have_n} and chromosomes {have_c}")
        full = [(n, c, 0) for n in names for c in chroms]
        if set(full) != set(keys):
            raise ValueError(f"{self.unit_name}: not every strain has every chromosome ({len(keys)} blocks, {len(full)} expected)")
        return full

    def key(self, sample: str, chrom: str, pos: int):
        b = self.preset["block"]
        return (sample if self.preset["keyed"] else "", chrom, 0 if b is None else int(pos) // b)

    def vec(self, pts: list[tuple]) -> np.ndarray:
        ix = []
        for s, ch, pos in pts:
            k = self.key(s, ch, pos)
            if k not in self.ix:
                raise KeyError(f"{k} is not in the block universe (a contig that is not scored?)")
            ix.append(self.ix[k])
        return np.bincount(np.asarray(ix, dtype=int), minlength=self.n).astype(float)

    def draws(self, n_draws: int, seed: int) -> np.ndarray:
        """Count matrix W (draw x block). Same random numbers as the G3 scorer of the preset (see the module text)."""
        mode, nb = self.preset.get("draw", "multinomial"), self.n
        if mode == "multinomial":                      # fam_score.py line 85; A. thaliana
            rng = np.random.default_rng(seed)
            return rng.multinomial(nb, np.full(nb, 1.0 / nb), size=n_draws).astype(float)
        if mode == "integers":                         # score_fly_freeze_lrcheck2.py line 87; score_three_tools_chrblock.py line 122
            idx = np.random.default_rng(seed).integers(0, nb, size=(n_draws, nb))
            return self.counts_of(idx)
        if mode == "pyrandom":                         # score_yeast_553_rerun.py lines 81 to 110; score_ath.py lines 87 to 90 (no strain loops)
            rng = random.Random(seed)
            if self.preset.get("stream_order"):        # yeast only
                chroms = list(range(self.n_chroms))
                for _ in range(self.n_samples):        # per-strain loops: the picks are thrown away, the stream state is what counts
                    for _ in range(n_draws):
                        for _ in chroms:
                            rng.choice(chroms)
            ids = list(range(nb))
            idx = np.empty((n_draws, nb), dtype=np.int64)
            for d in range(n_draws):
                idx[d] = [rng.choice(ids) for _ in ids]
            return self.counts_of(idx)
        raise ValueError(f"unknown draw mode {mode!r}")

    def counts_of(self, idx: np.ndarray) -> np.ndarray:
        """Block counts of an index matrix: ``counts_of(idx) @ v == v[idx].sum(1)`` for any vector v (integers, so exactly)."""
        d, nb = idx.shape[0], self.n
        flat = (idx + (np.arange(d, dtype=np.int64) * nb)[:, None]).ravel()
        return np.bincount(flat, minlength=d * nb).reshape(d, nb).astype(float)

    def vectors(self, cnt: dict) -> tuple[np.ndarray, np.ndarray]:
        tp = self.vec(cnt["tp_pts"])
        return tp, tp + self.vec(cnt["un_pts"])


def f1_draws(W: np.ndarray, tp: np.ndarray, calls: np.ndarray, sites: np.ndarray) -> np.ndarray:
    num, den = 2 * (W @ tp), W @ calls + W @ sites
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, num / den, np.nan)


def ci(x: np.ndarray, mode: str = "percentile") -> tuple[float, float]:
    """95% CI of a vector of draws. NaN draws are dropped. ``percentile``: np.percentile 2.5 and 97.5. ``sorted``: v[int(.025 n)] and
    v[int(.975 n) - 1] (Z. tritici, yeast). ``sorted_lo_m1``: v[int(.025 n) - 1] and v[int(.975 n) - 1] (fly: d[49], d[1949] at n = 2000)."""
    x = x[~np.isnan(x)]
    if not len(x):
        return float("nan"), float("nan")
    if mode == "percentile":
        lo, hi = np.percentile(x, [2.5, 97.5])
        return float(lo), float(hi)
    v, n = np.sort(x), len(x)
    lo_i = int(0.025 * n) - (1 if mode == "sorted_lo_m1" else 0)
    if mode not in ("sorted", "sorted_lo_m1"):
        raise ValueError(f"unknown CI mode {mode!r}")
    return float(v[max(0, lo_i)]), float(v[max(0, int(0.975 * n) - 1)])


# ------------------------------------------------------------------------------------------------ arms
def read_decisions(path) -> dict[tuple, int]:
    return {(d["outer"], d["fold"], d["row_id"]): int(d["admit"]) for d in O._read_tsv_rows(path)}


def level_counts(rows: list[dict]) -> dict:
    c = Counter(r.get("level", "") for r in rows)
    return dict(added_y1=c["y1"], added_y0=c["y0"], added_middle=c["middle"], added_called=c["already_called"],
                added_other=sum(v for k, v in c.items() if k not in ("y1", "y0", "middle", "already_called")))


def arm_rows(unit: Unit, ctx: O.Context, all_rows: list[dict], decisions: dict[str, dict] | None, outer=None, fold=None) -> dict[str, tuple]:
    """arm -> (admitted rows, rows after the later steps). The reference lines only for ``full`` units."""
    test = unit.test_rows
    arms: dict[str, tuple] = {"current": ([], [])}

    def later(rows):
        return rows, ctx.survivors(rows)

    arms["junction"] = later(test)
    if unit.kind == "full":
        sp_rows = [r for r in all_rows if r["species"] == unit.species]
        seta = [r for r in sp_rows if r["set"] == "a" and r["in_scope"]]
        arms["admit_all"] = (seta, seta)
        arms["gate_ceiling"] = later([r for r in test if r["level"] == "y1"])
        y1 = [r for r in test if r["level"] == "y1"]
        arms["gate_ceiling_desk"] = (y1, y1)
        arms["junction_desk"] = (test, test)
        at_truth = [r for r in seta if r["sites"]]
        arms["seta_ceiling"] = (at_truth, at_truth)
        b = [r for r in sp_rows if r["set"] == "b" and r["in_scope"] and L.fnum(r["check"]) == 1.0]
        arms["junction_ab"] = later(test + b)
    for name, dec in (decisions or {}).items():
        adm = []
        missing = 0
        for r in test:
            d = dec.get((outer, fold, r["row_id"])) if fold is not None else dec.get((outer, r["fold_name"], r["row_id"]))
            if d is None:
                missing += 1
            elif d:
                adm.append(r)
        if missing:
            raise ValueError(f"{unit.name}: {missing} test rows have no decision in the {name} file")
        arms[name] = later(adm)
    return arms


def score_unit(unit: Unit, arms: dict[str, tuple], preset_names: list[str], sizes, warnings: list[str], draws_override=None,
               unit_info: dict | None = None) -> tuple[list[dict], list[dict]]:
    counts = {a: unit.count(sv) for a, (_, sv) in arms.items()}
    score_rows, pair_rows = [], []
    for pn in preset_names:
        preset = PRESETS[pn]
        blocks = Blocks(unit, preset, sizes, warnings, counts)
        n_draws = draws_override or preset["draws"]
        W = blocks.draws(n_draws, preset["seed"])
        vecs = {a: blocks.vectors(c) for a, c in counts.items()}
        f1d = {a: f1_draws(W, tp, cl, blocks.sites_vec) for a, (tp, cl) in vecs.items()}
        if unit_info is not None:
            unit_info.setdefault("presets", {})[pn] = dict(blocks=blocks.n, draws=n_draws, seed=preset["seed"], block=preset["block"],
                                                           keyed=preset["keyed"], universe=preset["universe"], draw=preset["draw"],
                                                           ci=preset["ci"])
        for a, (adm, sv) in arms.items():
            c = counts[a]
            p, r, f = prf(c["tp"], c["calls"], c["sites"])
            lo, hi = ci(f1d[a], preset["ci"])
            score_rows.append(dict(unit=unit.name, species=unit.species, preset=pn, arm=a, test_rows=len(unit.test_rows), admitted=len(adm),
                                   survived=len(sv), **level_counts(sv), calls=c["calls"], sites=c["sites"], tp=c["tp"], precision=p,
                                   recall=r, f1=f, f1_lo=lo, f1_hi=hi, blocks=blocks.n, draws=n_draws, seed=preset["seed"]))
        pairs = [(a, "current") for a in arms if a != "current"] + [(a, "junction") for a in arms if a not in ("current", "junction")]
        pairs += [(a, "hand") for a in ("lgbm", "cnn") if a in arms and "hand" in arms] + ([("cnn", "lgbm")] if "cnn" in arms and "lgbm" in arms else [])
        for a, b in dict.fromkeys(pairs):
            ca, cb = counts[a], counts[b]
            pa, ra, fa = prf(ca["tp"], ca["calls"], ca["sites"])
            pb, rb, fb = prf(cb["tp"], cb["calls"], cb["sites"])
            lo, hi = ci(f1d[a] - f1d[b], preset["ci"])
            pair_rows.append(dict(unit=unit.name, species=unit.species, preset=pn, a=a, b=b, f1_a=fa, f1_b=fb, diff=fa - fb, lo=lo, hi=hi,
                                  tier=tier(lo, hi), prec_a=pa, rec_a=ra, prec_b=pb, rec_b=rb, blocks=blocks.n, draws=n_draws,
                                  seed=preset["seed"]))
    return score_rows, pair_rows


# ------------------------------------------------------------------------------------------------ driver
SCORE_COLS = ["unit", "species", "preset", "arm", "test_rows", "admitted", "survived", "added_y1", "added_y0", "added_middle",
              "added_called", "added_other", "calls", "sites", "tp", "precision", "recall", "f1", "f1_lo", "f1_hi", "blocks", "draws", "seed"]
PAIR_COLS = ["unit", "species", "preset", "a", "b", "f1_a", "f1_b", "diff", "lo", "hi", "tier", "prec_a", "rec_a", "prec_b", "rec_b",
             "blocks", "draws", "seed"]


def fmt(v) -> str:
    return f"{v:.6f}" if isinstance(v, float) else str(v)


def write_table(path, cols, rows) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def build_units(all_rows, layer, truth, roles, outers, pool_outers, full=True, pads=None) -> list[tuple]:
    """(Unit, outer, fold) for every unit to score. ``fold`` is None for pooled units."""
    by_id = {r["row_id"]: r for r in all_rows}
    units = []
    pads = pads or (lambda species: {})

    def mk(name, species, rows, **kw):
        return Unit(name, species, layer, truth, samples_of[species], rows, **pads(species), **kw)

    samples_of: dict[str, set] = defaultdict(set)
    for r in all_rows:
        samples_of[r["species"]].add(r["sample"])
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for ro in roles:
        if ro["outer"] in outers and ro["role"] == "test":
            key = (ro["outer"], None if ro["outer"] in pool_outers else ro["fold"], ro["species"])
            groups[key].append(ro)
    folds_seen = {(ro["outer"], ro["fold"]) for ro in roles if ro["outer"] in outers and ro["outer"] not in pool_outers}
    for (outer, fold, species), rl in sorted(groups.items(), key=lambda kv: tuple(str(x) for x in kv[0])):
        rows = [dict(by_id[x["row_id"]], fold_name=x["fold"]) for x in rl]
        name = f"{outer}:{species}" if fold is None else f"{outer}:{fold}"
        units.append((mk(name, species, rows), outer, fold))
        folds_seen.discard((outer, fold))
    for outer, fold in sorted(folds_seen):           # a left-out species without gate rows: "no candidates"
        sp = fold
        if sp in samples_of:
            u = mk(f"{outer}:{fold}", sp, [])
            u.no_candidates = True
            units.append((u, outer, fold))
    if full:
        for sp in sorted(samples_of):
            rows = [dict(r, fold_name="") for r in all_rows if r["species"] == sp and r["gate"] == 1]
            units.append((mk(f"full:{sp}", sp, rows, kind="full"), None, None))
    return units


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--layer", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--sizes", default=None, help="chrom_sizes.tsv of objective.py layer (the block universe)")
    ap.add_argument("--constants", default=None)
    ap.add_argument("--folds", required=True, help="fold_roles.tsv")
    ap.add_argument("--decisions", nargs="*", default=[], help="hand=path lgbm=path cnn=path (decisions_<arm>.tsv)")
    ap.add_argument("--outer", nargs="*", default=["splitA", "splitB", "loso"])
    ap.add_argument("--pool", nargs="*", default=["splitA", "splitB"], help="splits whose folds are pooled into one unit")
    ap.add_argument("--no-full", action="store_true", help="skip the full-sample units with the reference lines")
    ap.add_argument("--preset", nargs="*", default=[], help="species=preset overrides")
    ap.add_argument("--truth-pad", nargs="*", default=[], help="preset=N: matching reads a site as [start, max(end, start + N)] (fly default 1)")
    ap.add_argument("--call-pad", nargs="*", default=[], help="preset=N: matching reads a call as [bL, bL + N] (default 0)")
    ap.add_argument("--call-interval", nargs="*", default=[], help="preset=0|1: 1 = matching reads a call as [min(bL, bR), max(bL, bR)] (fly default 1, "
                                                                    "other presets 0)")
    ap.add_argument("--yeast-names", nargs="*", default=None, help="NAMES of the G3 yeast scorer, in its order (the pooled draw picks by index)")
    ap.add_argument("--yeast-chroms", nargs="*", default=None, help="CHROMS of the G3 yeast scorer, in its order")
    ap.add_argument("--draws", type=int, default=None, help="tests only: number of draws")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    ctx, rows = O.build_context(a.rows, a.layer, a.truth, a.constants)
    layer, truth = O.read_layer(a.layer), O.read_truth_scoped(a.truth)
    sizes = O._read_tsv_rows(a.sizes) if a.sizes else None
    roles = O.read_roles(a.folds)
    decisions = {}
    for kv in a.decisions:
        k, _, p = kv.partition("=")
        if k not in LEARNED:
            raise SystemExit(f"--decisions: unknown arm {k}")
        decisions[k] = read_decisions(p)
    STREAM_ORDER.update(names=a.yeast_names, chroms=a.yeast_chroms)
    over = dict(kv.split("=", 1) for kv in a.preset)
    warnings: list[str] = []
    info: dict = {}
    all_scores, all_pairs = [], []
    pad_over = {k: dict(kv.split("=", 1) for kv in v) for k, v in (("truth_pad", a.truth_pad), ("call_pad", a.call_pad),
                                                                                   ("call_interval", a.call_interval))}

    def pads(species):
        pn = over.get(species) or preset_for(species)
        return {k: int(pad_over[k].get(pn, PRESETS[pn].get(k, PAD_DEFAULT[k]))) for k in PAD_DEFAULT}

    for unit, outer, fold in build_units(rows, layer, truth, roles, set(a.outer), set(a.pool), full=not a.no_full, pads=pads):
        main_p = over.get(unit.species) or preset_for(unit.species)
        presets = [main_p] + EXTRA_PRESETS.get(main_p, [])
        arms = arm_rows(unit, ctx, rows, decisions if unit.kind != "full" else None, outer, fold)
        ui = dict(kind=unit.kind, species=unit.species, samples=unit.samples, test_rows=len(unit.test_rows), sites=unit.n_sites,
                  no_candidates=getattr(unit, "no_candidates", False), truth_pad=unit.truth_pad, call_pad=unit.call_pad,
                  call_interval=unit.call_interval)
        sc, pr = score_unit(unit, arms, presets, sizes, warnings, a.draws, ui)
        info[unit.name] = ui
        all_scores += sc
        all_pairs += pr
        print(f"{unit.name}: {len(unit.test_rows)} test rows, arms {sorted(arms)}, blocks "
              f"{[(k, v['blocks']) for k, v in ui['presets'].items()]}", flush=True)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    write_table(out / "arm_scores.tsv", SCORE_COLS, all_scores)
    write_table(out / "pair_diffs.tsv", PAIR_COLS, all_pairs)
    (out / "units.json").write_text(json.dumps(dict(units=info, warnings=warnings, environment=O.environment_report()), indent=1, default=str))
    for w in warnings:
        print("WARNING", w, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
