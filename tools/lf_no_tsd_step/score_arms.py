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
block of its bL. The block universe is every block of every scored contig (``chrom_sizes.tsv``, column ``scored``), so empty blocks
count. A draw gives every block a multinomial count (n blocks, equal probabilities), the same count vector for every arm of the unit
(paired). F1 of a draw = 2 TP / (calls + sites) over the weighted blocks. CI = 2.5% and 97.5% points. Tier: Higher when the lower bound
is above 0, Lower when the upper bound is below 0, else Comparable.

!! The draw code of the G3 scorers (score_ath.py, score_fly_freeze_lrcheck2.py line 87, fam_score.py line 85) and SCORING_RULEBOOK.md
were not available to the thread that wrote this file. The multinomial block-count draw above is rebuilt from the freeze text. Compare
one old G3 number (same preset, seed and call set) with this scorer before the freeze, and say if it differs.

Presets (section 11): see ``PRESETS``. ``--draws N`` overrides the number of draws (tests only).

Output (``--out``): arm_scores.tsv, pair_diffs.tsv, units.json (block counts, presets, seeds, warnings).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
import objective as O  # noqa: E402

PRESETS = {
    "ath": dict(block=1_000_000, draws=5000, seed=20261210, keyed=False),               # A. thaliana, also Sha+Kyo pooled
    "ath_chrom": dict(block=None, draws=5000, seed=20261028, keyed=False),              # comparison CI with the EviTEA paper
    "fly": dict(block=1_000_000, draws=2000, seed=20261004, keyed=True),
    "mouse": dict(block=5_000_000, draws=2000, seed=20261028, keyed=True),
    "yeast": dict(block=None, draws=10000, seed=20261111, keyed=True),
    "ztri": dict(block=None, draws=2000, seed=20261028, keyed=True),
}
SPECIES_PRESET = [("a. thal", "ath"), ("arabidopsis", "ath"), ("d. mel", "fly"), ("drosophila", "fly"), ("mouse", "mouse"),
                  ("mus ", "mouse"), ("s. cer", "yeast"), ("saccharomyces", "yeast"), ("z. tri", "ztri"), ("zymoseptoria", "ztri")]
EXTRA_PRESETS = {"ath": ["ath_chrom"]}
LEARNED = ("hand", "lgbm", "cnn")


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
                 kind: str = "pooled"):
        self.name, self.species, self.kind = name, species, kind
        self.samples = sorted(samples)
        self.test_rows = test_rows
        self.sites: dict[str, list[tuple]] = {s: [] for s in self.samples}
        self.base: dict[str, list[tuple]] = {s: [] for s in self.samples}
        for r in truth:
            if r["species"] == species and r["sample"] in self.sites and r["in_scope"]:
                self.sites[r["sample"]].append((r["chrom"], r["start"], r["end"]))
        for r in layer:
            if r["species"] == species and r["sample"] in self.base and r["status"] in O.CALL_STATUSES and r["in_scope"]:
                self.base[r["sample"]].append((r["chrom"], r["bL"]))
        self.n_sites = sum(len(v) for v in self.sites.values())

    def count(self, extra_rows: list[dict]) -> dict:
        """Match the current calls plus the calls at the bL of ``extra_rows`` (already filtered by the later steps)."""
        add: dict[str, list[tuple]] = defaultdict(list)
        for r in extra_rows:
            add[r["sample"]].append((r["chrom"], r["bL"]))
        tp_pts, un_pts, n_calls = [], [], 0
        for s in self.samples:
            calls = self.base[s] + add.get(s, [])
            sites = self.sites[s]
            pairs, _ = O.match_one_to_one(calls, sites)
            matched_c = {i for i, _ in pairs}
            tp_pts.extend((s, sites[j][0], sites[j][1]) for _, j in pairs)
            un_pts.extend((s, c[0], c[1]) for i, c in enumerate(calls) if i not in matched_c)
            n_calls += len(calls)
        stray = set(add) - set(self.samples)
        if stray:
            raise KeyError(f"{self.name}: admitted rows of samples {sorted(stray)} that are not in the unit")
        return dict(tp=len(tp_pts), calls=n_calls, sites=self.n_sites, tp_pts=tp_pts, un_pts=un_pts)

    def site_pts(self) -> list[tuple]:
        return [(s, c, a) for s in self.samples for c, a, _ in self.sites[s]]


def prf(tp: int, calls: int, sites: int) -> tuple[float, float, float]:
    p = tp / calls if calls else float("nan")
    r = tp / sites if sites else float("nan")
    f = 2 * tp / (calls + sites) if (calls + sites) else float("nan")
    return p, r, f


# ------------------------------------------------------------------------------------------------ blocks and draws
class Blocks:
    """The block universe of one unit under one preset, and the multinomial draws (same for every arm)."""

    def __init__(self, unit: Unit, preset: dict, sizes: list[dict] | None, warnings: list[str]):
        self.preset = preset
        keys: set = set()
        if sizes:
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
        self.ix = {k: i for i, k in enumerate(self.keys)}
        self.n = len(self.keys)
        if not self.n:
            raise ValueError(f"{unit.name}: empty block universe")
        self.sites_vec = self.vec(unit.site_pts())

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
        rng = np.random.default_rng(seed)
        return rng.multinomial(self.n, np.full(self.n, 1.0 / self.n), size=n_draws).astype(float)

    def vectors(self, cnt: dict) -> tuple[np.ndarray, np.ndarray]:
        tp = self.vec(cnt["tp_pts"])
        return tp, tp + self.vec(cnt["un_pts"])


def f1_draws(W: np.ndarray, tp: np.ndarray, calls: np.ndarray, sites: np.ndarray) -> np.ndarray:
    num, den = 2 * (W @ tp), W @ calls + W @ sites
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, num / den, np.nan)


def ci(x: np.ndarray) -> tuple[float, float]:
    x = x[~np.isnan(x)]
    if not len(x):
        return float("nan"), float("nan")
    lo, hi = np.percentile(x, [2.5, 97.5])
    return float(lo), float(hi)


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
        blocks = Blocks(unit, preset, sizes, warnings)
        n_draws = draws_override or preset["draws"]
        W = blocks.draws(n_draws, preset["seed"])
        vecs = {a: blocks.vectors(c) for a, c in counts.items()}
        f1d = {a: f1_draws(W, tp, cl, blocks.sites_vec) for a, (tp, cl) in vecs.items()}
        if unit_info is not None:
            unit_info.setdefault("presets", {})[pn] = dict(blocks=blocks.n, draws=n_draws, seed=preset["seed"], block=preset["block"],
                                                           keyed=preset["keyed"])
        for a, (adm, sv) in arms.items():
            c = counts[a]
            p, r, f = prf(c["tp"], c["calls"], c["sites"])
            lo, hi = ci(f1d[a])
            score_rows.append(dict(unit=unit.name, species=unit.species, preset=pn, arm=a, test_rows=len(unit.test_rows), admitted=len(adm),
                                   survived=len(sv), **level_counts(sv), calls=c["calls"], sites=c["sites"], tp=c["tp"], precision=p,
                                   recall=r, f1=f, f1_lo=lo, f1_hi=hi, blocks=blocks.n, draws=n_draws, seed=preset["seed"]))
        pairs = [(a, "current") for a in arms if a != "current"] + [(a, "junction") for a in arms if a not in ("current", "junction")]
        pairs += [(a, "hand") for a in ("lgbm", "cnn") if a in arms and "hand" in arms] + ([("cnn", "lgbm")] if "cnn" in arms and "lgbm" in arms else [])
        for a, b in dict.fromkeys(pairs):
            ca, cb = counts[a], counts[b]
            pa, ra, fa = prf(ca["tp"], ca["calls"], ca["sites"])
            pb, rb, fb = prf(cb["tp"], cb["calls"], cb["sites"])
            lo, hi = ci(f1d[a] - f1d[b])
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


def build_units(all_rows, layer, truth, roles, outers, pool_outers, full=True) -> list[tuple]:
    """(Unit, outer, fold) for every unit to score. ``fold`` is None for pooled units."""
    by_id = {r["row_id"]: r for r in all_rows}
    units = []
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
        units.append((Unit(name, species, layer, truth, samples_of[species], rows), outer, fold))
        folds_seen.discard((outer, fold))
    for outer, fold in sorted(folds_seen):           # a left-out species without gate rows: "no candidates"
        sp = fold
        if sp in samples_of:
            u = Unit(f"{outer}:{fold}", sp, layer, truth, samples_of[sp], [])
            u.no_candidates = True
            units.append((u, outer, fold))
    if full:
        for sp in sorted(samples_of):
            rows = [dict(r, fold_name="") for r in all_rows if r["species"] == sp and r["gate"] == 1]
            units.append((Unit(f"full:{sp}", sp, layer, truth, samples_of[sp], rows, kind="full"), None, None))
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
    over = dict(kv.split("=", 1) for kv in a.preset)
    warnings: list[str] = []
    info: dict = {}
    all_scores, all_pairs = [], []
    for unit, outer, fold in build_units(rows, layer, truth, roles, set(a.outer), set(a.pool), full=not a.no_full):
        main_p = over.get(unit.species) or preset_for(unit.species)
        presets = [main_p] + EXTRA_PRESETS.get(main_p, [])
        arms = arm_rows(unit, ctx, rows, decisions if unit.kind != "full" else None, outer, fold)
        ui = dict(kind=unit.kind, species=unit.species, samples=unit.samples, test_rows=len(unit.test_rows), sites=unit.n_sites,
                  no_candidates=getattr(unit, "no_candidates", False))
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
