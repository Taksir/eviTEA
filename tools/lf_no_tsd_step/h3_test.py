#!/usr/bin/env python3
"""H3 test (analysis freeze v4, section 13.3, table T9).

H3: the features of the cluster separate removed clusters at ground-truth sites better than the code's TSD share does, and better than the
junction check alone.

* Diagnostic score: in each outer fold of split A and split B, ``train_lgbm.LGBMLearner`` is fitted on the y1 and y0 outer-training rows with only
  C1 to C36 (the first 36 columns of ``lf_common.FEATURE_COLUMNS``) and the weights of section 8.3. The test rows get the prediction. A training set
  with one class gives every test row the share of y1 in the training rows (the rule of ``objective.run_outer``).
* TSD share: ``tsd_share`` of the R10 table, joined by (species, sample, contig_run, scan, cluster). The row's ``run`` is tried as contig_run
  first, then an empty contig_run. Every gate row must join. If a row does not, the script stops and lists the rows.
* AP: only y1 and y0 rows, sorted by score, highest first. Rows with equal scores are one step. AP = sum over the steps of (recall gain x precision
  at the step). It is computed for the diagnostic score, the TSD share and both learned gates (the ``score`` column of the decisions files), for
  split A pooled and split B pooled.
* Bootstrap of AP(diagnostic) - AP(TSD share): ``score_arms.Blocks`` of a Cvi-0 unit with ``PRESETS["ath"]`` and ``chrom_sizes.tsv``, draws with
  seed 20261210 (5,000 draws). In draw d a row has the weight W[d, block of its bL]. The CI is the 2.5% and 97.5% points. The tier comes from
  ``score_arms.tier``.
* H3 holds when the AP difference is in tier Higher in both splits and the chosen gate minus junction check only is in tier Higher on split A
  (``pair_diffs.tsv``, unit ``splitA:<species>``, preset ``ath``).

H3 is a statement about Cvi-0, so only the rows of ``--species`` (default A. thaliana) enter. Output: ``T9.tsv`` and ``T9.md``.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import objective as O  # noqa: E402
import score_arms as S  # noqa: E402
import train_lgbm as G  # noqa: E402

N_CLUSTER_FEATURES = 36
SEED_BOOT = 20261210
N_DRAWS = 5000
SPLITS = ("splitA", "splitB")
COLS = ["split", "quantity", "value", "lo", "hi", "tier", "rows", "y1"]


# ------------------------------------------------------------------------------------------------ AP
def ap_stepwise(scores: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Step-wise average precision. ``weights`` is (n,) or (draws, n) (a row of weight 0 is removed). Returns an array with one AP per weight
    vector (a single value for one vector). Rows with equal scores are one step: AP = sum over steps of (positives in the step / all positives) x
    (positives so far / rows so far)."""
    scores = np.asarray(scores, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(scores)
    w = np.ones((1, n)) if weights is None else np.atleast_2d(np.asarray(weights, dtype=float))
    order = np.argsort(-scores, kind="stable")
    s, yy, ww = scores[order], y[order], w[:, order]
    ends = np.flatnonzero(np.append(s[1:] != s[:-1], True))
    cum_all = np.cumsum(ww, axis=1)[:, ends]
    cum_pos_all = np.cumsum(ww * yy, axis=1)
    cum_pos = cum_pos_all[:, ends]
    prev = np.concatenate([np.zeros((w.shape[0], 1)), cum_pos[:, :-1]], axis=1)
    total = cum_pos_all[:, -1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        prec = np.where(cum_all > 0, cum_pos / cum_all, 0.0)
        ap = np.where(total[:, 0] > 0, ((cum_pos - prev) / total * prec).sum(axis=1), np.nan)
    return ap


# ------------------------------------------------------------------------------------------------ the diagnostic model
def fit_diagnostic(rows_by_id: dict, roles: list[dict], split: str, learner=None) -> dict[str, float]:
    """row_id -> diagnostic score for the test rows of every outer fold of ``split``."""
    learner = learner or G.LGBMLearner()
    out: dict[str, float] = {}
    groups: dict[str, list[dict]] = defaultdict(list)
    for ro in roles:
        if ro["outer"] == split:
            groups[ro["fold"]].append(ro)
    for fold, rl in sorted(groups.items()):
        train = O.labelled([_c36(rows_by_id[r["row_id"]]) for r in rl if r["role"] == "train"])
        test = [_c36(rows_by_id[r["row_id"]]) for r in rl if r["role"] == "test"]
        if not test:
            continue
        y = O.labels(train) if train else np.array([])
        if len(train) == 0 or y.min() == y.max():
            sc = np.full(len(test), float(y.mean()) if len(train) else 0.0)
        else:
            model, _ = learner.fit(train)
            sc = learner.predict(model, test)
        out.update({r["row_id"]: float(s) for r, s in zip(test, sc)})
    return out


def _c36(r: dict) -> dict:
    return dict(r, feat=np.asarray(r["feat"][:N_CLUSTER_FEATURES], dtype=float))


# ------------------------------------------------------------------------------------------------ TSD share
def read_r10(path) -> dict[tuple, float]:
    out = {}
    for r in R.read_tsv(path):
        out[(r["species"], r["sample"], r.get("contig_run", ""), r["scan"], r["cluster"])] = float(r["tsd_share"])
    return out


def join_tsd(rows: list[dict], r10: dict) -> dict[str, float]:
    got, missing = {}, []
    for r in rows:
        for run in (r.get("run", ""), ""):
            k = (r["species"], r["sample"], run, r["scan"], r["cluster"])
            if k in r10:
                got[r["row_id"]] = r10[k]
                break
        else:
            missing.append(r["row_id"])
    if missing:
        raise SystemExit(f"{len(missing)} gate rows have no R10 tsd_share:\n" + "\n".join(missing))
    return got


# ------------------------------------------------------------------------------------------------ bootstrap
def block_matrix(rows: list[dict], sizes: list[dict], species: str, samples: set[str], n_draws: int, seed: int) -> np.ndarray:
    """Weights (draws x rows): W[d, block of the row's bL] with the ``ath`` preset (``score_arms.Blocks.draws``)."""
    unit = S.Unit("H3", species, [], [], samples, [])
    blocks = S.Blocks(unit, S.PRESETS["ath"], sizes, [])
    W = blocks.draws(n_draws, seed)
    idx = np.array([blocks.ix[blocks.key(r["sample"], r["chrom"], r["bL"])] for r in rows])
    return W[:, idx]


def run(rows: list[dict], roles: list[dict], scores: dict[str, dict[str, float]], sizes: list[dict], species: str, n_draws=N_DRAWS,
        seed=SEED_BOOT) -> list[dict]:
    """T9 rows. ``scores`` = {'diagnostic': {...}, 'tsd_share': {...}, 'lgbm': {...}, 'cnn': {...}} (row_id -> score)."""
    out = []
    for split in SPLITS:
        ids = [ro["row_id"] for ro in roles if ro["outer"] == split and ro["role"] == "test"]
        by = {r["row_id"]: r for r in rows}
        sel = [by[i] for i in ids if i in by and by[i]["species"] == species and by[i]["level"] in ("y1", "y0")]
        if not sel:
            continue
        y = np.array([1.0 if r["level"] == "y1" else 0.0 for r in sel])
        sc = {k: np.array([scores[k][r["row_id"]] for r in sel]) for k in scores}
        ap = {k: float(ap_stepwise(v, y)[0]) for k, v in sc.items()}
        for k, v in ap.items():
            out.append(dict(split=split, quantity=f"AP {k}", value=v, lo="", hi="", tier="", rows=len(sel), y1=int(y.sum())))
        Wr = block_matrix(sel, sizes, species, {r["sample"] for r in sel}, n_draws, seed)
        diff = ap_stepwise(sc["diagnostic"], y, Wr) - ap_stepwise(sc["tsd_share"], y, Wr)
        lo, hi = S.ci(diff)
        out.append(dict(split=split, quantity="AP diagnostic - AP tsd_share", value=ap["diagnostic"] - ap["tsd_share"], lo=lo, hi=hi,
                        tier=S.tier(lo, hi), rows=len(sel), y1=int(y.sum())))
    return out


def verdict(table: list[dict], pair_rows: list[dict], chosen: str, species: str) -> dict:
    tiers = {t["split"]: t["tier"] for t in table if t["quantity"] == "AP diagnostic - AP tsd_share"}
    pr = [p for p in pair_rows if p["unit"] == f"splitA:{species}" and p["preset"] == "ath" and p["a"] == chosen and p["b"] == "junction"]
    if len(pr) != 1:
        raise SystemExit(f"pair_diffs.tsv: expected one row for splitA:{species}, preset ath, {chosen} minus junction (found {len(pr)})")
    arm_tier = pr[0]["tier"]
    holds = tiers.get("splitA") == "Higher" and tiers.get("splitB") == "Higher" and arm_tier == "Higher"
    return dict(ap_tiers=tiers, chosen_vs_junction_splitA=arm_tier, holds=holds)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--features", nargs="+", required=True)
    ap.add_argument("--folds", required=True)
    ap.add_argument("--lgbm", required=True, help="decisions_lgbm.tsv")
    ap.add_argument("--cnn", required=True, help="decisions_cnn.tsv")
    ap.add_argument("--pair-diffs", required=True)
    ap.add_argument("--sizes", required=True, help="chrom_sizes.tsv")
    ap.add_argument("--choice", required=True, help="choice.json")
    ap.add_argument("--r10", required=True, help="results/P4_R10_TSD_SKIP_2026-12-10_v1.tsv")
    ap.add_argument("--species", default="A. thaliana")
    ap.add_argument("--draws", type=int, default=N_DRAWS, help="tests only")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    rows = O.load_rows(inp.paths(a.rows), inp.paths(a.features))
    roles = O.read_roles(inp.path(a.folds))
    by_id = {r["row_id"]: r for r in rows}
    sp_rows = [r for r in rows if r["species"] == a.species]
    tsd = join_tsd(sp_rows, read_r10(inp.path(a.r10)))
    scores: dict[str, dict] = {"diagnostic": {}, "tsd_share": tsd, "lgbm": {}, "cnn": {}}
    for split in SPLITS:
        scores["diagnostic"].update(fit_diagnostic(by_id, roles, split))
    for arm, path in (("lgbm", a.lgbm), ("cnn", a.cnn)):
        for d in O._read_tsv_rows(inp.path(path)):
            if d["outer"] in SPLITS:
                scores[arm][d["row_id"]] = float(d["score"])
    sizes = O._read_tsv_rows(inp.path(a.sizes))
    table = run(sp_rows, roles, scores, sizes, a.species, a.draws)
    choice = json.loads(Path(inp.path(a.choice)).read_text())
    v = verdict(table, R.read_tsv(inp.path(a.pair_diffs)), choice["chosen"], a.species)
    table.append(dict(split="both", quantity="H3 holds", value=str(v["holds"]), lo="", hi="", tier="", rows="", y1=""))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "T9.tsv", COLS, table)
    lines = [f"H3 {'holds' if v['holds'] else 'does not hold'}: AP difference tiers {v['ap_tiers']}, chosen gate ({choice['chosen']}) minus junction "
             f"check only on split A: {v['chosen_vs_junction_splitA']}.", ""]
    lines += [f"- {t['split']} {t['quantity']}: {R.fmt(t['value'])}" + (f" ({R.fmt(t['lo'])} to {R.fmt(t['hi'])}, {t['tier']})" if t["tier"] else "")
              for t in table]
    R.write_md(out / "T9.md", "H3 test (T9)", lines, inp)
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
