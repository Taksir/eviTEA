#!/usr/bin/env python3
"""Shortcut check (analysis freeze v4, section 13.4, table T10).

Correlations
    Spearman (``scipy.stats.spearmanr``) of each learned gate score with e, fracL, fracR, D, n_low, geno and scan, per unit: split A pooled,
    split B pooled and each leave-one-species-out fold with gate rows. All levels count. Scan first = 0, second = 1. geno hom = 0, het = 1,
    low = 2 (the ``geno`` column of the places table; when it is missing, from the reference-path fraction with the cut points .15 and .85 of
    ``_p4_lib.py``). fracL, fracR, D, n_low and geno are joined from the places TSV of the row's scan by (sample, scan, chromosome, bL, cluster);
    e comes from the row table. A variable (or a score) with one value in a unit is "constant". |rho| >= .3 is flagged.
Gain importance
    LightGBM is refitted in each outer fold of split A, split B and leave one species out with ``objective.run_outer``. The decisions must equal
    ``decisions_lgbm.tsv``, or the script stops. T10 gives the mean gain per feature over the folds of each split and, when LightGBM is the chosen
    arm, the gain of the final model.
Label shuffle
    One ``numpy.random.default_rng(20261215)`` stream. The folds Chr1 to Chr5 of split A run in order. In each fold the y1 and y0 outer-training
    rows are sorted by row_id inside each species (species in sorted order) and their labels are permuted once per species (freeze section 13.4:
    "shuffled within species"; with one species this is the brief's single permutation). All learners of the fold use the same shuffled labels.
    Then the full inner procedure runs (``objective.run_outer`` on that fold). AUC (Mann-Whitney, ties count one half) of the test-fold scores of
    the y1 and y0 rows, per fold and pooled over the five folds. A pooled AUC outside .40 to .60 is flagged. The CNN needs ``--cnn-manifest``;
    without it only LightGBM is shuffled and T10.md says so.

Output: ``T10.tsv`` and ``T10.md``.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import objective as O  # noqa: E402
import train_lgbm as G  # noqa: E402

RHO_FLAG = 0.3
AUC_LO, AUC_HI = 0.40, 0.60
SEED_SHUFFLE = 20261215
HOM_MAX, HET_MAX = 0.15, 0.85                       # _p4_lib.py: genotype from the reference-path fraction
GENO_CODE = {"hom": 0, "het": 1, "low": 2}
VARIABLES = ["e", "fracL", "fracR", "D", "n_low", "geno", "scan"]
COLS = ["section", "unit", "arm", "name", "value", "n", "flag", "note"]
ARMS = ("lgbm", "cnn")


# ------------------------------------------------------------------------------------------------ places join
def geno_code(place: dict) -> float:
    g = (place.get("geno") or "").strip()
    if g in GENO_CODE:
        return float(GENO_CODE[g])
    fl, fr = L.fnum(place.get("fracL")), L.fnum(place.get("fracR"))
    frac = min(fl, fr) if (place.get("rstat") == "break" and fr == fr) else fl
    if frac != frac:
        return float("nan")
    return 0.0 if frac <= HOM_MAX else (1.0 if frac <= HET_MAX else 2.0)


def places_index(manifest_path: str) -> dict[tuple, dict]:
    """(sample, scan, chrom, bL, cluster) -> the places row of the member (stage S4_pass, dup != 1, cluster set)."""
    idx: dict[tuple, dict] = {}
    for species, cfg in BF.read_manifest(manifest_path).items():
        for run in cfg["runs"]:
            for scan, path in (("first", run["places"]), ("second", run.get("second_places", ""))):
                if not path:
                    continue
                for r in L.read_places(path):
                    if not (r.get("stage") == "S4_pass" and r.get("dup") != "1" and r.get("cluster", "") != ""):
                        continue
                    k = (run["sample"], scan, r["chrom"], int(r["bL"]), r["cluster"])
                    if k in idx:
                        raise ValueError(f"places key {k} twice")
                    idx[k] = r
    return idx


def row_variables(r: dict, idx: dict) -> dict[str, float]:
    p = idx.get((r["sample"], r["scan"], r["chrom"], int(r["bL"]), r["cluster"]))
    if p is None:
        raise SystemExit(f"no places row for {r['row_id']}")
    return dict(e=float(r["e_f"]) if r.get("e_f") is not None else L.fnum(r.get("e")), fracL=L.fnum(p.get("fracL")), fracR=L.fnum(p.get("fracR")),
                D=L.fnum(p.get("D")), n_low=L.fnum(p.get("n_low")), geno=geno_code(p), scan=0.0 if r["scan"] == "first" else 1.0)


# ------------------------------------------------------------------------------------------------ correlations
def spearman(x, y) -> tuple[float | str, int]:
    """(rho, n) or ("constant", n) when one of the two has a single value among the finite pairs (or fewer than 3 pairs remain)."""
    from scipy.stats import spearmanr

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3 or len(set(x.tolist())) < 2 or len(set(y.tolist())) < 2:
        return "constant", int(len(x))
    return float(spearmanr(x, y).statistic), int(len(x))


def correlations(units: dict[str, list[dict]], scores: dict[str, dict], vars_of: dict[str, dict]) -> list[dict]:
    """Rows of T10 (section correlation). ``scores`` = arm -> {(unit-independent) key (outer, fold, row_id) -> score} is looked up through the
    ``skey`` field of the unit rows."""
    out = []
    for unit, rows in units.items():
        for arm, sc in scores.items():
            s = np.array([sc.get(r["skey"], np.nan) for r in rows])
            for v in VARIABLES:
                x = np.array([vars_of[r["row_id"]][v] for r in rows])
                rho, n = spearman(s, x)
                flag = int(isinstance(rho, float) and abs(rho) >= RHO_FLAG)
                out.append(dict(section="correlation", unit=unit, arm=arm, name=v, value=rho, n=n, flag=flag,
                                note="constant" if rho == "constant" else ""))
    return out


def units_from_roles(rows_by_id: dict, roles: list[dict]) -> dict[str, list[dict]]:
    """splitA and splitB pooled, each leave-one-species-out fold. The unit rows carry ``skey`` = (outer, fold, row_id)."""
    units: dict[str, list[dict]] = defaultdict(list)
    for ro in roles:
        if ro["role"] != "test" or ro["row_id"] not in rows_by_id:
            continue
        name = ro["outer"] if ro["outer"] in ("splitA", "splitB") else (f"loso:{ro['fold']}" if ro["outer"] == "loso" else None)
        if name:
            units[name].append(dict(rows_by_id[ro["row_id"]], skey=(ro["outer"], ro["fold"], ro["row_id"])))
    return dict(units)


# ------------------------------------------------------------------------------------------------ AUC and shuffle
def auc(pos, neg) -> float:
    """Mann-Whitney AUC, ties count one half. NaN when a class is empty."""
    pos, neg = np.asarray(pos, dtype=float), np.asarray(neg, dtype=float)
    if not len(pos) or not len(neg):
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return float((gt + 0.5 * eq) / (len(pos) * len(neg)))


LABEL_KEYS = ("level", "sites", "truth_ids", "truth_called", "truth_classes")


def shuffled_sources(train_rows: list[dict], rng: np.random.Generator) -> dict[str, str]:
    """row_id -> row_id of the row whose label bundle (``LABEL_KEYS``) it takes. Only the y1 and y0 rows of ``train_rows`` move: species in sorted
    order, rows sorted by row_id, one permutation per species from the shared stream. The y1 sites move with the y1 level, so the objective
    still counts the sites of the rows that carry the label."""
    by_sp: dict[str, list[dict]] = defaultdict(list)
    for r in train_rows:
        if r["level"] in ("y1", "y0"):
            by_sp[r["species"]].append(r)
    out = {}
    for sp in sorted(by_sp):
        rs = sorted(by_sp[sp], key=lambda r: r["row_id"])
        perm = rng.permutation(len(rs))
        for r, k in zip(rs, perm):
            out[r["row_id"]] = rs[k]["row_id"]
    return out


def shuffle_rows(rows_by_id: dict, src: dict[str, str]) -> dict:
    out = dict(rows_by_id)
    for rid, sid in src.items():
        out[rid] = dict(rows_by_id[rid], **{k: rows_by_id[sid][k] for k in LABEL_KEYS if k in rows_by_id[sid]})
    return out


def shuffle_control(rows_by_id: dict, roles: list[dict], ctx, learners: dict, seed: int = SEED_SHUFFLE, outer: str = "splitA",
                    log=lambda *a: None) -> list[dict]:
    """T10 rows (section shuffle): AUC per fold and pooled, per learner."""
    rng = np.random.default_rng(seed)
    folds = sorted({ro["fold"] for ro in roles if ro["outer"] == outer})
    pooled: dict[str, tuple[list, list]] = {a: ([], []) for a in learners}
    out = []
    for fold in folds:
        rl = [ro for ro in roles if ro["outer"] == outer and ro["fold"] == fold]
        train = [rows_by_id[r["row_id"]] for r in rl if r["role"] == "train"]
        shuf = shuffle_rows(rows_by_id, shuffled_sources(train, rng))
        for arm, learner in learners.items():
            res = O.run_outer(shuf, roles, ctx, learner, [outer], [fold], log=log)
            pos, neg = [], []
            for d in res["decisions"]:
                lv = rows_by_id[d["row_id"]]["level"]
                if lv == "y1":
                    pos.append(d["score"])
                elif lv == "y0":
                    neg.append(d["score"])
            pooled[arm][0].extend(pos)
            pooled[arm][1].extend(neg)
            out.append(dict(section="shuffle", unit=f"{outer}:{fold}", arm=arm, name="AUC", value=auc(pos, neg), n=len(pos) + len(neg), flag="",
                            note=""))
    for arm, (pos, neg) in pooled.items():
        a = auc(pos, neg)
        out.append(dict(section="shuffle", unit=f"{outer} pooled", arm=arm, name="AUC", value=a, n=len(pos) + len(neg),
                        flag=int(not (AUC_LO <= a <= AUC_HI)) if a == a else 1, note=""))
    return out


# ------------------------------------------------------------------------------------------------ gain
def gain_of(model) -> np.ndarray:
    return np.asarray(model.feature_importance(importance_type="gain"), dtype=float)


def refit_gains(rows_by_id: dict, roles: list[dict], ctx, decisions_lgbm: dict, outers=("splitA", "splitB", "loso"), learner=None,
                log=lambda *a: None) -> list[dict]:
    """Refit LightGBM per outer fold, check the decisions against ``decisions_lgbm`` ((outer, fold, row_id) -> admit), and give the mean gain."""
    learner = learner or G.LGBMLearner()
    out = []
    for outer in outers:
        if not any(ro["outer"] == outer for ro in roles):
            continue
        res = O.run_outer(rows_by_id, roles, ctx, learner, [outer], None, log=log)
        bad = [(d["outer"], d["fold"], d["row_id"]) for d in res["decisions"] if decisions_lgbm.get((d["outer"], d["fold"], d["row_id"])) != d["admit"]]
        if bad:
            raise SystemExit(f"{outer}: the refit gives {len(bad)} decisions that differ from decisions_lgbm.tsv (first: {bad[0]}). Stop.")
        gains = [gain_of(m) for m in res["models"].values() if m is not None]
        if not gains:
            continue
        mean = np.mean(gains, axis=0)
        for name, g in zip(L.FEATURE_COLUMNS, mean):
            out.append(dict(section="gain", unit=outer, arm="lgbm", name=name, value=float(g), n=len(gains), flag="", note="mean gain over the folds"))
    return out


def final_gain(model_path: str) -> list[dict]:
    import lightgbm as lgb

    g = gain_of(lgb.Booster(model_file=str(model_path)))
    return [dict(section="gain", unit="final", arm="lgbm", name=n, value=float(v), n=1, flag="", note="final model") for n, v in zip(L.FEATURE_COLUMNS, g)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--features", nargs="+", required=True)
    ap.add_argument("--folds", required=True)
    ap.add_argument("--layer", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--constants", default=None)
    ap.add_argument("--lgbm", required=True, help="decisions_lgbm.tsv")
    ap.add_argument("--cnn", required=True, help="decisions_cnn.tsv")
    ap.add_argument("--manifest", required=True, help="feature manifest (the places TSV of each run)")
    ap.add_argument("--choice", required=True)
    ap.add_argument("--final-model", default=None, help="model_lgbm_final.bin (used when LightGBM is the chosen arm)")
    ap.add_argument("--cnn-manifest", default=None, help="feature manifest for the CNN windows (the CNN shuffle runs only with it)")
    ap.add_argument("--skip-env-check", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    if not a.skip_env_check:
        O.check_environment(("lightgbm",))
    ctx, _ = O.build_context(inp.paths(a.rows), inp.path(a.layer), inp.path(a.truth), a.constants)
    rows = O.load_rows(a.rows, inp.paths(a.features))
    by_id = {r["row_id"]: r for r in rows}
    roles = O.read_roles(inp.path(a.folds))
    idx = places_index(inp.path(a.manifest))
    vars_of = {r["row_id"]: row_variables(r, idx) for r in rows}
    dec = {k: O._read_tsv_rows(inp.path(p)) for k, p in (("lgbm", a.lgbm), ("cnn", a.cnn))}
    scores = {k: {(d["outer"], d["fold"], d["row_id"]): float(d["score"]) for d in v} for k, v in dec.items()}
    admit_lgbm = {(d["outer"], d["fold"], d["row_id"]): int(d["admit"]) for d in dec["lgbm"]}
    table = correlations(units_from_roles(by_id, roles), scores, vars_of)
    table += refit_gains(by_id, roles, ctx, admit_lgbm)
    chosen = json.loads(Path(inp.path(a.choice)).read_text())["chosen"]
    if chosen == "lgbm" and a.final_model:
        table += final_gain(inp.path(a.final_model))
    learners = {"lgbm": G.LGBMLearner()}
    notes = []
    if a.cnn_manifest:
        import train_cnn as TC

        learners["cnn"] = TC.CNNLearner(TC.build_store(inp.path(a.cnn_manifest)))
    else:
        notes.append("The CNN label shuffle did not run (no --cnn-manifest).")
    table += shuffle_control(by_id, roles, ctx, learners)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "T10.tsv", COLS, table)
    flagged = [t for t in table if t["flag"] == 1]
    lines = [f"Flags: {len(flagged)} of {sum(1 for t in table if t['flag'] != '')} flag-able values.", ""] + notes
    lines += [f"- FLAG {t['section']} {t['unit']} {t['arm']} {t['name']}: {R.fmt(t['value'])}" for t in flagged]
    R.write_md(out / "T10.md", "Shortcut check (T10)", lines, inp)
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
