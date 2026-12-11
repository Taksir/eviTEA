#!/usr/bin/env python3
"""Leave-one-species-out gate files for the Phase 6 runs of the training species. Fits only what Phase 5 fitted, with its seeds.

Phase 5 kept the final gate files but not the models of the leave-one-species-out (loso) folds. A training species runs with the gate
trained without it, so this script

* refits the LightGBM gate of every loso fold with ``objective.run_outer`` and ``train_lgbm.LGBMLearner`` (seed 20261211, the same
  rows, roles and context as Phase 5), saves ``model_lgbm_loso_<tag>.bin`` and ``threshold_lgbm_loso_<tag>.json`` (the format of the
  final threshold file), and checks that the thresholds equal ``folds_lgbm.json`` and that the test decisions (row, score, admit) of
  the saved model file equal ``decisions_lgbm.tsv``, value for value;
* writes the hand thresholds of every loso fold from ``folds_hand.json`` as ``thresholds_hand_loso_<tag>.json`` (the bytes of
  ``hand_rule.thresholds_json``) and, with ``--decisions-hand``, checks the admit flags of ``decisions_hand.tsv``;
* writes ``loso_hashes.json`` ({"files": {name: sha256}}, the form ``--gate-hashes`` reads) and ``loso_check.json``.

``<tag>`` is the species name with spaces as ``_`` and no dots (``A. thaliana`` -> ``A_thaliana``). The run stops with exit code 1 when
any check fails; the files stay for inspection.

    python3 save_fold_models.py --rows feat/*.rows.tsv.gz --features feat/*.features.parquet --folds folds/fold_roles.tsv \\
        --layer layer/layer.tsv.gz --truth layer/truth_scoped.tsv.gz --constants layer/constants.json \\
        --decisions-lgbm P5_s3_lgbm/out/decisions_lgbm.tsv --folds-lgbm P5_s3_lgbm/out/folds_lgbm.json \\
        --folds-hand P5_s3_hand/out/folds_hand.json --decisions-hand P5_s3_hand/out/decisions_hand.tsv --out loso_gates/
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hand_rule as HR  # noqa: E402
import lf_common as L  # noqa: E402
import objective as O  # noqa: E402

OUTER = "loso"


def tag(species: str) -> str:
    return species.replace(" ", "_").replace(".", "")


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def same(a, b) -> bool:
    """Equal numbers (NaN equals NaN; a number written as text by ``default=str`` is read back)."""
    try:
        x, y = float(a), float(b)
    except (TypeError, ValueError):
        return a == b
    return (x != x and y != y) or x == y


def read_decisions(path) -> dict[tuple, dict]:
    out = {}
    for r in O._read_tsv_rows(path):
        k = (r["outer"], r["fold"], r["row_id"])
        if k in out:
            raise SystemExit(f"{path}: {k} twice")
        out[k] = r
    return out


def hand_text(th: dict) -> str:
    res = {k: (None if th[k] == "off" else th[k]) for k in ("theta1", "theta2", "theta3")}
    res["o0"] = th["o0"]
    return HR.thresholds_json(res)


def lgbm_part(a, out: Path, check: dict, log) -> dict:
    import train_lgbm as TL

    env = O.environment_report() if a.skip_env_check else O.check_environment(("lightgbm",))
    ctx, _ = O.build_context(a.rows, a.layer, a.truth, a.constants)
    gate = O.load_rows(a.rows, a.features)
    by_id = {r["row_id"]: r for r in gate}
    learner = TL.LGBMLearner()
    res = O.run_outer(by_id, O.read_roles(a.folds), ctx, learner, [OUTER], a.fold, log=log)
    old_folds = {(f["outer"], f["fold"]): f for f in json.loads(Path(a.folds_lgbm).read_text()) if f["outer"] == OUTER}
    old_dec = {k: v for k, v in read_decisions(a.decisions_lgbm).items() if k[0] == OUTER}
    new_dec = {(d["outer"], d["fold"], d["row_id"]): d for d in res["decisions"]}
    files = {}
    for f in res["folds"]:
        key = (f["outer"], f["fold"])
        model = res["models"].get(key)
        entry = dict(fold=f["fold"], train=f["train"], test=f["test"], threshold=f.get("threshold"))
        old = old_folds.get(key)
        entry["threshold_equal"] = old is not None and same(old.get("threshold"), f.get("threshold")) and same(old.get("J_train"), f.get("J_train"))
        if model is None:
            entry["model"] = None
            check["lgbm"].append(entry)
            continue
        mp = out / f"model_lgbm_loso_{tag(f['fold'])}.bin"
        tp = out / f"threshold_lgbm_loso_{tag(f['fold'])}.json"
        learner.save(model, mp)
        tp.write_text(json.dumps(dict(threshold=f["threshold"], J_train=f["J_train"], epochs=f.get("epochs")), indent=1))
        files[mp.name], files[tp.name] = sha(mp), sha(tp)
        # the saved file gives the decisions of Phase 5
        import lightgbm as lgb

        test_ids = [k[2] for k in new_dec if k[:2] == key]
        rows = [by_id[r] for r in test_ids]
        sc = np.asarray(lgb.Booster(model_file=str(mp)).predict(learner.matrix(rows)), dtype=float) if rows else np.zeros(0)
        t = float(json.loads(tp.read_text())["threshold"])
        bad = []
        for rid, s in zip(test_ids, sc):
            o = old_dec.get((OUTER, f["fold"], rid))
            n = new_dec[(OUTER, f["fold"], rid)]
            if o is None or o["score"] != str(float(s)) or o["score"] != str(n["score"]) or int(o["admit"]) != int(s >= t):
                bad.append(rid)
        missing = [k[2] for k in old_dec if k[:2] == key and k not in new_dec]
        entry.update(model=mp.name, model_sha256=files[mp.name], threshold_file=tp.name, threshold_sha256=files[tp.name],
                     test_rows=len(test_ids), admitted=int(sum(s >= t for s in sc)), decisions_differ=len(bad), differ_examples=bad[:5],
                     phase5_rows_missing=len(missing))
        check["lgbm"].append(entry)
        log(f"lgbm loso/{f['fold']}: t={t} test {len(test_ids)} differ {len(bad)} missing {len(missing)} thresholds equal {entry['threshold_equal']}")
    extra = [k for k in old_folds if k not in {(f["outer"], f["fold"]) for f in res["folds"]}]
    check["lgbm_phase5_folds_not_rerun"] = [k[1] for k in extra]
    check["environment"] = env
    return files


def hand_part(a, out: Path, check: dict, log) -> dict:
    folds = [f for f in json.loads(Path(a.folds_hand).read_text()) if f["outer"] == OUTER and (not a.fold or f["fold"] in a.fold)]
    files = {}
    rows_by_id = {}
    old = {}
    if a.decisions_hand:
        old = {k: v for k, v in read_decisions(a.decisions_hand).items() if k[0] == OUTER}
        gate = O.load_rows(a.rows, a.features)
        rows_by_id = {r["row_id"]: r for r in gate}
    ix = {k: L.FEATURE_COLUMNS.index(v) for k, v in HR.FEATURES.items()}
    for f in folds:
        p = out / f"thresholds_hand_loso_{tag(f['fold'])}.json"
        p.write_text(hand_text(f["thresholds"]))
        files[p.name] = sha(p)
        entry = dict(fold=f["fold"], file=p.name, sha256=files[p.name], thresholds=f["thresholds"])
        if old:
            ids = [k[2] for k in old if k[1] == f["fold"]]
            rows = [rows_by_id[r] for r in ids]
            col = lambda k: np.array([r["feat"][ix[k]] for r in rows], dtype=float)  # noqa: E731
            m = HR.admit(col("end_low"), col("end_match"), col("o"), col("two_sided"), *HR.load_thresholds(p.read_text())) if rows else []
            bad = [rid for rid, x in zip(ids, m) if int(old[(OUTER, f["fold"], rid)]["admit"]) != int(x)]
            entry.update(test_rows=len(ids), admitted=int(sum(m)), decisions_differ=len(bad), differ_examples=bad[:5])
        check["hand"].append(entry)
        log(f"hand loso/{f['fold']}: {f['thresholds']}" + (f" differ {entry['decisions_differ']}" if old else ""))
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    O.add_common_args(ap)
    ap.add_argument("--decisions-lgbm", help="decisions_lgbm.tsv of the Phase 5 LightGBM run")
    ap.add_argument("--folds-lgbm", help="folds_lgbm.json of the Phase 5 LightGBM run")
    ap.add_argument("--folds-hand", help="folds_hand.json of the Phase 5 hand-rule run")
    ap.add_argument("--decisions-hand", help="decisions_hand.tsv of the Phase 5 hand-rule run (checks the admit flags)")
    ap.add_argument("--no-lgbm", action="store_true", help="only the hand thresholds")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    log = lambda s: print(s, flush=True)       # noqa: E731
    check: dict = dict(lgbm=[], hand=[], script_sha256=sha(__file__), objective_sha256=sha(O.__file__))
    files: dict = {}
    if not a.no_lgbm:
        if not (a.decisions_lgbm and a.folds_lgbm):
            ap.error("the LightGBM part needs --decisions-lgbm and --folds-lgbm (or --no-lgbm)")
        files.update(lgbm_part(a, out, check, log))
    if a.folds_hand:
        files.update(hand_part(a, out, check, log))
    (out / "loso_hashes.json").write_text(json.dumps({"files": dict(sorted(files.items()))}, indent=1))
    fail = [e["fold"] for e in check["lgbm"] if not e["threshold_equal"] or e.get("decisions_differ") or e.get("phase5_rows_missing")]
    fail += [e["fold"] for e in check["hand"] if e.get("decisions_differ")]
    fail += check.get("lgbm_phase5_folds_not_rerun", []) if not a.fold else []
    check["pass"] = not fail
    check["failed_folds"] = fail
    (out / "loso_check.json").write_text(json.dumps(check, indent=1, default=str))
    log("PASS: the loso gate files reproduce the Phase 5 decisions" if not fail else f"FAIL: {fail}")
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
