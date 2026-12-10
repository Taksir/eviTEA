#!/usr/bin/env python3
"""Freeze the final fits and apply them to the sealed rows (analysis freeze v4, section 12.2 and section 12.3 step 4.3).

``freeze`` (Phase 5 step 6)
    Inputs: ``folds_hand.json`` of ``objective.py hand-fit --outer final``, ``model_<arm>_final.bin`` and ``threshold_<arm>_final.json`` of
    the chosen learner, and ``choice.json``. It takes the entry with outer "final" and fold "all" of ``folds_hand.json`` and writes its
    thresholds as ``thresholds_hand_final.json`` with the same bytes as ``hand_rule.thresholds_json`` (``json.dumps(..., sort_keys=True)``).
    It checks that the learner files belong to the arm of ``choice.json`` (by file name and by content: a LightGBM text model starts with
    "tree", a CNN file starts with a JSON header line). Output: ``thresholds_hand_final.json`` and ``frozen_hashes.json`` (the chosen arm and
    the sha256 of the three files). These three hashes go into freeze section 12.2.

``apply`` (the sealed look, step 4.3)
    Inputs: the sealed row and feature tables of step 4.2, ``frozen_hashes.json`` and the three frozen files (for the CNN also the sealed
    manifest, because the windows need the reference and segment files). It first checks the sha256 of the three files against
    ``frozen_hashes.json`` and stops on a difference. Then, for every gate row (``gate = 1``), it writes the hand-rule decision
    (``hand_rule.admit`` with the final thetas) and the decision of the chosen gate (score >= the final threshold). The script reads no label
    column: the label columns of the row table are dropped when the table is read, and none is written. Output: ``decisions_hand.tsv`` and
    ``decisions_<arm>.tsv`` in the format of ``objective.write_decisions`` with outer "sealed" and fold = the accession (the sample).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hand_rule as HR  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import make_folds as MF  # noqa: E402
import objective as O  # noqa: E402

LABEL_COLUMNS = ("level", "truth_ids", "truth_classes", "truth_called", "assembly_near")
KEEP_COLUMNS = ("row_id", "species", "sample", "run", "scan", "chrom", "bL", "cluster", "cluster_uid", "gate")
ARMS = ("lgbm", "cnn")
OUTER, FINAL = "sealed", ("final", "all")


# ------------------------------------------------------------------------------------------------ freeze
def check_learner_file(arm: str, model_path: Path, threshold_path: Path) -> None:
    other = [a for a in ARMS if a != arm][0]
    for p, want in ((model_path, f"model_{arm}_final.bin"), (threshold_path, f"threshold_{arm}_final.json")):
        if p.name != want:
            raise SystemExit(f"{p.name} does not belong to the chosen arm {arm} (expected the file name {want}; {other} files are not allowed)")
    head = model_path.read_bytes()[:16]
    is_lgbm, is_cnn = head.startswith(b"tree"), head.startswith(b"[[")
    if (arm == "lgbm" and not is_lgbm) or (arm == "cnn" and not is_cnn):
        raise SystemExit(f"{model_path.name} does not hold a {arm} model (first bytes {head[:8]!r})")
    t = json.loads(threshold_path.read_text())
    if "threshold" not in t:
        raise SystemExit(f"{threshold_path.name} has no threshold")


def hand_final_text(folds_hand: list[dict]) -> str:
    entries = [f for f in folds_hand if f.get("outer") == FINAL[0] and f.get("fold") == FINAL[1]]
    if len(entries) != 1:
        raise SystemExit(f"folds_hand.json needs exactly one entry with outer 'final' and fold 'all' (found {len(entries)})")
    th = entries[0]["thresholds"]
    res = {k: (None if th[k] == "off" else th[k]) for k in ("theta1", "theta2", "theta3")}
    res["o0"] = th["o0"]
    return HR.thresholds_json(res)


def freeze(folds_hand: str, model: str, threshold: str, choice: str, out: str) -> dict:
    inp = R.Inputs()
    ch = json.loads(Path(inp.path(choice)).read_text())
    arm = ch["chosen"]
    if arm not in ARMS:
        raise SystemExit(f"choice.json: unknown arm {arm!r}")
    model_p, thr_p = Path(inp.path(model)), Path(inp.path(threshold))
    check_learner_file(arm, model_p, thr_p)
    text = hand_final_text(json.loads(Path(inp.path(folds_hand)).read_text()))
    outd = Path(out)
    outd.mkdir(parents=True, exist_ok=True)
    hand_p = outd / "thresholds_hand_final.json"
    hand_p.write_text(text)
    hashes = dict(arm=arm, files={hand_p.name: R.sha256_file(hand_p), model_p.name: R.sha256_file(model_p), thr_p.name: R.sha256_file(thr_p)})
    (outd / "frozen_hashes.json").write_text(json.dumps(hashes, indent=1, sort_keys=True) + "\n")
    lines = [f"Chosen gate: **{arm}**.", "", "sha256 of the three frozen files (freeze section 12.2):"] + [f"- `{k}`  {v}" for k, v in hashes["files"].items()]
    lines += ["", f"Hand thresholds: `{text}`"]
    R.write_md(outd / "frozen_hashes.md", "Frozen final fits", lines, inp)
    return hashes


# ------------------------------------------------------------------------------------------------ apply
def read_gate_rows(rows_paths, feature_paths) -> list[dict]:
    """Gate rows with the identification columns and the 54 features. The label columns are dropped at once and never used."""
    out = []
    for r in MF.read_rows(rows_paths):
        if r["gate"] != 1:
            continue
        out.append({k: r[k] for k in KEEP_COLUMNS})
    feats = O.read_feature_table(feature_paths, {r["row_id"] for r in out})
    for r in out:
        if r["row_id"] not in feats:
            raise SystemExit(f"no features for {r['row_id']}")
        r["feat"] = feats[r["row_id"]]
    return out


def verify_hashes(frozen_hashes: str, files: dict[str, Path]) -> dict:
    fh = json.loads(Path(frozen_hashes).read_text())
    for name, p in files.items():
        want = fh["files"].get(name)
        if want is None or R.sha256_file(p) != want:
            raise SystemExit(f"{name}: sha256 differs from frozen_hashes.json. Stop.")
    extra = set(fh["files"]) - set(files)
    if extra:
        raise SystemExit(f"frozen_hashes.json names files that were not given: {sorted(extra)}")
    return fh


def hand_decisions(rows: list[dict], thetas: tuple) -> np.ndarray:
    ix = {c: L.FEATURE_COLUMNS.index(c) for c in HR.FEATURES.values()}
    col = lambda name: np.array([r["feat"][ix[HR.FEATURES[name]]] for r in rows], dtype=float)  # noqa: E731
    return HR.admit(col("end_low"), col("end_match"), col("o"), col("two_sided"), *thetas)


def learner_scores(arm: str, model_path: Path, rows: list[dict], manifest: str | None) -> np.ndarray:
    if not rows:
        return np.zeros(0)
    if arm == "lgbm":
        import lightgbm as lgb

        booster = lgb.Booster(model_file=str(model_path))
        return np.asarray(booster.predict(np.vstack([r["feat"] for r in rows]).astype(float)), dtype=float)
    import train_cnn as TC

    if not manifest:
        raise SystemExit("the CNN gate needs --manifest (manifest_sealed.tsv)")
    net = TC.load_model(str(model_path))
    store = TC.build_store(manifest)
    return np.asarray(TC.predict_rows(net, store, rows), dtype=float)


def apply(rows_paths, feature_paths, frozen_hashes: str, hand: str, model: str, threshold: str, out: str, manifest: str | None = None) -> dict:
    inp = R.Inputs()
    files = {Path(p).name: Path(inp.path(p)) for p in (hand, model, threshold)}
    fh = verify_hashes(frozen_hashes, files)
    arm = fh["arm"]
    check_learner_file(arm, files[Path(model).name], files[Path(threshold).name])
    thetas = HR.load_thresholds(files[Path(hand).name].read_text())
    t = float(json.loads(files[Path(threshold).name].read_text())["threshold"])
    rows = read_gate_rows(inp.paths(rows_paths), inp.paths(feature_paths))
    adm_hand = hand_decisions(rows, thetas)
    scores = learner_scores(arm, files[Path(model).name], rows, manifest)
    hand_dec = [dict(outer=OUTER, fold=r["sample"], row_id=r["row_id"], species=r["species"], sample=r["sample"], score="", admit=int(a),
                     threshold="") for r, a in zip(rows, adm_hand)]
    arm_dec = [dict(outer=OUTER, fold=r["sample"], row_id=r["row_id"], species=r["species"], sample=r["sample"], score=float(s),
                    admit=int(s >= t), threshold=t) for r, s in zip(rows, scores)]
    outd = Path(out)
    outd.mkdir(parents=True, exist_ok=True)
    O.write_decisions(outd / "decisions_hand.tsv", hand_dec)
    O.write_decisions(outd / f"decisions_{arm}.tsv", arm_dec)
    lines = [f"Gate rows: {len(rows)}. Chosen gate: {arm} (threshold {t}).",
             f"Admitted by the hand rule: {sum(d['admit'] for d in hand_dec)}. Admitted by the {arm} gate: {sum(d['admit'] for d in arm_dec)}.",
             "No label column was read or written."]
    R.write_md(outd / "apply_frozen.md", "Frozen gates applied to the sealed rows", lines, inp)
    return dict(arm=arm, hand=hand_dec, learner=arm_dec)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("freeze")
    f.add_argument("--folds-hand", required=True)
    f.add_argument("--model", required=True)
    f.add_argument("--threshold", required=True)
    f.add_argument("--choice", required=True)
    f.add_argument("--out", required=True)
    p = sub.add_parser("apply")
    p.add_argument("--rows", nargs="+", required=True)
    p.add_argument("--features", nargs="+", required=True)
    p.add_argument("--frozen-hashes", required=True)
    p.add_argument("--hand", required=True, help="thresholds_hand_final.json")
    p.add_argument("--model", required=True)
    p.add_argument("--threshold", required=True)
    p.add_argument("--manifest", default=None, help="manifest_sealed.tsv (the CNN gate only)")
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "freeze":
        freeze(a.folds_hand, a.model, a.threshold, a.choice, a.out)
    else:
        apply(a.rows, a.features, a.frozen_hashes, a.hand, a.model, a.threshold, a.out, a.manifest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
