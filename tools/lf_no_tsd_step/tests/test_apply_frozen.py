import json

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import apply_frozen as A
import hand_rule as HR
import lf_common as L
import lf_report as R
import objective as O
import train_lgbm as G
from toy import feat_vec, layer_rows, mkrow, truth_rows

lgb = pytest.importorskip("lightgbm")
LABELS = ["level", "truth_ids", "truth_classes", "truth_called", "assembly_near"]


def toy(n=60, seed=0):
    r = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        y1 = i % 2 == 0
        f = feat_vec(C7_end_low=float(r.normal(1.0 if y1 else 0.0, 0.3)), S3_end_match=float(r.normal(0.5, 0.3)), S1_o=float(i % 3),
                     S18_two_sided=1.0)
        rows.append(mkrow(i, "y1" if y1 else "y0", sites=[(f"T{i}", False)] if y1 else [], bL=100_000 + 1000 * i, feat=f))
    return rows


def write_tables(d, rows, shuffle_labels=False):
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "cluster", "cluster_uid", "gate"] + LABELS
    labs = [r["level"] for r in rows]
    if shuffle_labels:
        labs = labs[::-1]
    recs = [dict(r, level=labs[i], truth_classes="Helitron", assembly_near="") for i, r in enumerate(rows)]
    R.write_tsv(d / "rows.tsv", cols, recs)
    tab = {"row_id": [r["row_id"] for r in rows]}
    for k, c in enumerate(L.FEATURE_COLUMNS):
        tab[c] = [float(r["feat"][k]) for r in rows]
    pq.write_table(pa.table(tab), d / "features.parquet")
    return [str(d / "rows.tsv")], [str(d / "features.parquet")]


def make_frozen(d, rows):
    tr = rows[:40]
    lr = G.LGBMLearner(n_trees=20)
    model, _ = lr.fit(tr)
    d.mkdir(exist_ok=True)
    lr.save(model, d / "model_lgbm_final.bin")
    (d / "threshold_lgbm_final.json").write_text(json.dumps(dict(threshold=0.5, J_train=0.1, epochs=None)))
    th = dict(theta1=0.5, theta2="off", theta3=1.0, o0=0)
    fh = [dict(outer="final", fold="all", thresholds=th)]
    (d / "folds_hand.json").write_text(json.dumps(fh))
    (d / "choice.json").write_text(json.dumps(dict(chosen="lgbm")))
    return lr, model


def freeze(d):
    return A.freeze(str(d / "folds_hand.json"), str(d / "model_lgbm_final.bin"), str(d / "threshold_lgbm_final.json"), str(d / "choice.json"),
                    str(d / "out"))


def test_freeze_writes_same_bytes_as_hand_rule_and_off_stays_off(tmp_path):
    make_frozen(tmp_path, toy())
    h = freeze(tmp_path)
    text = (tmp_path / "out" / "thresholds_hand_final.json").read_text()
    assert text == HR.thresholds_json(dict(theta1=0.5, theta2=None, theta3=1.0, o0=0))
    assert HR.load_thresholds(text) == (0.5, None, 1.0) and '"theta2": "off"' in text
    assert h["arm"] == "lgbm" and set(h["files"]) == {"thresholds_hand_final.json", "model_lgbm_final.bin", "threshold_lgbm_final.json"}


def test_freeze_stops_without_final_entry_and_on_other_arm(tmp_path):
    make_frozen(tmp_path, toy())
    (tmp_path / "folds_hand.json").write_text(json.dumps([dict(outer="splitA", fold="Chr1", thresholds={})]))
    with pytest.raises(SystemExit):
        freeze(tmp_path)
    make_frozen(tmp_path, toy())
    (tmp_path / "choice.json").write_text(json.dumps(dict(chosen="cnn")))             # the learner files are LightGBM files
    with pytest.raises(SystemExit):
        freeze(tmp_path)


def test_freeze_accepts_a_cnn_file_and_refuses_a_lgbm_file_as_cnn(tmp_path):
    torch = pytest.importorskip("torch")
    import train_cnn as TC

    make_frozen(tmp_path, toy())
    TC.save_model(TC.make_net(), tmp_path / "model_cnn_final.bin")
    (tmp_path / "threshold_cnn_final.json").write_text(json.dumps(dict(threshold=0.4)))
    (tmp_path / "choice.json").write_text(json.dumps(dict(chosen="cnn")))
    h = A.freeze(str(tmp_path / "folds_hand.json"), str(tmp_path / "model_cnn_final.bin"), str(tmp_path / "threshold_cnn_final.json"),
                 str(tmp_path / "choice.json"), str(tmp_path / "out"))
    assert h["arm"] == "cnn"
    with pytest.raises(SystemExit):
        A.check_learner_file("cnn", tmp_path / "model_lgbm_final.bin", tmp_path / "threshold_cnn_final.json")


def run_apply(d, rows, **kw):
    rp, fp = write_tables(d, rows, **kw)
    return A.apply(rp, fp, str(d / "out" / "frozen_hashes.json"), str(d / "out" / "thresholds_hand_final.json"), str(d / "model_lgbm_final.bin"),
                   str(d / "threshold_lgbm_final.json"), str(d / "applied"))


def test_apply_equals_run_outer_and_hand_rule(tmp_path):
    rows = toy()
    layer = layer_rows(n=12)
    truth = truth_rows([(f"T{i}", 100_000 + 1000 * i, False) for i in range(0, 60, 2)])
    ctx = O.Context(O.species_constants(layer, truth), layer, rows)
    roles = [dict(outer="final", fold="all", row_id=r["row_id"], species="SP", sample="S1", role="train" if i < 40 else "test",
                  inner_fold=str(i % 3) if i < 40 else "") for i, r in enumerate(rows)]
    lr = G.LGBMLearner(n_trees=20)
    res = O.run_outer({r["row_id"]: r for r in rows}, roles, ctx, lr, ["final"], log=lambda *a: None)
    fm = res["models"][("final", "all")]
    make_frozen(tmp_path, rows)
    lr.save(fm, tmp_path / "model_lgbm_final.bin")
    t = [f for f in res["folds"] if f["outer"] == "final"][0]["threshold"]
    (tmp_path / "threshold_lgbm_final.json").write_text(json.dumps(dict(threshold=t)))
    freeze(tmp_path)
    got = run_apply(tmp_path, rows[40:])
    want = {d["row_id"]: d["admit"] for d in res["decisions"]}
    assert {d["row_id"]: d["admit"] for d in got["learner"]} == want
    assert all(d["outer"] == "sealed" and d["fold"] == "S1" for d in got["learner"] + got["hand"])
    ix = {c: L.FEATURE_COLUMNS.index(c) for c in HR.FEATURES.values()}
    f = np.array([r["feat"] for r in rows[40:]])
    m = HR.admit(f[:, ix["C7_end_low"]], f[:, ix["S3_end_match"]], f[:, ix["S1_o"]], f[:, ix["S18_two_sided"]], 0.5, None, 1.0)
    assert [d["admit"] for d in got["hand"]] == [int(x) for x in m]
    assert (tmp_path / "applied" / "decisions_hand.tsv").read_text().startswith("outer\tfold\trow_id")


def test_changed_byte_stops_and_labels_do_not_matter(tmp_path):
    rows = toy()
    make_frozen(tmp_path, rows)
    freeze(tmp_path)
    a = run_apply(tmp_path, rows)
    b = run_apply(tmp_path, rows, shuffle_labels=True)
    assert a["learner"] == b["learner"] and a["hand"] == b["hand"]
    assert not any("level" in k for k in a["learner"][0])
    p = tmp_path / "model_lgbm_final.bin"
    p.write_bytes(p.read_bytes() + b" ")
    with pytest.raises(SystemExit):
        run_apply(tmp_path, rows)


def test_only_gate_rows_are_decided(tmp_path):
    rows = toy(10)
    rows[3]["gate"] = 0
    make_frozen(tmp_path, toy())
    freeze(tmp_path)
    got = run_apply(tmp_path, rows)
    assert len(got["learner"]) == 9 and rows[3]["row_id"] not in {d["row_id"] for d in got["learner"]}
