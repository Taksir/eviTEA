"""save_fold_models.py and gate_check.py on made-up data (no real data, no HPC)."""
import gzip
import json

import numpy as np
import pytest

import lf_common as L
import objective as O
import save_fold_models as S
import gate_check as GC
from toy import feat_vec, layer_rows, mkrow, truth_rows


def _rows(n=60, seed=0):
    r = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        y1 = i % 2 == 0
        sp = "S. pa" if i < n // 2 else "S. qu"
        f = feat_vec(C7_end_low=float(r.normal(1.0 if y1 else 0.0, 0.3)), S3_end_match=float(r.normal(0.5, 0.3)),
                     S1_o=float(r.integers(0, 4)), S18_two_sided=1.0)
        row = mkrow(i, "y1" if y1 else "y0", sites=[(f"T{i}", False)] if y1 else [], bL=500_000 + 10 * i, feat=f, species=sp,
                    sample="S1" if i < n // 2 else "S2", run="R1" if i < n // 2 else "R2")
        rows.append(row)
    return rows


def _write(d, rows):
    import pyarrow as pa
    import pyarrow.parquet as pq

    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set",
            "fam_status", "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_called", "assembly_near"]
    with gzip.open(d / "x.rows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    t = {"row_id": pa.array([r["row_id"] for r in rows])}
    for k, c in enumerate(L.FEATURE_COLUMNS):
        t[c] = pa.array([float(r["feat"][k]) for r in rows], type=pa.float64())
    pq.write_table(pa.table(t), d / "x.features.parquet")
    layers = layer_rows(n=12, species="S. pa", sample="S1") + layer_rows(n=12, species="S. qu", sample="S2", run="R2")
    with gzip.open(d / "layer.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.LAYER_COLUMNS) + "\n")
        for r in layers:
            fh.write("\t".join(str(r.get(c, "")) for c in O.LAYER_COLUMNS) + "\n")
    tr = truth_rows([("A", 500_000, True)], species="S. pa") + truth_rows([("B", 500_000, True)], sample="S2", species="S. qu")
    with gzip.open(d / "truth.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.TRUTH_COLUMNS) + "\n")
        for r in tr:
            fh.write("\t".join(str(r.get(c, "")) for c in O.TRUTH_COLUMNS) + "\n")
    with open(d / "roles.tsv", "w") as fh:
        fh.write("outer\tfold\trow_id\tspecies\tsample\trole\tinner_fold\n")
        for fold in ("S. pa", "S. qu"):
            for i, r in enumerate(rows):
                test = r["species"] == fold
                fh.write(f"loso\t{fold}\t{r['row_id']}\t{r['species']}\t{r['sample']}\t{'test' if test else 'train'}\t"
                         f"{(i // 2) % 3 if not test else ''}\n")


def _common(d):
    return ["--rows", str(d / "x.rows.tsv.gz"), "--features", str(d / "x.features.parquet"), "--folds", str(d / "roles.tsv"),
            "--layer", str(d / "layer.tsv.gz"), "--truth", str(d / "truth.tsv.gz")]


@pytest.fixture(scope="module")
def phase5(tmp_path_factory):
    pytest.importorskip("lightgbm")
    import train_lgbm as G

    d = tmp_path_factory.mktemp("p5")
    _write(d, _rows())
    assert G.main(_common(d) + ["--out", str(d / "lgbm"), "--skip-env-check"]) == 0
    assert O.main(["hand-fit"] + _common(d) + ["--out", str(d / "hand")]) == 0
    return d


def _save(d, out, extra=()):
    return S.main(_common(d) + ["--out", str(out), "--skip-env-check", "--decisions-lgbm", str(d / "lgbm" / "decisions_lgbm.tsv"),
                                "--folds-lgbm", str(d / "lgbm" / "folds_lgbm.json"), "--folds-hand", str(d / "hand" / "folds_hand.json"),
                                "--decisions-hand", str(d / "hand" / "decisions_hand.tsv"), *extra])


def test_tag():
    assert S.tag("A. thaliana") == "A_thaliana" and S.tag("D. mel") == "D_mel"


def test_saved_loso_files_reproduce_phase5(phase5, tmp_path):
    import lightgbm as lgb

    assert _save(phase5, tmp_path) == 0
    chk = json.loads((tmp_path / "loso_check.json").read_text())
    assert chk["pass"] and {e["fold"] for e in chk["lgbm"]} == {"S. pa", "S. qu"} and {e["fold"] for e in chk["hand"]} == {"S. pa", "S. qu"}
    h = json.loads((tmp_path / "loso_hashes.json").read_text())["files"]
    assert set(h) == {"model_lgbm_loso_S_pa.bin", "threshold_lgbm_loso_S_pa.json", "model_lgbm_loso_S_qu.bin", "threshold_lgbm_loso_S_qu.json",
                      "thresholds_hand_loso_S_pa.json", "thresholds_hand_loso_S_qu.json"}
    assert all(S.sha(tmp_path / k) == v for k, v in h.items())
    # the hand files have the bytes of hand_rule.thresholds_json; the threshold file holds the fold's t
    folds = json.loads((phase5 / "lgbm" / "folds_lgbm.json").read_text())
    t = next(f["threshold"] for f in folds if f["fold"] == "S. pa")
    assert json.loads((tmp_path / "threshold_lgbm_loso_S_pa.json").read_text())["threshold"] == t
    assert lgb.Booster(model_file=str(tmp_path / "model_lgbm_loso_S_pa.bin")).num_trees() > 0
    # a second run gives the same model bytes
    out2 = tmp_path / "again"
    assert _save(phase5, out2) == 0
    assert (out2 / "loso_hashes.json").read_text() == (tmp_path / "loso_hashes.json").read_text()


def test_changed_phase5_decision_fails(phase5, tmp_path):
    p = phase5 / "lgbm" / "decisions_lgbm.tsv"
    lines = p.read_text().splitlines()
    f = lines[1].split("\t")
    f[5] = str(float(f[5]) + 1e-12)
    bad = tmp_path / "decisions_lgbm.tsv"
    bad.write_text("\n".join([lines[0], "\t".join(f)] + lines[2:]) + "\n")
    rc = S.main(_common(phase5) + ["--out", str(tmp_path / "o"), "--skip-env-check", "--decisions-lgbm", str(bad),
                                   "--folds-lgbm", str(phase5 / "lgbm" / "folds_lgbm.json")])
    chk = json.loads((tmp_path / "o" / "loso_check.json").read_text())
    assert rc == 1 and not chk["pass"] and f[1] in chk["failed_folds"]


def _pipe(path, rows, arm="lgbm", sample="S1", run="R1"):
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "cluster", "arm", "score", "threshold", "admit", "status"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for rid, score, admit in rows:
            fh.write("\t".join([rid, "SP", sample, run, "first", "chr1", "1", "1", arm, score, "0.5", str(admit), "ADDED" if admit else "DROPPED_RULE_C"]) + "\n")


def test_gate_check_decisions(tmp_path):
    p5 = tmp_path / "d.tsv"
    p5.write_text("outer\tfold\trow_id\tspecies\tsample\tscore\tadmit\tthreshold\n"
                  "loso\tSP\tS1|first|chr1|1|1\tSP\tS1\t0.7\t1\t0.5\n"
                  "loso\tSP\tS1|first|chr1|2|1\tSP\tS1\t0.2\t0\t0.5\n"
                  "loso\tSP\tS9|first|chr1|2|1\tSP\tS9\t0.2\t0\t0.5\n"
                  "final\tall\tS1|first|chr1|1|1\tSP\tS1\t0.9\t1\t0.5\n")
    pipe = tmp_path / "p.tsv"
    _pipe(pipe, [("S1|first|chr1|1|1", "0.7", 1), ("S1|first|chr1|2|1", "0.2", 0)])
    assert GC.main(["--pipeline", str(pipe), "--phase5", str(p5), "--outer", "loso", "--fold", "SP", "--out", str(tmp_path / "r.json")]) == 0
    r = json.loads((tmp_path / "r.json").read_text())
    assert r["pass"] and r["rows_phase5"] == 2 and r["admitted_pipeline"] == 1
    _pipe(pipe, [("S1|first|chr1|1|1", "0.70000001", 1), ("S1|first|chr1|2|1", "0.2", 0)])
    assert GC.main(["--pipeline", str(pipe), "--phase5", str(p5), "--outer", "loso", "--fold", "SP"]) == 1
    _pipe(pipe, [("S1|first|chr1|1|1", "0.7", 1)])
    assert GC.main(["--pipeline", str(pipe), "--phase5", str(p5), "--outer", "loso", "--fold", "SP"]) == 1
    with pytest.raises(SystemExit):
        GC.main(["--pipeline", str(pipe), "--phase5", str(p5)])          # a row twice without the fold


def test_gate_check_junction(tmp_path):
    rows = tmp_path / "x.rows.tsv.gz"
    with gzip.open(rows, "wt") as fh:
        fh.write("row_id\tsample\trun\tgate\n")
        fh.write("S1|first|chr1|1|1\tS1\tR1\t1\nS1|first|chr1|2|1\tS1\tR1\t0\nS1|second|chr1|3|4\tS1\tR1\t1\nS1|first|chr1|5|1\tS1\tR0\t1\n")
    pipe = tmp_path / "p.tsv"
    _pipe(pipe, [("S1|first|chr1|1|1", "", 1), ("S1|second|chr1|3|4", "", 1)], arm="junction")
    assert GC.main(["--pipeline", str(pipe), "--rows", str(rows)]) == 0
    _pipe(pipe, [("S1|first|chr1|1|1", "", 1)], arm="junction")
    assert GC.main(["--pipeline", str(pipe), "--rows", str(rows)]) == 1
