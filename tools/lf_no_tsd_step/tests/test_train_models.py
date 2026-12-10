import json
"""Tests of train_lgbm.py and train_cnn.py on made-up data (no real data, no HPC)."""
import numpy as np
import pytest

import build_features as BF
import lf_common as L
import objective as O
import train_cnn as C
import train_lgbm as G
from toy import feat_vec, mkrow
from conftest import build_world

torch = pytest.importorskip("torch")


# ------------------------------------------------------------------------------------------------ LightGBM
def test_min_rows_per_leaf_rounds_halves_up():
    assert G.min_rows_per_leaf(100) == 5 and G.min_rows_per_leaf(250) == 5 and G.min_rows_per_leaf(300) == 6
    assert G.min_rows_per_leaf(275) == 6                       # 5.5 rounds up
    assert G.params(1000)["min_data_in_leaf"] == 20 and G.params(10)["seed"] == 20261211 and G.params(10)["num_threads"] == 4


def _toy_rows(n=60, seed=0):
    r = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        y1 = i % 2 == 0
        f = feat_vec(C7_end_low=float(r.normal(1.0 if y1 else 0.0, 0.3)), S3_end_match=float(r.normal(0.5, 0.3)))
        rows.append(mkrow(i, "y1" if y1 else "y0", sites=[(f"T{i}", False)] if y1 else [], bL=500_000 + 10 * i, feat=f,
                          species="SP" if i < n // 2 else "SQ", sample="S1" if i < n // 2 else "S2"))
    return rows


def test_lgbm_learner_is_deterministic_and_learns():
    pytest.importorskip("lightgbm")
    rows = _toy_rows()
    lr = G.LGBMLearner(n_trees=30)
    m1, info = lr.fit(rows)
    m2, _ = lr.fit(rows)
    p1, p2 = lr.predict(m1, rows), lr.predict(m2, rows)
    assert np.array_equal(p1, p2)
    y = O.labels(rows)
    assert p1[y == 1].mean() > p1[y == 0].mean() + 0.3
    assert info["min_data_in_leaf"] == 5


# ------------------------------------------------------------------------------------------------ CNN windows and network
def test_encode_and_window_layout():
    assert list(C.encode("ACGTNa")) == [0, 1, 2, 3, 4, 0]
    ref = "".join("ACGT"[i % 4] for i in range(200))
    w = C.window_codes("A" * 70, "C" * 70, 100, 98, ref)
    assert w.shape == (2, 84)
    assert "".join("ACGT"[c] for c in w[0, :20]) == ref[80:100] and set(w[0, 20:]) == {0}
    assert set(w[1, :64]) == {1} and "".join("ACGT"[c] for c in w[1, 64:]) == ref[98:118]


def test_window_padding_and_one_sided():
    w = C.window_codes("ACG", "TT", 5, None, "ACGTACGTAC")
    assert list(w[0, :15]) == [4] * 15 and list(w[0, 15:20]) == list(C.encode("ACGTA"))          # 5 bp of reference, the rest padding
    assert list(w[0, 20:23]) == [0, 1, 2] and set(w[0, 23:]) == {4}                               # short left segment padded on the right
    assert list(w[1, 62:64]) == [3, 3] and set(w[1, :62]) == {4} and set(w[1, 64:]) == {4}        # short right segment padded on the left, no bR


def test_flip_is_reverse_complement_and_an_involution():
    r = np.random.default_rng(1)
    c = r.integers(0, 5, size=(3, 2, 84)).astype(np.uint8)
    f = C.flip_codes(c)
    assert np.array_equal(C.flip_codes(f), c)
    seq = "".join("ACGTN"[x] for x in c[0, 1])
    assert "".join("ACGTN"[x] for x in f[0, 0]) == L.rc(seq)               # W_L' = rc(W_R)
    seq = "".join("ACGTN"[x] for x in c[0, 0])
    assert "".join("ACGTN"[x] for x in f[0, 1]) == L.rc(seq)               # W_R' = rc(W_L)


def test_network_parameter_counts():
    net = C.make_net()
    assert C.n_params(net) == 12545
    assert sum(p.numel() for n, p in net.named_parameters() if n.startswith("conv")) == 8384
    assert sum(p.numel() for n, p in net.named_parameters() if n.startswith("head")) == 4161


def _store(n_clusters=6, per=4, seed=3):
    """Clusters whose positive sites carry the motif GGGGGGGG in the left segment."""
    r = np.random.default_rng(seed)
    st, rows = C.WindowStore(), []
    for c in range(n_clusters):
        y1 = c % 2 == 0
        items = []
        for k in range(per):
            ls = "".join(r.choice(list("ACGT"), 60))
            if y1:
                ls = "GGGGGGGG" + ls[8:]
            rs = "".join(r.choice(list("ACGT"), 60))
            key = f"S1|first|chr1|{1000 * (c + 1) + k}|{c}"
            items.append((key, C.window_codes(ls, rs, 1000, 998, "ACGT" * 100)))
            rows.append(mkrow(c * per + k, "y1" if y1 else "y0", sites=[(f"T{c}{k}", False)] if y1 else [], bL=1000 * (c + 1) + k,
                              cluster=c, species="SP", sample="S1"))
        st.add_cluster(f"R1:first:{c}", items)
    return st, rows


def test_pool_is_capped_and_stable():
    st = C.WindowStore()
    items = [(f"k{i}", np.zeros((2, 84), dtype=np.uint8)) for i in range(500)]
    st.add_cluster("R1:first:9", items)
    st2 = C.WindowStore()
    st2.add_cluster("R1:first:9", items)
    assert len(st.pools["R1:first:9"]) == 200 and st.pools == st2.pools and st.sizes["R1:first:9"] == 500
    assert len(set(st.pools["R1:first:9"])) == 200


def test_context_includes_site_even_when_outside_the_sample():
    st, rows = _store(n_clusters=2, per=3)
    net = C.make_net()
    torch.manual_seed(0)
    net.eval()
    r0 = rows[0]
    with torch.no_grad():
        base = C._batch_scores(net, st, [r0], lambda k: False)
        st.pools[r0["cluster_uid"]] = [k for k in st.pools[r0["cluster_uid"]] if k != r0["row_id"]]       # the site leaves the sample
        out = C._batch_scores(net, st, [r0], lambda k: False)
    assert base.shape == out.shape == (1,) and np.isfinite(out.numpy()).all()


def test_cnn_fit_is_reproducible_and_early_stopping_reports_best_epoch():
    st, rows = _store()
    tr = [r for r in rows if r["cluster"] not in ("4", "5")]
    va = [r for r in rows if r["cluster"] in ("4", "5")]
    lr = C.CNNLearner(st, max_epochs=6, patience=3)
    m1, i1 = lr.fit(tr, valid_rows=va)
    m2, i2 = lr.fit(tr, valid_rows=va)
    p1, p2 = lr.predict(m1, rows), lr.predict(m2, rows)
    assert np.array_equal(p1, p2) and i1["best_epoch"] == i2["best_epoch"] and 1 <= i1["best_epoch"] <= 6
    assert ((p1 > 0) & (p1 < 1)).all()
    m3, i3 = lr.fit(tr, epochs=3)                                         # the outer fit: fixed epochs, no validation set
    assert i3["epochs_run"] == 3 and i3["best_epoch"] is None


def test_cnn_orientation_average_is_symmetric():
    st, rows = _store(n_clusters=2, per=2)
    lr = C.CNNLearner(st, max_epochs=2)
    m, _ = lr.fit(rows)
    flipped = C.WindowStore()
    flipped.pools, flipped.sizes = dict(st.pools), dict(st.sizes)
    flipped.codes = {k: C.flip_codes(v) for k, v in st.codes.items()}
    assert np.allclose(C.predict_rows(m, st, rows), C.predict_rows(m, flipped, rows), atol=1e-6)


def test_model_file_roundtrip_and_hash_is_stable(tmp_path):
    st, rows = _store(n_clusters=2, per=2)
    lr = C.CNNLearner(st, max_epochs=2)
    m, _ = lr.fit(rows)
    lr.save(m, tmp_path / "a.bin")
    lr.save(m, tmp_path / "b.bin")
    assert (tmp_path / "a.bin").read_bytes() == (tmp_path / "b.bin").read_bytes()
    m2 = C.load_model(tmp_path / "a.bin")
    assert np.allclose(C.predict_rows(m, st, rows), C.predict_rows(m2, st, rows), atol=1e-7)


def test_build_store_from_a_world(tmp_path):
    w = build_world(tmp_path)
    st = C.build_store(str(tmp_path / "manifest.tsv"), log=lambda *_: None)
    assert len(st.codes) == 7 and all(v.shape == (2, 84) for v in st.codes.values())          # the dup row is not a member
    key = "S1|first|chr1|1000|1"
    assert key in st.codes and key in st.pools["R1:first:1"]
    ls = w["sites"][0][2]
    assert "".join("ACGT"[c] for c in st.codes[key][0, 20:30]) == ls[:10]


# ------------------------------------------------------------------------------------------------ the command line
def _write_inputs(d, rows):
    import gzip
    import pyarrow as pa
    import pyarrow.parquet as pq
    from toy import layer_rows, truth_rows
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "fam_status",
            "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_called", "assembly_near"]
    with gzip.open(d / "x.rows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    t = {"row_id": pa.array([r["row_id"] for r in rows])}
    for k, c in enumerate(L.FEATURE_COLUMNS):
        t[c] = pa.array([float(r["feat"][k]) for r in rows], type=pa.float64())
    pq.write_table(pa.table(t), d / "x.features.parquet")
    layers = layer_rows(n=12, species="SP", sample="S1") + layer_rows(n=12, species="SQ", sample="S2", run="R2")
    with gzip.open(d / "layer.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.LAYER_COLUMNS) + "\n")
        for r in layers:
            fh.write("\t".join(str(r.get(c, "")) for c in O.LAYER_COLUMNS) + "\n")
    tr = truth_rows([("A", 500_000, True)]) + truth_rows([("B", 500_000, True)], sample="S2", species="SQ")
    with gzip.open(d / "truth.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.TRUTH_COLUMNS) + "\n")
        for r in tr:
            fh.write("\t".join(str(r.get(c, "")) for c in O.TRUTH_COLUMNS) + "\n")
    with open(d / "roles.tsv", "w") as fh:
        fh.write("outer\tfold\trow_id\tspecies\tsample\trole\tinner_fold\n")
        for i, r in enumerate(rows):
            test = i < 10
            fh.write(f"final\tall\t{r['row_id']}\t{r['species']}\t{r['sample']}\t{'train' if not test else 'dropped'}\t{(i // 2) % 3 if not test else ''}\n")
            fh.write(f"o1\tf\t{r['row_id']}\t{r['species']}\t{r['sample']}\t{'test' if test else 'train'}\t{(i // 2) % 3 if not test else ''}\n")


def test_train_lgbm_command_line(tmp_path):
    pytest.importorskip("lightgbm")
    rows = _toy_rows()
    for r in rows:
        r["run"] = "R1" if r["species"] == "SP" else "R2"
        r["cluster_uid"] = f"{r['run']}:first:{r['cluster']}"
    _write_inputs(tmp_path, rows)
    argv = ["--rows", str(tmp_path / "x.rows.tsv.gz"), "--features", str(tmp_path / "x.features.parquet"), "--folds", str(tmp_path / "roles.tsv"),
            "--layer", str(tmp_path / "layer.tsv.gz"), "--truth", str(tmp_path / "truth.tsv.gz"), "--out", str(tmp_path / "out"), "--skip-env-check"]
    assert G.main(argv) == 0
    out = tmp_path / "out"
    lines = (out / "decisions_lgbm.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["outer", "fold", "row_id", "species", "sample", "score", "admit", "threshold"] and len(lines) == 11
    folds = json.loads((out / "folds_lgbm.json").read_text())
    assert {f["outer"] for f in folds} == {"final", "o1"} and all(f["threshold"] is not None for f in folds)
    h = json.loads((out / "hashes_lgbm_final.json").read_text())
    assert set(h) == {"model_lgbm_final.bin", "threshold_lgbm_final.json"}
    assert json.loads((out / "environment_at_run.json").read_text())["lightgbm"] == "4.7.0"


def test_train_cnn_command_line(tmp_path, monkeypatch):
    from toy import layer_rows, truth_rows
    w = build_world(tmp_path / "w")
    st = C.build_store(str(tmp_path / "w" / "manifest.tsv"), log=lambda *_: None)
    keys = sorted(st.codes)
    rows = []
    for i, k in enumerate(keys):
        sample, scan, chrom, bL, cl = k.split("|")
        lvl = "y1" if i % 2 == 0 else "y0"
        rows.append(mkrow(i, lvl, chrom=chrom, bL=int(bL), cluster=cl, species="A. thaliana", sample=sample, run="R1",
                          sites=[(f"T{i}", False)] if lvl == "y1" else [], feat=feat_vec(C7_end_low=1.0 if lvl == "y1" else 0.0)))
        assert rows[-1]["row_id"] == k
    d = tmp_path / "in"
    d.mkdir()
    import gzip
    import pyarrow as pa
    import pyarrow.parquet as pq
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "fam_status",
            "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_called", "assembly_near"]
    with gzip.open(d / "x.rows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    t = {"row_id": pa.array([r["row_id"] for r in rows])}
    for j, c in enumerate(L.FEATURE_COLUMNS):
        t[c] = pa.array([float(r["feat"][j]) for r in rows], type=pa.float64())
    pq.write_table(pa.table(t), d / "x.features.parquet")
    layers = layer_rows(n=12, species="A. thaliana", sample="S1")
    with gzip.open(d / "layer.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.LAYER_COLUMNS) + "\n")
        for r in layers:
            fh.write("\t".join(str(r.get(c, "")) for c in O.LAYER_COLUMNS) + "\n")
    with gzip.open(d / "truth.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.TRUTH_COLUMNS) + "\n")
        for r in truth_rows([("A", 500_000, True)], species="A. thaliana"):
            fh.write("\t".join(str(r.get(c, "")) for c in O.TRUTH_COLUMNS) + "\n")
    with open(d / "roles.tsv", "w") as fh:
        fh.write("outer\tfold\trow_id\tspecies\tsample\trole\tinner_fold\n")
        for i, r in enumerate(rows):
            fh.write(f"o1\tf\t{r['row_id']}\tA. thaliana\tS1\t{'test' if i < 2 else 'train'}\t{(i // 2) % 2 if i >= 2 else ''}\n")
    monkeypatch.setattr(C, "MAX_EPOCHS", 2)
    argv = ["--manifest", str(tmp_path / "w" / "manifest.tsv"), "--rows", str(d / "x.rows.tsv.gz"), "--features", str(d / "x.features.parquet"),
            "--folds", str(d / "roles.tsv"), "--layer", str(d / "layer.tsv.gz"), "--truth", str(d / "truth.tsv.gz"), "--out", str(tmp_path / "out"),
            "--skip-env-check"]
    monkeypatch.setattr(C.CNNLearner, "__init__", lambda self, store, max_epochs=2, patience=C.PATIENCE, batch_clusters=C.BATCH_CLUSTERS:
                        (setattr(self, "store", store), setattr(self, "max_epochs", max_epochs), setattr(self, "patience", patience),
                         setattr(self, "batch_clusters", batch_clusters)) and None)
    assert C.main(argv) == 0
    lines = (tmp_path / "out" / "decisions_cnn.tsv").read_text().splitlines()
    assert len(lines) == 3
