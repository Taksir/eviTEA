import json

import numpy as np
import pytest

import mde_sim as M
import objective as O
import score_arms as S
from toy import layer_rows, mkrow, truth_rows


def sim_world(n=60):
    """n gate rows, one per Mb on a 100 Mb contig: every third row is y1 and sits on a ground-truth site; some are middle."""
    layer = layer_rows(n=12)
    rows, sites = [], []
    for i in range(n):
        lvl = "y1" if i % 3 == 0 else ("middle" if i % 3 == 1 else "y0")
        bl = 1_000_000 * (i + 1) + 5000
        if lvl == "y1":
            sites.append((f"T{i}", bl, False))
        rows.append(mkrow(i, lvl, sites=[(f"T{i}", False)] if lvl == "y1" else [], bL=bl))
        rows[-1]["fold_name"] = "f"
    truth = truth_rows(sites)
    size = [dict(species="SP", sample="S1", chrom="chr1", length="100000000", scored="1")]
    ctx = O.Context(O.species_constants(layer, truth), layer, rows)
    unit = S.Unit("sim", "SP", layer, truth, {"S1"}, rows, kind="full")
    blocks = S.Blocks(unit, S.PRESETS["ath"], size, [])
    return unit, ctx, rows, blocks


def test_steps_are_integer_hundredths():
    assert M.steps_for(0.97) == 3 and M.steps_for(0.90) == 10 and M.steps_for(0.80) == 20
    assert M.POINTS == [(0.97, 0.57), (0.90, 0.30), (0.80, 0.15)] and M.SEED == 20261213


def test_simulation_is_reproducible_and_stops_at_the_target():
    unit, ctx, rows, blocks = sim_world()
    kw = dict(points=[(0.80, 0.15), (0.97, 0.57)], pairs=6, draws=60, log=lambda *_: None)
    a = M.simulate(unit, ctx, rows, blocks, np.random.default_rng(M.SEED), **kw)
    b = M.simulate(unit, ctx, rows, blocks, np.random.default_rng(M.SEED), **kw)
    assert a == b
    for p in a["points"]:
        assert len(p["shares"]) <= M.steps_for(p["r"])
        if p["reached"]:
            assert p["shares"][-1]["share"] >= 0.8 and all(s["share"] < 0.8 for s in p["shares"][:-1])
        else:
            assert len(p["shares"]) == M.steps_for(p["r"])
    assert a["frozen"] == "not reached" or a["frozen"] == max(p["at"]["mean_f1_diff"] for p in a["points"] if p["reached"])


def test_stream_order_is_fixed():
    unit, ctx, rows, blocks = sim_world(30)
    rng = np.random.default_rng(M.SEED)
    ref = np.random.default_rng(M.SEED)
    M.simulate(unit, ctx, rows, blocks, rng, points=[(0.99, 0.5)], pairs=1, draws=10, log=lambda *_: None)
    n = len(rows)
    ref.random(n), ref.random(n), ref.multinomial(blocks.n, np.full(blocks.n, 1 / blocks.n), size=10)       # one pair at delta = .01
    assert rng.random() == ref.random()                                                                    # the stream is at the same place


def test_a_large_recall_gap_is_reached_with_a_positive_difference():
    unit, ctx, rows, blocks = sim_world()
    res = M.simulate(unit, ctx, rows, blocks, np.random.default_rng(1), points=[(0.1, 0.0)], pairs=8, draws=100, log=lambda *_: None)
    p = res["points"][0]
    assert p["reached"] and p["at"]["mean_f1_diff"] > 0 and res["frozen"] == p["at"]["mean_f1_diff"]


def test_markdown_and_cli(tmp_path):
    import gzip
    unit, ctx, rows, blocks = sim_world(30)
    d = tmp_path
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "fam_status",
            "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_called", "assembly_near"]
    with gzip.open(d / "SP.rows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with gzip.open(d / "layer.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.LAYER_COLUMNS) + "\n")
        for r in layer_rows(n=12):
            fh.write("\t".join(str(r.get(c, "")) for c in O.LAYER_COLUMNS) + "\n")
    with gzip.open(d / "truth.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.TRUTH_COLUMNS) + "\n")
        for r in unit_truth(rows):
            fh.write("\t".join(str(r.get(c, "")) for c in O.TRUTH_COLUMNS) + "\n")
    (d / "sizes.tsv").write_text("species\tsample\tchrom\tlength\tscored\nSP\tS1\tchr1\t100000000\t1\n")
    # the toy species is named SP: preset_for does not know it, so use the A. thaliana name through a rename
    for p in ("SP.rows.tsv.gz", "layer.tsv.gz", "truth.tsv.gz"):
        raw = gzip.open(d / p, "rt").read().replace("SP", "A. thaliana")
        gzip.open(d / p, "wt").write(raw)
    (d / "sizes.tsv").write_text("species\tsample\tchrom\tlength\tscored\nA. thaliana\tS1\tchr1\t100000000\t1\n")
    rc = M.main(["--rows", str(d / "SP.rows.tsv.gz"), "--layer", str(d / "layer.tsv.gz"), "--truth", str(d / "truth.tsv.gz"),
                 "--sizes", str(d / "sizes.tsv"), "--pairs", "3", "--draws", "30", "--subsample-rows", "20", "--out", str(d / "o")])
    assert rc == 0
    j = json.loads((d / "o" / "mde_t13.json").read_text())
    assert j["meta"]["subsample_rows"] == 20 and j["meta"]["gate_rows"] == 30 and j["meta"]["seed"] == 20261213
    assert "Frozen value" in (d / "o" / "mde_t13.md").read_text()


def unit_truth(rows):
    return [dict(sample="S1", species="SP", chrom="chr1", start=r["bL"], end=r["bL"], site_id=r["truth_ids"], **{"class": "Helitron"}, called="0", in_scope=1)
            for r in rows if r["level"] == "y1"]
