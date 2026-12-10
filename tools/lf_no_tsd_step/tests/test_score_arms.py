import json
import numpy as np
import pytest

import objective as O
import score_arms as S
from toy import layer_rows, mkrow, truth_rows, feat_vec


def world(extra_b=True):
    """12 current calls (chr1 500000 + 10000k), truth at the first 4 of them and at the 4 y1 rows. 8 gate rows (4 y1, 4 y0)."""
    layer = layer_rows(n=12)
    truth = truth_rows([(f"C{k}", 500_000 + 10_000 * k, True) for k in range(4)] + [(f"T{i}", 100_000 + 5000 * i, False) for i in range(4)])
    rows = []
    for i in range(4):
        rows.append(mkrow(i, "y1", sites=[(f"T{i}", False)], bL=100_000 + 5000 * i))
    for i in range(4, 8):
        rows.append(mkrow(i, "y0", bL=200_000 + 5000 * i))
    if extra_b:
        rows.append(mkrow(8, "y0", bL=700_000, set_="b", gate=0, check=1.0))
        rows.append(mkrow(9, "y0", bL=710_000, set_="b", gate=0, check=0.0))
    for r in rows:
        r["fold_name"] = "f"
    sizes = [dict(species="SP", sample="S1", chrom="chr1", length="30000000", scored="1")]
    const = O.species_constants(layer, truth)
    ctx = O.Context(const, layer, rows)
    return layer, truth, rows, sizes, ctx


def unit_of(layer, truth, rows, kind="full"):
    return S.Unit("u", "SP", layer, truth, {"S1"}, [r for r in rows if r["gate"] == 1], kind=kind)


def test_tier_and_prf():
    assert S.tier(0.01, 0.05) == "Higher" and S.tier(-0.01, 0.02) == "Comparable" and S.tier(-0.05, -0.01) == "Lower"
    p, r, f = S.prf(8, 20, 8)
    assert (p, r) == (0.4, 1.0) and f == pytest.approx(16 / 28)


def test_arm_values_and_reference_lines():
    layer, truth, rows, sizes, ctx = world()
    u = unit_of(layer, truth, rows)
    assert u.n_sites == 8 and len(u.base["S1"]) == 12
    arms = S.arm_rows(u, ctx, rows, None)
    got = {a: u.count(sv) for a, (_, sv) in arms.items()}
    assert (got["current"]["calls"], got["current"]["tp"]) == (12, 4)
    assert (got["junction"]["calls"], got["junction"]["tp"]) == (20, 8)
    assert (got["gate_ceiling"]["calls"], got["gate_ceiling"]["tp"]) == (16, 8)
    assert (got["admit_all"]["calls"], got["admit_all"]["tp"]) == (20, 8)             # 8 set (a) records
    assert (got["seta_ceiling"]["calls"], got["seta_ceiling"]["tp"]) == (16, 8)
    assert (got["junction_ab"]["calls"], got["junction_ab"]["tp"]) == (21, 8)         # one set (b) row with check 1
    assert S.prf(**{k: got["gate_ceiling"][k] for k in ("tp", "calls", "sites")})[2] == pytest.approx(16 / 24)


def test_later_steps_apply_to_arms_but_not_to_admit_all():
    layer, truth, rows, sizes, ctx = world()
    rows[0]["e_f"] = 0.5                                                  # het-looking among 12 homozygous places: the guard drops it
    ctx = O.Context(O.species_constants(layer, truth), layer, rows)
    assert ctx.guard_drop[rows[0]["row_id"]]
    u = unit_of(layer, truth, rows)
    arms = S.arm_rows(u, ctx, rows, None)
    assert len(arms["junction"][1]) == 7 and len(arms["junction_desk"][1]) == 8 and len(arms["admit_all"][1]) == 8
    assert u.count(arms["junction"][1])["tp"] == 7


def test_bootstrap_is_paired_reproducible_and_f1_matches_hand_calculation():
    layer, truth, rows, sizes, ctx = world()
    u = unit_of(layer, truth, rows)
    arms = S.arm_rows(u, ctx, rows, None)
    st = {}
    sr, pr = S.score_unit(u, arms, ["ath"], sizes, [], draws_override=200, unit_info=st)
    assert st["presets"]["ath"]["blocks"] == 30 and st["presets"]["ath"]["seed"] == 20261210
    sr2, pr2 = S.score_unit(u, arms, ["ath"], sizes, [], draws_override=200)
    assert [r["f1_lo"] for r in sr] == [r["f1_lo"] for r in sr2] and [r["lo"] for r in pr] == [r["lo"] for r in pr2]
    b = S.Blocks(u, S.PRESETS["ath"], sizes, [])
    W = b.draws(200, 20261210)
    assert (W.sum(axis=1) == b.n).all()
    tp, calls = b.vectors(u.count(arms["junction"][1]))
    f = S.f1_draws(W, tp, calls, b.sites_vec)
    i = int(np.flatnonzero(W[:, 0] > 0)[0])                    # everything of the toy lies in block 0; a draw without it has no F1
    assert f[i] == pytest.approx(2 * (W[i] @ tp) / (W[i] @ calls + W[i] @ b.sites_vec))
    assert np.isnan(f[W[:, 0] == 0]).all()
    same = [p for p in pr if p["a"] == "junction_desk" and p["b"] == "junction"][0]
    assert same["diff"] == 0 and same["lo"] == 0 and same["hi"] == 0 and same["tier"] == "Comparable"      # the same call set: zero difference
    gc = [p for p in pr if p["a"] == "gate_ceiling" and p["b"] == "junction"][0]
    assert gc["diff"] == pytest.approx(16 / 24 - 16 / 28) and gc["lo"] > 0 and gc["tier"] == "Higher"       # 4 spurious calls fewer, every draw


def test_block_keys_by_preset():
    layer, truth, rows, sizes, ctx = world()
    u = unit_of(layer, truth, rows)
    ath = S.Blocks(u, S.PRESETS["ath"], sizes, [])
    assert ath.key("S1", "chr1", 1_999_999) == ("", "chr1", 1)
    fly = S.Blocks(u, S.PRESETS["fly"], sizes, [])
    assert fly.key("S1", "chr1", 5) == ("S1", "chr1", 0)
    ch = S.Blocks(u, S.PRESETS["yeast"], sizes, [])
    assert ch.n == 1 and ch.key("S1", "chr1", 29_000_000) == ("S1", "chr1", 0)
    mouse = S.Blocks(u, S.PRESETS["mouse"], sizes, [])
    assert mouse.n == 6
    assert S.preset_for("A. thaliana") == "ath" and S.preset_for("Mouse") == "mouse" and S.preset_for("Z. tritici") == "ztri"
    assert S.PRESETS["yeast"]["draws"] == 10000 and S.PRESETS["fly"]["seed"] == 20261004
    with pytest.raises(KeyError):
        S.preset_for("Rice")


def test_no_sizes_warns():
    layer, truth, rows, sizes, ctx = world()
    u = unit_of(layer, truth, rows)
    w = []
    b = S.Blocks(u, S.PRESETS["ath"], None, w)
    assert w and b.n >= 1


def test_pooled_units_decisions_and_pairs(tmp_path):
    layer, truth, rows, sizes, ctx = world()
    roles = [dict(outer="splitA", fold="c1", row_id=r["row_id"], species="SP", sample="S1", role="test", inner_fold="") for r in rows[:8]]
    dec = {("splitA", "c1", r["row_id"]): int(r["level"] == "y1") for r in rows[:8]}
    units = S.build_units(rows, layer, truth, roles, {"splitA"}, {"splitA"}, full=False)
    assert len(units) == 1
    u, outer, fold = units[0]
    arms = S.arm_rows(u, ctx, rows, {"lgbm": dec, "hand": {k: 1 for k in dec}}, outer, fold)
    assert sorted(arms) == ["current", "hand", "junction", "lgbm"]
    assert len(arms["lgbm"][1]) == 4 and len(arms["hand"][1]) == 8
    sr, pr = S.score_unit(u, arms, ["ath", "ath_chrom"], sizes, [], draws_override=100)
    assert {p["preset"] for p in pr} == {"ath", "ath_chrom"}
    assert {(p["a"], p["b"]) for p in pr if p["preset"] == "ath"} >= {("lgbm", "current"), ("lgbm", "junction"), ("lgbm", "hand")}
    with pytest.raises(ValueError):
        S.arm_rows(u, ctx, rows, {"lgbm": {}}, outer, fold)


def test_loso_units_and_no_candidates():
    layer, truth, rows, sizes, ctx = world()
    roles = [dict(outer="loso", fold="SP", row_id=r["row_id"], species="SP", sample="S1", role="test", inner_fold="") for r in rows[:8]]
    roles.append(dict(outer="loso", fold="SQ", row_id="x", species="SQ", sample="S9", role="dropped", inner_fold=""))
    units = S.build_units(rows, layer, truth, roles, {"loso"}, {"splitA"}, full=False)
    names = [u.name for u, _, _ in units]
    assert names == ["loso:SP"]                              # SQ has no rows here, so it is not a unit
    rows_q = rows + [dict(mkrow(30, "y0", species="SQ", sample="S9"), fold_name="f")]
    units = S.build_units(rows_q, layer, truth, roles, {"loso"}, {"splitA"}, full=False)
    assert [u.name for u, _, _ in units] == ["loso:SP", "loso:SQ"] and units[1][0].no_candidates


def test_cli_end_to_end(tmp_path):
    import gzip
    layer, truth, rows, sizes, ctx = world()
    d = tmp_path
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "fam_status",
            "check", "check_stored", "e", "c_stored", "in_scope", "gate", "level", "truth_ids", "truth_called", "assembly_near"]
    with gzip.open(d / "SP.rows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    with gzip.open(d / "layer.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.LAYER_COLUMNS) + "\n")
        for r in layer:
            fh.write("\t".join(str(r.get(c, "")) for c in O.LAYER_COLUMNS) + "\n")
    with gzip.open(d / "truth.tsv.gz", "wt") as fh:
        fh.write("\t".join(O.TRUTH_COLUMNS) + "\n")
        for r in truth:
            fh.write("\t".join(str(r.get(c, "")) for c in O.TRUTH_COLUMNS) + "\n")
    (d / "sizes.tsv").write_text("species\tsample\tchrom\tlength\tscored\nSP\tS1\tchr1\t30000000\t1\n")
    (d / "roles.tsv").write_text("outer\tfold\trow_id\tspecies\tsample\trole\tinner_fold\n" + "".join(
        f"splitA\tc1\t{r['row_id']}\tSP\tS1\ttest\t\n" for r in rows[:8]))
    (d / "dec.tsv").write_text("outer\tfold\trow_id\tspecies\tsample\tscore\tadmit\tthreshold\n" + "".join(
        f"splitA\tc1\t{r['row_id']}\tSP\tS1\t0.5\t{int(r['level'] == 'y1')}\t0.5\n" for r in rows[:8]))
    rc = S.main(["--rows", str(d / "SP.rows.tsv.gz"), "--layer", str(d / "layer.tsv.gz"), "--truth", str(d / "truth.tsv.gz"),
                 "--sizes", str(d / "sizes.tsv"), "--folds", str(d / "roles.tsv"), "--decisions", f"lgbm={d / 'dec.tsv'}",
                 "--outer", "splitA", "--preset", "SP=ath", "--draws", "50", "--out", str(d / "out")])
    assert rc == 0
    lines = (d / "out" / "arm_scores.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    tab = [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]
    assert {(t["unit"], t["arm"]) for t in tab if t["preset"] == "ath"} >= {("splitA:SP", "lgbm"), ("full:SP", "gate_ceiling")}
    cur = [t for t in tab if t["unit"] == "splitA:SP" and t["arm"] == "current"][0]
    assert cur["calls"] == "12" and cur["tp"] == "4"
    info = json.loads((d / "out" / "units.json").read_text())
    assert info["units"]["splitA:SP"]["presets"]["ath"]["blocks"] == 30
