import json
import random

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
    counts = {a: u.count(sv) for a, (_, sv) in S.arm_rows(u, ctx, rows, None).items()}
    ath = S.Blocks(u, S.PRESETS["ath"], sizes, [])
    assert ath.key("S1", "chr1", 1_999_999) == ("", "chr1", 1)
    fly = S.Blocks(u, S.PRESETS["fly"], sizes, [], counts)
    assert fly.key("S1", "chr1", 5) == ("S1", "chr1", 0) and fly.n == 1                      # occupied blocks only
    ch = S.Blocks(u, S.PRESETS["yeast"], sizes, [])
    assert ch.n == 1 and ch.key("S1", "chr1", 29_000_000) == ("S1", "chr1", 0)
    mouse = S.Blocks(u, S.PRESETS["mouse"], sizes, [], counts)
    assert mouse.n == 1                                                                      # every site and call of the toy lies in 0 to 5 Mb
    assert S.Blocks(u, S.PRESETS["ath"], sizes, []).n == 30                                  # ath: every block of the scored contig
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


# ---------------------------------------------------------------------------------------------- G3 draw code (fix of 10 Dec)
def spread_world(species="SP", samples=("S1",), chroms=("chr1", "chr2"), chrom_len=30_000_000):
    """Calls every 700 kb on each chromosome (25 per chromosome, per sample), truth at every second call (+ 3 bp), 12 sites per chromosome."""
    layer, truth = [], []
    for s in samples:
        for ch in chroms:
            for k in range(25):
                bl = 300_000 + 700_000 * k
                layer.append(dict(run="R1", sample=s, species=species, scan="first", chrom=ch, bL=bl, bR=str(bl - 5), tsd="5",
                                  cluster=f"{ch}{k}", status="ADDED", e="0.05", e_f=0.05, in_scope=1))
            truth += truth_rows([(f"{s}{ch}T{k}", 300_000 + 700_000 * 2 * k + 3, k % 2 == 0) for k in range(12)], sample=s, species=species,
                                chrom=ch)
    sizes = [dict(species=species, sample=s, chrom=ch, length=str(chrom_len), scored="1") for s in samples for ch in chroms]
    return layer, truth, sizes


def extra_calls(sample="S1"):
    """Second call set: 3 calls at truth sites, 3 stray calls."""
    return ([dict(sample=sample, chrom="chr1", bL=300_000 + 700_000 * 2 * k + 3) for k in (1, 3, 5)] +
            [dict(sample=sample, chrom="chr2", bL=900_000 + k * 1_300_000) for k in range(3)])


def two_arms(u):
    ex = extra_calls(u.samples[0])
    return {"current": ([], []), "junction": (ex, ex)}


def test_ath_presets_keep_their_numbers():
    """Golden values of the first version of score_arms.py (commit 4894dc3a): the A. thaliana presets must not change."""
    layer, truth, sizes = spread_world()
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [])
    sr, pr = S.score_unit(u, two_arms(u), ["ath", "ath_chrom"], sizes, [], draws_override=400)
    got = {(r["preset"], r["arm"]): (r["blocks"], r["f1"], r["f1_lo"], r["f1_hi"]) for r in sr}
    assert got[("ath", "current")] == (60, pytest.approx(0.6486486486486487), pytest.approx(0.5633582746478873, abs=1e-12),
                                       pytest.approx(0.7247757073844029, abs=1e-12))
    assert got[("ath", "junction")][2:] == (pytest.approx(0.5084611245628194, abs=1e-12), pytest.approx(0.675, abs=1e-12))
    assert got[("ath_chrom", "current")][0] == 2 and got[("ath_chrom", "junction")][2] == pytest.approx(0.6)
    d = {(p["preset"], p["a"], p["b"]): p for p in pr}
    assert d[("ath", "junction", "current")]["lo"] == pytest.approx(-0.0826059308032898, abs=1e-12)
    assert d[("ath", "junction", "current")]["hi"] == pytest.approx(-0.016055848261327697, abs=1e-12)
    assert d[("ath", "junction", "current")]["tier"] == "Lower"
    # and the draw is the multinomial of the first version
    b = S.Blocks(u, S.PRESETS["ath"], sizes, [])
    ref = np.random.default_rng(20261210).multinomial(60, np.full(60, 1 / 60), size=50).astype(float)
    assert np.array_equal(b.draws(50, 20261210), ref)


def test_fly_draw_universe_and_ci_follow_g3():
    layer, truth, sizes = spread_world(chroms=("chr1", "chr2"))
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [])
    arms = two_arms(u)
    counts = {a: u.count(sv) for a, (_, sv) in arms.items()}
    b = S.Blocks(u, S.PRESETS["fly"], sizes, [], counts)
    # G3: sorted blocks (strain, chrom, Mb) that hold a site or an unmatched call of any tool
    want = {("S1", t["chrom"], t["start"] // 10**6) for t in truth}
    for c in counts.values():
        want |= {("S1", ch, p // 10**6) for _, ch, p in c["un_pts"]}
    assert b.keys == sorted(want) and b.n == len(want) and b.n < 60                          # empty blocks are out
    W = b.draws(2000, 20261004)
    idx = np.random.default_rng(20261004).integers(0, b.n, size=(2000, b.n))                 # line 87 of score_fly_freeze_lrcheck2.py
    cnt = np.random.default_rng(1).integers(0, 5, size=(b.n, 3)).astype(float)               # any block counts
    assert np.array_equal(W @ cnt, cnt[idx].sum(1))
    f1 = lambda a: 2 * a[..., 0] / (2 * a[..., 0] + a[..., 1] + a[..., 2])
    d = np.sort(f1(cnt[idx].sum(1)))
    assert S.ci(f1(W @ cnt), "sorted_lo_m1") == (d[49], d[1949])                             # fly: d[49], d[1949]
    assert S.ci(f1(W @ cnt), "sorted") == (d[50], d[1949])                                   # Z. tritici: d[int(.025 n)], d[int(.975 n) - 1]
    sr, pr = S.score_unit(u, arms, ["fly"], sizes, [], draws_override=300)
    assert {r["blocks"] for r in sr} == {b.n}


def test_ztri_and_mouse_draws_follow_g3():
    layer, truth, sizes = spread_world(species="SP")
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [])
    counts = {a: u.count(sv) for a, (_, sv) in two_arms(u).items()}
    z = S.Blocks(u, S.PRESETS["ztri"], sizes, [], counts)
    assert z.n == 2 and z.keys == [("S1", "chr1", 0), ("S1", "chr2", 0)]                    # isolate x chromosome
    assert np.array_equal(z.draws(2000, 20261028) @ np.eye(2), np.bincount(
        (np.random.default_rng(20261028).integers(0, 2, size=(2000, 2)) + 2 * np.arange(2000)[:, None]).ravel(), minlength=4000).reshape(2000, 2))
    m = S.Blocks(u, S.PRESETS["mouse"], sizes, [], counts)
    blocks = {("S1", t["chrom"], t["start"] // 5_000_000) for t in truth}
    for c in counts.values():
        blocks |= {("S1", ch, p // 5_000_000) for _, ch, p in c["un_pts"]}
    assert m.n == len(blocks) < 12                                                           # not every block of the 30 Mb contigs
    ref = np.random.default_rng(20261028).multinomial(m.n, np.full(m.n, 1 / m.n), size=2000).astype(float)   # fam_score.py line 85
    assert np.array_equal(m.draws(2000, 20261028), ref)
    assert S.ci(np.arange(1001.0)) == tuple(np.percentile(np.arange(1001.0), [2.5, 97.5]))
    with pytest.raises(ValueError):
        S.Blocks(u, S.PRESETS["mouse"], sizes, [])                                          # occupied blocks need the call sets


def test_yeast_draw_follows_the_g3_stream():
    import random
    samples, chroms = ("S1", "S2", "S3"), ("chrIV", "chrII", "chrX")
    layer, truth, sizes = spread_world(samples=samples, chroms=chroms)
    u = S.Unit("u", "SP", layer, truth, set(samples), [])
    S.STREAM_ORDER.update(names=["S3", "S1", "S2"], chroms=["chrX", "chrIV", "chrII"])
    try:
        w = []
        b = S.Blocks(u, S.PRESETS["yeast"], sizes, w)
        assert not w and b.n == 9 and b.keys[:3] == [("S3", "chrX", 0), ("S3", "chrIV", 0), ("S3", "chrII", 0)]
        got = b.draws(40, 20261111)
        # literal copy of lines 81 to 110 of score_yeast_553_rerun.py (draw part only), 40 draws instead of 10,000
        rng = random.Random(20261111)
        NAMES, CHROMS = ["S3", "S1", "S2"], ["chrX", "chrIV", "chrII"]
        for n in NAMES:
            for _ in range(40):
                pick = [rng.choice(CHROMS) for _ in CHROMS]
        blocks = [(n, c) for n in NAMES for c in CHROMS]
        ref = np.zeros((40, 9))
        for d in range(40):
            for x in [rng.choice(blocks) for _ in blocks]:
                ref[d, blocks.index(x)] += 1
        assert np.array_equal(got, ref)
        assert S.PRESETS["yeast"]["ci"] == "sorted" and S.PRESETS["yeast"]["draws"] == 10000 and S.PRESETS["yeast"]["seed"] == 20261111
        v = np.arange(10000.0)
        assert S.ci(v, "sorted") == (v[250], v[9749])
        with pytest.raises(ValueError):
            S.STREAM_ORDER.update(names=["S3", "S1"])
            S.Blocks(u, S.PRESETS["yeast"], sizes, [])
    finally:
        S.STREAM_ORDER.update(names=None, chroms=None)
    w = []                                                                                   # without the lists: sorted order and a warning
    b = S.Blocks(u, S.PRESETS["yeast"], sizes, w)
    assert b.keys[0] == ("S1", "chrII", 0) and any("yeast_order_assumed" in x for x in w)


def test_species_names_of_the_tables():
    assert S.preset_for("M. musculus") == "mouse" and S.preset_for("Mus musculus") == "mouse" and S.preset_for("mouse") == "mouse"
    assert S.preset_for("D. melanogaster") == "fly" and S.preset_for("S. cerevisiae") == "yeast" and S.preset_for("Z. tritici") == "ztri"
    assert S.preset_for("A. thaliana") == "ath"


def test_truth_pad_and_call_pad_in_matching():
    layer = layer_rows(n=3)                                  # calls at 500000, 510000, 520000
    truth = truth_rows([("a", 500_000 - 501, False), ("b", 510_000 + 500, False), ("c", 520_000 + 501, False)])
    sizes = [dict(species="SP", sample="S1", chrom="chr1", length="30000000", scored="1")]

    def tp(**kw):
        u = S.Unit("u", "SP", layer, truth, {"S1"}, [], **kw)
        return u.count([])["tp"], u.n_sites
    assert tp() == (1, 3)                                    # point call, point site: 500 bp matches (b), 501 does not (a, c)
    assert tp(truth_pad=1) == (2, 3)                         # site [P, P + 1]: the call right of site a is 500 away
    assert tp(call_pad=1) == (2, 3)                          # call [bL, bL + 1]: the call left of site c is 500 away
    assert tp(truth_pad=1, call_pad=1) == (3, 3)
    assert S.PRESETS["fly"]["truth_pad"] == 1 and all(S.PRESETS[k].get("truth_pad", 0) == 0 for k in S.PRESETS if k != "fly")
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [], truth_pad=1)
    assert u.sites["S1"][0][1:] == (500_000 - 501, 500_000 - 501)                  # the stored site and its block are not changed


# ------------------------------------------------------------------------------------------------ fly call interval, ath_chrom draw
def gim024_world(species="D. melanogaster"):
    """The GIM-024 chr2R case of job K2b: call bL 8,290,816, bR 8,292,350; ground-truth site truth_424 at 8,292,345."""
    layer = [dict(run="R1", sample="GIM-024", species=species, scan="first", chrom="chr2R", bL=8_290_816, bR="8292350", tsd="", cluster="38",
                  status="ADDED", e="0.05", e_f=0.05, in_scope=1),
             dict(run="R1", sample="GIM-024", species=species, scan="first", chrom="chr2R", bL=9_000_000, bR="", tsd="", cluster="39",
                  status="ADDED", e="0.05", e_f=0.05, in_scope=1)]
    truth = [dict(sample="GIM-024", species=species, chrom="chr2R", start=8_292_345, end=8_292_345, site_id="truth_424",
                  **{"class": "DNA/hAT"}, called="0", in_scope=1)]
    return layer, truth


def test_fly_call_is_the_interval_between_bl_and_br():
    layer, truth = gim024_world()
    u = S.Unit("u", "D. melanogaster", layer, truth, {"GIM-024"}, [], call_interval=1)
    assert u.base["GIM-024"] == [("chr2R", 8_290_816, 8_292_350), ("chr2R", 9_000_000, 9_000_000)]    # bR missing: the point bL
    c = u.count([])
    assert (c["tp"], c["calls"]) == (1, 2)                                                       # truth_424 is matched (gap 0)
    assert c["un_pts"] == [("GIM-024", "chr2R", 9_000_000)]
    assert c["tp_pts"] == [("GIM-024", "chr2R", 8_292_345)]                                      # the site stays in the block of its start
    p = S.Unit("u", "D. melanogaster", layer, truth, {"GIM-024"}, [], call_interval=0)
    assert p.count([])["tp"] == 0                                                                # the point bL is 1,529 bp from the site
    q = S.Unit("u", "D. melanogaster", layer, truth, {"GIM-024"}, [], call_interval=0, call_pad=1)
    assert q.count([])["tp"] == 0                                                                # the 1 bp pad does not help (K2 result)


def test_fly_interval_when_br_is_left_of_bl_or_negative():
    layer, truth = gim024_world()
    layer[0]["bL"], layer[0]["bR"] = 8_292_350, "8290816"                                       # swapped: min and max
    u = S.Unit("u", "D. melanogaster", layer, truth, {"GIM-024"}, [], call_interval=1)
    assert u.base["GIM-024"][0] == ("chr2R", 8_290_816, 8_292_350) and u.count([])["tp"] == 1
    layer[0]["bR"] = "-1"                                                                       # feature rows write bR = -1 for none
    u = S.Unit("u", "D. melanogaster", layer, truth, {"GIM-024"}, [], call_interval=1)
    assert u.base["GIM-024"][0] == ("chr2R", 8_292_350, 8_292_350)
    extra = [dict(sample="GIM-024", chrom="chr2R", bL=8_290_816, bR=8_292_350)]                  # an admitted row is read the same way
    base = S.Unit("u", "D. melanogaster", [], truth, {"GIM-024"}, [], call_interval=1)
    assert base.count(extra)["tp"] == 1
    base0 = S.Unit("u", "D. melanogaster", [], truth, {"GIM-024"}, [], call_interval=0)
    assert base0.count(extra)["tp"] == 0


def test_only_fly_reads_calls_as_intervals():
    import lf_common as L
    assert S.PRESETS["fly"]["call_interval"] is True
    assert all(not S.PRESETS[k].get("call_interval") for k in S.PRESETS if k != "fly")
    assert L.call_interval_species("D. melanogaster") and L.call_interval_species("Drosophila melanogaster")
    assert not any(L.call_interval_species(x) for x in ("Mouse", "M. musculus", "S. cerevisiae", "A. thaliana", "Z. tritici"))
    assert all(S.preset_for(x) != "fly" for x in ("Mouse", "S. cerevisiae", "A. thaliana", "Z. tritici"))
    # the species name picks the reading in the same way in both modules
    layer, truth = gim024_world(species="Mouse")
    assert O.species_constants([dict(r, in_scope=1) for r in layer], truth)["Mouse"]["TP0"] == 0
    layer, truth = gim024_world(species="D. melanogaster")
    assert O.species_constants(layer, truth)["D. melanogaster"] == dict(TP0=1, calls0=2, T=1, TP0_called_flag=0)


def test_pads_reach_the_units():
    layer, truth, rows, sizes, ctx = world()
    roles = [dict(outer="splitA", fold="c1", row_id=r["row_id"], species="SP", sample="S1", role="test", inner_fold="") for r in rows[:8]]
    u = S.build_units(rows, layer, truth, roles, {"splitA"}, {"splitA"}, full=True, pads=lambda sp: dict(call_interval=1, truth_pad=0))
    assert len(u) == 2 and all(x[0].call_interval == 1 for x in u)
    u = S.build_units(rows, layer, truth, roles, {"splitA"}, {"splitA"}, full=False)
    assert u[0][0].call_interval == 0


def test_ath_chrom_draw_is_the_g3_random_stream():
    layer, truth, sizes = spread_world(chroms=("chr1", "chr2", "chr3", "chr4", "chr5"))
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [])
    b = S.Blocks(u, S.PRESETS["ath_chrom"], sizes, [])
    assert b.n == 5 and b.keys == [("", f"chr{i}", 0) for i in range(1, 6)]
    W = b.draws(5000, 20261028)
    rng = random.Random(20261028)                                                                # score_ath.py lines 87 to 90
    CH = list(range(5))
    ref = np.zeros((5000, 5))
    for d in range(5000):
        for c in [rng.choice(CH) for _ in CH]:                                                   # d = [rng.choice(CH) for _ in CH]
            ref[d, c] += 1
    assert np.array_equal(W, ref) and (W.sum(1) == 5).all()
    cnt = np.random.default_rng(3).integers(0, 9, size=(5, 3)).astype(float)
    rng = random.Random(20261028)
    for d in range(20):                                                                          # sums over the drawn chromosomes, as in G3
        pick = [rng.choice(CH) for _ in CH]
        assert np.array_equal(W[d] @ cnt, cnt[pick].sum(0))
    sr, pr = S.score_unit(u, two_arms(u), ["ath_chrom"], sizes, [], draws_override=300)
    assert {r["blocks"] for r in sr} == {5}
    assert S.PRESETS["ath"]["draw"] == "multinomial" and not S.PRESETS["ath"].get("stream_order")      # the main ath draw is unchanged
    assert S.PRESETS["yeast"]["stream_order"] and S.PRESETS["yeast"]["draw"] == "pyrandom"             # yeast keeps its per-strain loops


# ------------------------------------------------------------------------------------------------ held-out species presets (B. rapa, B. mori)
def test_heldout_species_names():
    for n in ("B. rapa", "Brassica rapa", "brassica", "b. rapa subsp. pekinensis"):
        assert S.preset_for(n) == "brapa"
    for n in ("B. mori", "Bombyx mori", "bombyx", "Silkworm", "silkworm"):
        assert S.preset_for(n) == "bmori"
    assert S.preset_for("A. thaliana") == "ath" and S.preset_for("Mouse") == "mouse"
    assert "brapa" not in S.EXTRA_PRESETS and "bmori" not in S.EXTRA_PRESETS and S.EXTRA_PRESETS == {"ath": ["ath_chrom"]}


def test_heldout_presets_copy_ath_but_the_seed():
    for name, seed in (("brapa", 20261216), ("bmori", 20261217)):
        assert S.PRESETS[name] == {**S.PRESETS["ath"], "seed": seed}
        assert S.PRESETS[name]["keyed"] is False and S.PRESETS[name]["draws"] == 5000 and S.PRESETS[name]["block"] == 1_000_000


def test_heldout_unit_equals_ath_with_the_seed_swapped():
    layer, truth, sizes = spread_world()
    u = S.Unit("u", "SP", layer, truth, {"S1"}, [])
    base = {(r["arm"]): r for r in S.score_unit(u, two_arms(u), ["ath"], sizes, [], draws_override=300)[0]}
    # the same unit under the ath rule with the seed of each new preset gives the new preset's rows
    for name, seed in (("brapa", 20261216), ("bmori", 20261217)):
        old = S.PRESETS["ath"]
        S.PRESETS["ath"] = {**old, "seed": seed}
        try:
            ref_s, ref_p = S.score_unit(u, two_arms(u), ["ath"], sizes, [], draws_override=300)
        finally:
            S.PRESETS["ath"] = old
        got_s, got_p = S.score_unit(u, two_arms(u), [name], sizes, [], draws_override=300)
        key = lambda r: (r["arm"],)
        for a, b in zip(sorted(ref_s, key=key), sorted(got_s, key=key)):
            assert {k: v for k, v in a.items() if k != "preset"} == {k: v for k, v in b.items() if k != "preset"}
        keyp = lambda r: (r["a"], r["b"])
        for a, b in zip(sorted(ref_p, key=keyp), sorted(got_p, key=keyp)):
            assert {k: v for k, v in a.items() if k != "preset"} == {k: v for k, v in b.items() if k != "preset"}
        assert any(r["f1_lo"] != base[r["arm"]]["f1_lo"] or r["f1_hi"] != base[r["arm"]]["f1_hi"] for r in got_s)   # the seed matters


def test_heldout_accessions_share_one_block_draw():
    """keyed=False: the blocks of two accessions of one species are one universe (TU1 and OI1 on the CC1 reference)."""
    layer, truth, sizes = spread_world(species="B. rapa", samples=("TU1", "OI1"))
    u = S.Unit("u", "B. rapa", layer, truth, {"TU1", "OI1"}, [])
    b = S.Blocks(u, S.PRESETS["brapa"], sizes, [])
    assert b.n == 60 and b.key("TU1", "chr1", 5) == b.key("OI1", "chr1", 5) == ("", "chr1", 0)


def test_existing_presets_are_unchanged_by_the_heldout_presets():
    """The six presets of commit 646b2feb keep every field (rows on the toy data were also compared byte for byte with that commit)."""
    want = {
        "ath": (1_000_000, 5000, 20261210, False, "all", "multinomial", "percentile"),
        "ath_chrom": (None, 5000, 20261028, False, "all", "pyrandom", "percentile"),
        "fly": (1_000_000, 2000, 20261004, True, "occupied", "integers", "sorted_lo_m1"),
        "mouse": (5_000_000, 2000, 20261028, True, "occupied", "multinomial", "percentile"),
        "yeast": (None, 10000, 20261111, True, "all", "pyrandom", "sorted"),
        "ztri": (None, 2000, 20261028, True, "occupied", "integers", "sorted"),
    }
    for k, v in want.items():
        p = S.PRESETS[k]
        assert (p["block"], p["draws"], p["seed"], p["keyed"], p["universe"], p["draw"], p["ci"]) == v
