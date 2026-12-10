import itertools
import json
import math
import random

import numpy as np
import pytest

import objective as O
import hand_rule as HR
from toy import FEAT, feat_vec, layer_rows, mkrow, truth_rows

NAN = float("nan")


def brute(calls, sites, tol=500):
    """Best (pairs, total distance) by brute force: most pairs first, then least distance."""
    import lf_common as L
    best = (-1, 0)
    n, m = len(calls), len(sites)
    d = {(i, j): L.interval_distance(calls[i][1], sites[j][1], sites[j][2]) for i in range(n) for j in range(m) if calls[i][0] == sites[j][0]}
    d = {k: v for k, v in d.items() if v <= tol}
    edges = list(d)
    for r in range(min(n, m), -1, -1):
        found = None
        for combo in itertools.combinations(edges, r):
            if len({c[0] for c in combo}) == r and len({c[1] for c in combo}) == r:
                tot = sum(d[c] for c in combo)
                if found is None or tot < found:
                    found = tot
        if found is not None:
            return r, found
    return best


def test_match_basic_and_threshold():
    pairs, tot = O.match_one_to_one([("c", 100), ("c", 700), ("c", 5000)], [("c", 100, 100), ("c", 1200, 1200)])
    assert pairs == [(0, 0), (1, 1)] and tot == 0 + 500          # 700 -> 1200 is exactly 500
    pairs, _ = O.match_one_to_one([("c", 100)], [("c", 601, 601)])
    assert pairs == []                                            # 501 bp is too far
    pairs, _ = O.match_one_to_one([("a", 100)], [("b", 100, 100)])
    assert pairs == []                                            # other chromosome
    pairs, _ = O.match_one_to_one([("c", 150)], [("c", 100, 200)])    # inside an interval
    assert pairs == [(0, 0)]


def test_match_most_pairs_then_least_distance_vs_brute_force():
    rnd = random.Random(3)
    for _ in range(60):
        calls = [("c", rnd.randrange(0, 2500)) for _ in range(rnd.randrange(1, 6))]
        sites = [("c", s, s + rnd.randrange(0, 3)) for s in (rnd.randrange(0, 2500) for _ in range(rnd.randrange(1, 6)))]
        pairs, tot = O.match_one_to_one(calls, sites)
        want_n, want_tot = brute(calls, sites)
        assert (len(pairs), tot) == (want_n, want_tot)
        assert len({i for i, _ in pairs}) == len(pairs) and len({j for _, j in pairs}) == len(pairs)


def test_hungarian_agrees_with_scipy():
    scipy_opt = pytest.importorskip("scipy.optimize")
    rnd = np.random.default_rng(1)
    for n, m in [(3, 3), (2, 5), (5, 2), (6, 6), (1, 4)]:
        c = rnd.integers(0, 50, (n, m)).astype(float)
        a = O.assign(c.tolist())
        r, k = scipy_opt.linear_sum_assignment(c)
        assert len(a) == min(n, m)
        assert sum(c[i][j] for i, j in a) == pytest.approx(c[r, k].sum())


def make_ctx(rows, layer=None, constants=None):
    layer = layer if layer is not None else layer_rows()
    const = constants or {"SP": dict(TP0=2, calls0=10, T=20)}
    return O.Context(const, layer, rows)


def test_guard_drops_only_het_looking_call_among_homozygous_neighbours():
    rows = [mkrow(0, e=0.05, bL=500_050), mkrow(1, e=0.5, bL=500_060)]
    ctx = make_ctx(rows)
    assert ctx.guard_drop[rows[0]["row_id"]] is False        # e <= HOM_MAX: never dropped
    assert ctx.guard_drop[rows[1]["row_id"]] is True         # e > HOM_MAX, neighbours all homozygous
    ctx2 = make_ctx(rows, layer_rows(het=True))                # heterozygous neighbours: nothing dropped
    assert not any(ctx2.guard_drop.values())
    ctx3 = make_ctx(rows, layer_rows(n=4))                     # fewer than 10 confirmed places: no guard
    assert not any(ctx3.guard_drop.values())


def test_guard_counts_dropped_hom_region_records_as_confirmed():
    lay = layer_rows(n=9)
    one = dict(lay[0], status="DROPPED_HOM_REGION", bL=900_000, bR="899995", e="0.5", e_f=0.5, cluster="999")
    rows = [mkrow(0, e=0.5, bL=500_050)]
    assert not any(make_ctx(rows, lay).guard_drop.values())                        # 9 places: inactive
    # the 10th place is a DROPPED_HOM_REGION record that counts as confirmed, so the guard turns on;
    # one het-looking place of ten is a share of .1, below the .25 bar, so the call is dropped
    assert make_ctx(rows, lay + [one]).guard_drop[rows[0]["row_id"]] is True


def test_evaluator_value_and_later_steps():
    rows = [mkrow(0, "y1", sites=[("T1", False)], bL=500_001), mkrow(1, "y1", sites=[("T2", False)], bL=500_002),
            mkrow(2, "y0", bL=500_003), mkrow(3, "y1", sites=[("T3", False)], e=0.5, bL=500_004),      # guard drops this one
            mkrow(4, "middle", bL=500_005), mkrow(5, "already_called", sites=[("T4", True)], bL=500_006)]
    ctx = make_ctx(rows)
    ev = O.Evaluator(rows, ctx)
    allm = np.ones(6, dtype=bool)
    d = ev.detail(allm)["SP"]
    assert (d["A"], d["U"]) == (5, 2)                                          # r3 dropped by the guard; middle and called count in A only
    assert ev(allm) == pytest.approx(2 * (2 + 2) / (10 + 5 + 20))
    assert ev(np.zeros(6, dtype=bool)) == pytest.approx(2 * 2 / (10 + 0 + 20))   # nothing admitted: the current layer
    m = np.array([1, 0, 0, 1, 0, 0], dtype=bool)
    assert ev(m) == pytest.approx(2 * (2 + 1) / (10 + 1 + 20))
    assert [r["row_id"] for r in ctx.survivors([r for r, k in zip(rows, allm) if k])] == [r["row_id"] for i, r in enumerate(rows) if i != 3]


def test_second_scan_near_first_pass_and_admitted_first_scan_rows():
    layer = layer_rows()
    first = mkrow(0, "y1", sites=[("T1", False)], bL=100_000)
    near_layer = mkrow(1, "y1", sites=[("T2", False)], scan="second", bL=500_100)      # within 500 bp of a first-pass record
    near_adm = mkrow(2, "y1", sites=[("T3", False)], scan="second", bL=100_300)        # near an admitted first-scan row
    free = mkrow(3, "y1", sites=[("T4", False)], scan="second", bL=300_000)
    rows = [first, near_layer, near_adm, free]
    ctx = make_ctx(rows, layer)
    ev = O.Evaluator(rows, ctx)
    d = ev.detail(np.ones(4, dtype=bool))["SP"]
    assert d["A"] == 2 and d["U"] == 2                                                   # first and free survive
    d = ev.detail(np.array([0, 0, 1, 1], dtype=bool))["SP"]
    assert d["A"] == 2                                                                   # first not admitted: near_adm survives
    rnd = np.random.default_rng(0)
    for _ in range(20):                                                                  # fast and plain versions agree
        m = rnd.random(4) < 0.5
        assert ev.surviving(m).sum() == len(ctx.survivors([r for r, k in zip(rows, m) if k]))


def test_select_threshold_ties_go_to_higher_t():
    rows = [mkrow(i, "y1" if i < 3 else "y0", sites=[(f"T{i}", False)] if i < 3 else [], bL=500_001 + i) for i in range(6)]
    ctx = make_ctx(rows)
    ev = O.Evaluator(rows, ctx)
    scores = np.array([0.9, 0.8, 0.7, 0.2, 0.1, 0.1])
    t, j = O.select_threshold(scores, ev)
    assert t == 0.7 and j == ev(scores >= 0.7)                                  # the three y1 rows, no false admit
    flat = np.full(6, 0.3)
    t2, _ = O.select_threshold(flat, ev)
    assert t2 == 0.3


def test_row_weights_section_83():
    rows = [mkrow(0, "y1", species="A"), mkrow(1, "y0", species="A"), mkrow(2, "y0", species="A"),
            mkrow(3, "y0", species="B"), mkrow(4, "y0", species="B")]
    w = O.row_weights(rows)
    assert w.sum() == pytest.approx(1.0)
    assert w[0] == pytest.approx(1 / (2 * 2 * 1)) and w[1] == pytest.approx(1 / (2 * 2 * 2))      # k = 2, species A, two classes
    assert w[3] == pytest.approx(1 / (2 * 2)) and w[4] == pytest.approx(w[3])                       # species B, one class gets all of 1/k
    one = O.row_weights(rows[:3])                                                                    # k = 1: balanced class weights
    assert one[0] == pytest.approx(0.5) and one[1] == pytest.approx(0.25)


def test_median_round_half_up():
    assert O.median_round_half_up([3, 4]) == 4          # 3.5 -> 4
    assert O.median_round_half_up([5, 6, 9]) == 6
    assert O.median_round_half_up([2, 2, 3, 3]) == 3    # 2.5 -> 3
    assert O.median_round_half_up([7]) == 7


def test_species_constants_and_files(tmp_path):
    layer = layer_rows(n=3) + [dict(layer_rows(n=1)[0], status="DROPPED_RULE_C", bL=100, cluster="1"),
                               dict(layer_rows(n=1)[0], status="ADDED", bL=900_000, bR="", tsd="", cluster="2", in_scope=0)]
    truth = truth_rows([("T1", 500_003, True), ("T2", 40, False)])
    c = O.species_constants(layer, truth)
    assert c["SP"] == dict(TP0=1, calls0=3, T=2, TP0_called_flag=1)


class DummyLearner:
    """score = the first feature; the 'model' is a mean."""
    def __init__(self):
        self.fits = []

    def fit(self, train_rows, valid_rows=None, epochs=None):
        self.fits.append((len(train_rows), None if valid_rows is None else len(valid_rows), epochs))
        return float(np.mean([r["feat"][0] for r in train_rows])), dict(best_epoch=5 if valid_rows is not None else None)

    def predict(self, model, rows):
        return np.array([r["feat"][0] for r in rows])


def test_run_outer_dummy_learner():
    rows = []
    for i in range(12):
        lvl = "y1" if i % 2 == 0 else "y0"
        rows.append(mkrow(i, lvl, sites=[(f"T{i}", False)] if lvl == "y1" else [], bL=500_001 + i,
                          feat=feat_vec(C1_n_two=1.0 if lvl == "y1" else 0.0)))
    ctx = make_ctx(rows)
    by_id = {r["row_id"]: r for r in rows}
    roles = []
    for i, r in enumerate(rows):
        roles.append(dict(outer="o", fold="f", row_id=r["row_id"], role="test" if i < 4 else "train", inner_fold=str((i // 2) % 2) if i >= 4 else ""))
    L_ = DummyLearner()
    res = O.run_outer(by_id, roles, ctx, L_, log=lambda *_: None)
    d = {x["row_id"]: x for x in res["decisions"]}
    assert len(d) == 4
    f = res["folds"][0]
    assert f["inner_epochs"] == [5, 5] and f["epochs"] == 5                  # median of the inner best epochs, passed to the outer fit
    assert f["threshold"] == 1.0                                              # score 1 only for y1 rows
    for r in rows[:4]:
        assert d[r["row_id"]]["admit"] == int(r["level"] == "y1")
    assert L_.fits[-1][2] == 5 and L_.fits[-1][1] is None                     # last fit is the outer one: no validation set, fixed epochs


def test_run_outer_inner_fold_with_one_class_gets_prior():
    rows = [mkrow(i, "y0", bL=500_001 + i) for i in range(6)] + [mkrow(6, "y1", bL=500_020, sites=[("T", False)])]
    ctx = make_ctx(rows)
    by_id = {r["row_id"]: r for r in rows}
    roles = [dict(outer="o", fold="f", row_id=r["row_id"], role="train", inner_fold="a" if i < 6 else "b") for i, r in enumerate(rows)]
    res = O.run_outer(by_id, roles, ctx, DummyLearner(), log=lambda *_: None)
    assert res["folds"][0]["threshold"] is not None                            # inner fold "b" trained on y0 rows only: prior 0, no crash


def test_run_hand_outer():
    rows = []
    for i in range(20):
        good = i % 2 == 0
        rows.append(mkrow(i, "y1" if good else "y0", sites=[(f"T{i}", False)] if good else [], bL=500_001 + i,
                          feat=feat_vec(C7_end_low=0.9 if good else 0.1, S3_end_match=0.8 if good else 0.1, S1_o=1.0, S18_two_sided=1.0)))
    ctx = make_ctx(rows, constants={"SP": dict(TP0=2, calls0=10, T=20)})
    by_id = {r["row_id"]: r for r in rows}
    roles = [dict(outer="o", fold="f", row_id=r["row_id"], role="test" if i < 6 else "train", inner_fold="") for i, r in enumerate(rows)]
    res = O.run_hand_outer(by_id, roles, ctx, log=lambda *_: None)
    got = {d["row_id"]: d["admit"] for d in res["decisions"]}
    assert all(got[r["row_id"]] == int(r["level"] == "y1") for r in rows[:6])


def test_environment_check_refuses_other_version(monkeypatch):
    monkeypatch.setattr(O, "environment_report", lambda: dict(lightgbm="4.6.0", torch="2.15.0+cpu"))
    with pytest.raises(RuntimeError):
        O.check_environment(("lightgbm",))
    assert O.check_environment(("torch",))["torch"] == "2.15.0+cpu"


def test_match_reads_a_call_interval_and_a_point_the_same_way():
    import lf_common as L
    sites = [("chr2R", 8_292_345, 8_292_345)]
    assert O.match_one_to_one([("chr2R", 8_290_816)], sites)[0] == []                                  # point bL: 1,529 bp away
    assert O.match_one_to_one([("chr2R", 8_290_816, 8_292_350)], sites) == ([(0, 0)], 0)               # GIM-024 chr2R call: overlaps the site
    assert O.match_one_to_one([("chr2R", 8_291_000, 8_291_000)], sites)[0] == []
    assert O.match_one_to_one([("chr2R", 8_291_000, 8_291_845)], sites)[0] == [(0, 0)]                 # gap 500: still a pair
    assert O.match_one_to_one([("chr2R", 8_291_000, 8_291_844)], sites)[0] == []                       # gap 501
    assert O.match_one_to_one([("chr2R", 8_292_846, 8_295_000)], sites)[0] == []                       # right side, gap 501
    assert O.match_one_to_one([("chr2R", 8_292_845, 8_295_000)], sites) == ([(0, 0)], 500)
    assert O.match_one_to_one([("chr2L", 8_290_816, 8_292_350)], sites)[0] == []                       # other chromosome
    # a point is the interval [x, x]: both readings agree on random data, and the brute force agrees with the interval reading
    rng = random.Random(5)
    for _ in range(40):
        pts = [("c", rng.randint(0, 3000)) for _ in range(rng.randint(1, 5))]
        iv = [("c", x, x) for _, x in pts]
        st = [("c", a, a + rng.randint(0, 200)) for a in (rng.randint(0, 3000) for _ in range(rng.randint(1, 5)))]
        assert O.match_one_to_one(pts, st, tol=300) == O.match_one_to_one(iv, st, tol=300)
    assert L.call_span(5, "9") == (5, 9) and L.call_span(9, 5) == (5, 9) and L.call_span(9, "5") == (5, 9)
    assert L.call_span(7, "") == (7, 7) and L.call_span(7, None) == (7, 7) and L.call_span(7, -1) == (7, 7) and L.call_span(7, "-1") == (7, 7)
    assert L.interval_gap(0, 10, 5, 8) == 0 and L.interval_gap(0, 10, 15, 20) == 5 and L.interval_gap(30, 40, 15, 20) == 10


def test_species_constants_read_fly_calls_as_intervals():
    layer = [dict(layer_rows(n=1, species="D. melanogaster", sample="GIM-024", chrom="chr2R")[0], bL=8_290_816, bR="8292350", cluster="38"),
             dict(layer_rows(n=1, species="Mouse", sample="M1", chrom="chr2R")[0], bL=8_290_816, bR="8292350", cluster="38")]
    truth = (truth_rows([("truth_424", 8_292_345, False)], sample="GIM-024", species="D. melanogaster", chrom="chr2R")
             + truth_rows([("m1", 8_292_345, False)], sample="M1", species="Mouse", chrom="chr2R"))
    c = O.species_constants(layer, truth)
    assert c["D. melanogaster"] == dict(TP0=1, calls0=1, T=1, TP0_called_flag=0)
    assert c["Mouse"] == dict(TP0=0, calls0=1, T=1, TP0_called_flag=0)                                   # other species keep the point bL


def test_environment_report_finds_blastn_by_path(tmp_path, monkeypatch):
    exe = tmp_path / "blastn"
    exe.write_text("#!/bin/sh\necho 'blastn: 2.17.0+'\n")
    exe.chmod(0o755)
    monkeypatch.setenv("PATH", "/nonexistent")
    monkeypatch.setattr(O, "BLASTN_PATH", str(exe))
    rep = O.environment_report()
    assert rep["blastn"] == "blastn: 2.17.0+" and rep["blastn_path"] == str(exe)
    monkeypatch.setattr(O, "BLASTN_PATH", str(tmp_path / "none"))
    rep = O.environment_report()
    assert rep["blastn"] is None and rep["blastn_path"] is None
