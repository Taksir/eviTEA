import numpy as np
import pytest

import h3_test as H
import score_arms as S
from toy import feat_vec, mkrow


def test_ap_of_a_perfect_ranking_is_one():
    y = np.array([1, 1, 0, 0, 0.0])
    assert H.ap_stepwise(np.array([0.9, 0.8, 0.3, 0.2, 0.1]), y)[0] == pytest.approx(1.0)
    assert H.ap_stepwise(np.array([0.1, 0.2, 0.3, 0.8, 0.9]), y)[0] < 0.5


def test_ap_known_value():
    # ranking +, -, + : steps give precision 1 at recall 1/2 and 2/3 at recall 1
    y = np.array([1, 0, 1.0])
    assert H.ap_stepwise(np.array([3.0, 2.0, 1.0]), y)[0] == pytest.approx(0.5 * 1 + 0.5 * (2 / 3))


def test_ties_give_one_step():
    y = np.array([1, 0, 1, 0.0])
    # all four tied: one step, precision 1/2 at recall 1, AP = 0.5 whatever the row order
    assert H.ap_stepwise(np.full(4, 0.5), y)[0] == pytest.approx(0.5)
    assert H.ap_stepwise(np.full(4, 0.5), y[::-1])[0] == pytest.approx(0.5)
    # a tie between a positive and a negative at the top: the pair is one step
    assert H.ap_stepwise(np.array([0.9, 0.9, 0.1, 0.1]), np.array([1, 0, 1, 0.0]))[0] == pytest.approx(0.5 * 0.5 + 0.5 * 0.5)


def test_weight_zero_removes_a_row_and_weights_work_per_draw():
    s = np.array([0.9, 0.8, 0.7, 0.6])
    y = np.array([0, 1, 1, 0.0])
    w = np.array([[1, 1, 1, 1], [0, 1, 1, 1], [2, 2, 2, 2]], dtype=float)
    ap = H.ap_stepwise(s, y, w)
    assert ap[1] == pytest.approx(1.0)                                    # the top negative is gone
    assert ap[0] == pytest.approx(H.ap_stepwise(s, y)[0]) and ap[2] == pytest.approx(ap[0])     # doubling every weight changes nothing
    assert np.isnan(H.ap_stepwise(s, y, np.array([1, 0, 0, 1.0]))[0])    # no positive left


def test_bootstrap_weights_equal_blocks_draws_for_the_same_seed():
    sizes = [dict(species="SP", sample="S1", chrom="chr1", length="5000000", scored="1")]
    rows = [mkrow(i, "y1", bL=100 + i * 1_200_000, species="SP") for i in range(4)]
    Wr = H.block_matrix(rows, sizes, "SP", {"S1"}, 50, 20261210)
    u = S.Unit("x", "SP", [], [], {"S1"}, [])
    b = S.Blocks(u, S.PRESETS["ath"], sizes, [])
    W = b.draws(50, 20261210)
    assert Wr.shape == (50, 4) and np.array_equal(Wr[:, 0], W[:, 0]) and np.array_equal(Wr[:, 1], W[:, 1])
    assert np.array_equal(Wr[:, 3], W[:, 3])                              # bL 3.6 Mb: block 3


def test_join_stops_on_a_row_without_r10_value():
    rows = [mkrow(0, species="SP", sample="S1"), mkrow(1, species="SP", sample="S1")]
    r10 = {("SP", "S1", "", "first", "0"): 0.1}
    with pytest.raises(SystemExit) as e:
        H.join_tsd(rows, r10)
    assert rows[1]["row_id"] in str(e.value)
    r10[("SP", "S1", "R1", "first", "1")] = 0.3                            # the row's own run name is tried first
    assert H.join_tsd(rows, r10) == {rows[0]["row_id"]: 0.1, rows[1]["row_id"]: 0.3}


def toy_world(n=40):
    r = np.random.default_rng(1)
    rows = []
    for i in range(n):
        y1 = (i // 2) % 2 == 0
        f = feat_vec(**{"C7_end_low": float(r.normal(1.0 if y1 else 0.0, 0.3)), "C1_n_two": float(r.normal(0, 1))})
        rows.append(mkrow(i, "y1" if y1 else "y0", bL=100_000 + 1000 * i, species="SP", sample="S1", feat=f))
    roles = []
    for outer, folds in (("splitA", ["f1", "f2"]), ("splitB", ["g1", "g2"])):
        for k, fold in enumerate(folds):
            for i, row in enumerate(rows):
                roles.append(dict(outer=outer, fold=fold, row_id=row["row_id"], role="test" if i % 2 == k else "train", inner_fold="0"))
    return rows, roles


def test_diagnostic_scores_come_from_test_folds_and_use_36_features():
    rows, roles = toy_world()
    by = {r["row_id"]: r for r in rows}

    class Spy(H.G.LGBMLearner):
        widths = set()

        def fit(self, tr, valid_rows=None, epochs=None):
            Spy.widths |= {len(r["feat"]) for r in tr}
            return super().fit(tr)

        def predict(self, model, rows):
            Spy.widths |= {len(r["feat"]) for r in rows}
            return super().predict(model, rows)

    sc = H.fit_diagnostic(by, roles, "splitA", Spy(n_trees=10))
    assert set(sc) == set(by) and Spy.widths == {36}
    y = np.array([1.0 if by[k]["level"] == "y1" else 0.0 for k in sc])
    assert np.mean(list(sc.values()) * (y == 1)) > 0                      # runs; the signal is in C7, a cluster feature
    assert H.ap_stepwise(np.array(list(sc.values())), y)[0] > 0.8


def test_run_and_verdict():
    rows, roles = toy_world()
    by = {r["row_id"]: r for r in rows}
    sizes = [dict(species="SP", sample="S1", chrom="chr1", length="1000000", scored="1")]
    y = {k: 1.0 if by[k]["level"] == "y1" else 0.0 for k in by}
    perfect = {k: v + 0.01 * (hash(k) % 7) / 7 for k, v in y.items()}
    rng = np.random.default_rng(0)
    noise = {k: float(rng.random()) for k in by}
    scores = {"diagnostic": perfect, "tsd_share": noise, "lgbm": perfect, "cnn": noise}
    t = H.run(rows, roles, scores, sizes, "SP", n_draws=200)
    d = {x["split"]: x for x in t if x["quantity"] == "AP diagnostic - AP tsd_share"}
    assert d["splitA"]["value"] > 0.3 and d["splitA"]["tier"] == "Higher" and d["splitB"]["tier"] == "Higher"
    pair = [dict(unit="splitA:SP", preset="ath", a="lgbm", b="junction", tier="Higher")]
    assert H.verdict(t, pair, "lgbm", "SP")["holds"] is True
    pair[0]["tier"] = "Comparable"
    assert H.verdict(t, pair, "lgbm", "SP")["holds"] is False
    with pytest.raises(SystemExit):
        H.verdict(t, [], "lgbm", "SP")
