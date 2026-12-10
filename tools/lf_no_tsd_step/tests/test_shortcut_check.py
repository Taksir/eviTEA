import numpy as np
import pytest

import lf_common as L
import objective as O
import shortcut_check as S
import train_lgbm as G
from toy import feat_vec, layer_rows, mkrow, truth_rows

lgb = pytest.importorskip("lightgbm")


def world(n=60, seed=0):
    r = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        y1 = i % 2 == 0
        f = feat_vec(C7_end_low=float(r.normal(1.0 if y1 else 0.0, 0.3)), S3_end_match=float(r.normal(0.5, 0.3)), S1_o=float(i % 3),
                     S18_two_sided=1.0)
        rows.append(mkrow(i, "y1" if y1 else "y0", sites=[(f"T{i}", False)] if y1 else [], bL=100_000 + 1000 * i, feat=f))
    return rows


def roles_for(rows, outer="splitA"):
    out = []
    for i, r in enumerate(rows):
        fold = "Chr1" if i % 3 == 0 else "Chr2"
        for f in ("Chr1", "Chr2"):
            role = "test" if f == fold else "train"
            out.append(dict(outer=outer, fold=f, row_id=r["row_id"], species="SP", sample="S1", role=role,
                            inner_fold=str(i % 3) if role == "train" else ""))
    return out


def ctx_for(rows):
    layer = layer_rows(n=12)
    truth = truth_rows([(f"T{i}", 100_000 + 1000 * i, False) for i in range(0, len(rows), 2)])
    return O.Context(O.species_constants(layer, truth), layer, rows)


def test_spearman_monotone_constant_and_short():
    assert S.spearman([1, 2, 3, 4], [10, 20, 30, 50])[0] == pytest.approx(1.0)
    assert S.spearman([1, 2, 3, 4], [4, 3, 2, 1])[0] == pytest.approx(-1.0)
    assert S.spearman([1, 2, 3, 4], [5, 5, 5, 5]) == ("constant", 4)
    assert S.spearman([1, 2], [1, 2])[0] == "constant"
    assert S.spearman([1, 2, np.nan, 4, 5], [1, 2, 3, 4, 5])[1] == 4


def test_correlation_flag_at_point_three():
    rows = [dict(row_id=str(i), skey=("splitA", "Chr1", str(i))) for i in range(10)]
    scores = {"lgbm": {r["skey"]: float(i) for i, r in enumerate(rows)}}
    vars_of = {str(i): {v: (float(i) if v == "e" else 1.0) for v in S.VARIABLES} for i in range(10)}
    t = S.correlations({"splitA": rows}, scores, vars_of)
    byname = {x["name"]: x for x in t}
    assert byname["e"]["flag"] == 1 and byname["e"]["value"] == pytest.approx(1.0)
    assert byname["D"]["value"] == "constant" and byname["D"]["flag"] == 0 and byname["D"]["note"] == "constant"
    assert len(t) == len(S.VARIABLES)


def test_geno_code_and_cut_points():
    assert S.geno_code({"geno": "hom"}) == 0 and S.geno_code({"geno": "het"}) == 1 and S.geno_code({"geno": "low"}) == 2
    assert S.geno_code({"geno": "", "fracL": "0.15", "fracR": ""}) == 0
    assert S.geno_code({"geno": "", "fracL": "0.16", "fracR": ""}) == 1
    assert S.geno_code({"geno": "", "fracL": "0.85", "fracR": ""}) == 1
    assert S.geno_code({"geno": "", "fracL": "0.86", "fracR": ""}) == 2
    assert S.geno_code({"geno": "", "fracL": "", "fracR": ""}) != S.geno_code({"geno": "", "fracL": "", "fracR": ""})


def test_join_key_picks_the_right_place_when_two_clusters_share_bL():
    r = mkrow(0, bL=5000, cluster="7", e=0.2)
    r2 = mkrow(1, bL=5000, cluster="8", e=0.3)
    idx = {("S1", "first", "chr1", 5000, "7"): dict(fracL="0.1", fracR="", D="3", n_low="1", geno="hom"),
           ("S1", "first", "chr1", 5000, "8"): dict(fracL="0.5", fracR="", D="9", n_low="2", geno="het")}
    a, b = S.row_variables(r, idx), S.row_variables(r2, idx)
    assert (a["D"], a["geno"], a["e"], a["scan"]) == (3.0, 0.0, 0.2, 0.0)
    assert (b["D"], b["geno"], b["e"]) == (9.0, 1.0, 0.3)
    with pytest.raises(SystemExit):
        S.row_variables(mkrow(2, bL=9999), idx)


def test_auc_values():
    assert S.auc([1, 1], [1, 1]) == 0.5
    assert S.auc([3, 4], [1, 2]) == 1.0
    assert S.auc([1, 2], [3, 4]) == 0.0
    assert S.auc([1, 3], [2]) == 0.5
    assert np.isnan(S.auc([], [1]))


def test_shuffle_is_reproducible_keeps_counts_and_stays_within_species():
    rows = world(20)
    for i, r in enumerate(rows):
        r["species"] = "A" if i < 10 else "B"
    a = S.shuffled_sources(rows, np.random.default_rng(S.SEED_SHUFFLE))
    b = S.shuffled_sources(rows, np.random.default_rng(S.SEED_SHUFFLE))
    assert a == b
    by = {r["row_id"]: r for r in rows}
    assert all(by[k]["species"] == by[v]["species"] for k, v in a.items())
    assert sorted(a.values()) == sorted(a.keys())
    new = S.shuffle_rows(by, a)
    assert sum(r["level"] == "y1" for r in new.values()) == sum(r["level"] == "y1" for r in by.values())
    assert all((r["level"] == "y1") == bool(r["sites"]) for r in new.values())
    c = S.shuffled_sources(rows, np.random.default_rng(1))
    assert c != a


def test_shuffle_leaves_other_levels_alone():
    rows = world(10)
    rows[3]["level"] = "mid"
    src = S.shuffled_sources(rows, np.random.default_rng(0))
    assert rows[3]["row_id"] not in src


def test_refit_gains_pass_and_stop_on_a_changed_decision():
    rows = world()
    by = {r["row_id"]: r for r in rows}
    roles = roles_for(rows)
    ctx = ctx_for(rows)
    lr = G.LGBMLearner(n_trees=15)
    res = O.run_outer(by, roles, ctx, lr, ["splitA"], log=lambda *a: None)
    dec = {(d["outer"], d["fold"], d["row_id"]): d["admit"] for d in res["decisions"]}
    g = S.refit_gains(by, roles, ctx, dec, outers=("splitA",), learner=lr)
    assert {x["name"] for x in g} == set(L.FEATURE_COLUMNS) and all(x["n"] == 2 for x in g)
    assert sum(x["value"] for x in g) > 0
    k = next(iter(dec))
    dec[k] = 1 - dec[k]
    with pytest.raises(SystemExit):
        S.refit_gains(by, roles, ctx, dec, outers=("splitA",), learner=lr)


def test_shuffle_control_runs_and_gives_one_pooled_row():
    rows = world()
    by = {r["row_id"]: r for r in rows}
    t = S.shuffle_control(by, roles_for(rows), ctx_for(rows), {"lgbm": G.LGBMLearner(n_trees=10)})
    names = [(x["unit"], x["arm"]) for x in t]
    assert ("splitA:Chr1", "lgbm") in names and ("splitA:Chr2", "lgbm") in names and ("splitA pooled", "lgbm") in names
    pooled = [x for x in t if x["unit"] == "splitA pooled"][0]
    assert pooled["flag"] in (0, 1) and (pooled["flag"] == 1) == (not (0.40 <= pooled["value"] <= 0.60))
    again = S.shuffle_control(by, roles_for(rows), ctx_for(rows), {"lgbm": G.LGBMLearner(n_trees=10)})
    assert [x["value"] for x in t] == [x["value"] for x in again]


def test_units_from_roles_names():
    rows = world(6)
    by = {r["row_id"]: r for r in rows}
    roles = roles_for(rows, "splitA") + [dict(outer="loso", fold="SP", row_id=rows[0]["row_id"], species="SP", sample="S1", role="test", inner_fold="")]
    u = S.units_from_roles(by, roles)
    assert set(u) == {"splitA", "loso:SP"}
    assert len(u["splitA"]) == 6 and u["splitA"][0]["skey"][0] == "splitA"
