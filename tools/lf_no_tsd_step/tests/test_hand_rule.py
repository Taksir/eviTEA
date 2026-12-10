import json
import math

import numpy as np
import pytest

import hand_rule as H

NAN = float("nan")


def test_admit_semantics():
    el = [0.5, 0.2, NAN, 0.9, 0.9]
    em = [0.5, 0.5, 0.5, NAN, 0.9]
    o = [1, 1, 1, 1, 6]
    ts = [1, 1, 1, 1, 1]
    assert H.admit(el, em, o, ts, 0.4, 0.4, 2).tolist() == [True, False, False, False, False]
    assert H.admit(el, em, o, ts, None, None, None).tolist() == [True] * 5            # everything off
    assert H.admit(el, em, o, ts, None, 0.4, None).tolist() == [True, True, True, False, True]    # NaN passes only when its threshold is off
    # theta3: abs(o - 1) <= theta3, one-sided rows exempt, a NaN offset of a two-sided row fails
    assert H.admit([1, 1, 1, 1], [1, 1, 1, 1], [3, NAN, NAN, 1], [1, 1, 0, 0], 0.5, 0.5, 2).tolist() == [True, False, True, True]
    assert H.admit([1], [1], [NAN], [1], 0.5, 0.5, None).tolist() == [True]
    assert H.admit([1, 1], [1, 1], [0, 2], [1, 1], 0, 0, 0).tolist() == [False, False]
    assert H.admit([1, 1], [1, 1], [1, 2], [1, 1], 0, 0, 0).tolist() == [True, False]


def test_percentile_grid():
    g = H.percentile_grid(list(range(101)) + [NAN])
    assert g[0] is None and g[1:] == [float(x) for x in range(10, 100, 10)]
    assert H.percentile_grid([0.5] * 7) == [None, 0.5]                                 # equal values merged
    assert H.percentile_grid([NAN, NAN]) == [None]


def test_fit_picks_best_and_breaks_ties():
    rng = np.random.default_rng(0)
    n = 60
    el, em = rng.random(n), rng.random(n)
    o = rng.integers(0, 40, n).astype(float)
    ts = np.ones(n)
    truth = (el > 0.5) & (em > 0.4)
    def J(mask):                       # recall minus a small price per false admit
        return float((mask & truth).sum() - 0.5 * (mask & ~truth).sum())
    res = H.fit(el, em, o, ts, J)
    assert res["J"] >= J(H.admit(el, em, o, ts, None, None, None))
    assert res["admitted"] == int(H.admit(el, em, o, ts, res["theta1"], res["theta2"], res["theta3"]).sum())
    # a constant objective: every combination ties; the fewest admitted wins, then the largest theta1, theta2, the smallest theta3
    res0 = H.fit(el, em, o, ts, lambda m: 0.0)
    g1, g2 = H.percentile_grid(el), H.percentile_grid(em)
    assert res0["theta1"] == g1[-1] and res0["theta2"] == g2[-1] and res0["theta3"] == 0
    assert res0["admitted"] == int(H.admit(el, em, o, ts, g1[-1], g2[-1], 0).sum())
    # off is the least strict: with an objective that rewards admitting everything and nothing else, all three are off
    res1 = H.fit(el, em, o, ts, lambda m: float(m.sum()))
    assert (res1["theta1"], res1["theta2"], res1["theta3"]) == (None, None, None)


def test_thresholds_roundtrip():
    res = dict(theta1=0.25, theta2=None, theta3=None, o0=1)
    t = H.thresholds_json(res)
    assert json.loads(t)["theta2"] == "off"
    assert H.load_thresholds(t) == (0.25, None, None)


def test_cli(tmp_path, capsys):
    p = tmp_path / "r.tsv"
    p.write_text("row_id\tC7_end_low\tS3_end_match\tS1_o\tS18_two_sided\na\t0.5\t0.5\t1\t1\nb\t0.1\t0.5\t1\t1\nc\t\t0.5\t\t0\n")
    t = tmp_path / "t.json"
    t.write_text(json.dumps(dict(theta1=0.3, theta2=0.3, theta3=1, o0=1)))
    assert H.main(["apply", "--rows", str(p), "--thresholds", str(t)]) == 0
    assert capsys.readouterr().out.split() == ["a", "1", "b", "0", "c", "0"]
    assert H.main(["grid", "--rows", str(p)]) == 0
    assert json.loads(capsys.readouterr().out)["theta3"] == [0, 1, 2, 3, 5, 8, 20, None]
