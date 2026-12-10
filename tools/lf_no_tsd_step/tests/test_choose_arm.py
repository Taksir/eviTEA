import json
from decimal import Decimal

import pytest

import choose_arm as C
import lf_report as R


def world(n_a=6, n_b=6):
    """Split A and split B each hold n labelled rows (half y1) plus one middle row. Returns (level_of, roles)."""
    level_of, roles = {}, []
    for outer, n, fold in (("splitA", n_a, "Chr1"), ("splitB", n_b, "G1")):
        for i in range(n):
            rid = f"{outer}{i}"
            level_of[rid] = "y1" if i % 2 == 0 else "y0"
            roles.append(dict(outer=outer, fold=fold, row_id=rid, role="test"))
        level_of[f"{outer}m"] = "middle"
        roles.append(dict(outer=outer, fold=fold, row_id=f"{outer}m", role="test"))
        roles.append(dict(outer=outer, fold=fold, row_id=f"{outer}tr", role="train"))
        level_of[f"{outer}tr"] = "y1"
    return level_of, roles


def dec(level_of, roles, admit_ids, middle_admit=0):
    d = {}
    for ro in roles:
        if ro["role"] == "test":
            d[(ro["outer"], ro["fold"], ro["row_id"])] = int(ro["row_id"] in admit_ids or (level_of[ro["row_id"]] == "middle" and middle_admit))
    return d


def test_m_value_rounds_half_up():
    assert C.m_value(0.5, 0.5001) == Decimal("0.5001")                      # mean exactly .50005 in decimal: the half goes up
    assert C.m_value(0.5, 0.5) == Decimal("0.5000")
    assert C.m_value(0.25, 0.25) == Decimal("0.2500")


def test_gap_exactly_point_01_gives_cnn_and_point_0099_lgbm():
    assert C.choose(Decimal("0.5000"), Decimal("0.5100"))[0] == "cnn"
    assert C.choose(Decimal("0.5000"), Decimal("0.5099"))[0] == "lgbm"
    assert C.choose(Decimal("0.5000"), Decimal("0.5000"))[0] == "lgbm"       # a tie
    assert C.choose(Decimal("0.6000"), Decimal("0.5000"))[0] == "lgbm"


def test_counts_p_r_f1():
    lv, roles = world()
    d = dec(lv, roles, {"splitA0", "splitA2", "splitA1"})                    # two y1, one y0 admitted of 3 y1 and 3 y0
    c = C.split_counts(lv, roles, d, "splitA")
    assert c == dict(labelled_rows=6, labelled_y1=3, admitted=3, tp=2)
    p, r, f = C.f1_of(c)
    assert (p, r) == (2 / 3, 2 / 3) and f == pytest.approx(2 / 3)


def test_middle_rows_do_not_change_m():
    lv, roles = world()
    a = dec(lv, roles, {"splitA0", "splitB0"})
    b = dec(lv, roles, {"splitA0", "splitB0"}, middle_admit=1)
    t1, m1 = C.run(lv, roles, {"x": a})
    t2, m2 = C.run(lv, roles, {"x": b})
    assert m1 == m2 and t1 == t2


def test_arm_without_labelled_admission_gets_f1_zero():
    lv, roles = world()
    t, m = C.run(lv, roles, {"x": dec(lv, roles, set(), middle_admit=1)})
    assert all(r["F1"] == 0.0 for r in t) and m["x"] == Decimal("0.0000")


def test_missing_decision_stops():
    lv, roles = world()
    d = dec(lv, roles, {"splitA0"})
    d.pop(("splitA", "Chr1", "splitA3"))
    with pytest.raises(SystemExit):
        C.split_counts(lv, roles, d, "splitA")


def test_main_writes_choice(tmp_path):
    lv, roles = world()
    R.write_tsv(tmp_path / "roles.tsv", ["outer", "fold", "row_id", "species", "sample", "role", "inner_fold"], roles)
    rows = [dict(row_id=k, level=v, species="SP", sample="S", gate=1, in_scope=1, truth_ids="", truth_called="", bL=1, bR=1, set="a",
                 check=1, e=0.1, cluster="1", scan="first", run="R", chrom="c", cluster_uid="u", n_members=1, track="x") for k, v in lv.items()]
    cols = list(rows[0])
    R.write_tsv(tmp_path / "rows.tsv", cols, rows)
    good = {"splitA0", "splitA2", "splitA4", "splitB0", "splitB2", "splitB4"}
    bad = {"splitA1", "splitB1"}
    for name, ids in (("lgbm", bad), ("cnn", good)):
        d = dec(lv, roles, ids)
        R.write_tsv(tmp_path / f"d_{name}.tsv", ["outer", "fold", "row_id", "species", "sample", "score", "admit", "threshold"],
                    [dict(outer=k[0], fold=k[1], row_id=k[2], species="SP", sample="S", score=0.5, admit=v, threshold=0.5) for k, v in d.items()])
    rc = C.main(["--lgbm", str(tmp_path / "d_lgbm.tsv"), "--cnn", str(tmp_path / "d_cnn.tsv"), "--folds", str(tmp_path / "roles.tsv"),
                 "--rows", str(tmp_path / "rows.tsv"), "--expect-a", "6", "--out", str(tmp_path / "o")])
    ch = json.loads((tmp_path / "o" / "choice.json").read_text())
    assert rc == 0 and ch["chosen"] == "cnn" and ch["labelled_rows"] == dict(splitA=6, splitB=6)
    assert len(ch["sha256"]["lgbm"]) == 64
    with pytest.raises(SystemExit):                                          # split A must give the expected count
        C.main(["--lgbm", str(tmp_path / "d_lgbm.tsv"), "--cnn", str(tmp_path / "d_cnn.tsv"), "--folds", str(tmp_path / "roles.tsv"),
                "--rows", str(tmp_path / "rows.tsv"), "--expect-a", "261", "--out", str(tmp_path / "o2")])
