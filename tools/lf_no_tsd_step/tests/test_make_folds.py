import json

import pytest

import make_folds as M


def row(i, species="A. thaliana", sample="Cvi-0", chrom="Chr1", bL=1000, cl=1, gate=1, level="y1", truth="", run="r"):
    return dict(row_id=f"id{i}", species=species, sample=sample, run=run, scan="first", chrom=chrom, bL=bL, cluster_uid=f"{run}:first:{cl}",
                gate=gate, level=level, truth_ids=truth)


def cvi_rows():
    """Cluster 1: 3 gate rows on Chr1 (bL 1000, 1300, 9000). Cluster 2: 2 gate rows on Chr2, one non-gate member within 500 bp of cluster 1's
    1000 (so clusters 1 and 3 join). Cluster 4 and 5: one gate row each, 4 and 5 share a truth site. Cluster 6: one gate row, alone."""
    return [row(1, bL=1000, cl=1), row(2, bL=1300, cl=1), row(3, bL=9000, cl=1, level="already_called"),
            row(4, chrom="Chr2", bL=500, cl=2), row(5, chrom="Chr2", bL=40000, cl=2),
            row(6, chrom="Chr1", bL=1400, cl=3, gate=0),
            row(7, chrom="Chr3", bL=100, cl=4, truth="T1"), row(8, chrom="Chr4", bL=100, cl=5, truth="T1"),
            row(9, chrom="Chr5", bL=700, cl=6)]


def test_groups_by_distance_and_truth():
    gi = M.build_groups(cvi_rows())
    of = gi["of"]
    assert of["r:first:1"] == of["r:first:3"]                      # members within 500 bp
    assert of["r:first:4"] == of["r:first:5"]                      # a shared truth site
    assert len({of["r:first:1"], of["r:first:2"], of["r:first:4"], of["r:first:6"]}) == 4
    assert [gi["groups"][g]["lowest"] for g in sorted(gi["groups"])] == [1, 2, 4, 6]


def test_rank_ties_go_to_the_smaller_cluster_number():
    gi = M.build_groups(cvi_rows())
    counts = {1: 3, 2: 2, 3: 1, 4: 1}
    assert M.rank_groups(counts, gi["groups"]) == [1, 2, 3, 4]
    assert M.rank_groups({1: 1, 2: 1, 3: 1, 4: 1}, gi["groups"]) == [1, 2, 3, 4]
    assert M.rank_groups({4: 2, 3: 2, 2: 2, 1: 1}, gi["groups"]) == [2, 3, 4, 1]


def test_split_a_and_b_and_loso_and_final():
    rows = cvi_rows() + [row(20, species="D. mel", sample="f", chrom="2L", bL=10, cl=1, run="f", level="already_called"),
                         row(21, species="S. cer", sample="y", chrom="I", bL=10, cl=1, gate=0, run="y")]
    res = M.make_folds(rows, chroms=["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"])
    R = res["roles"]
    sel = lambda outer, fold: {r["row_id"]: r for r in R if r["outer"] == outer and r["fold"] == fold}      # noqa: E731
    # split A: fold Chr1 tests the three Chr1 gate rows and trains on the rest, with one inner fold per training chromosome
    a = sel("splitA", "Chr1")
    assert {k for k, v in a.items() if v["role"] == "test"} == {"id1", "id2", "id3"}
    assert a["id4"]["role"] == "train" and a["id4"]["inner_fold"] == "Chr2"
    assert "id20" not in a and "id6" not in a                                  # only Cvi-0 gate rows
    # split B: group 1 (clusters 1, 3) has 3 gate rows -> G1. The non-gate member of cluster 3 sits at Chr1:1400
    g1 = sel("splitB", "G1")
    assert {k for k, v in g1.items() if v["role"] == "test"} == {"id1", "id2", "id3"}
    assert all(v["role"] == "train" for k, v in g1.items() if k not in ("id1", "id2", "id3"))
    assert [f["fold"] for f in res["summary"]["folds"] if f["outer"] == "splitB"] == ["G1", "G2", "G3", "G4"]
    g2 = sel("splitB", "G2")                                                   # group of cluster 2 (2 gate rows)
    assert {k for k, v in g2.items() if v["role"] == "test"} == {"id4", "id5"}
    # a gate row within 500 bp of a test-group member is dropped: group 3 has cluster 4/5 (2 rows), tests Chr3 and Chr4 rows
    # loso: the yeast fold has no candidates
    assert "S. cer" in res["summary"]["no_candidates"]
    lo = sel("loso", "D. mel")
    assert lo["id20"]["role"] == "test" and lo["id1"]["role"] == "train" and lo["id1"]["inner_fold"] == "A. thaliana"
    assert sel("loso", "S. cer") and all(v["role"] == "train" for v in sel("loso", "S. cer").values())
    # final: all gate rows train, one species per inner fold
    fin = sel("final", "all")
    assert set(fin) == {f"id{i}" for i in (1, 2, 3, 4, 5, 7, 8, 9, 20)} and fin["id20"]["inner_fold"] == "D. mel"


def test_split_b_drops_rows_near_the_test_group_and_inner_roundrobin():
    # group X = cluster 1 (rows at 1000 and 1100), group Y = cluster 2 on the same chromosome at 1450 (gate): within 500 bp of X -> joins X.
    # So build a case where a different group is near only through a non-member: cluster 3 gate row at 1900 is 800 from 1100 (not near).
    rows = [row(1, bL=1000, cl=1), row(2, bL=1100, cl=1), row(3, bL=1900, cl=3), row(4, chrom="Chr2", bL=10, cl=5), row(5, chrom="Chr2", bL=5000, cl=6),
            row(6, chrom="Chr3", bL=10, cl=7), row(7, chrom="Chr4", bL=10, cl=8), row(8, chrom="Chr5", bL=10, cl=9),
            row(9, chrom="Chr1", bL=1300, cl=2, gate=1)]
    res = M.make_folds(rows, chroms=["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"])
    g = {r["row_id"]: r for r in res["roles"] if r["outer"] == "splitB" and r["fold"] == "G1"}
    # clusters 1, 2 and 3 form chain 1000-1100-1300-... : 1300 within 500 of 1100 joins cluster 2; 1900 is 600 from 1300 -> separate
    assert {k for k, v in g.items() if v["role"] == "test"} == {"id1", "id2", "id9"}
    assert g["id3"]["role"] == "train"
    inner = {v["inner_fold"] for v in g.values() if v["role"] == "train"}
    assert inner <= {"1", "2", "3", "4", "5"} and len(inner) >= 3               # round-robin over the training groups


def test_chain_of_clusters_is_one_group_so_the_drop_guard_never_fires():
    # Members within 500 bp share a group, so a gate row near a test-group member is always in that group. The drop rule of section 10 is
    # then a guard that never fires with this group definition; it stays in make_folds for the case of a changed definition.
    rows = [row(1, bL=1000, cl=1), row(2, bL=1400, cl=2, gate=0), row(3, bL=1800, cl=3)]
    res = M.make_folds(rows, chroms=["Chr1"])
    g = {r["row_id"]: r["role"] for r in res["roles"] if r["outer"] == "splitB" and r["fold"] == "G1"}
    assert g == {"id1": "test", "id3": "test"}                                  # chain of three clusters: one group


def test_read_rows_and_cli(tmp_path):
    import gzip
    cols = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "cluster_uid", "gate", "level", "truth_ids"]
    p = tmp_path / "a.rows.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in cvi_rows():
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    out = tmp_path / "out"
    assert M.main(["--rows", str(p), "--out", str(out)]) == 0
    assert (out / "fold_roles.tsv").read_text().startswith("outer\tfold\trow_id")
    assert json.loads((out / "folds.json").read_text())["folds"]
    with pytest.raises(ValueError):
        M.read_rows([p, p])
