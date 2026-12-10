import builtins
import json
from types import SimpleNamespace

import numpy as np
import pytest

import lf_common as L
import lf_report as R
import sealed_subsets as SS
from conftest import build_world

NOTE = """| Class | TSD expected | Basis | Check status |
|---|---|---|---|
| LINE (R2, RTE) | variable | Wicker | Verified (screenshot read). |
| Helitron | none | Wicker | Verified (figure and abstract). |
| Crypton | none | Wicker | Verified (screenshot read). |
| DIRS (also Ngaro, VIPER) | none | Wicker | Verified (screenshot read). |
| Telomeric retroTEs (HeT-A, TART, TAHRE) | none | general knowledge | Unverified. |
| R1 | none or small target-site change | general knowledge | Unverified. |
"""


def test_no_tsd_classes_from_note():
    names = SS.no_tsd_names(NOTE)
    assert {"helitron", "crypton", "dirs", "ngaro", "viper"} <= names and "line" not in names and "tart" not in names and "r1" not in names
    assert SS.is_no_tsd("Helitron", names) and SS.is_no_tsd("RC/Helitron", names) and SS.is_no_tsd("LTR/DIRS", names)
    assert not SS.is_no_tsd("LINE/L1", names) and not SS.is_no_tsd("unverified", names) and not SS.is_no_tsd("variable", names)
    assert not SS.is_no_tsd("RC/Helitron?", names)                      # the stand-alone Z. tritici row is not in a no-TSD total


def test_q_is_capped_and_rounds_halves_up():
    assert SS.n_rows_for(500, 100) == (1.0, 316)
    assert SS.n_rows_for(100, 100) == (1.0, 316)
    assert SS.n_rows_for(1, 632)[1] == 1                                # 316 / 632 = .5 -> 1
    assert SS.n_rows_for(1, 633)[1] == 0                                # just below .5
    assert SS.n_rows_for(50, 100) == (0.5, 158)
    with pytest.raises(SystemExit):
        SS.n_rows_for(5, 0)


def test_500_bp_is_not_far_and_501_is_far(tmp_path):
    pts = SS.Points([("Chr1", 10_000, 10_000), ("Chr1", 50_000, 50_100)])
    sealed = {"Sha": [dict(accession="Sha", site_id=s, chrom="Chr1", start=a, end=a, cls="Helitron")
                      for s, a in (("a", 10_500), ("b", 10_501), ("c", 9_500), ("d", 9_499), ("e", 50_600), ("f", 50_601), ("g", 30_000))]}
    got = {r["site_id"] for r in SS.far(sealed, {}, pts, {"helitron"})}
    assert got == {"b", "d", "f", "g"}
    r = SS.far(sealed, {}, pts, {"helitron"})[0]
    assert r["no_tsd"] == 1 and r["accession"] == "Sha"


def test_far_respects_contigs_and_mask(tmp_path):
    (tmp_path / "m.bed").write_text("Chr1\t90000\t95000\n")
    pts = SS.Points([("Chr1", 10, 10)])
    sites = [dict(accession="Sha", site_id=s, chrom=c, start=p, end=p, cls="LINE") for s, c, p in
             (("in", "Chr1", 20_000), ("masked", "Chr1", 91_000), ("chrM", "ChrM", 100), ("chr5", "Chr5", 100))]
    got = SS.far({"Sha": sites}, {"Sha": str(tmp_path / "m.bed")}, pts, {"helitron"})
    assert {r["site_id"] for r in got} == {"in", "chr5"} and all(r["no_tsd"] == 0 for r in got)


def test_cvi0_points(tmp_path):
    truth = [dict(species="A. thaliana", sample="Cvi-0", chrom="Chr1", start=5, end=9, in_scope=1, **{"class": "Helitron"}),
             dict(species="A. thaliana", sample="Cvi-0", chrom="Chr1", start=500, end=500, in_scope=0, **{"class": "Helitron"})]
    rows = [dict(species="A. thaliana", sample="Cvi-0", set="a", chrom="Chr2", bL=7, in_scope=0, check=0),
            dict(species="A. thaliana", sample="Cvi-0", set="b", chrom="Chr2", bL=8, in_scope=1, check="1"),
            dict(species="A. thaliana", sample="Cvi-0", set="b", chrom="Chr2", bL=9, in_scope=1, check="0"),
            dict(species="A. thaliana", sample="Cvi-0", set="b", chrom="Chr2", bL=10, in_scope=0, check="1")]
    assert SS.cvi0_points(truth, rows) == [("Chr1", 5, 9, "truth"), ("Chr2", 7, 7, "set_a"), ("Chr2", 8, 8, "set_b_check1")]


def test_far_command_never_opens_a_run_folder(tmp_path, monkeypatch):
    names = []
    real = builtins.open

    def spy(p, *a, **k):
        names.append(str(p))
        return real(p, *a, **k)

    (tmp_path / "note.md").write_text(NOTE)
    R.write_tsv(tmp_path / "truth_sha.tsv", ["chrom", "start", "end", "site_id", "class"],
                [dict(chrom="Chr1", start=100_000, end=100_000, site_id="s1", **{"class": "Helitron"})])
    R.write_tsv(tmp_path / "ct.tsv", ["sample", "species", "chrom", "start", "end", "site_id", "class", "called", "in_scope"],
                [dict(sample="Cvi-0", species="A. thaliana", chrom="Chr1", start=10, end=10, site_id="c1", **{"class": "Helitron"}, called=0, in_scope=1)])
    R.write_tsv(tmp_path / "rows.tsv", ["row_id", "species", "sample", "bL", "gate", "set", "chrom", "check", "in_scope"],
                [dict(row_id="r", species="A. thaliana", sample="Cvi-0", bL=3, gate=1, set="a", chrom="Chr1", check=1, in_scope=1)])
    monkeypatch.setattr(builtins, "open", spy)
    a = SimpleNamespace(tsd_note=str(tmp_path / "note.md"), cvi_truth=str(tmp_path / "ct.tsv"), cvi_rows=[str(tmp_path / "rows.tsv")],
                        truth=[f"Sha={tmp_path / 'truth_sha.tsv'}"], mask=[], contigs=SS.SCORED, gate_rows=316, out=str(tmp_path / "o"))
    c = SS.run_far(a)
    monkeypatch.undo()
    assert c["N"] == 1 and c["N_cvi"] == 1 and c["n_rows"] == 316 and not any("run_off" in n for n in names)
    assert json.loads((tmp_path / "o" / "far_counts.json").read_text())["far_sites"] == {"Sha": 1}
    assert "WARNING" in (tmp_path / "o" / "far.md").read_text()                # N < 100


class M:
    def __init__(self, chrom, bL):
        self.chrom, self.bL = chrom, bL


def test_draw_is_reproducible_and_depends_on_cluster_order():
    cl = [("a", [M("Chr1", i) for i in range(250)]), ("b", [M("Chr2", i) for i in range(300)])]
    a, b = SS.sample_members(cl), SS.sample_members(cl)
    assert [[m.bL for m in x] for x in a] == [[m.bL for m in x] for x in b] and [len(x) for x in a] == [200, 200]
    r = SS.sample_members(cl[::-1])
    assert [m.bL for m in r[1]] != [m.bL for m in a[0]] or [m.bL for m in r[0]] != [m.bL for m in a[1]]


def test_cluster_with_exactly_200_members_is_not_sampled_and_draws_nothing():
    small = ("s", [M("Chr1", i) for i in range(200)])
    big = ("b", [M("Chr1", i) for i in range(250)])
    with_small = SS.sample_members([small, big])
    without = SS.sample_members([big])
    assert len(with_small[0]) == 200 and [m.bL for m in with_small[1]] == [m.bL for m in without[0]]


def ends(*kmers):
    return frozenset(kmers)


def test_median_at_exactly_half_matches():
    assert SS.judge([0.5, 0.5, 0.5]) == (0.5, "matched")
    assert SS.judge([0.49, 0.5, 0.2])[1] == "not matched"
    assert SS.judge([]) == (None, "not judged")


def test_best_high_equals_brute_force_and_uses_one_end_rule():
    r = np.random.default_rng(3)
    alphabet = [f"k{i}" for i in range(60)]
    mk = lambda: ends(*r.choice(alphabet, 10, replace=False))  # noqa: E731
    pool = [(mk(), mk()) for _ in range(30)] + [(mk(), None), (None, mk()), (None, None)]
    idx = SS.EndIndex(pool)
    for _ in range(15):
        q = (mk(), mk()) if r.random() < 0.7 else (mk(), None)
        brute = max(L.end_scores(q, p)[1] for p in pool if p[0] or p[1])
        assert idx.best_high(q) == pytest.approx(brute)
    assert idx.best_high((None, None)) is None
    one = idx.best_high((ends(*alphabet[:10]), None))                       # the one-end rule: highest s against any end
    assert one == pytest.approx(max(L.end_scores((ends(*alphabet[:10]), None), p)[1] for p in pool if p[0] or p[1]))
    assert SS.EndIndex([(None, None)]).best_high((ends("a"), ends("b"))) is None


def test_newends_end_to_end_on_the_toy_world(tmp_path):
    w = build_world(tmp_path / "w")
    d = w["dir"]
    import make_folds as MF
    from conftest import write_tsv
    # Cvi-0 side: the toy world itself, with a row table that has a gate row in cluster 1 of the first scan
    rows = [dict(row_id="r1", species="A. thaliana", sample="S1", run="R1", scan="first", chrom="chr1", bL=1000, bR=999, cluster="1",
                 cluster_uid="R1:first:1", set="a", check=1, e=0.1, gate=1, in_scope=1, level="y0", truth_ids="", truth_called="", truth_classes="",
                 assembly_near="")]
    cols = list(rows[0])
    write_tsv(tmp_path / "rows.tsv", cols, rows)
    a = SimpleNamespace(sealed_manifest=str(d / "manifest.tsv"), cvi_manifest=str(d / "manifest.tsv"), cvi_rows=[str(tmp_path / "rows.tsv")],
                        cvi_sample="S1", seed=SS.SEED_NEWENDS, out=str(tmp_path / "o"))
    out = SS.run_newends(a)
    assert {r["status"] for r in out} <= {"matched", "not matched", "not judged"} and len(out) == 3
    # the same toy world on both sides: cluster 1 shares its core with itself, so it matches
    c1 = next(r for r in out if r["cluster"] == "1")
    assert c1["status"] == "matched" and c1["median"] >= 0.5
    assert (tmp_path / "o" / "newends_clusters.tsv").read_text().startswith("accession\trun\tscan\tcluster")
