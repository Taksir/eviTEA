import gzip
import json
import math

import numpy as np
import pytest

import build_features as B
import lf_common as L
from conftest import rnd, build_world

CL = B.CL


def member(lseg, rseg, bL=100, bR=99, o=1, two=1):
    m = B.Member()
    m.lseg, m.rseg, m.bL, m.bR, m.o, m.two = lseg, rseg, bL, bR, o, two
    m.lseg_len, m.rseg_len = len(lseg), len(rseg)
    m.rep, m.seg_reject, m.chrom = 0.1, "", "c"
    return m


def test_feature_name_lists():
    assert len(L.CLUSTER_FEATURES) == 36 and len(L.SITE_FEATURES) == 18 and len(L.FEATURE_COLUMNS) == 54
    assert len(set(L.FEATURE_COLUMNS)) == 54


def test_clean_readings_two_sided_overlap():
    ref = "A" * 90 + "GATC" + "T" * 100
    # bR = 92, bL = 94, o = 2: overlap ref[92:94] = "TC"
    m = member("LLLL", "RRRR", bL=94, bR=92, o=2)
    got = B.clean_readings(m, ref)
    assert got == [("TCLLLL", "RRRR"), ("CLLLL", "RRRRT"), ("LLLL", "RRRRTC")]
    assert B.clean_readings(member("LL", "RR", bL=94, bR=92, o=9), ref) == [("LL", "RR")]       # o over 3: one reading
    one = B.clean_readings(member("LL", "RR", bL=94, bR=None, o=None, two=0), ref)
    assert one == [("LL", "RR"), (ref[93] + "LL", "RR")]


def test_s2_at_flag_and_s8_helend():
    ref = "C" * 50 + "AT" + "C" * 50
    m = member("LL", "RR", bL=51, bR=51, o=0)                   # q = bR = 51: ref[50]='A', ref[51]='T'
    assert B.at_flag(m, ref) == 1.0
    m2 = member("LL", "RR", bL=60, bR=60, o=0)
    assert B.at_flag(m2, ref) == 0.0
    assert math.isnan(B.at_flag(member("LL", "RR", two=0, bR=None, o=None), ref))
    # a Helitron-like end: B starts with TC, E ends with CTAG
    assert B.helend_flag([("TCAAAA", "GGGGCTAG")]) == 1.0
    assert B.helend_flag([("AAAAAA", "GGGGGGGG")]) == 0.0


def test_site_features_bounds(tmp_path):
    w = build_world(tmp_path)
    ref = w["refs"]["chr1"]
    p, _, ls, rs = w["sites"][0]
    m = member(ls, rs, bL=1000, bR=999, o=1)
    f = B.site_features(m, ref)
    assert set(f) == set(L.SITE_FEATURES)
    assert f["S9_lseg_len"] == len(ls) and f["S10_rseg_len"] == len(rs) and f["S18_two_sided"] == 1.0
    assert f["S1_o"] == 1.0 and f["S11_closed"] in (0.0, 1.0)


def test_identity_c22_equals_feat_c():
    r = np.random.default_rng(3)
    base = rnd(300, 11)
    for n in (12, 80, 90):                         # 90 members: 4005 pairs, over the 3000-pair cap
        segs = []
        for i in range(n):
            s = list(base)
            for _ in range(10):
                s[int(r.integers(0, len(s)))] = "ACGT"[int(r.integers(0, 4))]
            segs.append(["".join(s)])
        ours = B.identity_features("u", segs)
        c, pairs, used = CL.feat_c(segs) if hasattr(CL, "feat_c") else (None, None, None)
        assert ours["C22_c"] == pytest.approx(c, abs=1e-12)


def test_ref31_pass():
    ref = rnd(500, 5)
    inside = ref[100:160]
    outside = rnd(60, 99)
    ms = [member(inside, outside), member(outside, outside)]
    B.ref31_pass(ms, {"c": ref})
    assert ms[0].feat["S17_ref31"] == pytest.approx(0.5)     # half the segments' distinct 31-mers are in the reference
    assert ms[1].feat["S17_ref31"] == 0.0


def test_scope_and_labels():
    sc = dict(contigs={"chr1", "chr2"}, include=None, mask={"chr2": (np.array([2900]), np.array([3100]))})
    assert B.in_scope(sc, "chr1", 10) and not B.in_scope(sc, "chr2", 3000) and not B.in_scope(sc, "chrX", 10)
    sc2 = dict(contigs=None, include={"chr1": (np.array([100]), np.array([200]))}, mask=None)
    assert B.in_scope(sc2, "chr1", 150) and not B.in_scope(sc2, "chr1", 250) and not B.in_scope(sc2, "chr2", 150)
    T = B.Sites([dict(chrom="c", start="1000", end="1000", site_id="a", **{"class": "h"}, called="0"),
                 dict(chrom="c", start="1400", end="1400", site_id="b", **{"class": "h"}, called="1")])
    A = B.Sites([dict(chrom="c", start="5000", end="5000")])
    mk = lambda bL: member("L", "R", bL=bL)
    assert B.label_levels(mk(1000), T, A)["level"] == "y1"
    assert B.label_levels(mk(1450), T, A)["level"] == "y1"                   # a is 450 bp away and uncalled
    Tb = B.Sites([dict(chrom="c", start="1400", end="1400", site_id="b", **{"class": "h"}, called="1")])
    assert B.label_levels(mk(1450), Tb, A)["level"] == "already_called"
    assert B.label_levels(mk(5400), Tb, A)["level"] == "middle"               # assembly insertion at 5000, 400 bp away
    assert B.label_levels(mk(9000), Tb, A)["level"] == "y0"


def test_main_end_to_end_and_workers(tmp_path):
    w = build_world(tmp_path / "w")
    out1, out2 = tmp_path / "o1", tmp_path / "o2"
    assert B.main(["--manifest", str(w["dir"] / "manifest.tsv"), "--out", str(out1), "--workers", "1"]) == 0
    assert B.main(["--manifest", str(w["dir"] / "manifest.tsv"), "--out", str(out2), "--workers", "2"]) == 0
    import pyarrow.parquet as pq
    tab = pq.read_table(out1 / "A_thaliana.features.parquet").to_pydict()
    tab2 = pq.read_table(out2 / "A_thaliana.features.parquet").to_pydict()
    assert len(tab["row_id"]) == 7                       # 8 sites, one dup dropped
    for c in L.FEATURE_COLUMNS:
        assert c in tab
        a, b = tab[c], tab2[c]
        assert all((x == y) or (x != x and y != y) for x, y in zip(a, b)), c    # one worker and two workers agree
    rid = {r: i for i, r in enumerate(tab["row_id"])}
    g = lambda col, key: tab[col][rid[key]]
    k1, k2, k3, k5 = "S1|first|chr1|1000|1", "S1|first|chr1|2000|1", "S1|first|chr2|3000|1", "S1|first|chr1|4000|2"
    assert (g("set", k1), g("check", k1), g("in_scope", k1), g("gate", k1), g("level", k1)) == ("a", 1.0, 1, 1, "y1")
    assert (g("set", k2), g("check", k2), g("gate", k2), g("level", k2)) == ("a", 0.0, 0, "already_called")
    assert (g("set", k3), g("in_scope", k3), g("gate", k3)) == ("a", 0, 0)
    assert (g("set", k5), g("check", k5)) == ("b", 1.0)
    assert g("level", "S1|first|chr2|1500|3") == "middle" and g("level", "S1|first|chr2|3500|1") == "y0"
    assert g("n_members", k1) == 4 and g("C1_n_two", k1) == 3.0 and g("C2_n_one", k1) == 1.0
    assert g("C4_off01_share", k1) == pytest.approx(2 / 3) and g("S18_two_sided", "S1|first|chr2|3500|1") == 0.0
    qc = json.loads((out1 / "A_thaliana.qc.json").read_text())
    assert qc["gate_rows"] == 1 and qc["set_a"] == 3 and qc["set_b"] == 1 and qc["clusters"] == 3
    assert qc["c_vs_family_table"]["n"] >= 0 and qc["script_sha256"] and qc["lf_common_sha256"]
    with gzip.open(out1 / "A_thaliana.rows.tsv.gz", "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        assert head == B.META_COLUMNS and len(fh.readlines()) == 7


def test_manifest_rejects_two_values(tmp_path):
    m = tmp_path / "m.tsv"
    m.write_text("species\tsample\trun\treference\tplaces\tsegments\tfamily_table\nA\ts\tr1\ta.fa\tp\ts\tf\nA\ts\tr2\tb.fa\tp\ts\tf\n")
    with pytest.raises(ValueError):
        B.read_manifest(str(m))
