import json

import numpy as np
import pytest

import build_features as BF
import lf_report as R
import objective as O
import phase5_tables as PT
import score_arms as SA
import sealed_score as S
import sealed_subsets as SS
from toy import layer_rows, mkrow, truth_rows

SP = "A. thaliana"
META = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "check", "e",
        "in_scope", "gate", "level", "truth_ids", "truth_classes", "truth_called", "assembly_near"]


def world():
    """One accession S1 of A. thaliana: 12 current calls, truth at the first 4 of them and at 4 y1 rows, 8 gate rows (4 y1, 4 y0)."""
    layer = layer_rows(species=SP, n=12)
    truth = truth_rows([(f"C{k}", 500_000 + 10_000 * k, True) for k in range(4)] + [(f"T{i}", 100_000 + 5000 * i, False) for i in range(4)], species=SP)
    rows = [mkrow(i, "y1", sites=[(f"T{i}", False)], bL=100_000 + 5000 * i, species=SP) for i in range(4)]
    rows += [mkrow(i, "y0", bL=200_000 + 5000 * i, species=SP) for i in range(4, 8)]
    return layer, truth, rows


def write_world(d, extra_calls=0):
    layer, truth, rows = world()
    R.write_tsv(d / "rows.tsv", META, [dict(r, truth_classes="Helitron" if r["level"] == "y1" else "") for r in rows])
    R.write_tsv(d / "layer.tsv", list(layer[0]), layer)
    R.write_tsv(d / "truth.tsv", list(truth[0]), truth)
    R.write_tsv(d / "sizes.tsv", ["species", "sample", "chrom", "length", "scored"], [dict(species=SP, sample="S1", chrom="chr1", length=30_000_000, scored=1)])
    for a, f in (("hand", lambda r: r["level"] == "y1"), ("lgbm", lambda r: True)):
        R.write_tsv(d / f"dec_{a}.tsv", ["outer", "fold", "row_id", "admit"],
                    [dict(outer="sealed", fold="S1", row_id=r["row_id"], admit=int(f(r))) for r in rows])
    (d / "choice.json").write_text(json.dumps({"chosen": "lgbm"}))
    return layer, truth, rows


def common(d):
    return ["score", "--rows", str(d / "rows.tsv"), "--layer", str(d / "layer.tsv"), "--truth", str(d / "truth.tsv"), "--sizes", str(d / "sizes.tsv"),
            "--decisions", f"hand={d / 'dec_hand.tsv'}", f"lgbm={d / 'dec_lgbm.tsv'}", "--choice", str(d / "choice.json"), "--draws", "60",
            "--date", "2026-12-10", "--out", str(d / "out")]


# ------------------------------------------------------------------------------------------------ prepare
TRUTH_HEAD = "truth_id\tsrc\tchr\tstart\tend\tfamily\tLA\tTWD\tTWS\tRES\tREP\tDISP\tprimary\tfamilies\tasm_segments\thow"
FAM_TABLE = ("FlyBase_Family\tStructural_Class\tSubtype\n" "ATREP1\tHelitron\tunknown\n" "ATLINE1_1\tLINE\tL1\n")      # ATREP2, ATREP3: only the name rule


def prepare_inputs(d, setting="off"):
    R.write_tsv(d / "fam.tsv", ["chrom", "bL", "bR", "status"],
                [dict(chrom="Chr1", bL=1000, bR=995, status="ADDED"), dict(chrom="Chr1", bL=1020, bR=1015, status="NEAR_EVITEA"),
                 dict(chrom="Chr1", bL=900_000, bR=899_995, status="ADDED"), dict(chrom="Chr1", bL=50_000, bR=49_995, status="NOT_CALLED")])
    run = {c: "" for c in BF.MANIFEST_COLUMNS}
    run.update(sample="Sha", run="R1", family_table="fam.tsv", species=SP, setting=setting)
    R.write_tsv(d / "runs.tsv", BF.MANIFEST_COLUMNS + ["setting"], [run])
    # the real TRUTH.tsv layout of ath_truth_wga.py: no class column, end = start + 1
    (d / "TRUTH.tsv").write_text(TRUTH_HEAD + "\n" + "\n".join(
        f"{i}\tsrc\t{c}\t{p}\t{p + 1}\t{fam}\t" + "\t".join(["x"] * 8) for i, c, p, fam in
        (("S1", "Chr1", 1100, "ATREP1"), ("S2", "Chr1", 1150, "ATREP2"), ("S3", "Chr1", 700000, "ATLINE1_1"), ("S4", "Chr1", 5000, "ATREP3"))) + "\n")
    (d / "fams.tsv").write_text(FAM_TABLE)
    (d / "MASK.bed").write_text("Chr1\t0\t4000\nChr1\t6000\t800000\n")        # the SCORED windows: the site at 5000 lies outside them
    (d / "ref.fa").write_text(">Chr1\nACGT\n")
    (d / "asm.tsv").write_text("chrom\tstart\tend\tstatus\nChr1\t1000\t1050\tcalled\n")
    (d / "tmpl.tsv").write_text("sample\tsite_id\tchrom\tend\tstart\tclass\tcalled\n")
    return ["prepare", "--runs", str(d / "runs.tsv"), "--truth", f"Sha={d / 'TRUTH.tsv'}", "--mask", f"Sha={d / 'MASK.bed'}",
            "--species", f"Sha={SP}", "--reference", f"Sha={d / 'ref.fa'}", "--family-table", str(d / "fams.tsv"), "--out", str(d / "prep")]


def test_prepare_writes_truth_in_template_order_with_one_to_one_called_flags(tmp_path):
    args = prepare_inputs(tmp_path) + ["--truth-template", str(tmp_path / "tmpl.tsv")]
    assert S.main(args) == 0
    t = (tmp_path / "prep" / "truth_Sha.tsv").read_text().splitlines()
    assert t[0] == "sample\tsite_id\tchrom\tend\tstart\tclass\tcalled"
    rows = [dict(zip(t[0].split("\t"), x.split("\t"))) for x in t[1:]]
    called = {r["site_id"]: r["called"] for r in rows}
    # two current calls (1000, 1020) lie near two sites (1100, 1150): each call takes one site; S3 has a call 200 kb away: not near; S4 is in the mask
    assert called["S1"] == "1" and called["S2"] == "1" and called["S3"] == "0" and called["S4"] == "0"
    # the class follows the family (P2b rule: the family table, then the name rule), the point is start = end
    assert {r["site_id"]: r["class"] for r in rows} == {"S1": "Helitron", "S2": "Helitron", "S3": "LINE", "S4": "Helitron"}
    assert {r["site_id"]: (r["start"], r["end"]) for r in rows}["S1"] == ("1100", "1100")
    man = BF.read_manifest(str(tmp_path / "prep" / "manifest_sealed.tsv"))
    assert "A. thaliana" in man or man
    run = next(iter(man.values()))["runs"][0]
    assert run["scope_include"] == str((tmp_path / "MASK.bed").resolve()) and not run.get("scope_mask")      # MASK.bed is the scored region
    assert not (tmp_path / "prep" / "assembly_Sha.tsv").exists()
    assert (tmp_path / "prep" / "scope_contigs_Sha.txt").read_text().split() == ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
    assert "sha256" in (tmp_path / "prep" / "prepare.md").read_text()


def test_one_call_near_two_sites_gives_one_called():
    assert S.called_flags([("Chr1", 1000)], [("Chr1", 1100, 1100), ("Chr1", 1150, 1150)]).count(1) == 1


def test_prepare_refuses_a_run_that_is_not_off(tmp_path):
    args = prepare_inputs(tmp_path, setting="on")
    with pytest.raises(SystemExit, match="refused"):
        S.main(args)
    assert not (tmp_path / "prep").exists() or not (tmp_path / "prep" / "truth_Sha.tsv").exists()


def test_prepare_writes_the_assembly_list_when_given(tmp_path):
    args = prepare_inputs(tmp_path) + ["--assembly", f"Sha={tmp_path / 'asm.tsv'}"]
    S.main(args)
    a = (tmp_path / "prep" / "assembly_Sha.tsv").read_text().splitlines()
    assert a[0].split("\t")[0] == "sample" and a[1].split("\t")[0] == "Sha"
    assert BF.read_manifest(str(tmp_path / "prep" / "manifest_sealed.tsv"))


# ------------------------------------------------------------------------------------------------ tool files
def test_tool_readers(tmp_path):
    t = tmp_path / "t2.tsv"
    t.write_text("chrom\tstart\tend\tclassification\tsupport\nChr1\t10\t20\t1p1\t3\nChr1\t30\t40\t2p\t7\nChr1\t50\t60\t2m\t9\nChr1\t90\t70\t1p1\t5\n")
    assert S.read_tool_calls(str(t), "temp2") == [("Chr1", 10, 20), ("Chr1", 30, 40), ("Chr1", 70, 90)]
    assert S.read_tool_calls(str(t), "temp2_ge5") == [("Chr1", 30, 40), ("Chr1", 70, 90)]
    bed = tmp_path / "tf.bed"
    bed.write_text("Chr2\t100\t200\nChr2\t300\t400\n")
    assert S.read_tool_calls(str(bed), "teforest") == [("Chr2", 100, 200), ("Chr2", 300, 400)]
    with pytest.raises(SystemExit, match="class column"):
        t2 = tmp_path / "bad.tsv"
        t2.write_text("chrom\tstart\tend\nChr1\t1\t2\n")
        S.read_tool_calls(str(t2), "temp2")
    with pytest.raises(SystemExit, match="header"):
        S.read_tool_calls(str(bed), "temp2")
    with pytest.raises(SystemExit):
        S.read_tool_calls(str(bed), "nope")
    t3 = tmp_path / "t3.tsv"
    t3.write_text("chrom\tstart\tend\tkind\tn\nChr1\t10\t20\t1p1\t5\n")
    assert S.read_tool_calls(str(t3), "temp2_ge5", class_col="kind", support_col="n") == [("Chr1", 10, 20)]


TEMP2_HEAD = ("#Chr\tStart\tEnd\tTransposon:Start:End:Strand\tFrequency\tStrand\tType\tSupportReads\tUnspportReads\t5primeSupportReads\t"
              "3primeSupportReads\tTSD\tConfidenceForSomaticInsertion\t5splicSiteSupportReads\t3spiceSiteSupportReads")


def temp2_row(chrom, start, end, typ, sup):
    return "\t".join([chrom, str(start), str(end), "TE1:1:300:+", "0.9", "+", typ, str(sup), "0", "3", "2", "TTAA", "1", "0", "0"])


def test_temp2_reader_takes_the_hash_header_and_applies_the_g3_rule(tmp_path):
    t = tmp_path / "insertion.bed"
    t.write_text(TEMP2_HEAD + "\n" + "\n".join([
        temp2_row("Chr1", 100, 101, "singleton", 9), temp2_row("Chr1", 200, 201, "1p1", 2.5), temp2_row("Chr1", 300, 301, "2p", 5),
        temp2_row("Chr1", 400, 401, "1p2", 7), temp2_row("Chr1", 500, 501, "1p1", 7), temp2_row("Chr2", 600, 601, "2p", 4.9)]) + "\n")
    assert S.read_tool_calls(str(t), "temp2") == [("Chr1", 200, 201), ("Chr1", 300, 301), ("Chr1", 500, 501), ("Chr2", 600, 601)]
    assert S.read_tool_calls(str(t), "temp2_ge5") == [("Chr1", 300, 301), ("Chr1", 500, 501)]       # 5 counts, 4.9 and 2.5 do not
    # the same file with a space-separated header (as it is printed) and tab-separated rows
    t2 = tmp_path / "space_head.bed"
    t2.write_text(TEMP2_HEAD.replace("\t", " ") + "\n" + temp2_row("Chr1", 200, 201, "1p1", 2.5) + "\n")
    assert S.read_tool_calls(str(t2), "temp2") == [("Chr1", 200, 201)]
    # a header with no class column stops with a message that names it
    t3 = tmp_path / "nohead.bed"
    t3.write_text("#Chr\tStart\tEnd\nChr1\t1\t2\n")
    with pytest.raises(SystemExit, match="class column"):
        S.read_tool_calls(str(t3), "temp2")
    # an empty file, and a file with only the header
    (tmp_path / "e.bed").write_text("")
    assert S.read_tool_calls(str(tmp_path / "e.bed"), "temp2") == []
    (tmp_path / "h.bed").write_text(TEMP2_HEAD + "\n")
    assert S.read_tool_calls(str(tmp_path / "h.bed"), "temp2") == []


def test_teforest_bed_with_and_without_hash_lines(tmp_path):
    b = tmp_path / "tf.bed"
    b.write_text("Chr2\t100\t200\n#note\nChr2\t300\t400\n")
    assert S.read_tool_calls(str(b), "teforest") == [("Chr2", 100, 200), ("Chr2", 300, 400)]
    h = tmp_path / "tf2.bed"
    h.write_text("#chrom\tstart\tend\tname\nChr2\t100\t200\tx\n")
    assert S.read_tool_calls(str(h), "teforest") == [("Chr2", 100, 200)]


def test_scope_filter_uses_the_midpoint(tmp_path):
    (tmp_path / "m.bed").write_text("Chr1\t100\t200\n")
    import lf_common as L

    sc = dict(contigs={"Chr1"}, include=None, mask=L.read_bed(str(tmp_path / "m.bed")))
    got = S.scope_filter([("Chr1", 0, 150), ("Chr1", 0, 400), ("Chr2", 0, 10)], sc)
    assert got == [("Chr1", 0, 150), ("Chr1", 0, 400)]          # midpoints 75 and 200 lie outside the masked window [100, 200)
    assert S.scope_filter([("Chr1", 120, 160)], sc) == []


# ------------------------------------------------------------------------------------------------ Far
def test_far_call_is_more_than_500_bp_from_every_point():
    pts = SS.Points([("Chr1", 1000, 1000), ("Chr1", 5000, 5100)])
    assert not S.far_call(("Chr1", 1500), pts)          # 500 bp: not far
    assert S.far_call(("Chr1", 1501), pts)
    assert not S.far_call(("Chr1", 4500, 4600), pts)    # midpoint 4550, 450 from 5000
    assert S.far_call(("Chr1", 3000, 3010), pts)
    assert S.far_call(("Chr2", 1000), pts)              # no point on that chromosome


def test_far_cut_filters_sites_and_calls_and_keeps_the_rest():
    layer, truth, rows = world()
    u = SA.Unit("u", SP, layer, truth, {"S1"}, [])
    far_sites = {("S1", "chr1", 100_000, 100_000), ("S1", "chr1", 500_000, 500_000)}
    pts = SS.Points([("chr1", 500_000, 500_000)])
    cut = S.far_cut(u, far_sites, pts)
    assert u.n_sites == 8 and cut.n_sites == 2
    assert len(u.base["S1"]) == 12 and len(cut.base["S1"]) == 11       # the call at 500000 is within 500 bp of the point
    assert cut.name == "u" and u.n_sites == 8


# ------------------------------------------------------------------------------------------------ lines and differences
def test_arm_rows_equal_score_arms_score_unit(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    assert S.main(common(tmp_path)) == 0
    out = (tmp_path / "out" / "P7_SEALED_2026-12-10.tsv").read_text().splitlines()
    head = out[0].split("\t")
    got = [dict(zip(head, x.split("\t"))) for x in out[1:]]
    ctx, allrows = O.build_context([str(tmp_path / "rows.tsv")], str(tmp_path / "layer.tsv"), str(tmp_path / "truth.tsv"))
    layer2, truth2 = O.read_layer(str(tmp_path / "layer.tsv")), O.read_truth_scoped(str(tmp_path / "truth.tsv"))
    test = [dict(r, fold_name="S1") for r in allrows if r["gate"] == 1]
    unit = SA.Unit("S1", SP, layer2, truth2, {"S1"}, test)
    dec = {k: SA.read_decisions(str(tmp_path / f"dec_{k}.tsv")) for k in ("hand", "lgbm")}
    arms = SA.arm_rows(unit, ctx, allrows, dec, "sealed", None)
    arms = {k: v for k, v in arms.items() if k in ("current", "junction", "hand", "lgbm")}
    sc, pr = SA.score_unit(unit, arms, ["ath", "ath_chrom"], None, [], draws_override=60)
    for want in sc:
        g = [x for x in got if x["section"] == "line" and x["name"] == want["arm"] and x["preset"] == want["preset"]]
        assert len(g) == 1 and g[0]["report"] == "All", (want["arm"], want["preset"])
        g = g[0]
        assert (int(g["calls"]), int(g["tp"])) == (want["calls"], want["tp"])
        assert float(g["f1"]) == pytest.approx(want["f1"], abs=1e-4)
        assert float(g["f1_lo"]) == pytest.approx(want["f1_lo"], abs=1e-4) and float(g["f1_hi"]) == pytest.approx(want["f1_hi"], abs=1e-4)
    for want in pr:
        g = [x for x in got if x["section"] == "diff" and x["a"] == want["a"] and x["b"] == want["b"] and x["preset"] == want["preset"]]
        assert len(g) == 1, want
        assert float(g[0]["diff"]) == pytest.approx(want["diff"], abs=1e-4) and g[0]["tier"] == want["tier"]
    need = {("lgbm", "current"), ("hand", "junction"), ("lgbm", "junction"), ("lgbm", "hand"), ("junction", "current"), ("hand", "current")}
    assert need <= {(x["a"], x["b"]) for x in got if x["section"] == "diff"}


def test_tool_line_shares_blocks_and_w_with_the_arms(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    # TEforest with the same calls as the current layer: its F1 and its difference to current are exact
    (tmp_path / "tf.bed").write_text("".join(f"chr1\t{l['bL'] - 5}\t{l['bL']}\n" for l in layer if True))
    # the current calls are points at bL: a call interval [bL - 5, bL] matches the same sites within 500 bp
    assert S.main(common(tmp_path) + ["--tool", f"teforest:S1={tmp_path / 'tf.bed'}"]) == 0
    out = (tmp_path / "out" / "P7_SEALED_2026-12-10.tsv").read_text().splitlines()
    head = out[0].split("\t")
    got = [dict(zip(head, x.split("\t"))) for x in out[1:]]
    tool = [x for x in got if x["section"] == "line" and x["name"] == "TEforest" and x["report"] == "All" and x["preset"] == "ath"][0]
    cur = [x for x in got if x["section"] == "line" and x["name"] == "current" and x["report"] == "All" and x["preset"] == "ath"][0]
    assert (tool["calls"], tool["tp"], tool["sites"], tool["blocks"], tool["seed"]) == (cur["calls"], cur["tp"], cur["sites"], cur["blocks"], cur["seed"])
    d = [x for x in got if x["section"] == "diff" and x["name"] == "TEforest minus current" and x["preset"] == "ath"][0]
    assert float(d["diff"]) == 0.0 and float(d["lo"]) == 0.0 and float(d["hi"]) == 0.0 and d["tier"] == "Comparable"


def test_held_out_species_get_no_tool_far_or_newends_report(tmp_path):
    layer = layer_rows(species="B. rapa", n=12)
    truth = truth_rows([(f"C{k}", 500_000 + 10_000 * k, True) for k in range(4)], species="B. rapa")
    rows = [mkrow(i, "y0", bL=200_000 + 5000 * i, species="B. rapa") for i in range(3)]
    R.write_tsv(tmp_path / "rows.tsv", META, rows)
    R.write_tsv(tmp_path / "layer.tsv", list(layer[0]), layer)
    R.write_tsv(tmp_path / "truth.tsv", list(truth[0]), truth)
    for a in ("hand", "lgbm"):
        R.write_tsv(tmp_path / f"dec_{a}.tsv", ["outer", "fold", "row_id", "admit"], [dict(outer="sealed", fold="S1", row_id=r["row_id"], admit=1) for r in rows])
    (tmp_path / "choice.json").write_text(json.dumps({"chosen": "lgbm"}))
    (tmp_path / "tf.bed").write_text("chr1\t1\t2\n")
    assert S.main(["score", "--rows", str(tmp_path / "rows.tsv"), "--layer", str(tmp_path / "layer.tsv"), "--truth", str(tmp_path / "truth.tsv"),
                   "--decisions", f"hand={tmp_path / 'dec_hand.tsv'}", f"lgbm={tmp_path / 'dec_lgbm.tsv'}", "--choice", str(tmp_path / "choice.json"),
                   "--tool", f"teforest:S1={tmp_path / 'tf.bed'}", "--draws", "30", "--date", "d", "--out", str(tmp_path / "out")]) == 0
    t = (tmp_path / "out" / "P7_SEALED_d.tsv").read_text()
    assert "TEforest" not in t and "\tFar\t" not in t and "brapa" in t and "ath_chrom" not in t
    assert (tmp_path / "out" / "T15.tsv").read_text().count("\n") >= 5
    assert (tmp_path / "out" / "P7_SEALED_d_newends.tsv").read_text().count("\n") == 1


# ------------------------------------------------------------------------------------------------ Far report in score, New ends
def test_far_report_cuts_before_matching_and_keeps_blocks(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    R.write_tsv(tmp_path / "far.tsv", ["accession", "chrom", "start", "end"],
                [dict(accession="S1", chrom="chr1", start=100_000 + 5000 * i, end=100_000 + 5000 * i) for i in range(4)])
    R.write_tsv(tmp_path / "points.tsv", ["chrom", "start", "end"], [dict(chrom="chr1", start=500_000, end=500_000)])
    assert S.main(common(tmp_path) + ["--far", str(tmp_path / "far.tsv"), "--points", str(tmp_path / "points.tsv")]) == 0
    out = (tmp_path / "out" / "P7_SEALED_2026-12-10.tsv").read_text().splitlines()
    head = out[0].split("\t")
    got = [dict(zip(head, x.split("\t"))) for x in out[1:]]
    far = {x["name"]: x for x in got if x["section"] == "line" and x["report"] == "Far" and x["preset"] == "ath"}
    allr = {x["name"]: x for x in got if x["section"] == "line" and x["report"] == "All" and x["preset"] == "ath"}
    assert far["current"]["sites"] == "4" and far["current"]["calls"] == "11" and far["current"]["tp"] == "0"
    assert far["junction"]["tp"] == "4" and far["junction"]["calls"] == "19"
    assert far["current"]["blocks"] == allr["current"]["blocks"]
    assert "Far report" in (tmp_path / "out" / "P7_SEALED_2026-12-10.md").read_text()


def test_newends_counts_only_not_matched_clusters_and_not_judged(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    R.write_tsv(tmp_path / "ne.tsv", ["accession", "run", "scan", "cluster", "status"],
                [dict(accession="S1", run="R1", scan="first", cluster=r["cluster"],
                      status={0: "matched", 1: "not matched", 2: "not matched", 3: "not judged"}.get(int(r["cluster"]), "not matched")) for r in rows])
    assert S.main(common(tmp_path) + ["--newends", str(tmp_path / "ne.tsv")]) == 0
    t = [dict(zip((tmp_path / "out" / "P7_SEALED_2026-12-10_newends.tsv").read_text().splitlines()[0].split("\t"), x.split("\t")))
         for x in (tmp_path / "out" / "P7_SEALED_2026-12-10_newends.tsv").read_text().splitlines()[1:]]
    by = {x["arm"]: x for x in t}
    assert set(by) == {"current", "junction", "hand", "lgbm"}
    assert by["current"]["precision"] == "" and by["current"]["gate_rows_not_judged"] == "1" and by["current"]["clusters_not_judged"] == "1"
    assert by["current"]["gate_rows_in_not_matched"] == "6" and by["current"]["gate_rows_matched"] == "1"
    assert (by["junction"]["labelled"], by["junction"]["y1"], by["junction"]["admitted"], by["junction"]["tp"]) == ("6", "2", "6", "2")
    assert (by["hand"]["admitted"], by["hand"]["tp"]) == ("2", "2") and float(by["hand"]["precision"]) == 1.0
    assert (by["lgbm"]["admitted"], by["lgbm"]["tp"]) == ("6", "2")


def test_newends_stops_when_a_cluster_is_missing():
    layer, truth, rows = world()
    u = SA.Unit("u", SP, layer, truth, {"S1"}, [])
    with pytest.raises(SystemExit, match="not in newends_clusters"):
        S.newends_rows(u, rows, {}, {})


def test_pair_spec_and_main_outputs(tmp_path):
    assert S.pair_spec(["current", "junction", "hand", "lgbm", "TEforest"], "lgbm") == [
        ("junction", "current"), ("hand", "current"), ("lgbm", "current"), ("TEforest", "current"), ("hand", "junction"), ("lgbm", "junction"), ("lgbm", "hand")]
    write_world(tmp_path)
    assert S.main(common(tmp_path)) == 0
    for n in ("P7_SEALED_2026-12-10.tsv", "P7_SEALED_2026-12-10_classes.tsv", "P7_SEALED_2026-12-10_newends.tsv", "P7_SEALED_2026-12-10.md", "T15.tsv"):
        assert (tmp_path / "out" / n).exists(), n
    t15 = (tmp_path / "out" / "T15.tsv").read_text().splitlines()
    assert t15[0].startswith("unit\tspecies") and len(t15) == 1          # T15 holds the held-out species only


def test_two_accessions_give_a_pooled_unit_with_tool_far_and_newends(tmp_path):
    d = tmp_path
    rows, layer, truth = [], [], []
    for s in ("S1", "S2"):
        layer += layer_rows(species=SP, sample=s, n=12)
        truth += truth_rows([(f"C{k}{s}", 500_000 + 10_000 * k, True) for k in range(4)] + [(f"T{i}{s}", 100_000 + 5000 * i, False) for i in range(4)],
                            sample=s, species=SP)
        rows += [mkrow(i, "y1", sites=[(f"T{i}{s}", False)], bL=100_000 + 5000 * i, species=SP, sample=s) for i in range(4)]
        rows += [mkrow(i, "y0", bL=200_000 + 5000 * i, species=SP, sample=s) for i in range(4, 8)]
    R.write_tsv(d / "rows.tsv", META, [dict(r, truth_classes="Helitron" if r["level"] == "y1" else "") for r in rows])
    R.write_tsv(d / "layer.tsv", list(layer[0]), layer)
    R.write_tsv(d / "truth.tsv", list(truth[0]), truth)
    for a, f in (("hand", lambda r: r["level"] == "y1"), ("lgbm", lambda r: True)):
        R.write_tsv(d / f"dec_{a}.tsv", ["outer", "fold", "row_id", "admit"],
                    [dict(outer="sealed", fold=r["sample"], row_id=r["row_id"], admit=int(f(r))) for r in rows])
    (d / "choice.json").write_text(json.dumps({"chosen": "lgbm"}))
    R.write_tsv(d / "far.tsv", ["accession", "chrom", "start", "end"],
                [dict(accession=s, chrom="chr1", start=100_000 + 5000 * i, end=100_000 + 5000 * i) for s in ("S1", "S2") for i in range(4)])
    R.write_tsv(d / "points.tsv", ["chrom", "start", "end"], [dict(chrom="chr1", start=500_000, end=500_000)])
    R.write_tsv(d / "ne.tsv", ["accession", "run", "scan", "cluster", "status"],
                [dict(accession=r["sample"], run="R1", scan="first", cluster=r["cluster"], status="not matched") for r in rows])
    for s in ("S1", "S2"):
        (d / f"t_{s}.tsv").write_text("chrom\tstart\tend\tclassification\tsupport\n" + "".join(f"chr1\t{l['bL'] - 5}\t{l['bL']}\t1p1\t6\n" for l in layer if l["sample"] == s))
    args = ["score", "--rows", str(d / "rows.tsv"), "--layer", str(d / "layer.tsv"), "--truth", str(d / "truth.tsv"),
            "--decisions", f"hand={d / 'dec_hand.tsv'}", f"lgbm={d / 'dec_lgbm.tsv'}", "--choice", str(d / "choice.json"), "--far", str(d / "far.tsv"),
            "--points", str(d / "points.tsv"), "--newends", str(d / "ne.tsv"), "--draws", "40", "--date", "x", "--out", str(d / "out"),
            "--tool"] + [f"temp2_ge5:{s}={d / f't_{s}.tsv'}" for s in ("S1", "S2")]
    assert S.main(args) == 0
    head, *body = (d / "out" / "P7_SEALED_x.tsv").read_text().splitlines()
    got = [dict(zip(head.split("\t"), b.split("\t"))) for b in body]
    units = {g["unit"] for g in got}
    assert units == {"S1", "S2", "S1+S2 pooled"}
    pooled = [g for g in got if g["unit"] == "S1+S2 pooled" and g["report"] == "Far" and g["preset"] == "ath" and g["section"] == "line"]
    assert {g["name"] for g in pooled} == {"current", "junction", "hand", "lgbm", "TEMP2 support>=5"} and all(g["sites"] == "8" for g in pooled)
    md = (d / "out" / "P7_SEALED_x.md").read_text()
    assert md.index("S1+S2 pooled") < md.index("- S1: ")
    ne = (d / "out" / "P7_SEALED_x_newends.tsv").read_text()
    assert ne.count("S1+S2 pooled") == 4
