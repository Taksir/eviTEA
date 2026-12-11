"""INSurVeyor reader and tool line of sealed_score.py (Addendum 2 of the freeze). Toy files only."""
import gzip
import json

import pytest

import lf_report as R
import phase5_tables as PT
import score_arms as SA
import sealed_score as S
from test_sealed_score import META, SP, common, write_world
from toy import layer_rows, mkrow, truth_rows

VCF_HEAD = ("##fileformat=VCFv4.2\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"x\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def rec(chrom, pos, info, alt="<INS>", filt="PASS"):
    return f"{chrom}\t{pos}\t.\tN\t{alt}\t.\t{filt}\t{info}\tGT\t0/1\n"


def write_vcf(path, records, head=VCF_HEAD):
    text = head + "".join(records)
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return str(path)


TOY = [
    rec("Chr1", 1001, "SVTYPE=INS;SVLEN=60"),                                   # kept
    rec("Chr1", 2001, "SVTYPE=INS;SVLEN=-70"),                                  # kept (negative SVLEN)
    rec("Chr1", 3001, "SVTYPE=INS;SVLEN=30"),                                   # size dropped
    rec("Chr1", 4001, "SVTYPE=INS;INCOMPLETE_ASSEMBLY"),                        # kept by the flag (ALT <INS>, no SVLEN)
    rec("Chr1", 5001, "SVTYPE=INS", alt="A" * 81),                              # kept: len(ALT) - 1 = 80
    rec("Chr1", 6001, "SVLEN=55"),                                              # no SVTYPE: counts as INS, kept
    rec("Chr1", 7001, "SVTYPE=DEL;SVLEN=-500"),                                 # non-INS dropped
    rec("Chr2", 8001, "SVTYPE=INS", alt="<INS>"),                               # no SVLEN, no flag: len(ALT) - 1 = 4, dropped
    rec("Chr2", 9001, "SVTYPE=INS;SVLEN=49"),                                   # size dropped (49 < 50)
    rec("Chr2", 9501, "SVTYPE=INS;SVLEN=50"),                                   # kept (50)
]
KEPT = [("Chr1", 1000, 1001), ("Chr1", 2000, 2001), ("Chr1", 4000, 4001), ("Chr1", 5000, 5001), ("Chr1", 6000, 6001), ("Chr2", 9500, 9501)]
STATS = dict(records=10, passed=10, non_ins_dropped=1, size_dropped=3, kept=6)


def test_reader_rules_on_a_toy_vcf(tmp_path, capsys):
    calls, stats = S.read_insurveyor(write_vcf(tmp_path / "t.vcf", TOY))
    assert calls == KEPT and stats == STATS
    assert capsys.readouterr().out == ""                      # the reader prints nothing


def test_gz_gives_the_same_result(tmp_path):
    plain = S.read_insurveyor(write_vcf(tmp_path / "t.vcf", TOY))
    gz = S.read_insurveyor(write_vcf(tmp_path / "t.vcf.gz", TOY))
    assert plain == gz


def test_call_position_is_pos_minus_one_to_pos(tmp_path):
    calls, _ = S.read_insurveyor(write_vcf(tmp_path / "p.vcf", [rec("chrX", 1001, "SVTYPE=INS;SVLEN=60;END=1500")]))
    assert calls == [("chrX", 1000, 1001)]                    # END is not read


def test_a_record_that_is_not_pass_stops_the_reader_and_names_no_position(tmp_path):
    p = write_vcf(tmp_path / "bad.vcf", [rec("Chr1", 1001, "SVTYPE=INS;SVLEN=60"), rec("Chr1", 987654, "SVTYPE=INS;SVLEN=60", filt="SMALL")])
    with pytest.raises(SystemExit) as e:
        S.read_insurveyor(p)
    msg = str(e.value)
    assert "bad.vcf" in msg and "'SMALL'" in msg and "987654" not in msg and "Chr1" not in msg
    # a non-INS record must pass FILTER too
    with pytest.raises(SystemExit, match="'LowQual'"):
        S.read_insurveyor(write_vcf(tmp_path / "bad2.vcf", [rec("Chr1", 5, "SVTYPE=DEL;SVLEN=-80", filt="LowQual")]))


def test_reader_faults(tmp_path):
    with pytest.raises(SystemExit, match="#CHROM"):
        S.read_insurveyor(write_vcf(tmp_path / "nohead.vcf", [rec("Chr1", 5, "SVTYPE=INS;SVLEN=60")], head="##fileformat=VCFv4.2\n"))
    with pytest.raises(SystemExit, match="SVLEN"):
        S.read_insurveyor(write_vcf(tmp_path / "svlen.vcf", [rec("Chr1", 5, "SVTYPE=INS;SVLEN=abc")]))
    with pytest.raises(SystemExit, match="columns"):
        S.read_insurveyor(write_vcf(tmp_path / "short.vcf", ["Chr1\t5\t.\tN\t<INS>\n"]))
    assert S.read_insurveyor(write_vcf(tmp_path / "empty.vcf", [])) == ([], dict(records=0, passed=0, non_ins_dropped=0, size_dropped=0, kept=0))


def test_read_tool_calls_dispatches_and_fills_stats(tmp_path):
    p = write_vcf(tmp_path / "t.vcf.gz", TOY)
    st: dict = {}
    assert S.read_tool_calls(p, "insurveyor", stats=st) == KEPT and st == STATS
    assert S.read_tool_calls(p, "insurveyor") == KEPT          # stats is optional
    assert S.TOOLS["insurveyor"] == "INSurVeyor"


# ------------------------------------------------------------------------------------------------ the tool line in score
def read_main(d, stem="P7_SEALED_2026-12-10"):
    head, *body = (d / "out" / f"{stem}.tsv").read_text().splitlines()
    return [dict(zip(head.split("\t"), b.split("\t"))) for b in body]


def write_ins_vcf(d, layer, name="ins.vcf"):
    """The calls of the current layer as INSurVeyor records, plus a size drop, a DEL and a call far from every site."""
    recs = [rec("chr1", l["bL"], "SVTYPE=INS;SVLEN=60") for l in layer]
    recs += [rec("chr1", 900_001, "SVTYPE=INS;SVLEN=20"), rec("chr1", 900_101, "SVTYPE=DEL;SVLEN=-90"), rec("chr1", 900_201, "SVTYPE=INS;INCOMPLETE_ASSEMBLY")]
    return write_vcf(d / name, recs)


def test_insurveyor_line_shares_blocks_and_w_with_the_arms(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    vcf = write_ins_vcf(tmp_path, layer)
    assert S.main(common(tmp_path) + ["--tool", f"insurveyor:S1={vcf}"]) == 0
    got = read_main(tmp_path)
    tool = [x for x in got if x["section"] == "line" and x["name"] == "INSurVeyor" and x["report"] == "All" and x["preset"] == "ath"][0]
    cur = [x for x in got if x["section"] == "line" and x["name"] == "current" and x["report"] == "All" and x["preset"] == "ath"][0]
    # 12 calls like the current layer plus the INCOMPLETE_ASSEMBLY record far from every site
    assert (int(tool["calls"]), tool["tp"], tool["sites"], tool["blocks"], tool["seed"]) == (13, cur["tp"], cur["sites"], cur["blocks"], cur["seed"])
    assert tool["kind"] == "tool"
    d = [x for x in got if x["section"] == "diff" and x["name"] == "INSurVeyor minus current" and x["preset"] == "ath"]
    assert len(d) == 1
    md = (tmp_path / "out" / "P7_SEALED_2026-12-10.md").read_text()
    assert "INSurVeyor reader counts" in md
    assert "- S1: 15 records, 1 non-INS dropped, 1 dropped by size, 13 kept, 13 kept in scope" in md
    assert "INSurVeyor: Helitron recall" in md and "precision" in md.split("INSurVeyor: Helitron recall")[1].splitlines()[0]


def test_tool_class_rows_are_in_the_classes_table(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    (tmp_path / "tf.bed").write_text("".join(f"chr1\t{l['bL'] - 5}\t{l['bL']}\n" for l in layer))
    vcf = write_ins_vcf(tmp_path, layer)
    assert S.main(common(tmp_path) + ["--tool", f"insurveyor:S1={vcf}", f"teforest:S1={tmp_path / 'tf.bed'}"]) == 0
    head, *body = (tmp_path / "out" / "P7_SEALED_2026-12-10_classes.tsv").read_text().splitlines()
    got = [dict(zip(head.split("\t"), b.split("\t"))) for b in body]
    assert head.split("\t") == PT.T6_COLS
    for tool in ("INSurVeyor", "TEforest"):
        mine = [g for g in got if g["arm"] == tool]
        assert [g["class"] for g in mine] == ["Helitron", "Helitron (total)", "(not at ground truth)"]
        h = [g for g in mine if g["class"] == "Helitron (total)"][0]
        assert (h["sites"], h["matched_current"], h["matched_arm"], h["recall_current"], h["recall_arm"], h["floor"]) == ("8", "4", "4", "", "", "counts only")
    nat = [g for g in got if g["arm"] == "INSurVeyor" and g["class"] == "(not at ground truth)"][0]
    assert nat["added_not_at_truth"] == "9"                     # 13 calls, 4 matched
    assert [g for g in got if g["arm"] == "TEforest" and g["class"] == "(not at ground truth)"][0]["added_not_at_truth"] == "8"
    assert {g["arm"] for g in got} >= {"current", "junction", "hand", "lgbm", "INSurVeyor", "TEforest"}


def test_tool_class_rows_floor_and_counts(tmp_path):
    sites = [(f"H{i}", 1000 * (i + 1), True) for i in range(24)]
    truth = truth_rows(sites, species=SP)
    truth += [dict(t, site_id=f"L{i}", start=100_000 + 1000 * i, end=100_000 + 1000 * i, **{"class": "LTR"}) for i, t in enumerate(truth_rows([(f"x{i}", 0, False) for i in range(5)], species=SP))]
    layer = layer_rows(species=SP, n=0)
    pads = {k: v for k, v in PT.pads_of({})(SP).items() if k != "call_interval"}
    cur_calls = [("chr1", 1000 * (i + 1)) for i in range(20)]                       # 20 of the 24 Helitron sites
    cur = [dict(species=SP, sample="S1", status="ADDED", in_scope=1, chrom=c, bL=p, bR=p) for c, p in cur_calls]
    unit = SA.Unit("u", SP, cur, truth, {"S1"}, [], kind="pooled", **PT.pads_of({})(SP))
    tool_calls = [("chr1", 1000 * (i + 1) - 1, 1000 * (i + 1)) for i in range(12)] + [("chr1", 100_000 + 1000 * i - 1, 100_000 + 1000 * i) for i in range(2)] \
        + [("chr1", 700_000, 700_001)] * 3
    tu = SA.Unit("INSurVeyor", SP, S.tool_layer(SP, "S1", tool_calls), truth, {"S1"}, [], kind="pooled", call_interval=1, **pads)
    tclass = PT.truth_classes(truth)
    rows = S.tool_class_rows(unit, unit.count([]), "INSurVeyor", tu.count([]), tclass, set())
    by = {r["class"]: r for r in rows}
    assert list(by) == ["Helitron", "LTR", "Helitron (total)", "(not at ground truth)"]
    h = by["Helitron"]
    assert (h["sites"], h["matched_current"], h["matched_arm"], h["floor"]) == (24, 20, 12, "rate")
    assert h["recall_current"] == pytest.approx(20 / 24) and h["recall_arm"] == pytest.approx(12 / 24)
    assert by["Helitron (total)"]["sites"] == 24 and by["Helitron (total)"]["matched_arm"] == 12
    ltr = by["LTR"]                                                                  # 5 sites: under the 20-site floor
    assert (ltr["sites"], ltr["matched_arm"], ltr["floor"], ltr["recall_arm"], ltr["recall_current"]) == (5, 2, "counts only", "", "")
    nat = by["(not at ground truth)"]
    assert nat["added_not_at_truth"] == 17 - 14 and nat["sites"] == "" and nat["floor"] == ""
    assert set(rows[0]) == set(PT.T6_COLS)
    line = S.tool_md_line(unit, "INSurVeyor", rows, tu.count([]))
    assert "Helitron recall 12/24 = 0.5000" in line and "calls 17, tp 14, precision 0.8235" in line


def test_held_out_species_still_get_no_insurveyor_line(tmp_path):
    layer = layer_rows(species="B. rapa", n=12)
    truth = truth_rows([(f"C{k}", 500_000 + 10_000 * k, True) for k in range(4)], species="B. rapa")
    rows = [mkrow(i, "y0", bL=200_000 + 5000 * i, species="B. rapa") for i in range(3)]
    R.write_tsv(tmp_path / "rows.tsv", META, rows)
    R.write_tsv(tmp_path / "layer.tsv", list(layer[0]), layer)
    R.write_tsv(tmp_path / "truth.tsv", list(truth[0]), truth)
    for a in ("hand", "lgbm"):
        R.write_tsv(tmp_path / f"dec_{a}.tsv", ["outer", "fold", "row_id", "admit"], [dict(outer="sealed", fold="S1", row_id=r["row_id"], admit=1) for r in rows])
    (tmp_path / "choice.json").write_text(json.dumps({"chosen": "lgbm"}))
    vcf = write_vcf(tmp_path / "ins.vcf", [rec("chr1", 5, "SVTYPE=INS;SVLEN=60")])
    assert S.main(["score", "--rows", str(tmp_path / "rows.tsv"), "--layer", str(tmp_path / "layer.tsv"), "--truth", str(tmp_path / "truth.tsv"),
                   "--decisions", f"hand={tmp_path / 'dec_hand.tsv'}", f"lgbm={tmp_path / 'dec_lgbm.tsv'}", "--choice", str(tmp_path / "choice.json"),
                   "--tool", f"insurveyor:S1={vcf}", "--draws", "30", "--date", "d", "--out", str(tmp_path / "out")]) == 0
    assert "INSurVeyor" not in (tmp_path / "out" / "P7_SEALED_d.tsv").read_text()
    assert "INSurVeyor" not in (tmp_path / "out" / "P7_SEALED_d_classes.tsv").read_text()
    assert "INSurVeyor" not in (tmp_path / "out" / "P7_SEALED_d.md").read_text()


def test_a_missing_insurveyor_file_for_an_accession_stops(tmp_path):
    layer, truth, rows = write_world(tmp_path)
    with pytest.raises(SystemExit, match="no insurveyor file for S1"):
        S.main(common(tmp_path) + ["--tool", f"insurveyor:S2={write_vcf(tmp_path / 'other.vcf', [])}"])
