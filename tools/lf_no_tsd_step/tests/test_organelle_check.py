import shutil
from pathlib import Path

import pytest

import lf_common as L
import organelle_check as OC


def test_pident_89_99_is_no_hit_and_90_is_a_hit():
    assert not OC.is_hit("89.99", 1, 100, 100)
    assert OC.is_hit("90.00", 1, 100, 100)
    assert OC.is_hit("90", 1, 100, 100)


def test_span_of_exactly_half_is_a_hit():
    assert OC.is_hit("99.0", 1, 50, 100) and not OC.is_hit("99.0", 1, 49, 100)
    assert OC.is_hit("99.0", 11, 60, 100)                              # span (qend - qstart + 1) = 50
    assert OC.is_hit("99.0", 1, 25, 49) and not OC.is_hit("99.0", 1, 24, 49)      # odd length: 25 of 49 is more than half


def test_parse_outfmt6_counts_one_hsp_that_holds_both_limits():
    lines = ["a|l\tChrM\t95.0\t1\t40\t100\n",              # identity ok, span 40%: no
             "a|l\tChrM\t80.0\t1\t100\t100\n",             # span ok, identity low: no (two HSPs never add up)
             "b|r\tChrC\t91.5\t3\t60\t100\n",
             "bad line\n"]
    assert OC.parse_outfmt6(lines) == {"b|r"}


def test_row_with_one_missing_segment_is_tested_on_the_other():
    items = {"R|first|c|1|7": dict(run="R", scan="first", chrom="c", bL=1, cluster="7"),
             "R|first|c|2|8": dict(run="R", scan="first", chrom="c", bL=2, cluster="8")}
    segs = {("c", "1", "7"): dict(lseg="ACGT", rseg=""), ("c", "2", "8"): dict(lseg="", rseg="")}
    q = OC.build_queries(items, lambda it: segs.get((it["chrom"], str(it["bL"]), it["cluster"])))
    assert q == {"R|first|c|1|7|l": "ACGT"}                             # no empty query
    hit = OC.rows_with_hit(items, q, {"R|first|c|1|7|l"})
    assert hit == {"R|first|c|1|7"}
    assert OC.rows_with_hit(items, q, {"R|first|c|2|8|r"}) == set()     # a query that was never made cannot hit


def test_summary_share_and_empty_group():
    groups = [("lgbm", "splitA:A. thaliana", "A. thaliana", {"k1": {}, "k2": {}, "k3": {}, "k4": {}}), ("hand", "loso:x", "x", {})]
    t = OC.summary_rows(groups, {"k1", "k2", "zz"})
    assert (t[0]["rows"], t[0]["rows_with_hit"], t[0]["share"]) == (4, 2, 0.5) and t[1]["rows"] == 0 and t[1]["share"] != t[1]["share"]


def test_item_key_matches_query_prefix():
    it = dict(run="R", scan="second", chrom="Chr1", bL=5, cluster="9")
    assert OC.item_key(it) == "R|second|Chr1|5|9" and OC.query_ids(OC.item_key(it)) == ("R|second|Chr1|5|9|l", "R|second|Chr1|5|9|r")


BLASTN = shutil.which("blastn")


@pytest.mark.skipif(not BLASTN or not shutil.which("makeblastdb"), reason="blastn is not installed here")
def test_blastn_integration(tmp_path):
    from conftest import rnd

    chrm = rnd(3000, 11)
    fa = tmp_path / "o.fa"
    fa.write_text(f">ChrM\n{chrm}\n")
    queries = {"in|l": chrm[500:700], "out|l": rnd(200, 12), "half|r": chrm[1000:1100] + rnd(200, 13)}
    hits = OC.run_blast(BLASTN, shutil.which("makeblastdb"), fa, queries, tmp_path / "w")
    assert "in|l" in hits and "out|l" not in hits and "half|r" not in hits


def test_run_blast_with_fake_binaries(tmp_path):
    """The command line of the two programs and the parsing, with shell scripts that stand in for blastn and makeblastdb."""
    log = tmp_path / "calls.log"
    (tmp_path / "makeblastdb").write_text(f'#!/bin/sh\necho "makeblastdb $@" >> {log}\n')
    (tmp_path / "blastn").write_text(f'#!/bin/sh\necho "blastn $@" >> {log}\nprintf "q1|l\\tChrM\\t99.0\\t1\\t60\\t100\\nq2|l\\tChrM\\t99.0\\t1\\t10\\t100\\n"\n')
    for n in ("makeblastdb", "blastn"):
        (tmp_path / n).chmod(0o755)
    fa = tmp_path / "o.fa"
    fa.write_text(">ChrM\nACGT\n")
    hits = OC.run_blast(str(tmp_path / "blastn"), str(tmp_path / "makeblastdb"), fa, {"q1|l": "A" * 100, "q2|l": "C" * 100}, tmp_path / "w")
    assert hits == {"q1|l"}
    text = log.read_text()
    assert "-dbtype nucl" in text and "-task megablast" in text and 'qseqid sseqid pident qstart qend qlen' in text
    assert "-evalue" not in text and "-perc_identity" not in text                  # every other setting stays at its default


def test_organelle_fasta_takes_named_records(tmp_path):
    ref = tmp_path / "ref.fa"
    ref.write_text(">Chr1\nAAAA\n>ChrM\nCCCC\n>ChrC\nGGGG\n")
    out = OC.write_organelle_fasta(str(ref), ["ChrM", "ChrC"], tmp_path / "o.fa")
    assert out.read_text() == ">ChrM\nCCCC\n>ChrC\nGGGG\n"
    with pytest.raises(SystemExit):
        OC.write_organelle_fasta(str(ref), ["chrM"], tmp_path / "x.fa")
