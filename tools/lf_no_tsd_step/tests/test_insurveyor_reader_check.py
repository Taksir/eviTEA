"""The dry-check helper of the INSurVeyor reader. Toy files only."""
import pytest

import insurveyor_reader_check as C
import lf_common as L
from test_insurveyor import TOY, rec, write_vcf

MASK = "chr2L\t0\t1_000_000\n".replace("_", "") + "chr3R\t5000\t6000\nchrM\t0\t100\n"


def setup_strain(d, strain="AKA017", g3_rows=None):
    recs = [rec("chr2L", 1001, "SVTYPE=INS;SVLEN=60"),            # kept, inside the mask
            rec("chr2L", 2001, "SVTYPE=INS;INCOMPLETE_ASSEMBLY"),  # kept by the flag
            rec("chr3R", 5501, "SVTYPE=INS;SVLEN=80"),            # kept, inside the second window
            rec("chr3R", 7001, "SVTYPE=INS;SVLEN=80"),            # outside the mask
            rec("chrM", 51, "SVTYPE=INS;SVLEN=80"),               # not a scored contig
            rec("chr2L", 3001, "SVTYPE=INS;SVLEN=20"),            # size dropped
            rec("chr2L", 4001, "SVTYPE=DEL;SVLEN=-200")]          # non-INS dropped
    vcf = write_vcf(d / f"{strain}.out.pass.vcf.gz", recs)
    rows = g3_rows if g3_rows is not None else [("chr2L", 1000, 1001), ("chr2L", 2000, 2001), ("chr3R", 5500, 5501)]
    calls = d / f"{strain}.calls.tsv"
    calls.write_text("strain\tchrom\tstart\tend\n" + "".join(f"{strain}\t{c}\t{s}\t{e}\n" for c, s, e in rows) + f"OTHER\tchr2L\t99\t100\n")
    (d / "mask.bed").write_text(MASK)
    return vcf, calls


def run(d, strains, extra=()):
    return C.main(["fly", "--strains", *strains, "--vcf", str(d / "{strain}.out.pass.vcf.gz"), "--calls", str(d / "{strain}.calls.tsv"),
                   "--mask", str(d / "mask.bed"), *extra])


def test_fly_check_passes_on_equal_sets_and_prints_counts_only(tmp_path, capsys):
    setup_strain(tmp_path)
    assert run(tmp_path, ["AKA017"], ["--expect-kept", "AKA017=5"]) == 0
    out = capsys.readouterr().out
    assert "AKA017: PASS" in out and "records 7" in out and "kept 5" in out and "non-INS dropped 1" in out and "size dropped 1" in out
    assert "kept on scored contigs inside the mask 3" in out and "G3 calls 3" in out and out.strip().endswith("ALL PASS")
    assert "1000" not in out and "5500" not in out and "chr2L" not in out          # no position, no contig


@pytest.mark.parametrize("rows,why", [
    ([("chr2L", 1000, 1001), ("chr2L", 2000, 2001)], "only in the reader 1; only in G3 0"),
    ([("chr2L", 1000, 1001), ("chr2L", 2000, 2001), ("chr3R", 5500, 5501), ("chr2L", 9000, 9001)], "only in the reader 0; only in G3 1"),
])
def test_fly_check_fails_on_a_difference(tmp_path, capsys, rows, why):
    setup_strain(tmp_path, g3_rows=rows)
    assert run(tmp_path, ["AKA017"]) == 1
    out = capsys.readouterr().out
    assert "AKA017: FAIL" in out and why in out and out.strip().endswith("FAIL")


def test_fly_check_fails_on_the_kept_count_and_hints_at_a_shift(tmp_path, capsys):
    setup_strain(tmp_path)
    assert run(tmp_path, ["AKA017"], ["--expect-kept", "AKA017=1575"]) == 1
    assert "expected 1575: DIFFERENT" in capsys.readouterr().out
    setup_strain(tmp_path, g3_rows=[("chr2L", 1001, 1002), ("chr2L", 2001, 2002), ("chr3R", 5501, 5502)])
    assert run(tmp_path, ["AKA017"]) == 1
    assert "shifted by +1" in capsys.readouterr().out


def test_g3_calls_columns(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_text("#chrom\tpos\nchr2L\t1001\nchr2L\t2001\n")
    assert C.read_g3_calls(str(p), "X") == {("chr2L", 1000, 1001), ("chr2L", 2000, 2001)}        # a 1-based POS
    p.write_text("contig\tbegin\nchr2L\t1000\n")
    assert C.read_g3_calls(str(p), "X") == {("chr2L", 1000, 1001)}                                 # no end: start + 1
    p.write_text("a\tb\tc\nchr2L\t1000\t1001\n")
    with pytest.raises(SystemExit, match="no chrom column"):
        C.read_g3_calls(str(p), "X")
    assert C.read_g3_calls(str(p), "X", chrom_col="a", start_col="b", end_col="c") == {("chr2L", 1000, 1001)}
    with pytest.raises(SystemExit, match="column zz not found"):
        C.read_g3_calls(str(p), "X", chrom_col="zz")


def test_inside_needs_the_whole_interval(tmp_path):
    (tmp_path / "m.bed").write_text("chr2L\t100\t200\n")
    bed = L.read_bed(tmp_path / "m.bed")
    assert C.inside(bed, "chr2L", 100, 101) and C.inside(bed, "chr2L", 199, 200)
    assert not C.inside(bed, "chr2L", 99, 100) and not C.inside(bed, "chr2L", 200, 201) and not C.inside(bed, "chr3L", 100, 101)


def test_count_prints_counts_only(tmp_path, capsys):
    vcf = write_vcf(tmp_path / "cvi.out.pass.vcf.gz", TOY)
    (tmp_path / "w.bed").write_text("Chr1\t0\t5500\nChr2\t0\t9000\n")
    assert C.main(["count", "--vcf", vcf, "--mask", str(tmp_path / "w.bed")]) == 0
    out = capsys.readouterr().out.strip()
    assert out.startswith("records 10; FILTER PASS 10; non-INS dropped 1; size dropped 3; kept 6; kept in scope 4 (")
    for pos in ("1000", "2000", "4000", "9500", "Chr1,"):
        assert pos not in out.split("(")[0]
    assert C.main(["count", "--vcf", vcf]) == 0
    assert "kept in scope 6" in capsys.readouterr().out
