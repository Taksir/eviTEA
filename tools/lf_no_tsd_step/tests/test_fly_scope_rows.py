import pytest

import build_features as B
import fly_scope_rows as F


def _write(tmp_path, runs, species="D. melanogaster"):
    cols = ["species", "sample", "run", "reference", "places", "segments", "family_table", "scope_include", "scope_contigs"]
    lines = ["\t".join(cols)]
    lines += ["\t".join([species, s, r, "ref.fa", "p", "s", "f", "euchr.bed", "all.txt"]) for r, s in runs]
    lines += ["\t".join(["Yeast", "y", "y1", "ref2.fa", "p", "s", "f", "", ""])]
    m = tmp_path / "m.tsv"
    m.write_text("\n".join(lines) + "\n")
    (tmp_path / "all.txt").write_text("chr2L\nchr2R\nchr3L\nchr3R\nchrX\n")
    return m


RUNS = [("fly_GIM-024", "GIM-024"), ("fly_MUN-009", "MUN-009"), ("fly_SLA-001", "SLA-001"), ("fly_JUT-011", "JUT-011")]


def test_fly_scope_rows(tmp_path):
    m = _write(tmp_path, RUNS)
    out = tmp_path / "m2.tsv"
    two = tmp_path / "two.txt"
    assert F.main(["--manifest", str(m), "--out", str(out), "--contigs", str(tmp_path / "all.txt"), "--two-arm-file", str(two)]) == 0
    assert two.read_text() == "chr2L\nchr2R\n"
    man = B.read_manifest(str(out))
    sc = {r["sample"]: r["scope_contigs"] for r in man["D. melanogaster"]["runs"]}
    assert sc["GIM-024"] == sc["MUN-009"] == str(two.resolve())
    assert sc["SLA-001"] == sc["JUT-011"] == str((tmp_path / "all.txt").resolve())
    assert all(r["scope_include"].endswith("euchr.bed") for r in man["D. melanogaster"]["runs"])      # the BED stays
    assert man["Yeast"]["runs"][0]["scope_contigs"] == ""                                                # other species unchanged
    assert m.read_text().count("two.txt") == 0                                                           # the input file is not touched


def test_fly_scope_rows_stops_on_a_wrong_manifest(tmp_path):
    m = _write(tmp_path, RUNS[:3])
    with pytest.raises(SystemExit):
        F.main(["--manifest", str(m), "--out", str(tmp_path / "o.tsv"), "--contigs", str(tmp_path / "all.txt"), "--two-arm-file", str(tmp_path / "t.txt")])
    m = _write(tmp_path, [("a", "GIM-024"), ("b", "MUN-009"), ("c", "SLA-001"), ("d", "OTHER")])
    with pytest.raises(SystemExit):
        F.main(["--manifest", str(m), "--out", str(tmp_path / "o.tsv"), "--contigs", str(tmp_path / "all.txt"), "--two-arm-file", str(tmp_path / "t.txt")])
    with pytest.raises(SystemExit):
        F.main(["--manifest", str(m), "--out", str(m), "--contigs", str(tmp_path / "all.txt"), "--two-arm-file", str(tmp_path / "t.txt")])
