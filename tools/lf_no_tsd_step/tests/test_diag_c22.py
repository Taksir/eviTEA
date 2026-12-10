import diag_c22 as D
from conftest import build_world


def test_diag_prints_the_readings(tmp_path, capsys):
    w = build_world(tmp_path / "w")
    assert D.main(["--manifest", str(w["dir"] / "manifest.tsv"), "--species", "A. thaliana", "--clusters", "R1:first:1", "R1:first:3",
                   "--pairs", str(tmp_path / "pairs.tsv")]) == 0
    out = capsys.readouterr().out
    assert "=== R1:first:1" in out and "R1 build_features" in out and "R4 priority+min3" in out and "stored (c, c_pairs, c_used)" in out
    lines = [ln for ln in out.splitlines() if ln.strip().startswith(("R1 build", "R2 plain"))]
    c = [ln.split("c=")[1].split()[0] for ln in lines]
    assert c[0] == c[1]                                                  # R1 equals R2 in the first cluster
    assert (tmp_path / "pairs.tsv").read_text().startswith("cluster\ti\tj\tidentity")


def test_priority_rule_changes_the_member_set(tmp_path, capsys):
    """Anchored left segments (stop starts with a_) are left out by the priority rule, so R3 sees one segment per member and R2 sees two."""
    w = build_world(tmp_path / "w")
    p = w["dir"] / "places.tsv"
    lines = p.read_text().rstrip("\n").split("\n")
    lines[0] += "\tlstop\trstop"
    lines[1:] = [ln + "\ta_end\t" for ln in lines[1:]]
    p.write_text("\n".join(lines) + "\n")
    assert D.main(["--manifest", str(w["dir"] / "manifest.tsv"), "--species", "A. thaliana", "--clusters", "R1:first:1"]) == 0
    out = capsys.readouterr().out
    assert "priority rule changes the set: True" in out
