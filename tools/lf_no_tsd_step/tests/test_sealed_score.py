import json
from pathlib import Path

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
    t = (tmp_path / "prep" / "truth_A_thaliana.tsv").read_text().splitlines()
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
    assert not (tmp_path / "prep" / "assembly_A_thaliana.tsv").exists()
    assert (tmp_path / "prep" / "scope_contigs_Sha.txt").read_text().split() == ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
    assert "sha256" in (tmp_path / "prep" / "prepare.md").read_text()


def test_one_call_near_two_sites_gives_one_called():
    assert S.called_flags([("Chr1", 1000)], [("Chr1", 1100, 1100), ("Chr1", 1150, 1150)]).count(1) == 1


def test_prepare_refuses_a_run_that_is_not_off(tmp_path):
    args = prepare_inputs(tmp_path, setting="on")
    with pytest.raises(SystemExit, match="refused"):
        S.main(args)
    assert not (tmp_path / "prep").exists() or not (tmp_path / "prep" / "truth_A_thaliana.tsv").exists()


def test_prepare_writes_the_assembly_list_when_given(tmp_path):
    args = prepare_inputs(tmp_path) + ["--assembly", f"Sha={tmp_path / 'asm.tsv'}"]
    S.main(args)
    a = (tmp_path / "prep" / "assembly_A_thaliana.tsv").read_text().splitlines()
    assert a[0].split("\t")[0] == "sample" and a[1].split("\t")[0] == "Sha"
    assert BF.read_manifest(str(tmp_path / "prep" / "manifest_sealed.tsv"))


# ------------------------------------------------------------------------------------------------ prepare: two accessions, library, classes
def trow(i, c, p, fam):
    return f"{i}\tsrc\t{c}\t{p}\t{p + 1}\t{fam}\t" + "\t".join(["x"] * 8)


def two_accessions(d, species=SP):
    """Sha (as ``prepare_inputs``) and Kyo of one species in one runs table. The class source is not in the arguments."""
    prepare_inputs(d)
    R.write_tsv(d / "fam_k.tsv", ["chrom", "bL", "bR", "status"], [dict(chrom="Chr2", bL=3000, bR=2995, status="ADDED")])
    runs = [{c: "" for c in BF.MANIFEST_COLUMNS} for _ in range(2)]
    for r, (acc, ft) in zip(runs, (("Sha", "fam.tsv"), ("Kyo", "fam_k.tsv"))):
        r.update(sample=acc, run=f"{acc}_R1", family_table=ft, species=species, setting="off")
    R.write_tsv(d / "runs.tsv", BF.MANIFEST_COLUMNS + ["setting"], runs)
    (d / "TRUTH_K.tsv").write_text(TRUTH_HEAD + "\n" + "\n".join(trow(*x) for x in (("K1", "Chr2", 3100, "ATREP1"), ("K2", "Chr2", 9000, "ATLINE1_1"))) + "\n")
    (d / "MASK_K.bed").write_text("Chr2\t0\t100000\n")
    (d / "asm_k.tsv").write_text("chrom\tstart\tend\tstatus\nChr2\t3000\t3040\tcalled\n")
    return ["prepare", "--runs", str(d / "runs.tsv"), "--truth", f"Sha={d / 'TRUTH.tsv'}", f"Kyo={d / 'TRUTH_K.tsv'}",
            "--mask", f"Sha={d / 'MASK.bed'}", f"Kyo={d / 'MASK_K.bed'}", "--species", f"Sha={species}", f"Kyo={species}",
            "--reference", f"Sha={d / 'ref.fa'}", f"Kyo={d / 'ref.fa'}", "--out", str(d / "prep"), "--contigs", "Chr1", "Chr2"]


def rd(path):
    t = path.read_text().splitlines()
    return [dict(zip(t[0].split("\t"), x.split("\t"))) for x in t[1:]]


def test_two_accessions_of_one_species_give_one_truth_file_and_a_readable_manifest(tmp_path):
    one = tmp_path / "one"
    one.mkdir()
    S.main(prepare_inputs(one))
    ref = {r["site_id"]: r["called"] for r in rd(one / "prep" / "truth_A_thaliana.tsv")}
    d = tmp_path / "two"
    d.mkdir()
    assert S.main(two_accessions(d) + ["--family-table", str(d / "fams.tsv")]) == 0
    rows = rd(d / "prep" / "truth_A_thaliana.tsv")
    assert [r["sample"] for r in rows] == ["Kyo"] * 2 + ["Sha"] * 4                       # accessions sorted by name, file order inside
    assert {r["site_id"]: r["called"] for r in rows if r["sample"] == "Sha"} == ref       # the flags of a one-accession call
    assert {r["site_id"]: r["called"] for r in rows if r["sample"] == "Kyo"} == {"K1": "1", "K2": "0"}
    man = BF.read_manifest(str(d / "prep" / "manifest_sealed.tsv"))
    assert list(man) == [SP] and len(man[SP]["runs"]) == 2
    assert man[SP]["truth"].endswith("truth_A_thaliana.tsv") and not man[SP].get("assembly")
    assert not (d / "prep" / "truth_Sha.tsv").exists()
    md = (d / "prep" / "prepare.md").read_text()
    assert "Sha:" in md and "Kyo:" in md and md.count("sha256") >= 2 and "Helitron in scope" in md
    # the sample column splits the file, as build_features.read_sites does
    assert {s for s in (r["sample"] for r in rows)} == {"Sha", "Kyo"}


def test_assembly_lists_of_both_accessions_give_one_file_and_a_list_for_one_stops(tmp_path):
    args = two_accessions(tmp_path) + ["--family-table", str(tmp_path / "fams.tsv"), "--assembly", f"Sha={tmp_path / 'asm.tsv'}", f"Kyo={tmp_path / 'asm_k.tsv'}"]
    S.main(args)
    a = rd(tmp_path / "prep" / "assembly_A_thaliana.tsv")
    assert [(r["sample"], r["chrom"]) for r in a] == [("Kyo", "Chr2"), ("Sha", "Chr1")]
    man = BF.read_manifest(str(tmp_path / "prep" / "manifest_sealed.tsv"))
    assert man[SP]["assembly"].endswith("assembly_A_thaliana.tsv")
    d = tmp_path / "half"
    d.mkdir()
    args = two_accessions(d) + ["--family-table", str(d / "fams.tsv"), "--assembly", f"Sha={d / 'asm.tsv'}"]
    with pytest.raises(SystemExit, match="Kyo"):
        S.main(args)
    assert not (d / "prep" / "manifest_sealed.tsv").exists()


CLASS_TABLE = [  # header class text, class, no-TSD token
    ("RC/Helitron", "Helitron", True), ("DNA/Helitron", "Helitron", True),
    ("LTR/DIRS", "other no-TSD (DIRS/Crypton)", True), ("LTR/Ngaro", "other no-TSD (DIRS/Crypton)", True), ("LTR/Viper", "other no-TSD (DIRS/Crypton)", True),
    ("DNA/Crypton-V", "other no-TSD (DIRS/Crypton)", True),
    ("LTR/Copia", "LTR/Copia", False), ("LTR/Gypsy", "LTR/Ty3", False), ("LTR/unknown", "LTR/other", False), ("LTR/Pao", "LTR/other", False),
    ("DNA/DTA", "DNA/hAT", False), ("DNA/hAT-Ac", "DNA/hAT", False), ("DNA/DTC", "DNA/CACTA", False), ("DNA/CMC-EnSpm", "DNA/CACTA", False),
    ("DNA/DTH", "DNA/Harbinger", False), ("DNA/PIF-Harbinger", "DNA/Harbinger", False), ("DNA/DTM", "DNA/MuDR", False),
    ("DNA/MULE-MuDR", "DNA/MuDR", False), ("DNA/DTT", "DNA/Mariner", False), ("DNA/TcMar-Tc1", "DNA/Mariner", False),
    ("MITE/DTA", "MITE", False), ("Unknown", "unclassified", False), ("SINE/tRNA", "SINE", False), ("LINE/L1", "LINE", False),
    ("PLE/Penelope", "unlabelled", False)]


def test_library_headers_give_the_classes_of_the_brief(tmp_path):
    fa = tmp_path / "lib.fa"
    fa.write_text("".join(f">fam{i}#{t}\nACGT\n" for i, (t, _, _) in enumerate(CLASS_TABLE)) + ">withdesc#RC/Helitron some description here\nAC\n>bare#Unknown\nA\n")
    lib = S.read_library(str(fa))
    names = {"Helitron", "other no-TSD (DIRS/Crypton)"}
    for i, (t, cls, no_tsd) in enumerate(CLASS_TABLE):
        assert lib[f"fam{i}"] == cls, t
        assert SS.is_no_tsd(cls, S.NO_TSD_TOKENS) is no_tsd, t
    assert lib["withdesc"] == "Helitron" and lib["bare"] == "unclassified" and names


def test_library_header_faults(tmp_path):
    fa = tmp_path / "a.fa"
    fa.write_text(">fam1\nACGT\n")
    with pytest.raises(SystemExit, match="no '#'"):
        S.read_library(str(fa))
    fa.write_text(">fam1#LTR/Copia\nA\n>fam1#LTR/Gypsy\nA\n")
    with pytest.raises(SystemExit, match="two class texts"):
        S.read_library(str(fa))
    fa.write_text(">fam1#LTR/Copia\nA\n>fam1#LTR/Copia\nC\n")
    assert S.read_library(str(fa)) == {"fam1": "LTR/Copia"}


def heldout(d, species="B. mori", lib=None, helitron=("fam1", "fam3")):
    """Two accessions of a held-out species. Library: fam1 Helitron, fam2 LTR/Copia, fam3 Helitron."""
    args = two_accessions(d, species=species)
    (d / "lib.fa").write_text(lib or ">fam1#RC/Helitron\nA\n>fam2#LTR/Copia\nA\n>fam3#DNA/Helitron desc\nA\n")
    (d / "TRUTH.tsv").write_text(TRUTH_HEAD + "\n" + "\n".join(trow(*x) for x in (("S1", "Chr1", 1100, "fam1"), ("S2", "Chr1", 1150, "fam2"),
                                                                                  ("S3", "Chr1", 700000, "fam3"), ("S4", "Chr1", 5000, "fam1"))) + "\n")
    (d / "TRUTH_K.tsv").write_text(TRUTH_HEAD + "\n" + "\n".join(trow(*x) for x in (("K1", "Chr2", 3100, "fam1"), ("K2", "Chr2", 9000, "fam2"))) + "\n")
    return args


def test_library_classes_reach_the_truth_file(tmp_path):
    args = heldout(tmp_path) + ["--library", str(tmp_path / "lib.fa")]
    S.main(args)
    rows = rd(tmp_path / "prep" / "truth_B_mori.tsv")
    assert {r["site_id"]: r["class"] for r in rows} == {"S1": "Helitron", "S2": "LTR/Copia", "S3": "Helitron", "S4": "Helitron", "K1": "Helitron", "K2": "LTR/Copia"}
    md = (tmp_path / "prep" / "prepare.md").read_text()
    assert "Sha: 4 sites (3 in scope" in md and "2 Helitron in scope" in md and "Kyo: 2 sites (2 in scope" in md and "1 Helitron in scope" in md


def test_a_truth_family_that_the_library_lacks_stops(tmp_path):
    args = heldout(tmp_path, lib=">fam1#RC/Helitron\nA\n") + ["--library", str(tmp_path / "lib.fa")]
    with pytest.raises(SystemExit, match="family names are not in the library"):
        S.main(args)
    assert not (tmp_path / "prep").exists()


def test_expect_helitron_passes_on_an_equal_count_and_stops_before_the_manifest(tmp_path):
    args = heldout(tmp_path) + ["--library", str(tmp_path / "lib.fa")]
    S.main(args + ["--expect-helitron", "Sha=2", "--expect-helitron", "Kyo=1"])
    assert (tmp_path / "prep" / "manifest_sealed.tsv").exists()
    d = tmp_path / "bad"
    d.mkdir()
    args = heldout(d) + ["--library", str(d / "lib.fa"), "--expect-helitron", "Sha=2", "--expect-helitron", "Kyo=2"]
    with pytest.raises(SystemExit, match="Kyo has 1 Helitron"):
        S.main(args)
    assert not (d / "prep" / "manifest_sealed.tsv").exists() and not (d / "prep" / "truth_B_mori.tsv").exists()
    with pytest.raises(SystemExit, match="expect-helitron"):
        S.main(heldout(d) + ["--library", str(d / "lib.fa"), "--expect-helitron", "Nope=2"])


def test_two_references_in_one_call_stop(tmp_path):
    args = two_accessions(tmp_path) + ["--family-table", str(tmp_path / "fams.tsv")]
    (tmp_path / "ref2.fa").write_text(">Chr1\nACGT\n")
    args[args.index(f"Kyo={tmp_path / 'ref.fa'}")] = f"Kyo={tmp_path / 'ref2.fa'}"
    with pytest.raises(SystemExit, match="one reference per species"):
        S.main(args)
    assert not (tmp_path / "prep" / "manifest_sealed.tsv").exists()


def test_two_species_in_one_call_stop(tmp_path):
    args = two_accessions(tmp_path) + ["--family-table", str(tmp_path / "fams.tsv")]
    args[args.index(f"Kyo={SP}")] = "Kyo=B. mori"
    with pytest.raises(SystemExit, match="one species per call"):
        S.main(args)
    d = tmp_path / "runs"
    d.mkdir()
    args = two_accessions(d) + ["--family-table", str(d / "fams.tsv")]
    rows = (d / "runs.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    k = head.index("species")
    last = rows[2].split("\t")
    last[k] = "B. mori"
    (d / "runs.tsv").write_text("\n".join(rows[:2] + ["\t".join(last)]) + "\n")
    with pytest.raises(SystemExit, match="one species per call"):
        S.main(args)


def test_class_source_follows_the_species(tmp_path):
    def run(species, which, d):
        d.mkdir()
        args = heldout(d, species=species)
        extra = {"fam": ["--family-table", str(d / "fams.tsv")], "lib": ["--library", str(d / "lib.fa")], "both": ["--family-table", str(d / "fams.tsv"),
                 "--library", str(d / "lib.fa")], "none": []}[which]
        return args + extra

    for k, (species, which, msg) in enumerate(((SP, "lib", "takes --family-table"), ("B. mori", "fam", "takes --library"), ("B. rapa", "fam", "takes --library"),
                                               (SP, "both", "not both"), ("B. mori", "both", "not both"), (SP, "none", "not neither"),
                                               ("B. rapa", "none", "not neither"), ("Z. tritici", "lib", "unknown species"), ("Z. tritici", "fam", "unknown species"))):
        d = tmp_path / f"x{k}"
        args = run(species, which, d)
        with pytest.raises(SystemExit, match=msg):
            S.main(args)
        assert not (d / "prep" / "manifest_sealed.tsv").exists()
    d = tmp_path / "ok_rapa"
    S.main(run("B. rapa", "lib", d))
    assert (d / "prep" / "truth_B_rapa.tsv").exists()


def test_classes_gives_the_classes_of_prepare_and_reads_no_run_file(tmp_path):
    args = heldout(tmp_path) + ["--library", str(tmp_path / "lib.fa")]
    S.main(args)
    prep = {r["site_id"]: r["class"] for r in rd(tmp_path / "prep" / "truth_B_mori.tsv")}
    cargs = ["classes", "--truth", f"Sha={tmp_path / 'TRUTH.tsv'}", f"Kyo={tmp_path / 'TRUTH_K.tsv'}", "--mask", f"Sha={tmp_path / 'MASK.bed'}",
             f"Kyo={tmp_path / 'MASK_K.bed'}", "--species", "Sha=B. mori", "Kyo=B. mori", "--contigs", "Chr1", "Chr2", "--library", str(tmp_path / "lib.fa"),
             "--out", str(tmp_path / "cls")]
    assert S.main(cargs) == 0
    rows = rd(tmp_path / "cls" / "classes.tsv")
    assert list(rows[0]) == ["accession", "class", "sites_in_scope", "no_tsd"]
    by = {(r["accession"], r["class"]): (int(r["sites_in_scope"]), r["no_tsd"]) for r in rows}
    # the same classes as prepare: Sha has S1, S3, S4 (class Helitron; S4 lies outside the scored windows) and S2 (LTR/Copia)
    assert by == {("Sha", "Helitron"): (2, "yes"), ("Sha", "LTR/Copia"): (1, "no"), ("Kyo", "Helitron"): (1, "yes"), ("Kyo", "LTR/Copia"): (1, "no")}
    for acc, cls in ((a, c) for a, c in by):
        assert cls in set(prep.values())
    md = (tmp_path / "cls" / "classes.md").read_text()
    assert "Sha: 4 sites, 3 in scope, 2 Helitron in scope." in md and "sha256" in md
    with pytest.raises(SystemExit):                    # a run table is not an argument of classes
        S.main(cargs + ["--runs", str(tmp_path / "runs.tsv")])
    # and the classes subcommand stops on the same faults
    bad = cargs[:-2] + ["--family-table", str(tmp_path / "fams.tsv"), "--out", str(tmp_path / "cls2")]
    with pytest.raises(SystemExit):
        S.main(bad)


def test_two_accession_truth_file_is_split_by_the_sample_column(tmp_path):
    """The feature code reads the manifest and splits the truth file by its sample column."""
    assert S.main(two_accessions(tmp_path) + ["--family-table", str(tmp_path / "fams.tsv")]) == 0
    man = BF.read_manifest(str(tmp_path / "prep" / "manifest_sealed.tsv"))
    assert set(BF.read_sites(man[SP]["truth"])) == {"Sha", "Kyo"}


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


def test_manifest_of_two_accessions_goes_through_objective_layer(tmp_path):
    """The toy world of conftest, twice (Sha and Kyo): the manifest that prepare writes is read by ``objective.py layer`` (no real data)."""
    from conftest import build_world

    runs = []
    for acc in ("Sha", "Kyo"):
        w = build_world(tmp_path / acc)
        d = w["dir"]
        (d / "TRUTH.tsv").write_text(TRUTH_HEAD + "\n" + "\n".join(trow(*x) for x in (("T1", "chr1", 1100, "ATREP1"), ("T2", "chr1", 2100, "ATREP2"))) + "\n")
        (d / "MASK.bed").write_text("chr1\t0\t6000\nchr2\t0\t2800\n")
        r = {c: "" for c in BF.MANIFEST_COLUMNS}
        r.update(species=SP, sample=acc, run=f"{acc}_R1", reference=str(d / "ref.fa"), places=str(d / "places.tsv"), segments=str(d / "segs.fa"),
                 family_table=str(d / "family.tsv"), setting="off")
        runs.append(r)
    R.write_tsv(tmp_path / "runs.tsv", BF.MANIFEST_COLUMNS + ["setting"], runs)
    (tmp_path / "fams.tsv").write_text(FAM_TABLE)
    args = ["prepare", "--runs", str(tmp_path / "runs.tsv"), "--truth", *[f"{a}={tmp_path / a / 'TRUTH.tsv'}" for a in ("Sha", "Kyo")],
            "--mask", *[f"{a}={tmp_path / a / 'MASK.bed'}" for a in ("Sha", "Kyo")], "--species", f"Sha={SP}", f"Kyo={SP}",
            "--reference", *[f"{a}={tmp_path / 'Sha' / 'ref.fa'}" for a in ("Sha", "Kyo")], "--contigs", "chr1", "chr2",
            "--family-table", str(tmp_path / "fams.tsv"), "--out", str(tmp_path / "prep")]
    assert S.main(args) == 0
    assert O.main(["layer", "--manifest", str(tmp_path / "prep" / "manifest_sealed.tsv"), "--out", str(tmp_path / "layer")]) == 0
    truth = O.read_truth_scoped(str(tmp_path / "layer" / "truth_scoped.tsv.gz")) if (tmp_path / "layer" / "truth_scoped.tsv.gz").exists() else []
    assert {r["sample"] for r in truth} >= {"Sha", "Kyo"}
