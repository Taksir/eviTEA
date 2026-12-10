import pytest

import build_features as BF
import objective as O
import phase5_tables as P
import score_arms as S
from toy import layer_rows, mkrow, truth_rows
from test_score_arms import world


def scored_world():
    layer, truth, rows, sizes, ctx = world()
    for r in rows:
        r["fold_name"] = "chr1"
    roles = [dict(outer="splitA", fold="chr1", row_id=r["row_id"], species="SP", sample="S1", role="test", inner_fold="") for r in rows if r["gate"] == 1]
    dec = {"hand": {("splitA", "chr1", r["row_id"]): int(r["level"] == "y1") for r in rows if r["gate"] == 1},
           "lgbm": {("splitA", "chr1", r["row_id"]): 1 for r in rows if r["gate"] == 1}}
    units = S.build_units(rows, layer, truth, roles, {"splitA"}, {"splitA"}, full=True)
    scores, pairs, arms_of = [], [], {}
    for unit, outer, fold in units:
        arms = S.arm_rows(unit, ctx, rows, dec if unit.kind != "full" else None, outer, fold)
        arms_of[unit.name] = (unit, arms)
        sc, pr = S.score_unit(unit, arms, ["ath"], None, [], draws_override=40)
        scores += sc
        pairs += pr
    fmt = lambda rs: [{k: str(v) for k, v in r.items()} for r in rs]          # noqa: E731  (read back from a file gives text)
    return layer, truth, rows, ctx, units, fmt(scores), fmt(pairs), arms_of


def test_t2_rows_equal_arm_scores_rows_and_carry_the_differences():
    *_, scores, pairs, _ = scored_world()
    t = P.arm_table(scores, pairs, ("splitA:",), drop=P.SA_REFERENCE)
    want = [s for s in scores if s["unit"].startswith("splitA:") and s["arm"] not in P.SA_REFERENCE]
    assert len(t) == len(want) and {r["arm"] for r in t} == {"current", "junction", "hand", "lgbm"}
    for r, s in zip(t, want):
        assert (r["unit"], r["arm"], r["calls"], r["tp"], r["f1"], r["precision"], r["recall"]) == (s["unit"], s["arm"], s["calls"], s["tp"], s["f1"], s["precision"], s["recall"])
        assert r["added"] == s["survived"] and r["not_at_ground_truth"] == s["added_y0"]
    lg = [r for r in t if r["arm"] == "lgbm"][0]
    assert lg["d_cur_tier"] in ("Higher", "Comparable", "Lower") and lg["d_hand_tier"] != "" and lg["d_junc_tier"] != ""
    assert [r for r in t if r["arm"] == "current"][0]["d_cur"] == ""
    assert set(P.arm_cols()) <= set(lg)


def test_no_candidates_mark_and_other_units_left_out():
    *_, scores, pairs, _ = scored_world()
    scores = scores + [dict(s, unit="loso:X", test_rows="0") for s in scores if s["unit"] == "splitA:SP"]
    t = P.arm_table(scores, pairs, ("loso:",), drop=P.SA_REFERENCE)
    assert t and all(r["no_candidates"] == 1 and r["unit"] == "loso:X" for r in t)
    assert not P.arm_table(scores, pairs, ("splitB:",))


def test_t5_has_junction_ab_with_set_b_counts_and_reference_lines():
    layer, truth, rows, ctx, units, scores, pairs, _ = scored_world()
    t5 = P.t5_rows(scores, pairs, rows)
    ab = [r for r in t5 if r["arm"] == "junction_ab"][0]
    assert ab["unit"] == "full:SP" and ab["set_b_rows"] == 2 and ab["check1_rows"] == 1 and ab["check1_in_scope_rows"] == 1
    ref = P.reference_rows(scores)
    assert {r["arm"] for r in ref} == set(P.REFERENCE_ARMS)


def tclass_of(truth):
    return P.truth_classes(truth)


def test_class_rows_floor_helitron_total_and_rc_helitron_question():
    layer = layer_rows(n=3)
    sites = [(f"H{i}", 100_000 + 1000 * i, False) for i in range(20)] + [(f"R{i}", 400_000 + 1000 * i, False) for i in range(3)] + \
            [(f"L{i}", 600_000 + 1000 * i, False) for i in range(25)]
    truth = truth_rows(sites)
    for r in truth:
        r["class"] = "Helitron" if r["site_id"].startswith("H") else ("RC/Helitron?" if r["site_id"].startswith("R") else "LINE")
    rows = [mkrow(i, "y1", sites=[(f"H{i}", False)], bL=100_000 + 1000 * i) for i in range(5)]
    ctx = O.Context(O.species_constants(layer, truth), layer, rows)
    unit = S.Unit("u", "SP", layer, truth, {"S1"}, rows)
    arms = {"current": ([], []), "lgbm": (rows, rows)}
    out = P.class_rows(unit, arms, tclass_of(truth), {("SP", "RC/Helitron?"): 7}, {"helitron", "crypton", "dirs"})
    by = {(r["arm"], r["class"]): r for r in out}
    h, rc, line, tot = by[("lgbm", "Helitron")], by[("lgbm", "RC/Helitron?")], by[("lgbm", "LINE")], by[("lgbm", "Helitron (total)")]
    assert (h["sites"], h["matched_current"], h["matched_arm"], h["floor"]) == (20, 0, 5, "rate") and h["recall_arm"] == 0.25
    assert rc["floor"] == "counts only" and rc["recall_arm"] == "" and rc["l5"] == 7 and rc["matched_arm"] == 0 and rc["no_tsd"] == 0
    assert line["floor"] == "rate" and line["no_tsd"] == 0 and h["no_tsd"] == 1
    assert tot["sites"] == 20 and tot["matched_arm"] == 5
    nat = by[("lgbm", "(not at ground truth)")]
    assert nat["added_not_at_truth"] == 0
    assert ("current", "(not at ground truth)") not in by


def test_added_not_at_ground_truth_counts_unmatched_added_calls():
    layer = layer_rows(n=3)
    truth = truth_rows([(f"H{i}", 100_000 + 1000 * i, False) for i in range(2)])
    rows = [mkrow(0, "y1", sites=[("H0", False)], bL=100_000), mkrow(5, "y0", bL=300_000), mkrow(6, "y0", bL=310_000)]
    unit = S.Unit("u", "SP", layer, truth, {"S1"}, rows)
    out = P.class_rows(unit, {"current": ([], []), "lgbm": (rows, rows)}, tclass_of(truth), {}, set())
    nat = [r for r in out if r["class"] == "(not at ground truth)"][0]
    assert nat["added_not_at_truth"] == 2


def test_t7_splits_admitted_rows_by_assembly_status(tmp_path):
    p = tmp_path / "asm.tsv"
    p.write_text("sample\tchrom\tstart\tend\tstatus\nS1\tchr1\t300000\t300100\tNOT_TE\nS1\tchr1\t310000\t310100\tNONREF\n")
    asm = {"SP": BF.read_sites(str(p))}
    rows = [mkrow(0, "y1", sites=[("T0", False)], bL=100_000), mkrow(1, "already_called", bL=120_000), mkrow(2, "middle", bL=300_050),
            mkrow(3, "middle", bL=310_050), mkrow(4, "y0", bL=900_000), mkrow(5, "middle", bL=800_000)]
    unit = S.Unit("u", "SP", [], [], {"S1"}, rows)
    out = P.t7_rows(unit, {"current": ([], []), "lgbm": (rows, rows)}, asm)
    got = {r["category"]: r["rows"] for r in out}
    assert got == {"at_ground_truth": 2, "middle:NOT_TE": 1, "middle:NONREF": 1, "none": 1, "middle:(no list)": 1}
    assert all(r["admitted"] == 6 for r in out) and {r["arm"] for r in out} == {"lgbm"}


def test_sacct_parser_reads_k_m_g_suffixes_and_takes_the_peak_over_steps():
    text = ("JobID|JobName|Elapsed|MaxRSS|AllocCPUS|State\n5535030|feat|01:02:03||8|COMPLETED\n5535030.batch|batch|01:02:03|2097152K|8|COMPLETED\n"
            "5535030.0|python|01:00:00|3.5G|8|COMPLETED\n5535031|fit|00:10:00||2|COMPLETED\n5535031.batch|batch|00:10:00|512M|2|COMPLETED\n")
    jobs = P.parse_sacct(text)
    assert [j["job"] for j in jobs] == ["5535030", "5535031"]
    a, b = jobs
    assert a["elapsed"] == "01:02:03" and a["cpus"] == "8" and a["name"] == "feat" and a["max_rss_gib"] == 3.5 and a["max_rss_text"] == "3.5G"
    assert b["max_rss_gib"] == 0.5 and b["state"] == "COMPLETED"
    assert P.rss_gib("2097152K") == 2.0 and P.rss_gib("2048M") == 2.0 and P.rss_gib("") == ""
    with pytest.raises(ValueError):
        P.rss_gib("12 X")
    with pytest.raises(ValueError):
        P.parse_sacct("JobID|Elapsed\n1|2\n")


def test_t1_counts_cells_classes_and_assembly(tmp_path):
    p = tmp_path / "asm.tsv"
    p.write_text("sample\tchrom\tstart\tend\tstatus\nS1\tchr1\t1\t30\tNOT_TE\nS1\tchr1\t50\t90\tNONREF\nS1\tchr1\t95\t120\tNOT_TE\n")
    rows = [mkrow(0, "y1", sites=[("T0", False)]), mkrow(1, "y0", gate=0, check=0.0), mkrow(2, "y0", in_scope=0)]
    rows[0]["truth_classes"] = "Helitron;Helitron"
    for r in rows:
        r.setdefault("truth_classes", "")
    out = P.t1_rows(rows, {"SP": BF.read_sites(str(p))})
    cells = [r for r in out if r["section"] == "cells"]
    assert sum(r["rows"] for r in cells) == 3 and len(cells) == 3
    assert [r["rows"] for r in out if r["section"] == "class"] == [1]
    asm = {r["status"]: r["rows"] for r in out if r["section"] == "assembly"}
    assert asm == {"NOT_TE": 2, "NONREF": 1, "(all)": 3}


def test_l5_reader_and_helitron_total_rule(tmp_path):
    p = tmp_path / "loss.tsv"
    p.write_text("# comment\nspecies\tclass\tsites\tnot:L5\nZ. tritici\tRC/Helitron?\t3\t2\nZ. tritici\tHelitron\t9\t0\n")
    assert P.read_loss_l5(str(p)) == {("Z. tritici", "RC/Helitron?"): 2, ("Z. tritici", "Helitron"): 0}
    assert P.helitron_total({"Helitron", "RC/Helitron?", "LINE", "RC/Helitron"}) == {"Helitron", "RC/Helitron"}


def test_main_smoke_writes_every_table(tmp_path):
    import lf_report as R

    layer, truth, rows, ctx, units, scores, pairs, _ = scored_world()
    d = tmp_path
    meta = ["row_id", "species", "sample", "run", "scan", "chrom", "bL", "bR", "cluster", "cluster_uid", "n_members", "track", "set", "check",
            "e", "in_scope", "gate", "level", "truth_ids", "truth_classes", "truth_called", "assembly_near"]
    R.write_tsv(d / "rows.tsv", meta, [dict(r, truth_classes="Helitron" if r["level"] == "y1" else "") for r in rows])
    R.write_tsv(d / "layer.tsv", list(layer[0]), layer)
    R.write_tsv(d / "truth.tsv", list(truth[0]), truth)
    R.write_tsv(d / "folds.tsv", ["outer", "fold", "row_id", "species", "sample", "role", "inner_fold"],
                [dict(outer="splitA", fold="chr1", row_id=r["row_id"], species="SP", sample="S1", role="test", inner_fold="") for r in rows if r["gate"] == 1])
    R.write_tsv(d / "scores.tsv", list(scores[0]), scores)
    R.write_tsv(d / "pairs.tsv", list(pairs[0]), pairs)
    for a in ("hand", "lgbm"):
        R.write_tsv(d / f"dec_{a}.tsv", ["outer", "fold", "row_id", "admit"],
                    [dict(outer="splitA", fold="chr1", row_id=r["row_id"], admit=int(a == "lgbm" or r["level"] == "y1")) for r in rows if r["gate"] == 1])
    (d / "loss.tsv").write_text("species\tclass\tnot:L5\nSP\tHelitron\t4\n")
    (d / "note.md").write_text("| Class | TSD expected | Basis | Check status |\n|---|---|---|---|\n| Helitron | none | x | Verified |\n")
    (d / "sacct.txt").write_text("JobID|JobName|Elapsed|MaxRSS|AllocCPUS|State\n1|a|00:01:00||2|COMPLETED\n1.batch|batch|00:01:00|1024K|2|COMPLETED\n")
    rc = P.main(["--rows", str(d / "rows.tsv"), "--folds", str(d / "folds.tsv"), "--scores", str(d / "scores.tsv"), "--pairs", str(d / "pairs.tsv"),
                 "--layer", str(d / "layer.tsv"), "--truth", str(d / "truth.tsv"), "--decisions", f"hand={d / 'dec_hand.tsv'}", f"lgbm={d / 'dec_lgbm.tsv'}",
                 "--loss-table", str(d / "loss.tsv"), "--tsd-note", str(d / "note.md"), "--sacct", str(d / "sacct.txt"), "--preset", "SP=ath", "--out", str(d / "out")])
    assert rc == 0
    for n in ("T1", "T2", "T3", "T4", "T5", "T6", "T7", "T14", "reference_lines"):
        assert (d / "out" / f"{n}.tsv").read_text().startswith(("section", "unit", "job")), n
    t2 = (d / "out" / "T2.tsv").read_text().splitlines()
    assert len(t2) == 1 + 4 and "sha256" in (d / "out" / "phase5_tables.md").read_text()
    assert (d / "out" / "T6.tsv").read_text().count("Helitron") >= 2
