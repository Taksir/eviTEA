import check_repro as C
import lf_report as R

EXP = {"S. cerevisiae": ("yeast", 0.694, 100, 50, 80), "Z. tritici": ("ztri", 0.4918, 100, 50, 80),
       "A. thaliana": ("ath", 0.1875, 194, 90, 766), "D. melanogaster": ("fly", 0.7489, 100, 50, 80),
       "M. musculus": ("mouse", 0.5797, 100, 50, 80)}


def rows(over=None, extra=()):
    out = []
    for sp, (pre, f1, calls, tp, sites) in EXP.items():
        d = dict(unit=f"full:{sp}", species=sp, arm="current", f1=f1, calls=calls, tp=tp, sites=sites)
        d.update((over or {}).get(sp, {}))
        out.append(d)
        for pn in (["ath_chrom"] if pre == "ath" else []):
            out.append(dict(d, preset=pn))
    return out + list(extra)


def test_passes():
    t, p = C.check(rows())
    assert not p and all(x["pass"] for x in t) and len(t) == 8


def test_one_unit_off_in_last_decimal_fails():
    t, p = C.check(rows({"Z. tritici": dict(f1=0.4919)}))
    assert [x["species"] for x in t if not x["pass"]] == ["Z. tritici"]


def test_half_rounds_up():
    t, _ = C.check(rows({"Z. tritici": dict(f1=0.49175)}))                  # .49175 -> .4918 (Python round would give .4917 or .4918 by luck)
    z = next(x for x in t if x["species"] == "Z. tritici")
    assert z["pass"] == 1 and z["rounded"] == ".4918"
    assert str(R.round_half_up(0.6935, 3)) == "0.694" and str(R.round_half_up(0.1875, 4)) == "0.1875"
    t, _ = C.check(rows({"S. cerevisiae": dict(f1=0.6935)}))
    assert next(x for x in t if x["species"] == "S. cerevisiae")["pass"] == 1


def test_cvi0_193_calls_fails():
    t, _ = C.check(rows({"A. thaliana": dict(calls=193)}))
    assert [(x["species"], x["quantity"]) for x in t if not x["pass"]] == [("A. thaliana (Cvi-0)", "calls")]


def test_presets_with_different_f1_fail():
    extra = [dict(unit="full:A. thaliana", species="A. thaliana", arm="current", f1=0.1877, calls=194, tp=90, sites=766)]
    t, p = C.check(rows(extra=extra))
    assert p and not all(x["pass"] for x in t)


def test_missing_species_is_a_problem():
    t, p = C.check(rows()[:-1])
    assert p


def test_main_exit_code(tmp_path):
    cols = ["unit", "species", "preset", "arm", "f1", "calls", "tp", "sites"]
    R.write_tsv(tmp_path / "a.tsv", cols, [{"preset": "x", **r} for r in rows()])
    assert C.main(["--arm-scores", str(tmp_path / "a.tsv"), "--out", str(tmp_path / "o")]) == 0
    assert (tmp_path / "o" / "repro_check.tsv").read_text().startswith("species\tquantity")
    R.write_tsv(tmp_path / "b.tsv", cols, [{"preset": "x", **r} for r in rows({"D. melanogaster": dict(f1=0.75)})])
    assert C.main(["--arm-scores", str(tmp_path / "b.tsv"), "--out", str(tmp_path / "o2")]) == 1
