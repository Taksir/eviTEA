#!/usr/bin/env python3
"""Choice of the learned gate (analysis freeze v4, section 12.1, Phase 5 step 5, table T11).

A prediction is the ``admit`` value of the decisions file, before the later steps. Only rows with level y1 or y0 take part. Middle and
already-called rows take no part. Split A is the five test folds pooled, split B the four test groups pooled.
Precision = admitted y1 / admitted labelled. Recall = admitted y1 / all y1. F1 = 2PR / (P + R), and F1 = 0 when the arm admits no labelled
row. M = the mean of the split A F1 and the split B F1 (the two F1 values are kept at full precision; the mean is computed with Decimal
numbers made from their repr), rounded halves up to 4 decimals. gap = M_cnn - M_lgbm. The CNN gate goes only when gap >= .0100. In every other case the
LightGBM gate goes. A test row with no decision stops the script.

Output (``--out``): ``T11.tsv``, ``choice.json`` (chosen arm, both M, gap, sha256 of both decisions files) and ``choice.md`` with the
labelled-row count of each split (on the real data split A must give 261; ``--expect-a`` checks it).
"""

from __future__ import annotations

import argparse
import json
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_report as R  # noqa: E402
import make_folds as MF  # noqa: E402
import objective as O  # noqa: E402

SPLITS = ("splitA", "splitB")
THRESHOLD = Decimal("0.0100")
COLS = ["arm", "split", "labelled_rows", "labelled_y1", "admitted", "tp", "P", "R", "F1", "M"]


def split_counts(level_of: dict, roles: list[dict], decisions: dict, outer: str) -> dict:
    """Counts of one arm on one split. ``decisions`` maps (outer, fold, row_id) -> admit (0 or 1)."""
    n = n_y1 = adm = tp = 0
    missing = []
    for ro in roles:
        if ro["outer"] != outer or ro["role"] != "test":
            continue
        lvl = level_of[ro["row_id"]]
        if lvl not in ("y1", "y0"):
            continue
        d = decisions.get((outer, ro["fold"], ro["row_id"]))
        if d is None:
            missing.append(ro["row_id"])
            continue
        n += 1
        n_y1 += lvl == "y1"
        if d:
            adm += 1
            tp += lvl == "y1"
    if missing:
        raise SystemExit(f"{outer}: {len(missing)} test rows have no decision (first: {missing[0]})")
    return dict(labelled_rows=n, labelled_y1=n_y1, admitted=adm, tp=tp)


def f1_of(c: dict) -> tuple[float, float, float]:
    p = c["tp"] / c["admitted"] if c["admitted"] else 0.0
    r = c["tp"] / c["labelled_y1"] if c["labelled_y1"] else 0.0
    f = 2 * p * r / (p + r) if (p + r) else 0.0
    return p, r, f


def m_value(f_a: float, f_b: float) -> Decimal:
    """Mean of the two F1 values, rounded halves up to 4 decimals (Decimal arithmetic on the exact doubles)."""
    mean = (Decimal(repr(float(f_a))) + Decimal(repr(float(f_b)))) / 2
    return mean.quantize(Decimal("0.0001"), rounding=ROUND_HALF_UP)


def choose(m_lgbm: Decimal, m_cnn: Decimal) -> tuple[str, Decimal]:
    gap = m_cnn - m_lgbm
    return ("cnn" if gap >= THRESHOLD else "lgbm"), gap


def run(level_of, roles, decisions: dict[str, dict]) -> tuple[list[dict], dict]:
    table, f1s = [], {}
    for arm, dec in decisions.items():
        for sp in SPLITS:
            c = split_counts(level_of, roles, dec, sp)
            p, r, f = f1_of(c)
            f1s[(arm, sp)] = f
            table.append(dict(arm=arm, split=sp, **c, P=p, R=r, F1=f, M=""))
        m = m_value(f1s[(arm, "splitA")], f1s[(arm, "splitB")])
        for t in table:
            if t["arm"] == arm:
                t["M"] = str(m)
    ms = {arm: m_value(f1s[(arm, "splitA")], f1s[(arm, "splitB")]) for arm in decisions}
    return table, ms


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lgbm", required=True, help="decisions_lgbm.tsv")
    ap.add_argument("--cnn", required=True, help="decisions_cnn.tsv")
    ap.add_argument("--folds", required=True, help="fold_roles.tsv")
    ap.add_argument("--rows", nargs="+", required=True, help="the *.rows.tsv.gz tables (they give the level of each row)")
    ap.add_argument("--expect-a", type=int, default=261, help="labelled rows that split A must give (real data 261; 0 = no check)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    roles = O.read_roles(inp.path(a.folds))
    level_of = {r["row_id"]: r["level"] for r in MF.read_rows(inp.paths(a.rows))}
    dec_files = {"lgbm": inp.path(a.lgbm), "cnn": inp.path(a.cnn)}
    decisions = {k: {(d["outer"], d["fold"], d["row_id"]): int(d["admit"]) for d in O._read_tsv_rows(p)} for k, p in dec_files.items()}
    table, ms = run(level_of, roles, decisions)
    arm, gap = choose(ms["lgbm"], ms["cnn"])
    n_a = next(t["labelled_rows"] for t in table if t["split"] == "splitA")
    n_b = next(t["labelled_rows"] for t in table if t["split"] == "splitB")
    if a.expect_a and n_a != a.expect_a:
        raise SystemExit(f"split A has {n_a} labelled rows, the freeze says {a.expect_a}. Stop.")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "T11.tsv", COLS, table)
    choice = dict(chosen=arm, M_lgbm=str(ms["lgbm"]), M_cnn=str(ms["cnn"]), gap=str(gap), rule="cnn only when gap >= 0.0100",
                  sha256={k: R.sha256_file(p) for k, p in dec_files.items()}, labelled_rows=dict(splitA=n_a, splitB=n_b))
    (out / "choice.json").write_text(json.dumps(choice, indent=1, sort_keys=True) + "\n")
    lines = [f"Chosen gate: **{arm}** (M LightGBM {ms['lgbm']}, M CNN {ms['cnn']}, gap {gap}; the CNN goes only at a gap of .0100 or more).",
             f"Labelled rows: split A {n_a}, split B {n_b}.", ""]
    lines += [f"- {t['arm']} {t['split']}: P {t['P']:.4f}, R {t['R']:.4f}, F1 {t['F1']:.4f}, admitted {t['admitted']}, tp {t['tp']}" for t in table]
    R.write_md(out / "choice.md", "Choice of the learned gate (T11)", lines, inp)
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
