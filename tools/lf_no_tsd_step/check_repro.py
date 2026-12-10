#!/usr/bin/env python3
"""Reproduction check of the five G3 species (analysis freeze v4, section 3, Phase 5 step 2).

Reads ``arm_scores.tsv`` of ``score_arms.py`` (run on the full units with the arguments of job K3). For each species it takes the
``current`` rows of the unit ``full:<species>``. F1 does not depend on the preset, so every preset row of a unit must give the same F1.
The F1 is rounded halves up to the decimals of the expected value (Decimal arithmetic, never Python ``round``) and compared with it.

Expected values (constants of this file): S. cerevisiae .694, Z. tritici .4918, A. thaliana Cvi-0 .1875 with 194 calls, 90 matched (tp)
and 766 sites, D. melanogaster .7489, mouse CC055 .5797.

Output (``--out``): ``repro_check.tsv`` (species, quantity, expected, measured, rounded, pass) and ``repro_check.md``. Exit code 1 on any
difference. A difference stops Phase 5.
"""

from __future__ import annotations

import argparse
import sys
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_report as R  # noqa: E402
import score_arms as S  # noqa: E402

EXPECTED = {                                  # preset name -> (label, {quantity: expected text})
    "yeast": ("S. cerevisiae", {"f1": ".694"}),
    "ztri": ("Z. tritici", {"f1": ".4918"}),
    "ath": ("A. thaliana (Cvi-0)", {"f1": ".1875", "calls": "194", "tp": "90", "sites": "766"}),
    "fly": ("D. melanogaster", {"f1": ".7489"}),
    "mouse": ("M. musculus (CC055)", {"f1": ".5797"}),
}
COLS = ["species", "quantity", "expected", "measured", "rounded", "pass"]


def check(score_rows: list[dict]) -> tuple[list[dict], list[str]]:
    """Rows of the check table and a list of problems (unit missing, presets that disagree)."""
    out, problems = [], []
    by_unit: dict[str, list[dict]] = {}
    for r in score_rows:
        if r["arm"] == "current" and r["unit"].startswith("full:"):
            by_unit.setdefault(r["unit"], []).append(r)
    for preset, (label, quantities) in EXPECTED.items():
        units = [u for u, rs in by_unit.items() if S.preset_for(rs[0]["species"]) == preset]
        if len(units) != 1:
            problems.append(f"{label}: expected one full unit, found {sorted(units)}")
            continue
        rs = by_unit[units[0]]
        for q, exp in quantities.items():
            vals = {r[q] for r in rs}
            if len(vals) != 1:
                problems.append(f"{label}: the preset rows of {units[0]} disagree on {q}: {sorted(vals)}")
            measured = rs[0][q]
            if q == "f1":
                shown = str(R.round_half_up(float(measured), R.decimals_of(exp)))
                shown = shown.lstrip("0") if shown.startswith("0.") else shown
                ok = Decimal(shown) == Decimal(exp)
            else:
                shown = str(int(float(measured)))
                ok = shown == exp
            out.append(dict(species=label, quantity=q, expected=exp, measured=measured, rounded=shown, **{"pass": int(ok and len(vals) == 1)}))
    return out, problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm-scores", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    rows = R.read_tsv(inp.path(a.arm_scores))
    rows = [dict(r, f1=float(r["f1"]), calls=int(r["calls"]), tp=int(r["tp"]), sites=int(r["sites"])) for r in rows]
    table, problems = check(rows)
    ok = not problems and all(t["pass"] for t in table)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "repro_check.tsv", COLS, table)
    lines = [f"Result: {'all checks pass' if ok else 'DIFFERENCE FOUND. Phase 5 stops.'}", ""]
    lines += [f"- {t['species']} {t['quantity']}: expected {t['expected']}, measured {t['measured']}, rounded {t['rounded']}, "
              f"{'pass' if t['pass'] else 'FAIL'}" for t in table]
    lines += [f"- PROBLEM: {p}" for p in problems]
    R.write_md(out / "repro_check.md", "Reproduction check of the five G3 species", lines, inp)
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
