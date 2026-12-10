#!/usr/bin/env python3
"""The hand rule of Part 2 (analysis freeze v4, section 7). Written before any fit. No learned model is read here.

The rule admits a gate row when all three conditions hold:

    1. cluster end_low (C7) is at least theta1
    2. site end_match (S3) is at least theta2
    3. for a two-sided row, abs(o - o0) is at most theta3, with o0 = 1. A row that is not two-sided has no offset to test, so
       condition 3 does not apply to it.

A NaN value in condition 1 or 2 fails the condition, unless that threshold is "off". A NaN offset of a two-sided row fails condition 3
unless theta3 is "off". "Off" is ``None`` in the code and ``"off"`` in files.

Grids (section 7): theta1 and theta2 are off or the 10th, 20th, ..., 90th percentile of the feature over the outer-training gate rows
(numpy's default linear interpolation; NaN skipped; equal values merged). theta3 is 0, 1, 2, 3, 5, 8, 20 or off.

``fit`` takes the combination with the highest J on the outer-training gate rows. ``objective(mask)`` is the objective J of section 9
(``objective.py``) and must return a number for a boolean admit mask over those rows. Ties go to fewer admitted rows, then to the larger
theta1, the larger theta2 and the smaller theta3. "Off" counts as the least strict value: the smallest for theta1 and theta2, the
largest for theta3.

Command line::

    python3 hand_rule.py grid  --rows train.tsv                  # print the grids of the outer-training rows
    python3 hand_rule.py apply --rows test.tsv --thresholds t.json   # print the admit flag of every row
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from collections.abc import Callable, Sequence

import numpy as np

O0 = 1
THETA3_GRID = (0, 1, 2, 3, 5, 8, 20, None)
PERCENTILES = tuple(range(10, 100, 10))
FEATURES = dict(end_low="C7_end_low", end_match="S3_end_match", o="S1_o", two_sided="S18_two_sided")


def percentile_grid(values: Sequence[float]) -> list:
    """[None (off), p10, ..., p90] of the non-NaN values, equal values merged (so at most 10 entries)."""
    v = np.asarray([x for x in values if x is not None and not math.isnan(x)], dtype=float)
    out: list = [None]
    if len(v):
        for q in sorted({float(np.percentile(v, p)) for p in PERCENTILES}):
            out.append(q)
    return out


def admit(end_low, end_match, o, two_sided, theta1, theta2, theta3, o0: int = O0) -> np.ndarray:
    """Boolean admit mask. Arguments are arrays of the same length (NaN for missing); a theta is a number or None (off)."""
    el, em, oo, ts = (np.asarray(x, dtype=float) for x in (end_low, end_match, o, two_sided))
    ok = np.ones(len(el), dtype=bool)
    if theta1 is not None:
        ok &= ~np.isnan(el) & (el >= theta1)
    if theta2 is not None:
        ok &= ~np.isnan(em) & (em >= theta2)
    if theta3 is not None:
        c3 = np.where(ts == 1.0, ~np.isnan(oo) & (np.abs(oo - o0) <= theta3), True)
        ok &= c3
    return ok


def _strict_key(theta, off_is_smallest: bool):
    """Sort key where larger = stricter for theta1 and theta2 (off smallest); for theta3 the caller negates."""
    if theta is None:
        return -math.inf if off_is_smallest else math.inf
    return theta


def fit(end_low, end_match, o, two_sided, objective: Callable[[np.ndarray], float]) -> dict:
    """Best (theta1, theta2, theta3) on the given outer-training gate rows. Returns the thresholds, J, the admitted count and the grids."""
    g1, g2 = percentile_grid(end_low), percentile_grid(end_match)
    best = None
    best_key = None
    for t1, t2, t3 in itertools.product(g1, g2, THETA3_GRID):
        mask = admit(end_low, end_match, o, two_sided, t1, t2, t3)
        j = float(objective(mask))
        n = int(mask.sum())
        # larger key is better: higher J, then fewer admitted rows, then larger theta1, larger theta2, smaller theta3 (off largest)
        key = (j, -n, _strict_key(t1, True), _strict_key(t2, True), -_strict_key(t3, False))
        if best_key is None or key > best_key:
            best_key, best = key, dict(theta1=t1, theta2=t2, theta3=t3, J=j, admitted=n)
    best["o0"] = O0
    best["grid_theta1"], best["grid_theta2"], best["grid_theta3"] = g1, g2, list(THETA3_GRID)
    return best


def thresholds_json(res: dict) -> str:
    keep = {k: ("off" if res[k] is None else res[k]) for k in ("theta1", "theta2", "theta3")}
    keep["o0"] = res["o0"]
    return json.dumps(keep, sort_keys=True)


def load_thresholds(text: str) -> tuple:
    d = json.loads(text)
    return tuple(None if d[k] == "off" else d[k] for k in ("theta1", "theta2", "theta3"))


# ------------------------------------------------------------------------------------------------ command line
def _read_rows(path: str) -> dict[str, np.ndarray]:
    """Columns of a ``.parquet`` or ``.tsv[.gz]`` file: row_id and the four features of ``FEATURES`` (a gate-rows file is expected)."""
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq

        t = pq.read_table(path).to_pydict()
        cols = {k: [("" if x is None else x) for x in v] for k, v in t.items()}
    else:
        import gzip

        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt", encoding="utf-8") as fh:
            head = fh.readline().rstrip("\r\n").split("\t")
            cols = {c: [] for c in head}
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                for c, v in zip(head, f + [""] * (len(head) - len(f))):
                    cols[c].append(v)

    def num(c):
        return np.array([float(x) if x not in ("", "nan", "NaN") else np.nan for x in cols[c]], dtype=float)

    return {k: num(v) for k, v in FEATURES.items()} | {"row_id": np.array(cols.get("row_id", []))}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("grid")
    g.add_argument("--rows", required=True, help="TSV with the columns C7_end_low, S3_end_match, S1_o, S18_two_sided")
    s = sub.add_parser("apply")
    s.add_argument("--rows", required=True)
    s.add_argument("--thresholds", required=True, help="JSON of thresholds_json")
    a = ap.parse_args(argv)
    d = _read_rows(a.rows)
    if a.cmd == "grid":
        print(json.dumps(dict(theta1=percentile_grid(d["end_low"]), theta2=percentile_grid(d["end_match"]), theta3=list(THETA3_GRID)), indent=1))
    else:
        t1, t2, t3 = load_thresholds(open(a.thresholds).read())
        m = admit(d["end_low"], d["end_match"], d["o"], d["two_sided"], t1, t2, t3)
        for rid, x in zip(d["row_id"], m):
            print(f"{rid}\t{int(x)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
