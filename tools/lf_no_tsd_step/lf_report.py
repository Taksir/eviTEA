#!/usr/bin/env python3
"""Small shared helpers of the nine Phase 5 and sealed-look scripts (analysis freeze v4, section 15.1): round-half-up, TSV output, the
sha256 of every input file that a script read, and the short ``.md`` summary. It computes nothing about the data. It is hashed with the
scripts (a tenth row of section 15.1) because the nine scripts import it.

* ``round_half_up(x, nd)``     ``decimal.Decimal(repr(x)).quantize(..., ROUND_HALF_UP)`` as a Decimal (freeze sections 3 and 12.1).
* ``Inputs``                   ``Inputs.path(p)`` returns the path and records its sha256. ``Inputs.table()`` gives the lines for the summary.
* ``write_tsv(path, cols, rows)``  a TSV with a header. Floats are written with 6 decimals, NaN as ``nan``.
* ``write_md(path, title, lines, inputs)``  the summary: title, lines, then one line per input with its sha256.
"""

from __future__ import annotations

import hashlib
import math
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path


def round_half_up(x: float, nd: int) -> Decimal:
    """x rounded to ``nd`` decimals, halves up (away from zero for the positive values of this paper), as a Decimal."""
    return Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)


def decimals_of(text: str) -> int:
    """Number of decimals that a number written as text shows (".4918" gives 4)."""
    return len(text.split(".")[1]) if "." in text else 0


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Inputs:
    """The input files of one run, with their sha256 (freeze section 15.1: every script writes them)."""

    def __init__(self):
        self.files: dict[str, str] = {}

    def path(self, p) -> str:
        p = str(p)
        self.files[p] = sha256_file(p)
        return p

    def paths(self, ps) -> list[str]:
        return [self.path(p) for p in ps]

    def lines(self) -> list[str]:
        return [f"- `{p}`  sha256 {h}" for p, h in sorted(self.files.items())]


def fmt(v) -> str:
    if isinstance(v, float):
        return "nan" if math.isnan(v) else f"{v:.6f}"
    return str(v)


def write_tsv(path, cols, rows) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c, "")) for c in cols) + "\n")


def write_md(path, title: str, lines: list[str], inputs: Inputs | None = None) -> None:
    out = [f"# {title}", ""] + list(lines)
    if inputs is not None and inputs.files:
        out += ["", "Input files read (sha256):"] + inputs.lines()
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")


def read_tsv(path) -> list[dict]:
    """Rows of a TSV (or .tsv.gz) with a header, as text fields. Lines that start with # are skipped (the result tables carry one)."""
    import lf_common as L

    rows = []
    with L.open_text(path) as fh:
        head = None
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if head is None:
                head = f
                continue
            f += [""] * (len(head) - len(f))
            rows.append(dict(zip(head, f)))
    return rows
