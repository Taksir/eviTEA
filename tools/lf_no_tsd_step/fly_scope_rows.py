#!/usr/bin/env python3
"""Write the per-strain scope rows of the fly in a feature manifest (no compute, text only).

The G3 main scope scores GIM-024 and MUN-009 on 2L and 2R only, and SLA-001 and JUT-011 on all five arms. This script reads a manifest, finds
the runs of the fly by their ``run`` or ``sample`` name, and writes a new manifest in which

* ``scope_contigs`` of every fly run is explicit: the 2L+2R file for the two-arm strains, the full file for the others, and
* every other cell stays as it was (``scope_include`` keeps the euchromatin BED of the species).

The 2L+2R file is the species' contig list cut to the lines ``2L`` / ``2R`` (with or without ``chr``). It must hold exactly two. The script stops
when a strain matches no run or two runs, or when a fly run belongs to no listed strain.

    python3 fly_scope_rows.py --manifest manifest.tsv --out manifest_fly_scope.tsv --contigs scope_contigs_D_melanogaster.txt \\
        --two-arm-file scope_contigs_D_melanogaster_2L2R.txt
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

TWO_ARM = ("GIM-024", "MUN-009")
FIVE_ARM = ("SLA-001", "JUT-011")


def match(rows: list[dict], strain: str) -> list[dict]:
    key = strain.lower()
    hit = [r for r in rows if key in r["run"].lower() or key in r["sample"].lower()]
    if len(hit) != 1:
        raise SystemExit(f"strain {strain} matches {len(hit)} fly runs ({[r['run'] for r in hit]}), expected 1")
    return hit


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True, help="new manifest (never the input file)")
    ap.add_argument("--contigs", required=True, help="the species' contig list (all five arms)")
    ap.add_argument("--two-arm-file", required=True, help="where the 2L+2R list is written")
    ap.add_argument("--species", default="D. melanogaster")
    a = ap.parse_args(argv)
    if Path(a.out).resolve() == Path(a.manifest).resolve():
        raise SystemExit("--out must differ from --manifest")
    lines = Path(a.manifest).read_text().rstrip("\n").split("\n")
    head = lines[0].split("\t")
    rows = [dict(zip(head, ln.split("\t") + [""] * (len(head) - len(ln.split("\t"))))) for ln in lines[1:] if ln.strip() and not ln.startswith("#")]
    fly = [r for r in rows if r["species"] == a.species]
    if len(fly) != 4:
        raise SystemExit(f"{a.species}: {len(fly)} runs in the manifest, expected 4")
    names = [ln.strip() for ln in open(a.contigs) if ln.strip()]
    two = [n for n in names if re.fullmatch(r"(chr)?2[LR]", n)]
    if len(two) != 2:
        raise SystemExit(f"{a.contigs}: found {two} for 2L and 2R, expected two names")
    Path(a.two_arm_file).write_text("\n".join(two) + "\n")
    two_runs = {id(x) for s in TWO_ARM for x in match(fly, s)}
    five_runs = {id(x) for s in FIVE_ARM for x in match(fly, s)}
    if two_runs & five_runs or len(two_runs | five_runs) != 4:
        raise SystemExit("the four strains must match the four fly runs, one each")
    for r in fly:
        r["scope_contigs"] = str(Path(a.two_arm_file).resolve()) if id(r) in two_runs else str(Path(a.contigs).resolve())
    if "scope_contigs" not in head:
        raise SystemExit("the manifest has no scope_contigs column")
    with open(a.out, "w") as fh:
        fh.write("\t".join(head) + "\n")
        for r in rows:
            fh.write("\t".join(r.get(c, "") for c in head) + "\n")
    for r in fly:
        print(f"{r['run']}\t{r['sample']}\t{r['scope_contigs']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
