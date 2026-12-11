#!/usr/bin/env python3
"""Dry check of the INSurVeyor reader of ``sealed_score.py`` (Addendum 2 section 6). A helper, not a freeze script (like ``diag_c22.py``).

``fly``: the G3 control. For each strain, the reader (``sealed_score.read_insurveyor``) reads the G3 ``out.pass.vcf.gz``. Calls on the scored
contigs (default chr2L chr2R chr3L chr3R chrX) whose [POS - 1, POS) lies wholly inside the G3 mask (``dm6_euchromatin_TEforest.bed``) are
compared, as a set of (chrom, start, end), with the ``calls.tsv`` of the same strain (the G3 scorer is ``insurveyor/plan/score_insurveyor.py``).
It prints the counts and PASS or FAIL per strain; it exits 1 when any strain fails. Paths come in as templates with ``{strain}``::

    python3 insurveyor_reader_check.py fly --strains AKA017 GIM024 JUT011 MUN009 SLA001 \\
        --vcf '/.../runs/{strain}/insurveyor_out/out.pass.vcf.gz' --calls '/.../scores/{strain}/calls.tsv' \\
        --mask /.../dm6_euchromatin_TEforest.bed --expect-kept AKA017=1575

The columns of ``calls.tsv`` are found by name (``--chrom-col``, ``--start-col``, ``--end-col`` name them when the guess is wrong): chrom from
chrom/chr/contig/seqname; start from start/begin/chromStart; end from end/stop/chromEnd; with no end column the end is start + 1; with only a
``pos`` or ``position`` column it is a 1-based POS, so the call is (pos - 1, pos). When the file has a ``strain``, ``sample`` or ``accession``
column, only the rows of the strain count. ``--expect-kept STRAIN=n`` also checks the count of records the reader keeps before the contig and mask
filter (AKA017: all 1,575 records).

``count``: one VCF (Cvi-0 only, unsealed). Prints records, PASS, non-INS dropped, size dropped, kept, and kept in scope (scope = ``--contigs``,
default Chr1 to Chr5, and with ``--mask`` the scored windows, tested at the call position as ``sealed_score.scope_filter``). No matching, no truth.

The helper prints counts only: no record and no position. It reads no sealed file unless it is pointed at one, and it writes nothing.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
import sealed_score as S  # noqa: E402

FLY_CONTIGS = ["chr2L", "chr2R", "chr3L", "chr3R", "chrX"]
CHROM_NAMES = ("chrom", "chr", "contig", "seqname", "chromosome")
START_NAMES = ("start", "begin", "chromStart")
END_NAMES = ("end", "stop", "chromEnd")
POS_NAMES = ("pos", "position")
STRAIN_NAMES = ("strain", "sample", "accession")


def inside(bed: dict, chrom: str, start: int, end: int) -> bool:
    """[start, end) lies wholly inside one merged interval of ``bed`` (``lf_common.read_bed``)."""
    if chrom not in bed:
        return False
    st, en = bed[chrom]
    k = int(st.searchsorted(start, side="right")) - 1
    return k >= 0 and end <= int(en[k])


def read_g3_calls(path: str, strain: str, chrom_col=None, start_col=None, end_col=None) -> set[tuple[str, int, int]]:
    """The call set of a G3 ``calls.tsv`` as (chrom, start, end), with the 0-based point interval as the reader writes it."""
    with L.open_text(path) as fh:
        lines = [x.rstrip("\r\n") for x in fh if x.strip()]
    if not lines:
        return set()
    head = [h.strip().lstrip("#") for h in lines[0].split("\t")]
    low = [h.lower() for h in head]

    def col(names, given, what, required=True):
        for n in ((given,) if given else names):
            if n in head:
                return head.index(n)
            if n.lower() in low:
                return low.index(n.lower())
        if given:
            raise SystemExit(f"{path}: column {given} not found (columns: {head})")
        if required:
            raise SystemExit(f"{path}: no {what} column (looked for {list(names)}; columns: {head}). Name it with --{what}-col.")
        return None

    ic = col(CHROM_NAMES, chrom_col, "chrom")
    is_ = col(START_NAMES, start_col, "start", required=False)
    ie = col(END_NAMES, end_col, "end", required=False)
    ip = col(POS_NAMES, None, "start", required=False) if is_ is None else None
    if is_ is None and ip is None:
        raise SystemExit(f"{path}: no start column (looked for {list(START_NAMES + POS_NAMES)}; columns: {head}). Name it with --start-col.")
    ist = col(STRAIN_NAMES, None, "strain", required=False)
    out = set()
    for ln in lines[1:]:
        f = ln.split("\t")
        if ist is not None and f[ist] != strain:
            continue
        if ip is not None:
            pos = int(float(f[ip]))
            out.add((f[ic], pos - 1, pos))
        else:
            s = int(float(f[is_]))
            e = int(float(f[ie])) if ie is not None else s + 1
            out.add((f[ic], s, e))
    return out


def check_strain(strain: str, vcf: str, calls: str, mask: dict, contigs: list[str], cols: dict, expect_kept: int | None) -> tuple[bool, str]:
    raw, st = S.read_insurveyor(vcf)
    ours = {c for c in raw if c[0] in contigs and inside(mask, c[0], c[1], c[2])}
    g3 = read_g3_calls(calls, strain, **cols)
    only_ours, only_g3 = len(ours - g3), len(g3 - ours)
    ok = not only_ours and not only_g3
    notes = []
    if expect_kept is not None:
        kept_ok = st["kept"] == expect_kept
        ok = ok and kept_ok
        notes.append(f"kept before filter {st['kept']} (expected {expect_kept}: {'ok' if kept_ok else 'DIFFERENT'})")
    if not ok and g3 and ours and {(c, s + 1, e + 1) for c, s, e in ours} == g3:
        notes.append("hint: the G3 coordinates equal the reader's calls shifted by +1")
    line = (f"{strain}: {'PASS' if ok else 'FAIL'}; records {st['records']}, FILTER PASS {st['passed']}, non-INS dropped {st['non_ins_dropped']}, "
            f"size dropped {st['size_dropped']}, kept {st['kept']}; kept on scored contigs inside the mask {len(ours)}; G3 calls {len(g3)}; "
            f"only in the reader {only_ours}; only in G3 {only_g3}")
    if notes:
        line += "; " + "; ".join(notes)
    return ok, line


def fly(a) -> int:
    mask = L.read_bed(a.mask)
    expect = {}
    for kv in a.expect_kept:
        k, _, v = kv.partition("=")
        if not v.strip().isdigit():
            raise SystemExit(f"--expect-kept {kv!r}: use STRAIN=n")
        expect[k] = int(v)
    cols = dict(chrom_col=a.chrom_col, start_col=a.start_col, end_col=a.end_col)
    allok = True
    for strain in a.strains:
        ok, line = check_strain(strain, a.vcf.format(strain=strain), a.calls.format(strain=strain), mask, list(a.contigs), cols, expect.get(strain))
        allok &= ok
        print(line)
    print("ALL PASS" if allok else "FAIL")
    return 0 if allok else 1


def count(a) -> int:
    raw, st = S.read_insurveyor(a.vcf)
    sc = dict(contigs=set(a.contigs), include=L.read_bed(a.mask) if a.mask else None, mask=None)
    in_scope = S.scope_filter(raw, sc)
    print(f"records {st['records']}; FILTER PASS {st['passed']}; non-INS dropped {st['non_ins_dropped']}; size dropped {st['size_dropped']}; "
          f"kept {st['kept']}; kept in scope {len(in_scope)} (contigs {', '.join(a.contigs)}; windows {'from ' + Path(a.mask).name if a.mask else 'none'})")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fly", help="the G3 fly control")
    f.add_argument("--strains", nargs="+", required=True)
    f.add_argument("--vcf", required=True, help="path of the G3 out.pass.vcf.gz with {strain}")
    f.add_argument("--calls", required=True, help="path of the G3 calls.tsv with {strain}")
    f.add_argument("--mask", required=True, help="dm6_euchromatin_TEforest.bed")
    f.add_argument("--contigs", nargs="+", default=FLY_CONTIGS)
    f.add_argument("--expect-kept", nargs="*", default=[], help="STRAIN=n: the reader keeps n records before the contig and mask filter")
    f.add_argument("--chrom-col", default=None)
    f.add_argument("--start-col", default=None)
    f.add_argument("--end-col", default=None)
    c = sub.add_parser("count", help="counts of one VCF (Cvi-0)")
    c.add_argument("--vcf", required=True)
    c.add_argument("--mask", default=None, help="the scored windows of the accession (BED)")
    c.add_argument("--contigs", nargs="+", default=S.DEFAULT_CONTIGS)
    a = ap.parse_args(argv)
    return fly(a) if a.cmd == "fly" else count(a)


if __name__ == "__main__":
    sys.exit(main())
