#!/usr/bin/env python3
"""Diagnostic for the C22 control of ``build_features.py``: why does C22 differ from the ``c`` stored in the family table?

For each named cluster it prints the members, the stored ``c`` / ``c_pairs`` / ``c_used`` of the family table, and ``c`` under these readings of
"the members of the cluster", each as (c, pairs, used) and the difference to the stored c:

    R1 build_features   what build_features.py writes as C22: reading R4 (it must equal R4; before the fix it was R2)
    R2 plain            ``calling.feat_c`` on all members: the run with first_pass_priority off and identity_min_comparisons 0
                        (``Options.previous()``)
    R3 priority         first_pass_priority on, no minimum: members keep only plain-extension segments (``priority.cluster_members``)
    R4 priority+min3    the defaults of ``Options`` (first_pass_priority on, identity_min_comparisons 3): the R3 members, all members
                        when R3 gives fewer than 3 usable pairs, NaN when both give fewer
    R5 min3             first_pass_priority off, identity_min_comparisons 3 (R2, or NaN below 3 usable pairs)

R1 must equal R4 (the test suite checks it). The diagnostic job of 10 Dec found the stored c equal to R4 in 12 of 12 clusters.
If it equals none, the members or the segments differ from the run (other places or family files, a regrouped second scan, other run
folder). Compare ``c_pairs`` and ``c_used`` first: they show whether the member set is the same.

Reads: the manifest of build_features.py. Writes nothing except ``--out`` (a TSV of every pair, with --pairs). Computes only the pairs of the named
clusters, so it is small. A cluster is named ``<run>:<scan>:<cluster>`` (the cluster uid of the row tables, scan = first or second)::

    python3 diag_c22.py --manifest manifest.tsv --species "A. thaliana" --clusters A_Cvi0:first:30 A_Cvi0:second:38 ...
"""

from __future__ import annotations

import argparse
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402
import build_features as B  # noqa: E402

CL, P = B.CL, B.P


def rows_of(run: dict, scan: str):
    pf = run["places"] if scan == "first" else run.get("second_places", "")
    sf = run["segments"] if scan == "first" else run.get("second_segments", "")
    if not pf:
        raise SystemExit(f"{run['run']}: no {scan} scan in the manifest")
    return L.read_places(pf), L.read_segments(sf)


def mean_stat(v):
    return "nan" if v is None else f"{v:.6f}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--clusters", nargs="+", required=True, help="run:scan:cluster, e.g. A_Cvi0:first:30 (up to about 10)")
    ap.add_argument("--evitea-src", default=None)
    ap.add_argument("--pairs", default=None, help="write every pair (cluster, reading R1, i, j, identity) to this TSV")
    ap.add_argument("--max-members", type=int, default=12, help="members listed per cluster")
    a = ap.parse_args(argv)
    if a.evitea_src:
        L.add_evitea_src(a.evitea_src)
        import importlib
        importlib.reload(CL)
    from evitea.library_free import assemble as AS  # noqa: E402  (for _judged, the rule of the run)
    from evitea.library_free import priority as PR  # noqa: E402

    man = B.read_manifest(a.manifest)[a.species]
    runs = {r["run"]: r for r in man["runs"]}
    cache_rows: dict = {}
    pair_out = open(a.pairs, "w") if a.pairs else None
    if pair_out:
        pair_out.write("cluster\ti\tj\tidentity\n")
    print(f"evitea src: {Path(CL.__file__).resolve().parents[2]}   calling.C_MAXPAIRS={CL.C_MAXPAIRS} C_SEED={CL.C_SEED} SEG_MIN={CL.SEG_MIN}")
    t0 = time.time()
    for name in a.clusters:
        run_name, scan, cl = name.split(":")
        run = runs[run_name]
        if (run_name, scan) not in cache_rows:
            cache_rows[(run_name, scan)] = rows_of(run, scan)
        places, segs = cache_rows[(run_name, scan)]
        fam = B.read_family_index(run["family_table"])
        mine = [p for p in places if p["cluster"] == cl]
        grouped = [p for p in mine if p["stage"] == "S4_pass" and p["dup"] != "1"]
        stored = {(r.get("c", ""), r.get("c_pairs", ""), r.get("c_used", "")) for k, r in fam.items() if k[0] == scan and k[3] == cl}
        print(f"\n=== {name}: {len(mine)} places rows with this cluster number, {len(grouped)} S4_pass non-dup members")
        print("stored (c, c_pairs, c_used) in the family table:", sorted(stored) if stored else "none (no family call in this cluster)")
        print(f"{'#':>3} {'chrom':<10} {'bL':>10} {'delta':>5} {'two':>3} {'lseg':>5} {'rseg':>5} {'lstop':<10} {'rstop':<10} {'walked':>6}")
        for k, p in enumerate(grouped[:a.max_members]):
            print(f"{k:>3} {p['chrom']:<10} {p['bL']:>10} {p.get('delta', ''):>5} {p.get('two_sided', ''):>3} {p['lseg_len']:>5} {p['rseg_len']:>5} "
                  f"{(p.get('lstop') or '-'):<10} {(p.get('rstop') or '-'):<10} {(p.get('walked') or '-'):>6}")
        if len(grouped) > a.max_members:
            print(f"    ... {len(grouped) - a.max_members} more")
        allm = PR.cluster_members(places, segs, priority=False).get(cl, [])
        prio = PR.cluster_members(places, segs, priority=True).get(cl, [])
        n_prio = sum(1 for m in prio if m)
        print(f"members: all {len(allm)} (with a segment: {sum(1 for m in allm if m)}), after the priority rule {len(prio)} (with a segment: {n_prio}); "
              f"priority rule changes the set: {prio != allm}")
        n = len(allm)
        total = n * (n - 1) // 2
        print(f"pairs: {total} possible, {min(total, CL.C_MAXPAIRS)} used (cap {CL.C_MAXPAIRS}{', sampled with seed ' + str(CL.C_SEED) if total > CL.C_MAXPAIRS else ', all pairs'})")
        # R1: the build_features reading
        r1 = B.identity_features(name, [list(m) for m in allm], [list(m) for m in prio], 3)
        rd = {"R1 build_features": (r1["C22_c"], r1["c_pairs"], r1["c_used"])}
        rd["R2 plain"] = CL.feat_c(allm)
        rd["R3 priority"] = CL.feat_c(prio)
        rd["R4 priority+min3"] = AS._judged(prio, allm, 3, None)
        rd["R5 min3"] = AS._judged(allm, allm, 3, None)
        sc = next(iter(stored))[0] if stored and next(iter(stored))[0] != "" else None
        scv = float(sc) if sc is not None else None
        for k, (c, np_, nu) in rd.items():
            diff = "" if scv is None else f"  diff to stored {abs(c - scv):.3g}" if c == c else "  (nan)"
            print(f"  {k:<18} c={mean_stat(c)}  pairs={np_}  used={nu}{diff}")
        if pair_out:
            seglists = [list(m) for m in allm]
            if total > CL.C_MAXPAIRS:
                import numpy as np
                sel = np.sort(np.random.default_rng(CL.C_SEED).choice(total, CL.C_MAXPAIRS, replace=False))
                ii, jj = L.pair_from_index(n, sel)
                pr = list(zip(ii.tolist(), jj.tolist()))
            else:
                pr = [(i, j) for i in range(n) for j in range(i + 1, n)]
            for i, j in pr:
                v = CL.pair_identity(seglists[i], seglists[j]) if seglists[i] and seglists[j] else None
                pair_out.write(f"{name}\t{i}\t{j}\t{'' if v is None else v}\n")
    print(f"\nrun time {time.time() - t0:.1f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
