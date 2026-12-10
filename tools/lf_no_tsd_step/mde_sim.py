#!/usr/bin/env python3
"""Smallest detectable F1 difference between two gates on Cvi-0 (analysis freeze v4, section 11, table T13). Labels only, no
features, no model. Run it on a laptop or in the cloud before any fit.

Procedure (section 11, steps 1 to 5)
  1. Gate X admits each gate row with y = 1 with probability r and each y = 0 or middle row with probability f. Operating points
     (r, f) = (.97, .57), (.90, .30), (.80, .15).
  2. Gate Y has the same f and recall r + delta. X and Y draw their decisions independently.
  3. For each delta, 200 pairs. Each pair is scored with the real scorer (``score_arms``: current calls + the admitted rows that survive
     the later steps, one-to-one matching, 1 Mb blocks of the whole genome) and the paired block bootstrap (5,000 draws, the same draws
     for X and Y). One random stream, ``numpy.random.default_rng(20261213)``, drives everything in a fixed order: per pair, first the
     X uniform numbers (one per gate row, in row order), then the Y uniform numbers, then the 5,000 multinomial block-count vectors.
     Points run one after the other in the order above, delta after delta.
  4. delta starts at .01 and rises in steps of .01 (integers of hundredths, no float drift) until at least 80% of the pairs have a CI
     lower bound above 0. It stops at 1 - r.
  5. The mean F1 difference (Y minus X, point estimates) at that delta is reported for each point. A point that does not reach 80% by
     delta = 1 - r is reported "not reached", with the share at each delta. The frozen value is the largest mean difference over the
     points that reach 80%; "not reached" when no point does.

``--subsample-rows N`` is the second run (section 12.3 step 2). The freeze says "subsamples Cvi-0 rows to the size of the no-TSD ground
truth". This file reads that as: draw N of the gate rows first (from the same stream, before the pairs) and let only those rows be
admitted by either gate. The current calls and the ground truth stay whole. If the orchestrator wants another reading (for example
scaling the ground truth too), say so before the sealed step.

Later steps (``--later-steps on``, the default) run on the admitted rows as in every arm of ``score_arms.py``.

Output: ``mde_t13.json`` and ``mde_t13.md`` in ``--out``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import objective as O  # noqa: E402
import score_arms as S  # noqa: E402

SEED = O.SEED_SIM
POINTS = [(0.97, 0.57), (0.90, 0.30), (0.80, 0.15)]
PAIRS, DRAWS, TARGET = 200, 5000, 0.8


def steps_for(r: float) -> int:
    """Number of delta steps of .01 that fit between 0 and 1 - r (integer hundredths)."""
    return int(round((1.0 - r) * 100))


def simulate(unit, ctx, rows, blocks, rng, points=POINTS, pairs=PAIRS, draws=DRAWS, later=True, target=TARGET, log=print) -> dict:
    """``rows``: the gate rows that can be admitted. Returns dict(points=[...], frozen=...)."""
    y1 = np.array([r["level"] == "y1" for r in rows])
    n = len(rows)
    p_uni = np.full(blocks.n, 1.0 / blocks.n)

    def score(mask: np.ndarray):
        adm = [r for r, k in zip(rows, mask) if k]
        sv = ctx.survivors(adm) if later else adm
        c = unit.count(sv)
        tp, calls = blocks.vectors(c)
        return S.prf(c["tp"], c["calls"], c["sites"])[2], tp, calls

    out = []
    for r, f in points:
        shares, means, reached = [], [], None
        for k in range(1, steps_for(r) + 1):
            delta = k / 100.0
            lo_pos, diffs = 0, []
            for _ in range(pairs):
                ux = rng.random(n)
                uy = rng.random(n)
                mx = np.where(y1, ux < r, ux < f)
                my = np.where(y1, uy < r + delta, uy < f)
                W = rng.multinomial(blocks.n, p_uni, size=draws).astype(float)
                fx, tpx, cx = score(mx)
                fy, tpy, cy = score(my)
                d = S.f1_draws(W, tpy, cy, blocks.sites_vec) - S.f1_draws(W, tpx, cx, blocks.sites_vec)
                lo, _ = S.ci(d)
                lo_pos += int(lo > 0)
                diffs.append(fy - fx)
            share, mean = lo_pos / pairs, float(np.mean(diffs))
            shares.append(dict(delta=delta, share=share, mean_f1_diff=mean))
            log(f"  point r={r} f={f} delta={delta:.2f}: share {share:.3f}, mean F1 difference {mean:.4f}")
            if share >= target:
                reached = dict(delta=delta, share=share, mean_f1_diff=mean)
                break
        out.append(dict(r=r, f=f, reached=reached is not None, at=reached, delta_max=steps_for(r) / 100.0, shares=shares))
    got = [p["at"]["mean_f1_diff"] for p in out if p["reached"]]
    return dict(points=out, frozen=max(got) if got else "not reached")


def to_markdown(res: dict, meta: dict) -> str:
    lines = ["# T13 Smallest detectable F1 difference (Cvi-0 simulation)", "",
             f"Seed {meta['seed']}, {meta['pairs']} pairs per delta, {meta['draws']} bootstrap draws, 1 Mb blocks ({meta['blocks']} blocks), "
             f"{meta['gate_rows']} gate rows ({meta['y1']} y = 1, {meta['y0']} y = 0, {meta['middle']} middle), "
             f"later steps {'on' if meta['later_steps'] else 'off'}" + (f", {meta['subsample_rows']} rows subsampled" if meta["subsample_rows"] else "") + ".",
             "", "| Operating point (r, f) | Reached 80% | delta | Mean F1 difference | Shares by delta |", "|---|---|---|---|---|"]
    for p in res["points"]:
        shares = ", ".join(f"{s['delta']:.2f}: {s['share']:.2f}" for s in p["shares"])
        if p["reached"]:
            lines.append(f"| ({p['r']}, {p['f']}) | yes | {p['at']['delta']:.2f} | {p['at']['mean_f1_diff']:.4f} | {shares} |")
        else:
            lines.append(f"| ({p['r']}, {p['f']}) | not reached by delta = {p['delta_max']:.2f} | | | {shares} |")
    fr = res["frozen"]
    lines += ["", f"Frozen value: {fr if isinstance(fr, str) else format(fr, '.4f')}", ""]
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--layer", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--sizes", required=True, help="chrom_sizes.tsv (the 121 blocks of Cvi-0 come from it)")
    ap.add_argument("--constants", default=None)
    ap.add_argument("--species", default="A. thaliana")
    ap.add_argument("--later-steps", choices=("on", "off"), default="on")
    ap.add_argument("--subsample-rows", type=int, default=None, help="second run: only N randomly chosen gate rows can be admitted")
    ap.add_argument("--pairs", type=int, default=PAIRS, help="tests only")
    ap.add_argument("--draws", type=int, default=DRAWS, help="tests only")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    ctx, rows = O.build_context(a.rows, a.layer, a.truth, a.constants)
    layer, truth = O.read_layer(a.layer), O.read_truth_scoped(a.truth)
    sizes = O._read_tsv_rows(a.sizes)
    gate = [r for r in rows if r["species"] == a.species and r["gate"] == 1]
    if not gate:
        raise SystemExit(f"no gate rows of {a.species}")
    samples = {r["sample"] for r in rows if r["species"] == a.species}
    unit = S.Unit(f"sim:{a.species}", a.species, layer, truth, samples, gate, kind="full")
    warnings: list[str] = []
    blocks = S.Blocks(unit, S.PRESETS[S.preset_for(a.species)], sizes, warnings)
    rng = np.random.default_rng(SEED)
    pool = gate
    if a.subsample_rows:
        if a.subsample_rows > len(gate):
            raise SystemExit("--subsample-rows is larger than the number of gate rows")
        pick = np.sort(rng.choice(len(gate), size=a.subsample_rows, replace=False))
        pool = [gate[i] for i in pick]
    lv = {k: sum(1 for r in gate if r["level"] == k) for k in ("y1", "y0", "middle")}
    print(f"{a.species}: {len(gate)} gate rows {lv}, {blocks.n} blocks, {unit.n_sites} sites, {len(unit.base[sorted(samples)[0]])} current calls", flush=True)
    t0 = time.time()
    res = simulate(unit, ctx, pool, blocks, rng, pairs=a.pairs, draws=a.draws, later=a.later_steps == "on")
    meta = dict(seed=SEED, pairs=a.pairs, draws=a.draws, blocks=blocks.n, gate_rows=len(gate), later_steps=a.later_steps == "on",
                subsample_rows=a.subsample_rows, seconds=round(time.time() - t0, 1), warnings=warnings, species=a.species, **lv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "mde_t13.json").write_text(json.dumps(dict(meta=meta, result=res), indent=1))
    (out / "mde_t13.md").write_text(to_markdown(res, meta))
    print(to_markdown(res, meta))
    return 0


if __name__ == "__main__":
    sys.exit(main())
