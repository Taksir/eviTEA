#!/usr/bin/env python3
"""Phase 6 go/stop check: the decisions of the gate inside the layer against the Phase 5 decisions. Text work only.

Input: ``library_free_gate_decisions.tsv`` of one layer run (``evitea library-free --gate ...``), and

* hand or lgbm: the Phase 5 decision file of the same arm (``decisions_<arm>.tsv``: outer, fold, row_id, score, admit) with the outer
  split and fold whose model the run used (``--outer loso --fold "A. thaliana"`` for a training species, ``--outer final --fold all``
  or a sealed-look decision file for Sha, Kyo and the held-out species). Only the Phase 5 rows of the run's sample are compared.
* junction: the Phase 5 row table of the species (``<species>.rows.tsv.gz``); the gate rows of the run must be the rows with gate = 1 of
  its sample and run.

The check passes when the row sets are equal and every admit flag (and, for lgbm, every score, as text) is equal. Writes a JSON
report to ``--out`` (or stdout) and exits 1 on a difference.

    python3 gate_check.py --pipeline run/library_free_gate_decisions.tsv --phase5 decisions_lgbm.tsv --outer loso --fold "A. thaliana"
    python3 gate_check.py --pipeline run/library_free_gate_decisions.tsv --rows features_v2/A_thaliana.rows.tsv.gz
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lf_common as L  # noqa: E402


def read_tsv(path) -> list[dict]:
    return L.read_places(path)


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compare(pipeline: list[dict], phase5: dict[str, dict], arm: str) -> dict:
    got = {r["row_id"]: r for r in pipeline}
    if len(got) != len(pipeline):
        raise SystemExit("the pipeline decision file names a row twice")
    only_pipe = sorted(set(got) - set(phase5))
    only_p5 = sorted(set(phase5) - set(got))
    admit_diff, score_diff, max_abs = [], [], 0.0
    for rid in sorted(set(got) & set(phase5)):
        a, b = got[rid], phase5[rid]
        if int(a["admit"]) != int(b["admit"]):
            admit_diff.append(rid)
        if arm == "lgbm":
            if a["score"] != b["score"]:
                score_diff.append(rid)
            max_abs = max(max_abs, abs(float(a["score"]) - float(b["score"])))
    ok = not (only_pipe or only_p5 or admit_diff or score_diff)
    return dict(pass_=ok, rows_pipeline=len(got), rows_phase5=len(phase5), only_pipeline=len(only_pipe), only_phase5=len(only_p5),
                admit_differ=len(admit_diff), score_differ=len(score_diff), score_max_abs_diff=max_abs if arm == "lgbm" else None,
                admitted_pipeline=sum(int(r["admit"]) for r in got.values()), admitted_phase5=sum(int(r["admit"]) for r in phase5.values()),
                examples=dict(only_pipeline=only_pipe[:5], only_phase5=only_p5[:5], admit_differ=admit_diff[:5], score_differ=score_diff[:5]))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pipeline", required=True, help="library_free_gate_decisions.tsv of the layer run")
    ap.add_argument("--phase5", help="decisions_<arm>.tsv of Phase 5 (hand, lgbm)")
    ap.add_argument("--outer", help="outer split of the Phase 5 decisions (loso, final, ...); default: all rows of the file")
    ap.add_argument("--fold", help="fold of the Phase 5 decisions (the species name for loso)")
    ap.add_argument("--rows", nargs="+", help="Phase 5 row tables (junction)")
    ap.add_argument("--out", help="JSON report (default: stdout)")
    a = ap.parse_args(argv)
    pipe = read_tsv(a.pipeline)
    arms = {r["arm"] for r in pipe}
    samples = {r["sample"] for r in pipe}
    runs = {r["run"] for r in pipe}
    if len(arms) > 1 or len(samples) > 1 or len(runs) > 1:
        raise SystemExit(f"one arm, sample and run per pipeline file (found {arms}, {samples}, {runs})")
    if not pipe:
        print("note: the pipeline file has no gate row", file=sys.stderr)
    arm = next(iter(arms), "")
    sample, run = next(iter(samples), ""), next(iter(runs), "")
    report = dict(pipeline=a.pipeline, pipeline_sha256=sha(a.pipeline), arm=arm, sample=sample, run=run)
    if a.rows:
        if arm and arm != "junction":
            raise SystemExit("--rows compares the gate row set of a junction run; give --phase5 for hand and lgbm")
        p5 = {}
        for path in a.rows:
            for r in read_tsv(path):
                if r["gate"] == "1" and r["sample"] == sample and r["run"] == run:
                    p5[r["row_id"]] = dict(admit=1, score="")
        report.update(phase5=a.rows, phase5_sha256=[sha(p) for p in a.rows])
        res = compare(pipe, p5, "junction")
    else:
        if not a.phase5:
            ap.error("give --phase5 (hand, lgbm) or --rows (junction)")
        p5 = {}
        for r in read_tsv(a.phase5):
            if a.outer and r.get("outer") != a.outer:
                continue
            if a.fold and r.get("fold") != a.fold:
                continue
            if r["row_id"].split("|", 1)[0] != sample:
                continue
            if r["row_id"] in p5:
                raise SystemExit(f"{a.phase5}: {r['row_id']} twice for outer {a.outer} fold {a.fold}; name the fold")
            p5[r["row_id"]] = r
        report.update(phase5=a.phase5, phase5_sha256=sha(a.phase5), outer=a.outer, fold=a.fold)
        res = compare(pipe, p5, arm)
    res["pass"] = res.pop("pass_")
    report.update(res)
    text = json.dumps(report, indent=1)
    if a.out:
        Path(a.out).write_text(text + "\n")
    print(text)
    print("PASS" if report["pass"] else "FAIL", file=sys.stderr)
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
