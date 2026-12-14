"""The no-TSD step of the library-free layer (Phase 6): a gate that admits family calls the family-identity filter drops.

A gate row is a family call with status DROPPED_RULE_C (either scan) that passes the one-site check (check = 1) and lies in the scope
of the run (inclusion list, mask, scored contigs; with no scope file every place is in scope). These are the rows of set (a) with
gate = 1 in the Phase 5 feature job (``tools/lf_no_tsd_step/build_features.py``). The arm says which gate rows are admitted:

    current    none. The layer runs as before and writes the same files (the gate is not called).
    junction   every gate row (the paper's lead arm: the one-site check alone).
    hand       the hand rule of ``hand_rule.py`` with a thresholds file (``thresholds_hand_final.json`` or a fold file).
    lgbm       the LightGBM gate: a model file and a threshold file; a row is admitted when its score is at least the threshold.

An admitted row skips the family-identity filter and meets the later statuses in code order (first scan: NEAR_EVITEA, DROPPED_CHECK,
the resident-copy test, the single-copy rule, the local heterozygous guard; second scan: NEAR_EVITEA and the same later steps). The
guard's confirmed places stay those of the current calls (Phase 5 judged the guard against the current layer). Every arm keeps the
current calls and the TSD skip.

The features are the Phase 5 features: this module loads ``build_features.py``, ``lf_common.py`` and ``hand_rule.py`` from
``tools/lf_no_tsd_step`` (or another folder) and checks their sha256 against the Phase 5 files before use. They read the places tables
and segment files that the run has just written, the family records of the run (status, c, check, e) and the reference, so a cluster
uid ``<run>:<scan>:<cluster>`` must use the run name of the Phase 5 manifest (``run``) for the pair sampling seeds to agree. The C22
control (the feature c against the run's own c) stops the run when they differ by more than 1e-9.

The gate is passed into ``runtime.run_library_free`` and ``assemble.assemble`` like ``tsd_skip`` and ``het_guard``; it is no switch of
``Options``, so the identity of saved scan pieces does not change.
"""

from __future__ import annotations

import hashlib
import importlib
import json
import math
import sys
import time
from collections import defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path

from ..errors import InputContractError

__all__ = ["ARMS", "PHASE5_TOOLS", "FROZEN_FINAL", "Gate", "DECISION_COLUMNS", "decisions_tsv_bytes", "file_sha256"]

ARMS = ("current", "junction", "hand", "lgbm")
# sha256 of the Phase 5 feature code (SCRIPT_HASHES.sha256 at commit 12957040; unchanged at 43a43c99)
PHASE5_TOOLS = {
    "build_features.py": "ab3dd07ae03ea8afe7004fd8b43685bb5150602ae674428d4c266a6241504ac1",
    "lf_common.py": "74b5784d77753e613dea67cd0920985ed28e88a14566ba9fdb82f5d006e1d916",
    "hand_rule.py": "c26879703d7351eea8e8c516d5ef8da2495bcbccf7fda6d8a40b2b302082339e",
}
# sha256 of the frozen final gate files (results/P5_s6_freeze_5541672/frozen/)
FROZEN_FINAL = {
    "thresholds_hand_final.json": "eab82085b0a4f23bce1fe14fa11e302f71ffab3a04bb2e8ef7fc301cbb5cad42",
    "model_lgbm_final.bin": "b33493d494267cf8129318e10f1117c85371e2980c20509054c42099817fec17",
    "threshold_lgbm_final.json": "68e99f4588f4b28172f0d18d70c5e7e696e89963f8935b6e8aaf63b3d9068b34",
}
C22_TOLERANCE = 1e-9
DECISION_COLUMNS = ("row_id", "species", "sample", "run", "scan", "chrom", "bL", "cluster", "arm", "score", "threshold", "admit", "status")


def file_sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _default_tools() -> Path:
    return Path(__file__).resolve().parents[3] / "tools" / "lf_no_tsd_step"


@dataclass
class Gate:
    """``--gate`` and its files. ``bind`` adds the files of one run; ``decide`` gives the admitted rows."""

    arm: str = "current"
    thresholds: Path | None = None          # hand: thresholds JSON
    model: Path | None = None               # lgbm: model file
    threshold: Path | None = None           # lgbm: threshold JSON ({"threshold": t, ...})
    sample: str = ""
    run: str = ""
    species: str = ""
    scope_include: Path | None = None
    scope_mask: Path | None = None
    scope_contigs: Path | None = None
    tools: Path | None = None
    expected: dict = field(default_factory=dict)     # file name -> sha256 the gate files must have (``--gate-hashes``)
    workers: int = 1
    files: dict = field(default_factory=dict)        # bound: places, segments, second_places, second_segments, reference
    decisions: list = field(default_factory=list)    # after decide: one record per gate row

    @property
    def on(self) -> bool:
        return self.arm != "current"

    # ------------------------------------------------------------------------------------------------ set-up
    def check(self) -> dict:
        """Refuse a gate that cannot run (before the scan starts); return the hashes of its files and tools."""
        if self.arm not in ARMS:
            raise InputContractError(f"--gate must be one of {', '.join(ARMS)}")
        if not self.on:
            return {}
        need = {"hand": ("thresholds",), "lgbm": ("model", "threshold")}.get(self.arm, ())
        for k in need:
            if getattr(self, k) is None:
                raise InputContractError(f"--gate {self.arm} needs --gate-{k}")
        for k in ("thresholds", "model", "threshold"):
            if getattr(self, k) is not None and k not in need:
                raise InputContractError(f"--gate-{k} is not used by --gate {self.arm}")
        if not self.run or not self.sample or not self.species:
            raise InputContractError("--gate needs --gate-run, --gate-sample and --gate-species (the names of the Phase 5 manifest: "
                                     "the run name is part of the pair sampling seeds)")
        out = {"files": {}, "tools": {}}
        for k in need:
            p = Path(getattr(self, k))
            if not p.is_file():
                raise InputContractError(f"--gate-{k}: no file {p}")
            h = file_sha256(p)
            want = self.expected.get(p.name)
            if want is not None and want != h:
                raise InputContractError(f"--gate-{k}: sha256 of {p.name} is {h}, --gate-hashes says {want}")
            out["files"][p.name] = dict(sha256=h, frozen_final=FROZEN_FINAL.get(p.name) == h)
        tools = Path(self.tools) if self.tools is not None else _default_tools()
        for name, want in PHASE5_TOOLS.items():
            p = tools / name
            if not p.is_file():
                raise InputContractError(f"--gate-tools: no {name} in {tools}")
            h = file_sha256(p)
            if h != want:
                raise InputContractError(f"{p}: sha256 {h} is not the Phase 5 file ({want})")
            out["tools"][name] = h
        out["tools_dir"] = str(tools)
        for k in ("scope_include", "scope_mask", "scope_contigs"):
            p = getattr(self, k)
            if p is not None:
                if not Path(p).is_file():
                    raise InputContractError(f"--gate-{k.replace('_', '-')}: no file {p}")
                out["files"][Path(p).name] = dict(sha256=file_sha256(p))
        return out

    def bind(self, *, places, segments, reference, second_places=None, second_segments=None) -> "Gate":
        """A copy of this gate for one run: the places tables and segment files the run wrote, and its reference FASTA."""
        return replace(self, files=dict(places=str(places), segments=str(segments), reference=str(reference),
                                        second_places=str(second_places) if second_places else "",
                                        second_segments=str(second_segments) if second_segments else ""),
                       decisions=[])

    def _modules(self):
        tools = Path(self.tools) if self.tools is not None else _default_tools()
        if str(tools) not in sys.path:
            sys.path.insert(0, str(tools))
        BF = importlib.import_module("build_features")
        HR = importlib.import_module("hand_rule")
        for mod, name in ((BF, "build_features.py"), (HR, "hand_rule.py"), (BF.L, "lf_common.py")):
            h = file_sha256(mod.__file__)
            if h != PHASE5_TOOLS[name]:
                raise InputContractError(f"{mod.__file__}: sha256 {h} is not the Phase 5 file (another module of that name was imported?)")
        return BF, HR, BF.L

    def _scope(self, L) -> dict:
        sc = dict(contigs=None, include=None, mask=None)
        if self.scope_contigs:
            sc["contigs"] = {ln.strip() for ln in open(self.scope_contigs) if ln.strip()}
        if self.scope_include:
            sc["include"] = L.read_bed(str(self.scope_include))
        if self.scope_mask:
            sc["mask"] = L.read_bed(str(self.scope_mask))
        return sc

    # ------------------------------------------------------------------------------------------------ decision
    def decide(self, family_index: dict, *, c_priority: bool = True, c_min: int = 3) -> tuple[set, dict]:
        """(admitted keys, report). ``family_index``: (scan, chrom, bL text, cluster) -> dict(status, c, check, e) as the family table
        writes them, for every family call of the run with its current status. A key is (scan, chrom, bL int, cluster)."""
        if not self.on:
            return set(), {}
        if not self.files:
            raise InputContractError("the gate is not bound to a run (Gate.bind)")
        t0 = time.time()
        BF, HR, L = self._modules()
        run = dict(run=self.run, sample=self.sample, places=self.files["places"], segments=self.files["segments"],
                   second_places=self.files["second_places"], second_segments=self.files["second_segments"])
        members = BF.load_members(run, self.species, family_index)
        clusters: dict[str, list] = defaultdict(list)
        for m in members:
            clusters[m.uid].append(m)
        scope = self._scope(L)
        gate_m = [m for m in members if m.meta["fam_status"] == "DROPPED_RULE_C" and L.fnum(m.meta["check_stored"]) == 1.0
                  and BF.in_scope(scope, m.chrom, m.bL)]
        set_a = sum(1 for m in members if m.meta["fam_status"] == "DROPPED_RULE_C")
        report: dict = dict(arm=self.arm, run=self.run, sample=self.sample, species=self.species, set_a=set_a, gate_rows=len(gate_m),
                            c22_rule=dict(first_pass_priority=bool(c_priority), identity_min_comparisons=int(c_min)))
        scores: list = [""] * len(gate_m)
        thr = ""
        vecs: list = [None] * len(gate_m)
        if self.arm == "junction":
            admit = [True] * len(gate_m)
        else:
            vecs, c_diff = self._features(BF, L, gate_m, clusters, c_priority, c_min)
            report["c22_vs_family_c"] = dict(n=len(c_diff), max_abs_diff=max(c_diff) if c_diff else None)
            if c_diff and max(c_diff) > C22_TOLERANCE:
                raise InputContractError(f"gate: C22 differs from the run's c by {max(c_diff)} (> {C22_TOLERANCE}): the features are not "
                                         "the Phase 5 features")
            if self.arm == "hand":
                import numpy as np

                thetas = HR.load_thresholds(Path(self.thresholds).read_text())
                ix = {k: L.FEATURE_COLUMNS.index(v) for k, v in HR.FEATURES.items()}
                col = lambda k: np.array([v[ix[k]] for v in vecs], dtype=float)  # noqa: E731
                admit = [bool(a) for a in HR.admit(col("end_low"), col("end_match"), col("o"), col("two_sided"), *thetas)] if vecs else []
                report["thresholds"] = json.loads(Path(self.thresholds).read_text())
            else:
                import lightgbm as lgb
                import numpy as np

                thr = float(json.loads(Path(self.threshold).read_text())["threshold"])
                if vecs:
                    booster = lgb.Booster(model_file=str(self.model))
                    sc = np.asarray(booster.predict(np.vstack(vecs).astype(float)), dtype=float)
                    scores = [float(s) for s in sc]
                admit = [s >= thr for s in scores]
                report["threshold"] = thr
                report["lightgbm"] = lgb.__version__
        admitted = set()
        self.decisions = []
        for m, a, s, v in zip(gate_m, admit, scores, vecs):
            key = (m.scan, m.chrom, m.bL, m.cluster)
            if a:
                admitted.add(key)
            self.decisions.append(dict(row_id="|".join(map(str, m.key)), species=self.species, sample=self.sample, run=self.run, scan=m.scan,
                                       chrom=m.chrom, bL=m.bL, cluster=m.cluster, arm=self.arm, score=s, threshold=thr, admit=int(a),
                                       status="DROPPED_RULE_C", key=key, feat=v))
        report.update(admitted=len(admitted), admitted_by_scan={s: sum(1 for k in admitted if k[0] == s) for s in ("first", "second")},
                      seconds=round(time.time() - t0, 1))
        return admitted, report

    def _features(self, BF, L, gate_m, clusters, c_priority, c_min):
        """54-feature vectors of the gate rows (``build_features.process_species`` order) and the C22 differences."""
        import numpy as np

        if not gate_m:
            return [], []
        need = sorted({m.uid for m in gate_m}, key=lambda u: -len(clusters[u]))
        refs = L.read_fasta(self.files["reference"])
        BF._ST.update(clusters={u: clusters[u] for u in need}, refs=refs, c_priority=c_priority, c_min=c_min)
        try:
            if self.workers > 1 and len(need) > 1:
                import multiprocessing as mp

                with mp.get_context("fork").Pool(self.workers) as pool:
                    results = list(pool.imap_unordered(BF.cluster_job, need, chunksize=1))
            else:
                results = [BF.cluster_job(u) for u in need]
        finally:
            BF._ST.clear()
        cres = {}
        for uid, sfs, c in results:
            for m, s in zip(clusters[uid], sfs):
                m.feat = s
            cres[uid] = c
        mem = [m for u in need for m in clusters[u]]
        BF.ref31_pass(mem, refs)
        for u in need:
            cres[u]["C36_ref31_median"] = L.median([m.feat["S17_ref31"] for m in clusters[u]])
        vecs, c_diff = [], []
        for m in gate_m:
            c = cres[m.uid]
            if not math.isnan(m.meta["c_stored"]) and not math.isnan(c["C22_c"]):
                c_diff.append(abs(m.meta["c_stored"] - c["C22_c"]))
            feat = dict(m.feat)
            feat.update({k: v for k, v in c.items() if k in L.CLUSTER_FEATURES})
            feat["S18_two_sided"] = float(m.two)
            missing = [k for k in L.FEATURE_COLUMNS if k not in feat]
            if missing:
                raise RuntimeError(f"gate: features not built: {missing}")
            vecs.append(np.array([feat[k] for k in L.FEATURE_COLUMNS], dtype=float))
        return vecs, c_diff


def _cell(v) -> str:
    if isinstance(v, float):
        return "" if math.isnan(v) else repr(v)
    return str(v)


def decisions_tsv_bytes(decisions) -> bytes:
    lines = ["\t".join(DECISION_COLUMNS)]
    for d in decisions:
        lines.append("\t".join(_cell(d[c]) for c in DECISION_COLUMNS))
    return ("\n".join(lines) + "\n").encode("utf-8")
