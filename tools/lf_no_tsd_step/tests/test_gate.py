"""The no-TSD gate in the layer (src/evitea/library_free/gate.py, Phase 6) on a small made-up run.

G1  arm current (and no gate) gives the same rows and summary as the layer without a gate.
G2  junction admits every gate row (DROPPED_RULE_C, check 1, in scope); they become ADDED; other rows keep their status.
G3  the gate rows and their 54 features equal the rows with gate = 1 of build_features.process_species on the same files.
G4  hand: theta3 0 admits none of the offset-0 rows, theta3 20 admits all; the decision file has one line per gate row.
G5  lgbm: a model file and a threshold file; admitted when the score is at least the threshold; scores equal Booster.predict.
G6  scope: a gate row outside the inclusion BED is not a gate row.
G7  the gate refuses a run without the TSD skip, missing files, and tools whose sha256 is not the Phase 5 file.
G8  the guard's confirmed places leave out the admitted calls.
G9  the command-line flags make the Gate (or None for current).
"""
import json
import random
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
sys.path.insert(0, str(TOOLS))
import lf_common as L  # noqa: E402

L.add_evitea_src()
from evitea.errors import InputContractError  # noqa: E402
from evitea.library_free import assemble as AS  # noqa: E402
from evitea.library_free import calling as CL  # noqa: E402
from evitea.library_free import gate as GT  # noqa: E402
from evitea.library_free import tsd_skip as TS  # noqa: E402
from evitea.library_free.options import Options  # noqa: E402

D0 = 20.0


class World:
    def __init__(self, seed=5):
        self.rng = random.Random(seed)
        self.genome = {"chrS": self.rnd(80_000)}

    def rnd(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def mutate(self, s, rate):
        return "".join(self.rng.choice([b for b in "ACGT" if b != c]) if self.rng.random() < rate else c for c in s)


class Table:
    def __init__(self, w):
        self.w, self.rows, self.segs, self.cluster = w, [], {}, 0

    def family(self, sites, e=0.0, tsd=5, diverged=False, ratio=1.0):
        w = self.w
        cl = str(self.cluster)
        self.cluster += 1
        body, rbody = w.rnd(220), w.rnd(160)
        for k, bL in enumerate(sites):
            ls = w.mutate(body, 0.08) if diverged else body
            rs = w.mutate(rbody, 0.08) if diverged else rbody
            T = int(round(ratio * D0))
            row = dict(chrom="chrS", first=str(bL - 10), last=str(bL), n_low="1", D=str(D0), stage="S4_pass", why="", bL=str(bL),
                       bR=str(bL - tsd), delta=str(tsd), tsd=str(tsd), two_sided="1", geno="het", fracL=str(e), fracR=str(e), rep="0.1",
                       lstop="support", rstop="support", rstat="break", seg_keep="L,R", seg_reject="", dup="0", cluster=cl,
                       track="family", fam_pair="1", fam_vtsd="1", target="", lseg_len=str(len(ls)), rseg_len=str(len(rs)),
                       chkL_T=str(T), chkL_junction=w.rnd(60), chkR_T=str(T), chkR_junction=w.rnd(60), origin="", walked="", bL0="")
            self.rows.append(row)
            self.segs[("chrS", str(bL), cl)] = dict(lseg=ls, rseg=rs)
        return cl

    def write(self, places, segments):
        head = list(self.rows[0])
        with open(places, "w") as fh:
            fh.write("\t".join(head) + "\n")
            for r in self.rows:
                fh.write("\t".join(r[c] for c in head) + "\n")
        with open(segments, "w") as fh:
            for (ch, bl, cl), d in self.segs.items():
                for side in ("lseg", "rseg"):
                    if side in d:
                        fh.write(f">{ch}:{bl}:{side}:cl{cl}\n{d[side]}\n")

    def get(self):
        return self.rows, self.segs


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("gate")
    w = World()
    first = Table(w)
    first.family([2000, 6000, 10000, 14000, 18000, 22000], tsd=5)                    # kept family: identical members
    first.family([30000, 33000, 36000, 39000, 42000, 45000], tsd=0, diverged=True)   # dropped by the filter, no TSD: gate rows
    first.family([50000, 53000, 56000, 59000, 62000], tsd=0, diverged=True, ratio=2.0)   # dropped, fails the check: not gate rows
    second = Table(w)
    second.family([70000, 72000, 74000, 76000, 78000], e=0.5, tsd=0, diverged=True)  # second scan, dropped by the filter, check 1
    ref = tmp / "ref.fa"
    ref.write_text(">chrS\n" + w.genome["chrS"] + "\n")
    first.write(tmp / "places.tsv", tmp / "segments.fa")
    second.write(tmp / "second_places.tsv", tmp / "second_segments.fa")
    return dict(tmp=tmp, w=w, first=first, second=second, ref=ref)


def assemble(run, gate=None, het_guard=None, tsd=True):
    opts = Options()
    skip = TS.Skip() if tsd else None
    bound = None
    if gate is not None:
        t = run["tmp"]
        bound = gate.bind(places=t / "places.tsv", segments=t / "segments.fa", reference=run["ref"],
                          second_places=t / "second_places.tsv", second_segments=t / "second_segments.fa")
    rows, summ = AS.assemble(run["first"].get(), run["second"].get(), CL.CallIndex({}), opts, identity_filter=True,
                             reference=run["w"].genome, tsd_skip=skip, het_guard=het_guard, gate=bound)
    return rows, summ, bound


def mkgate(arm, **kw):
    return GT.Gate(arm=arm, run="R1", sample="S1", species="SP", **kw)


def st(rows):
    return {(r.scan, r.bL): r.status for r in rows}


def test_g1_current_same(run):
    r0, s0, _ = assemble(run)
    r1, s1, _ = assemble(run, gate=mkgate("current"))
    assert repr(r0) == repr(r1) and repr(s0) == repr(s1) and "gate" not in s1
    stat = st(r0)
    assert stat[("first", 2000)] == "ADDED"
    assert {stat[("first", b)] for b in (30000, 33000, 36000)} == {"DROPPED_RULE_C"}
    assert {stat[("second", b)] for b in (70000, 72000)} == {"DROPPED_RULE_C"}


def test_g2_junction(run):
    r0, _, _ = assemble(run)
    r1, s1, g = assemble(run, gate=mkgate("junction"))
    a, b = st(r0), st(r1)
    gate_keys = {("first", x) for x in (30000, 33000, 36000, 39000, 42000, 45000)} | {("second", x) for x in (70000, 72000, 74000, 76000, 78000)}
    for k in a:
        if k in gate_keys:
            assert a[k] == "DROPPED_RULE_C" and b[k] == "ADDED", k
        else:
            assert a[k] == b[k], k
    assert s1["gate"]["gate_rows"] == 11 and s1["gate"]["admitted"] == 11
    assert s1["gate"]["admitted_statuses"] == {"ADDED": 11}
    assert {d["status"] for d in g.decisions} == {"ADDED"}
    text = GT.decisions_tsv_bytes(g.decisions).decode()
    assert text.splitlines()[0].split("\t") == list(GT.DECISION_COLUMNS) and len(text.splitlines()) == 12


def _phase5_features(run, rows, tmp):
    import build_features as BF

    fam = tmp / "family.tsv"
    fam.write_bytes(AS.family_calls_tsv_bytes(rows, extended=True))
    t = run["tmp"]
    man = tmp / "manifest.tsv"
    head = ["species", "sample", "run", "reference", "places", "segments", "second_places", "second_segments", "family_table"]
    man.write_text("\t".join(head) + "\n" + "\t".join(["SP", "S1", "R1", str(run["ref"]), str(t / "places.tsv"), str(t / "segments.fa"),
                                                        str(t / "second_places.tsv"), str(t / "second_segments.fa"), str(fam)]) + "\n")
    cfg = BF.read_manifest(str(man))["SP"]
    out = tmp / "feat"
    BF.process_species("SP", cfg, out, 1, lambda s: None)
    import pyarrow.parquet as pq

    tab = pq.read_table(out / "SP.features.parquet").to_pydict()
    return {rid: np.array([tab[c][k] for c in L.FEATURE_COLUMNS], dtype=float)
            for k, rid in enumerate(tab["row_id"]) if tab["gate"][k] == 1}


def test_g3_features_equal_phase5(run, tmp_path):
    thr = tmp_path / "t.json"
    thr.write_text(json.dumps({"o0": 1, "theta1": "off", "theta2": "off", "theta3": 20}, sort_keys=True))
    r0, _, _ = assemble(run)
    want = _phase5_features(run, r0, tmp_path)
    _, s1, g = assemble(run, gate=mkgate("hand", thresholds=thr))
    got = {d["row_id"]: d["feat"] for d in g.decisions}
    assert set(got) == set(want) and len(got) == 11
    for rid in got:
        assert np.array_equal(got[rid], want[rid], equal_nan=True), rid
    assert s1["gate"]["c22_vs_family_c"]["n"] == 11 and s1["gate"]["c22_vs_family_c"]["max_abs_diff"] <= 1e-9


def test_g4_hand(run, tmp_path):
    for theta3, n in ((0, 0), (20, 11)):
        thr = tmp_path / f"t{theta3}.json"
        thr.write_text(json.dumps({"o0": 1, "theta1": "off", "theta2": "off", "theta3": theta3}, sort_keys=True))
        rows, s, g = assemble(run, gate=mkgate("hand", thresholds=thr))
        assert s["gate"]["admitted"] == n and len(g.decisions) == 11
        assert sum(r.status == "ADDED" for r in rows if r.cluster in ("1",) and r.scan == "first") == (6 if n else 0)


def test_g5_lgbm(run, tmp_path):
    lgb = pytest.importorskip("lightgbm")
    rng = np.random.default_rng(0)
    x = rng.normal(size=(200, len(L.FEATURE_COLUMNS)))
    y = (x[:, 0] > 0).astype(int)
    b = lgb.train(dict(objective="binary", verbosity=-1, num_leaves=4, seed=1, deterministic=True, force_row_wise=True),
                  lgb.Dataset(x, label=y), num_boost_round=5)
    model = tmp_path / "m.bin"
    b.save_model(str(model))
    for t, n in ((0.0, 11), (1.1, 0)):
        tf = tmp_path / f"thr{t}.json"
        tf.write_text(json.dumps({"threshold": t}))
        _, s, g = assemble(run, gate=mkgate("lgbm", model=model, threshold=tf))
        assert s["gate"]["admitted"] == n
        sc = lgb.Booster(model_file=str(model)).predict(np.vstack([d["feat"] for d in g.decisions]))
        assert [d["score"] for d in g.decisions] == [float(v) for v in sc]
        assert all(d["admit"] == int(d["score"] >= t) for d in g.decisions)


def test_g6_scope(run, tmp_path):
    bed = tmp_path / "inc.bed"
    bed.write_text("chrS\t29000\t40000\n")            # first family 30000..39000 inside, 42000/45000 and the second scan outside
    rows, s, g = assemble(run, gate=mkgate("junction", scope_include=bed))
    assert s["gate"]["gate_rows"] == 4 and s["gate"]["admitted"] == 4
    stat = st(rows)
    assert stat[("first", 42000)] == "DROPPED_RULE_C" and stat[("first", 36000)] == "ADDED"


def test_g7_refusals(run, tmp_path):
    with pytest.raises(InputContractError):
        assemble(run, gate=mkgate("junction"), tsd=False)
    with pytest.raises(InputContractError):
        mkgate("hand").check()
    with pytest.raises(InputContractError):
        GT.Gate(arm="junction").check()                  # no run, sample, species
    with pytest.raises(InputContractError):
        GT.Gate(arm="bogus").check()
    other = tmp_path / "tools"
    other.mkdir()
    for name in GT.PHASE5_TOOLS:
        shutil.copy(TOOLS / name, other / name)
    with open(other / "hand_rule.py", "a") as fh:
        fh.write("\n# changed\n")
    with pytest.raises(InputContractError):
        mkgate("junction", tools=other).check()
    rep = mkgate("junction").check()
    assert rep["tools"] == GT.PHASE5_TOOLS
    thr = tmp_path / "t.json"
    thr.write_text("{}")
    with pytest.raises(InputContractError):
        mkgate("hand", thresholds=thr, expected={"t.json": "0" * 64}).check()
    assert mkgate("current").check() == {}


def test_g8_guard_profile(run, monkeypatch):
    from evitea.library_free import het_guard as HG

    seen = []
    real = HG.apply

    def spy(guard, items, passes):
        seen.append(list(items))
        return real(guard, items, passes)

    monkeypatch.setattr(HG, "apply", spy)
    assemble(run, het_guard=HG.Guard(on=True))
    assemble(run, gate=mkgate("junction"), het_guard=HG.Guard(on=True))
    assert seen[0] == seen[1] and len(seen[0]) == 6       # the kept family only, not the 6 admitted first-scan calls


def test_g9_cli(tmp_path):
    import argparse

    from evitea import cli

    ns = argparse.Namespace(gate="current", gate_thresholds=None, gate_model=None, gate_threshold=None, gate_scope_include=None,
                            gate_scope_mask=None, gate_scope_contigs=None, gate_tools=None, gate_run=None, gate_sample=None,
                            gate_species=None, gate_hashes=None, workers=4)
    assert cli._gate_from_args(ns) is None
    ns.gate_run = "R1"
    with pytest.raises(ValueError):
        cli._gate_from_args(ns)
    h = tmp_path / "h.json"
    h.write_text(json.dumps({"files": {"m.bin": "ab"}}))
    ns.gate, ns.gate_sample, ns.gate_species, ns.gate_hashes = "junction", "S1", "SP", str(h)
    g = cli._gate_from_args(ns)
    assert g.arm == "junction" and g.run == "R1" and g.expected == {"m.bin": "ab"} and g.workers == 4
