#!/usr/bin/env python3
"""Objective J, emulated later steps, one-to-one matching and the nested gate procedure of Part 2
(analysis freeze v4, sections 5, 9 and 11). Fits no model by itself: ``train_lgbm.py`` and ``train_cnn.py`` supply the learners.

What is here

* ``match_one_to_one``    interval distance <= 500 bp, most matches first, then least total distance (rulebook, P3 note, L14).
* ``make_layer``          writes ``layer.tsv.gz`` (every family-table record with its scope flag), ``truth_scoped.tsv.gz`` and
                          ``chrom_sizes.tsv`` from the feature-job manifest. Text work only.
* ``species_constants``   TP0_s, calls0_s and T_s of section 9 (whole-sample values), from the two files above.
* ``Context``             the constants, the heterozygous-site guard decision of every candidate row (computed once, against the
                          current layer, with ``het_guard.apply`` and a small adapter, R15) and the NEAR_FIRST_PASS neighbours.
* ``Evaluator``           J of section 9 for an admit mask over a set of rows.
* ``select_threshold``    the threshold t of a learned gate (section 9): highest J over the scores, ties to the higher t, a row
                          is admitted when its score is at least t.
* ``row_weights``         the weights of section 8.3.
* ``run_outer``           the nested procedure for one learner: inner out-of-fold scores, t, outer fit, test decisions.
* ``run_hand_outer``      the same for the hand rule (``hand_rule.fit`` on the outer-training rows, J as objective).

Choices of this file where the freeze is silent (all can be reversed; they are hashed with the script):

1. A call is a family-table record with status ADDED or NEAR_EVITEA in the scored scope (``CALL_STATUSES``). In no-library mode
   only ADDED occurs. The check ``TP0`` against the truth file's ``called`` column is printed by ``constants``.
2. Rows that survive the later steps (A_s) are the admitted rows that the heterozygous-site guard keeps and that NEAR_FIRST_PASS
   keeps. DROPPED_CHECK cannot fire (a gate row has check = 1). NEAR_EVITEA has no effect. A second-scan row is NEAR_FIRST_PASS
   when a first-pass family-table record (any status) or an admitted first-scan row lies within 500 bp.
3. U_s counts the distinct ground-truth sites that no current call matches (``truth_called`` is not 1) within 500 bp of a surviving
   admitted y = 1 row. Sites are keyed by (sample, site id).
4. Candidate thresholds of a learned gate are the distinct inner out-of-fold scores. "Admit nothing" is not a candidate.
5. k of section 8.3 is the number of training species with at least one labelled (y = 0 or y = 1) row.
6. A learner whose inner training rows hold one class gives every row of that inner fold the share of y = 1 in the training rows.
7. The guard's confirmed places of a run are the first-scan records with status ADDED, NEAR_EVITEA or DROPPED_HOM_REGION (the
   last was ADDED before the guard), judged by ``het_guard.confirmed``.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hand_rule as HR  # noqa: E402
import lf_common as L  # noqa: E402
import make_folds as MF  # noqa: E402

NEAR_BP = 500
CALL_STATUSES = ("ADDED", "NEAR_EVITEA")
SEED_LGBM, SEED_CNN, SEED_SIM = 20261211, 20261212, 20261213
BLASTN_PATH = "/work/users/t/a/taksir/mousevita/envs/asm/bin/blastn"     # BLAST 2.17.0+, read only, outside the project folder (section 15)
PINS = {"lightgbm": "4.7.0", "torch": "2.15.0"}          # section 8 (R8); pyarrow 23.0.1 is recorded, not enforced
LAYER_COLUMNS = ["run", "sample", "species", "scan", "chrom", "bL", "bR", "tsd", "cluster", "status", "e", "in_scope"]
TRUTH_COLUMNS = ["sample", "species", "chrom", "start", "end", "site_id", "class", "called", "in_scope"]


# ------------------------------------------------------------------------------------------------ environment
def environment_report() -> dict:
    """Versions of the interpreter and the packages that matter, for ``environment_at_run.json``."""
    import importlib
    import platform

    out = dict(python=sys.version.split()[0], platform=platform.platform())
    for pkg in ("numpy", "scipy", "pyarrow", "lightgbm", "torch", "parasail"):
        try:
            mod = importlib.import_module(pkg)
            out[pkg] = getattr(mod, "__version__", "unknown")
        except Exception:                                   # noqa: BLE001
            out[pkg] = None
    import os
    import shutil
    import subprocess

    out["blastn"], out["blastn_path"] = None, None
    for exe in (shutil.which("blastn"), os.environ.get("LF_BLASTN"), BLASTN_PATH):    # PATH first, then the project copy (section 15)
        if not exe or not os.path.exists(exe):
            continue
        try:
            v = subprocess.run([exe, "-version"], capture_output=True, text=True, timeout=20).stdout.split("\n")[0].strip() or None
        except Exception:                                   # noqa: BLE001
            continue
        if v:
            out["blastn"], out["blastn_path"] = v, exe
            break
    return out


def check_environment(need=("lightgbm",)) -> dict:
    """Stop when a package of ``PINS`` is missing or has another version (the local tag ``+cpu`` is ignored)."""
    rep = environment_report()
    for pkg in need:
        have = rep.get(pkg)
        if have is None:
            raise RuntimeError(f"{pkg} is not installed (the freeze needs {pkg} {PINS[pkg]})")
        if have.split("+")[0] != PINS[pkg]:
            raise RuntimeError(f"{pkg} {have} found, the freeze needs {PINS[pkg]}")
    return rep


# ------------------------------------------------------------------------------------------------ matching
def _hungarian(cost: list[list[float]]) -> list[int]:
    """Minimum-cost assignment of every row to a column (rows <= columns). Returns the column of each row."""
    n, m = len(cost), len(cost[0])
    inf = float("inf")
    u, v, p, way = [0.0] * (n + 1), [0.0] * (m + 1), [0] * (m + 1), [0] * (m + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [inf] * (m + 1)
        used = [False] * (m + 1)
        while True:
            used[j0] = True
            i0, delta, j1 = p[j0], inf, 0
            for j in range(1, m + 1):
                if not used[j]:
                    cur = cost[i0 - 1][j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j], way[j] = cur, j0
                    if minv[j] < delta:
                        delta, j1 = minv[j], j
            for j in range(m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    ans = [-1] * n
    for j in range(1, m + 1):
        if p[j]:
            ans[p[j] - 1] = j - 1
    return ans


def assign(cost: list[list[float]]) -> list[tuple[int, int]]:
    """(row, column) pairs of a minimum-cost assignment of a rectangular matrix (all of the smaller side)."""
    n, m = len(cost), len(cost[0])
    if n <= m:
        return [(i, j) for i, j in enumerate(_hungarian(cost))]
    t = [[cost[i][j] for i in range(n)] for j in range(m)]
    return [(i, j) for j, i in enumerate(_hungarian(t))]


def match_one_to_one(calls, sites, tol: int = NEAR_BP) -> tuple[list[tuple[int, int]], int]:
    """One-to-one matching of calls to sites. ``calls``: (chrom, position) or (chrom, lo, hi) (a call interval, closed). ``sites``:
    (chrom, start, end), closed intervals. A pair needs interval distance <= tol (the gap between the two intervals; a point is [x, x]).
    The matching has the most pairs, and among those the least total distance.
    Returns ([(call index, site index)], total distance). Ties are settled by index order (deterministic)."""
    by_site: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for j, (ch, s, e) in enumerate(sites):
        by_site[ch].append((int(s), int(e), j))
    span, starts = {}, {}
    for ch, v in by_site.items():
        v.sort()
        starts[ch] = [x[0] for x in v]
        span[ch] = max(x[1] - x[0] for x in v)
    edges: dict[int, dict[int, int]] = {}
    for i, call in enumerate(calls):
        ch = call[0]
        lo, hi = (int(call[1]), int(call[1])) if len(call) == 2 else (int(call[1]), int(call[2]))
        v = by_site.get(ch)
        if not v:
            continue
        a = bisect.bisect_left(starts[ch], lo - tol - span[ch])
        b = bisect.bisect_right(starts[ch], hi + tol)
        for s, e, j in v[a:b]:
            d = L.interval_gap(lo, hi, s, e)
            if d <= tol:
                edges.setdefault(i, {})[j] = d
    # connected components of the edge graph
    parent: dict = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, nb in edges.items():
        for j in nb:
            ra, rb = find(("c", i)), find(("s", j))
            if ra != rb:
                parent[rb] = ra
    comps: dict = defaultdict(lambda: ([], []))
    for i, nb in edges.items():
        r = find(("c", i))
        comps[r][0].append(i)
        for j in nb:
            if j not in comps[r][1]:
                comps[r][1].append(j)
    pairs, total = [], 0
    big = 1e7
    for r in sorted(comps, key=lambda k: min(comps[k][0])):
        ci, sj = sorted(comps[r][0]), sorted(comps[r][1])
        if len(ci) == 1 or len(sj) == 1:
            if len(ci) == 1:
                i = ci[0]
                j = min(edges[i], key=lambda jj: (edges[i][jj], jj))
            else:
                j = sj[0]
                i = min(ci, key=lambda ii: (edges[ii][j], ii))
            pairs.append((i, j))
            total += edges[i][j]
            continue
        cost = [[float(edges[i].get(j, big)) for j in sj] for i in ci]
        for a, b in assign(cost):
            if cost[a][b] < big:
                pairs.append((ci[a], sj[b]))
                total += int(cost[a][b])
    pairs.sort()
    return pairs, total


# ------------------------------------------------------------------------------------------------ files
def _read_tsv_rows(path) -> list[dict]:
    return L.read_places(path)


def read_layer(path) -> list[dict]:
    rows = _read_tsv_rows(path)
    for r in rows:
        r["bL"] = int(r["bL"])
        r["e_f"] = L.fnum(r.get("e"))
        r["in_scope"] = int(r["in_scope"] or 0)
    return rows


def read_truth_scoped(path) -> list[dict]:
    rows = _read_tsv_rows(path)
    for r in rows:
        r["start"], r["end"] = int(r["start"]), int(r["end"])
        r["in_scope"] = int(r["in_scope"] or 0)
    return rows


def enrich_rows(rows: list[dict]) -> list[dict]:
    """Add the parsed fields the objective uses: ``e_f`` (family-table e), ``sites`` (list of (sample, site id, called))."""
    for r in rows:
        r["e_f"] = L.fnum(r.get("e")) if not isinstance(r.get("e"), float) else r["e"]
        ids = [x for x in (r.get("truth_ids") or "").split(";") if x]
        called = (r.get("truth_called") or "").split(";")
        called += [""] * (len(ids) - len(called))
        r["sites"] = [(r["sample"], i, c in ("1", "yes", "true", "True")) for i, c in zip(ids, called)]
        r["in_scope"] = int(r.get("in_scope") or 0)
    return rows


def _read_scope(run: dict) -> dict:
    sc = dict(contigs=None, include=None, mask=None)
    if run.get("scope_contigs"):
        sc["contigs"] = {ln.strip() for ln in open(run["scope_contigs"], encoding="utf-8") if ln.strip()}
    if run.get("scope_include"):
        sc["include"] = L.read_bed(run["scope_include"])
    if run.get("scope_mask"):
        sc["mask"] = L.read_bed(run["scope_mask"])
    return sc


def make_layer(manifest: str, out: str, log=print) -> dict:
    """Write ``layer.tsv.gz``, ``truth_scoped.tsv.gz`` and ``chrom_sizes.tsv`` from the manifest of ``build_features.py``."""
    import build_features as BF

    man = BF.read_manifest(manifest)
    outp = Path(out)
    outp.mkdir(parents=True, exist_ok=True)
    n_layer = n_truth = 0
    with gzip.open(outp / "layer.tsv.gz", "wt", encoding="utf-8", newline="") as lay, \
            gzip.open(outp / "truth_scoped.tsv.gz", "wt", encoding="utf-8", newline="") as tru, \
            open(outp / "chrom_sizes.tsv", "w", encoding="utf-8") as cs:
        lay.write("\t".join(LAYER_COLUMNS) + "\n")
        tru.write("\t".join(TRUTH_COLUMNS) + "\n")
        cs.write("species\tsample\tchrom\tlength\tscored\n")
        for species, cfg in man.items():
            scopes = {run["run"]: _read_scope(run) for run in cfg["runs"]}
            by_sample: dict[str, list[dict]] = defaultdict(list)
            for run in cfg["runs"]:
                by_sample[run["sample"]].append(run)
                for r in _read_tsv_rows(run["family_table"]):
                    scan = r.get("scan") or "first"
                    ins = int(BF.in_scope(scopes[run["run"]], r["chrom"], int(r["bL"])))
                    lay.write("\t".join(str(x) for x in (run["run"], run["sample"], species, scan, r["chrom"], r["bL"], r.get("bR", ""),
                                                         r.get("tsd", ""), r["cluster"], r.get("status", ""), r.get("e", ""), ins)) + "\n")
                    n_layer += 1
            if cfg.get("truth"):
                for r in _read_tsv_rows(cfg["truth"]):
                    runs = by_sample.get(r["sample"], [])
                    ins = int(any(BF.in_scope(scopes[x["run"]], r["chrom"], int(r["start"])) for x in runs))
                    tru.write("\t".join(str(x) for x in (r["sample"], species, r["chrom"], r["start"], r["end"], r.get("site_id", ""),
                                                         r.get("class", ""), r.get("called", ""), ins)) + "\n")
                    n_truth += 1
            refs = L.read_fasta(cfg["reference"])
            for sample, runs in by_sample.items():
                contigs = None
                for x in runs:
                    if scopes[x["run"]]["contigs"] is not None:
                        contigs = (contigs or set()) | scopes[x["run"]]["contigs"]
                for ch, seq in refs.items():
                    cs.write(f"{species}\t{sample}\t{ch}\t{len(seq)}\t{int(contigs is None or ch in contigs)}\n")
    log(f"layer rows {n_layer}, truth rows {n_truth}")
    return dict(layer_rows=n_layer, truth_rows=n_truth)


# ------------------------------------------------------------------------------------------------ constants
def species_constants(layer: list[dict], truth: list[dict]) -> dict[str, dict]:
    """Per species: calls0 (in-scope current calls), T (in-scope ground-truth sites), TP0 (sites matched by one-to-one matching of the
    current calls) and ``TP0_called_flag`` (the truth file's own ``called`` column, a control)."""
    out: dict[str, dict] = {}
    calls: dict[tuple, list] = defaultdict(list)
    sites: dict[tuple, list] = defaultdict(list)
    for r in layer:
        if r["status"] in CALL_STATUSES and r["in_scope"]:
            calls[(r["species"], r["sample"])].append((r["chrom"], *L.call_span(r["bL"], r.get("bR"))) if L.call_interval_species(r["species"]) else (r["chrom"], r["bL"]))
    for r in truth:
        if r["in_scope"]:
            sites[(r["species"], r["sample"])].append(r)
    for sp, sm in sorted(set(calls) | set(sites)):
        d = out.setdefault(sp, dict(TP0=0, calls0=0, T=0, TP0_called_flag=0))
        c, s = calls.get((sp, sm), []), sites.get((sp, sm), [])
        pairs, _ = match_one_to_one(c, [(x["chrom"], x["start"], x["end"]) for x in s])
        d["TP0"] += len(pairs)
        d["calls0"] += len(c)
        d["T"] += len(s)
        d["TP0_called_flag"] += sum(1 for x in s if x["called"] in ("1", "yes", "true"))
    return out


# ------------------------------------------------------------------------------------------------ context and objective
class Context:
    """Constants per species, guard decisions and first-pass neighbours of the candidate rows.

    ``constants``: species -> dict(TP0, calls0, T). ``layer``: records of ``layer.tsv.gz``. ``rows``: row table rows (enriched)."""

    def __init__(self, constants: dict, layer: list[dict], rows: list[dict]):
        self.constants = constants
        self.first_pos: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
        for r in layer:
            if r["scan"] == "first":
                self.first_pos[r["run"]][r["chrom"]].append(r["bL"])
        for run in self.first_pos.values():
            for v in run.values():
                v.sort()
        self.guard_drop = self._guard(layer, rows)
        self.near_layer = {r["row_id"]: (r["scan"] == "second" and self._within(self.first_pos.get(r["run"], {}), r["chrom"], r["bL"]))
                           for r in rows}

    @staticmethod
    def _within(pos: dict, chrom: str, x: int, d: int = NEAR_BP) -> bool:
        v = pos.get(chrom)
        if not v:
            return False
        j = bisect.bisect_left(v, x - d)
        return j < len(v) and v[j] <= x + d

    @staticmethod
    def _guard(layer: list[dict], rows: list[dict]) -> dict[str, bool]:
        """row_id -> True when the heterozygous-site guard drops the row if it were an added call (against the current layer)."""
        L.add_evitea_src()
        from evitea.library_free import het_guard as HG

        by_run_items: dict[str, list] = defaultdict(list)
        for r in layer:
            if r["scan"] != "first":
                continue
            before = "ADDED" if r["status"] == "DROPPED_HOM_REGION" else r["status"]
            e = r["e_f"]
            if HG.confirmed("first", before, {"bL": str(r["bL"]), "bR": r.get("bR", ""), "tsd": r.get("tsd", "")}, e):
                by_run_items[r["run"]].append((r["chrom"], r["bL"], bool(e > HG.HOM_MAX)))
        cand: dict[tuple, list[dict]] = defaultdict(list)
        for r in rows:
            if r.get("set") in ("a", "b") and r.get("in_scope", 1):
                cand[(r["run"], r["scan"])].append(r)
        out: dict[str, bool] = {}
        for run in {k[0] for k in cand}:
            items = by_run_items.get(run, [])
            guard = HG.Guard(on=True, fixed=HG.Profile.build(items), source="current layer")
            passes = []
            for scan in ("first", "second"):
                rr = cand.get((run, scan), [])
                if not rr:
                    continue
                pa = SimpleNamespace(scan=scan, places=[{"chrom": r["chrom"], "bL": str(r["bL"])} for r in rr],
                                     calls=list(range(len(rr))), e={i: r["e_f"] for i, r in enumerate(rr)})
                passes.append((pa, {i: "ADDED" for i in range(len(rr))}, rr))
            HG.apply(guard, items, [(pa, st) for pa, st, _ in passes])
            for pa, st, rr in passes:
                for i, r in enumerate(rr):
                    out[r["row_id"]] = st[i] != "ADDED"
        return out

    # a plain (slow, clear) version of the later steps, used by the scorer and by the tests of ``Evaluator``
    def survivors(self, admitted: list[dict]) -> list[dict]:
        first_adm: dict[str, dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
        for r in admitted:
            if r["scan"] == "first":
                first_adm[r["run"]][r["chrom"]].append(r["bL"])
        for run in first_adm.values():
            for v in run.values():
                v.sort()
        out = []
        for r in admitted:
            if self.guard_drop.get(r["row_id"], False):
                continue
            if r["scan"] == "second" and (self.near_layer.get(r["row_id"], False)
                                          or self._within(first_adm.get(r["run"], {}), r["chrom"], r["bL"])):
                continue
            out.append(r)
        return out


class Evaluator:
    """J of section 9 for admit masks over ``rows`` (a fixed list of candidate rows, enriched).

    J = mean over the species present in ``rows`` of F1_s = 2 (TP0_s + U_s) / (calls0_s + |A_s| + T_s)."""

    def __init__(self, rows: list[dict], ctx: Context):
        self.rows, self.ctx = rows, ctx
        self.species = sorted({r["species"] for r in rows})
        sp_ix = {s: k for k, s in enumerate(self.species)}
        self.sp = np.array([sp_ix[r["species"]] for r in rows], dtype=int)
        self.base = np.array([not ctx.guard_drop.get(r["row_id"], False) and not ctx.near_layer.get(r["row_id"], False) for r in rows],
                             dtype=bool)
        self.is_y1 = np.array([r.get("level") == "y1" for r in rows], dtype=bool)
        site_ix: dict = {}
        self.y1_sites: dict[int, list[int]] = {}
        for i, r in enumerate(rows):
            if self.is_y1[i]:
                self.y1_sites[i] = [site_ix.setdefault(k, len(site_ix)) for k in ((s[0], s[1]) for s in r["sites"] if not s[2])]
        # second-scan rows and the first-scan rows of the same run within 500 bp (an admitted first-scan row also blocks them)
        first = defaultdict(list)
        for i, r in enumerate(rows):
            if r["scan"] == "first":
                first[(r["run"], r["chrom"])].append((r["bL"], i))
        for v in first.values():
            v.sort()
        self.first_nb: dict[int, np.ndarray] = {}
        for i, r in enumerate(rows):
            if r["scan"] != "second":
                continue
            v = first.get((r["run"], r["chrom"]))
            if not v:
                continue
            keys = [x[0] for x in v]
            lo, hi = bisect.bisect_left(keys, r["bL"] - NEAR_BP), bisect.bisect_right(keys, r["bL"] + NEAR_BP)
            if hi > lo:
                self.first_nb[i] = np.array([x[1] for x in v[lo:hi]], dtype=int)
        for s in self.species:
            if s not in ctx.constants:
                raise KeyError(f"no constants for species {s}")

    def surviving(self, mask: np.ndarray) -> np.ndarray:
        surv = np.asarray(mask, dtype=bool) & self.base
        for i, nb in self.first_nb.items():
            if surv[i] and np.asarray(mask, dtype=bool)[nb].any():
                surv[i] = False
        return surv

    def detail(self, mask: np.ndarray) -> dict[str, dict]:
        surv = self.surviving(mask)
        out = {}
        for k, s in enumerate(self.species):
            sel = self.sp == k
            a = int((surv & sel).sum())
            u: set = set()
            for i in np.flatnonzero(surv & sel & self.is_y1):
                u.update(self.y1_sites[int(i)])
            c = self.ctx.constants[s]
            out[s] = dict(A=a, U=len(u), F1=2 * (c["TP0"] + len(u)) / (c["calls0"] + a + c["T"]) if (c["calls0"] + a + c["T"]) else float("nan"))
        return out

    def __call__(self, mask: np.ndarray) -> float:
        d = self.detail(mask)
        return float(np.mean([v["F1"] for v in d.values()])) if d else float("nan")


def select_threshold(scores: np.ndarray, evaluator: Evaluator) -> tuple[float, float]:
    """(t, J). The candidates are the distinct scores. J of the best; ties go to the higher t. A row is admitted when score >= t."""
    scores = np.asarray(scores, dtype=float)
    best_j, best_t = None, None
    for t in sorted(set(scores.tolist()), reverse=True):
        j = evaluator(scores >= t)
        if best_j is None or j > best_j:
            best_j, best_t = j, t
    if best_t is None:
        return float("inf"), evaluator(np.zeros(len(scores), dtype=bool))
    return best_t, best_j


# ------------------------------------------------------------------------------------------------ weights, labels
def labelled(rows: list[dict]) -> list[dict]:
    return [r for r in rows if r.get("level") in ("y1", "y0")]


def labels(rows: list[dict]) -> np.ndarray:
    return np.array([1.0 if r["level"] == "y1" else 0.0 for r in rows])


def row_weights(rows: list[dict]) -> np.ndarray:
    """Weights of section 8.3 for labelled rows. Each species with labelled rows gets 1/k; inside a species the classes present share
    it equally. The weights sum to 1."""
    sp: dict[str, dict[int, int]] = defaultdict(lambda: {0: 0, 1: 0})
    for r in rows:
        sp[r["species"]][int(r["level"] == "y1")] += 1
    k = len(sp)
    w = np.zeros(len(rows))
    for i, r in enumerate(rows):
        c = sp[r["species"]]
        y = int(r["level"] == "y1")
        classes = int(c[0] > 0) + int(c[1] > 0)
        w[i] = 1.0 / (k * classes * c[y])
    return w


def median_round_half_up(vals: list[int]) -> int:
    return int(math.floor(float(np.median(vals)) + 0.5))


# ------------------------------------------------------------------------------------------------ nested procedure
def read_roles(path) -> list[dict]:
    return _read_tsv_rows(path)


def _group_roles(roles: list[dict], outers=None, folds=None):
    g: dict[tuple, list[dict]] = defaultdict(list)
    for r in roles:
        if outers and r["outer"] not in outers:
            continue
        if folds and r["fold"] not in folds:
            continue
        g[(r["outer"], r["fold"])].append(r)
    return g


def run_outer(rows_by_id: dict[str, dict], roles: list[dict], ctx: Context, learner, outers=None, folds=None, log=print) -> dict:
    """The nested procedure for one learner (``learner.fit(train_rows, valid_rows=None, epochs=None) -> (model, info)`` and
    ``learner.predict(model, rows) -> array``). Returns dict(decisions=[...], folds=[...], models={(outer, fold): model})."""
    decisions, fold_info, models = [], [], {}
    for (outer, fold), rl in sorted(_group_roles(roles, outers, folds).items()):
        train = [rows_by_id[r["row_id"]] for r in rl if r["role"] == "train"]
        inner_of = {r["row_id"]: r["inner_fold"] for r in rl if r["role"] == "train"}
        test = [rows_by_id[r["row_id"]] for r in rl if r["role"] == "test"]
        inner_names = sorted({inner_of[r["row_id"]] for r in train})
        oof = np.full(len(train), np.nan)
        epochs_seen = []
        for k in inner_names:
            val_ix = [i for i, r in enumerate(train) if inner_of[r["row_id"]] == k]
            tr = labelled([r for r in train if inner_of[r["row_id"]] != k])
            val = [train[i] for i in val_ix]
            y = labels(tr)
            if len(tr) == 0 or y.min() == y.max():
                oof[val_ix] = float(y.mean()) if len(tr) else 0.0
                continue
            model, info = learner.fit(tr, valid_rows=labelled(val))
            oof[val_ix] = learner.predict(model, val)
            if info.get("best_epoch") is not None:
                epochs_seen.append(int(info["best_epoch"]))
        info_f = dict(outer=outer, fold=fold, train=len(train), test=len(test), inner_folds=inner_names)
        if not train:
            fold_info.append(info_f)
            continue
        ev = Evaluator(train, ctx)
        t, j = select_threshold(oof, ev) if len(train) and not np.isnan(oof).any() else (float("inf"), float("nan"))
        tr_all = labelled(train)
        y_all = labels(tr_all)
        model = None
        if len(tr_all) and y_all.min() != y_all.max():
            epochs = median_round_half_up(epochs_seen) if epochs_seen else None
            model, finfo = learner.fit(tr_all, epochs=epochs)
            info_f["epochs"] = epochs
            info_f["fit"] = {k: v for k, v in finfo.items() if k != "history"}
        info_f.update(threshold=t, J_train=j, inner_epochs=epochs_seen)
        models[(outer, fold)] = model
        if test and model is not None:
            sc = learner.predict(model, test)
            for r, s in zip(test, sc):
                decisions.append(dict(outer=outer, fold=fold, row_id=r["row_id"], species=r["species"], sample=r["sample"],
                                      score=float(s), admit=int(s >= t), threshold=t))
        fold_info.append(info_f)
        log(f"{outer}/{fold}: train {len(train)} test {len(test)} t={t:.4f} J={j:.4f}")
    return dict(decisions=decisions, folds=fold_info, models=models)


def run_hand_outer(rows_by_id: dict[str, dict], roles: list[dict], ctx: Context, outers=None, folds=None, log=print) -> dict:
    """The hand rule in every outer fold: fit on the outer-training gate rows with J, apply to the test rows."""
    ix = {c: L.FEATURE_COLUMNS.index(c) for c in HR.FEATURES.values()}
    decisions, fold_info = [], []

    def col(rows, name):
        return np.array([r["feat"][ix[HR.FEATURES[name]]] for r in rows], dtype=float)

    for (outer, fold), rl in sorted(_group_roles(roles, outers, folds).items()):
        train = [rows_by_id[r["row_id"]] for r in rl if r["role"] == "train"]
        test = [rows_by_id[r["row_id"]] for r in rl if r["role"] == "test"]
        if not train:
            continue
        ev = Evaluator(train, ctx)
        res = HR.fit(col(train, "end_low"), col(train, "end_match"), col(train, "o"), col(train, "two_sided"), ev)
        if test:
            m = HR.admit(col(test, "end_low"), col(test, "end_match"), col(test, "o"), col(test, "two_sided"),
                         res["theta1"], res["theta2"], res["theta3"])
            for r, a in zip(test, m):
                decisions.append(dict(outer=outer, fold=fold, row_id=r["row_id"], species=r["species"], sample=r["sample"],
                                      score="", admit=int(a), threshold=""))
        fold_info.append(dict(outer=outer, fold=fold, train=len(train), test=len(test), thresholds=json.loads(HR.thresholds_json(res)),
                              J_train=res["J"], admitted_train=res["admitted"]))
        log(f"hand {outer}/{fold}: thresholds {fold_info[-1]['thresholds']} J={res['J']:.4f}")
    return dict(decisions=decisions, folds=fold_info)


# ------------------------------------------------------------------------------------------------ loading
def read_feature_table(paths, row_ids: set[str] | None = None) -> dict[str, np.ndarray]:
    """row_id -> the 54 features in ``lf_common.FEATURE_COLUMNS`` order, from ``*.features.parquet``."""
    import pyarrow.parquet as pq

    out: dict[str, np.ndarray] = {}
    for p in paths:
        t = pq.read_table(p, columns=["row_id"] + L.FEATURE_COLUMNS)
        ids = t.column("row_id").to_pylist()
        mat = np.column_stack([np.asarray(t.column(c).to_numpy(zero_copy_only=False), dtype=float) for c in L.FEATURE_COLUMNS])
        for k, rid in enumerate(ids):
            if row_ids is None or rid in row_ids:
                out[rid] = mat[k]
    return out


def load_rows(rows_paths, feature_paths=None, gate_only=True) -> list[dict]:
    rows = enrich_rows(MF.read_rows(rows_paths))
    if gate_only:
        rows = [r for r in rows if r["gate"] == 1]
    if feature_paths:
        feats = read_feature_table(feature_paths, {r["row_id"] for r in rows})
        for r in rows:
            r["feat"] = feats.get(r["row_id"])
            if r["feat"] is None:
                raise KeyError(f"no features for {r['row_id']}")
    return rows


def write_decisions(path, decisions: list[dict]) -> None:
    cols = ["outer", "fold", "row_id", "species", "sample", "score", "admit", "threshold"]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for d in decisions:
            fh.write("\t".join(str(d[c]) for c in cols) + "\n")


def build_context(rows_paths, layer_path, truth_path, constants_path=None) -> tuple[Context, list[dict]]:
    """Context over ALL rows of the row tables (the guard is evaluated for set (a) and (b) rows). Returns (context, all rows)."""
    all_rows = enrich_rows(MF.read_rows(rows_paths))
    layer = read_layer(layer_path)
    if constants_path:
        const = json.loads(Path(constants_path).read_text())
    else:
        const = species_constants(layer, read_truth_scoped(truth_path))
    return Context(const, layer, all_rows), all_rows


# ------------------------------------------------------------------------------------------------ shared command line of the learners
def add_common_args(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--rows", nargs="+", required=True, help="the *.rows.tsv.gz files of build_features.py (all species)")
    ap.add_argument("--features", nargs="+", required=True, help="the *.features.parquet files of build_features.py")
    ap.add_argument("--folds", required=True, help="fold_roles.tsv of make_folds.py")
    ap.add_argument("--layer", required=True, help="layer.tsv.gz of objective.py layer")
    ap.add_argument("--truth", required=True, help="truth_scoped.tsv.gz of objective.py layer")
    ap.add_argument("--constants", default=None, help="constants.json (default: computed from --layer and --truth)")
    ap.add_argument("--outer", nargs="*", default=None, help="outer splits to run (splitA splitB loso final); default all")
    ap.add_argument("--fold", nargs="*", default=None, help="only these folds of the outer splits")
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-env-check", action="store_true", help="tests only: do not require the pinned library versions")


def run_learner_cli(a, name: str, make_learner, need=("lightgbm",), log=print) -> int:
    """Run ``run_outer`` for the learner ``make_learner(gate_rows)`` and write ``decisions_<name>.tsv``, ``folds_<name>.json``,
    ``environment_at_run.json`` and, when the final fit ran, the model file, the threshold file and their sha256 (section 12.2)."""
    import hashlib

    env = environment_report() if a.skip_env_check else check_environment(need)
    ctx, _ = build_context(a.rows, a.layer, a.truth, a.constants)
    gate = load_rows(a.rows, a.features)
    by_id = {r["row_id"]: r for r in gate}
    learner = make_learner(gate)
    res = run_outer(by_id, read_roles(a.folds), ctx, learner, a.outer, a.fold, log=log)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    write_decisions(out / f"decisions_{name}.tsv", res["decisions"])
    (out / f"folds_{name}.json").write_text(json.dumps(res["folds"], indent=1, default=str))
    (out / "environment_at_run.json").write_text(json.dumps(env, indent=1))
    final = res["models"].get(("final", "all"))
    if final is not None:
        mp = out / f"model_{name}_final.bin"
        learner.save(final, mp)
        info = next(f for f in res["folds"] if f["outer"] == "final")
        tp = out / f"threshold_{name}_final.json"
        tp.write_text(json.dumps(dict(threshold=info["threshold"], J_train=info["J_train"], epochs=info.get("epochs")), indent=1))
        (out / f"hashes_{name}_final.json").write_text(json.dumps(
            {mp.name: hashlib.sha256(mp.read_bytes()).hexdigest(), tp.name: hashlib.sha256(tp.read_bytes()).hexdigest()}, indent=1))
    return 0


# ------------------------------------------------------------------------------------------------ command line
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("layer", help="write layer.tsv.gz, truth_scoped.tsv.gz and chrom_sizes.tsv from the feature-job manifest")
    s.add_argument("--manifest", required=True)
    s.add_argument("--out", required=True)
    s = sub.add_parser("constants", help="write constants.json (TP0, calls0, T per species) and print the check against the called flag")
    s.add_argument("--layer", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("--out", required=True)
    sub.add_parser("env", help="print the versions of the interpreter and the packages (for the environment lock)")
    s = sub.add_parser("hand-fit", help="the hand rule in every outer fold")
    s.add_argument("--rows", nargs="+", required=True)
    s.add_argument("--features", nargs="+", required=True)
    s.add_argument("--folds", required=True, help="fold_roles.tsv of make_folds.py")
    s.add_argument("--layer", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("--constants", default=None)
    s.add_argument("--outer", nargs="*", default=None)
    s.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "env":
        print(json.dumps(environment_report(), indent=1))
    elif a.cmd == "layer":
        make_layer(a.manifest, a.out)
    elif a.cmd == "constants":
        c = species_constants(read_layer(a.layer), read_truth_scoped(a.truth))
        Path(a.out).write_text(json.dumps(c, indent=1, sort_keys=True))
        for sp, d in c.items():
            print(sp, d, "OK" if d["TP0"] == d["TP0_called_flag"] else "TP0 differs from the called flag")
    else:
        ctx, allr = build_context(a.rows, a.layer, a.truth, a.constants)
        gate = load_rows(a.rows, a.features)
        by_id = {r["row_id"]: r for r in gate}
        res = run_hand_outer(by_id, read_roles(a.folds), ctx, a.outer)
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        write_decisions(out / "decisions_hand.tsv", res["decisions"])
        (out / "folds_hand.json").write_text(json.dumps(res["folds"], indent=1, default=str))
        (out / "environment_at_run.json").write_text(json.dumps(environment_report(), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
