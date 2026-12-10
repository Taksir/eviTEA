#!/usr/bin/env python3
"""Folds of Part 2 (analysis freeze v4, sections 9 and 10). Reads the row tables of ``build_features.py``, fits nothing.

Outer splits
    splitA  Cvi-0 only. Five folds, one per chromosome. Tuning only.
    splitB  Cvi-0 only. Clusters form groups. The four groups with the most gate rows are the four test groups, largest first. Ties
            go to the group with the smaller lowest cluster number. Each fold leaves out one group. The training rows drop every row
            within 500 bp of a member of the test group. Tuning only.
    loso    leave one species out. One fold per species. A species with no gate row is a "no candidates" fold.
    final   one final fit on the gate rows of all species (section 12.2). No test rows.

Inner folds (section 9), for the training rows of each outer fold
    splitA  one training chromosome per inner fold
    splitB  the training groups, sorted by their gate rows in the training rows (largest first, ties to the smaller lowest cluster
            number), assigned round-robin to 5 inner folds. A group with no training gate row is left out.
    loso    one training species per inner fold (a species with at least one training gate row)
    final   one species per inner fold

Output files (``--out``):
    fold_roles.tsv   outer, fold, row_id, species, sample, role (test | train | dropped), inner_fold
    groups.tsv       every group of Cvi-0 clusters with its gate rows, y = 1 rows, clusters and its test rank
    folds.json       sizes per fold and the list of "no candidates" folds
Only gate rows (``gate = 1``) take a role. Groups are built from all members of the row table, not only the gate rows (section 10).
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

NEAR_BP = 500
N_TEST_GROUPS = 4
N_INNER_B = 5


# ------------------------------------------------------------------------------------------------ reading
def read_rows(paths) -> list[dict]:
    """Rows of one or more ``*.rows.tsv.gz`` / ``*.rows.tsv`` files (text fields, plus ints for bL, gate)."""
    rows = []
    for p in paths:
        op = gzip.open if str(p).endswith(".gz") else open
        with op(p, "rt", encoding="utf-8", newline="") as fh:
            head = fh.readline().rstrip("\r\n").split("\t")
            for line in fh:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                f = line.split("\t")
                r = dict(zip(head, f + [""] * (len(head) - len(f))))
                r["bL"] = int(r["bL"])
                r["gate"] = int(r["gate"])
                rows.append(r)
    ids = [r["row_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("row_id is not unique across the row tables")
    return rows


# ------------------------------------------------------------------------------------------------ groups
class UnionFind:
    def __init__(self):
        self.p: dict = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def cluster_number(uid: str) -> int:
    """Cluster number of a cluster uid ``<run>:<scan>:<cluster>``."""
    return int(uid.rsplit(":", 1)[1])


def build_groups(members: list[dict]) -> dict:
    """Groups of clusters of one sample (section 10). Two clusters join one group when they share a ground-truth site or hold members
    within 500 bp of each other. ``members`` are all the sites of the sample (gate or not). Returns group id -> info, and the map
    cluster -> group id. Group ids run 1, 2, ... in the order of the smallest cluster number."""
    uf = UnionFind()
    by_chrom = defaultdict(list)
    site_clusters: dict[str, set] = defaultdict(set)
    for r in members:
        uf.find(r["cluster_uid"])
        by_chrom[(r["run"], r["chrom"])].append(r)
        for t in filter(None, r["truth_ids"].split(";")):
            site_clusters[t].add(r["cluster_uid"])
    for rows in by_chrom.values():
        rows.sort(key=lambda r: r["bL"])
        for a, b in zip(rows, rows[1:]):
            if b["bL"] - a["bL"] <= NEAR_BP:
                uf.union(a["cluster_uid"], b["cluster_uid"])
    for cl in site_clusters.values():
        cl = sorted(cl)
        for c in cl[1:]:
            uf.union(cl[0], c)
    roots: dict[str, list[str]] = defaultdict(list)
    for uid in {r["cluster_uid"] for r in members}:
        roots[uf.find(uid)].append(uid)
    ordered = sorted(roots.values(), key=lambda v: (min(cluster_number(u) for u in v), sorted(v)))
    groups, of = {}, {}
    for gid, cl in enumerate(ordered, 1):
        groups[gid] = dict(clusters=sorted(cl), lowest=min(cluster_number(u) for u in cl))
        for u in cl:
            of[u] = gid
    return dict(groups=groups, of=of)


def rank_groups(counts: dict[int, int], groups: dict) -> list[int]:
    """Group ids by gate rows, largest first. Ties go to the smaller lowest cluster number, then to the smaller group id."""
    return sorted(counts, key=lambda g: (-counts[g], groups[g]["lowest"], g))


# ------------------------------------------------------------------------------------------------ folds
def inner_roundrobin(gate_rows: list[dict], gid_of, groups: dict, n: int = N_INNER_B) -> dict[str, str]:
    """row_id -> inner fold ``1..n`` for the training gate rows of split B."""
    counts: dict[int, int] = defaultdict(int)
    for r in gate_rows:
        counts[gid_of(r)] += 1
    out_g = {g: str(1 + k % n) for k, g in enumerate(rank_groups(counts, groups))}
    return {r["row_id"]: out_g[gid_of(r)] for r in gate_rows}


def make_folds(rows: list[dict], ath_species: str = "A. thaliana", ath_sample: str = "Cvi-0", chroms=None) -> dict:
    """Return dict(roles=[...], groups=[...], summary={...})."""
    roles: list[dict] = []
    summary: dict = {"folds": []}
    gate = [r for r in rows if r["gate"] == 1]
    cvi_all = [r for r in rows if r["species"] == ath_species and r["sample"] == ath_sample]
    cvi_gate = [r for r in cvi_all if r["gate"] == 1]

    def role(outer, fold, r, rl, inner=""):
        roles.append(dict(outer=outer, fold=fold, row_id=r["row_id"], species=r["species"], sample=r["sample"], role=rl, inner_fold=inner))

    # ---- split A: one chromosome per fold
    if cvi_gate:
        chs = list(chroms) if chroms else sorted({r["chrom"] for r in cvi_gate})
        for r in cvi_gate:
            if r["chrom"] not in chs:
                raise ValueError(f"gate row {r['row_id']} lies on {r['chrom']}, not in the chromosome list {chs}")
        for ch in chs:
            n_test = n_train = 0
            for r in cvi_gate:
                if r["chrom"] == ch:
                    role("splitA", ch, r, "test")
                    n_test += 1
                else:
                    role("splitA", ch, r, "train", r["chrom"])
                    n_train += 1
            summary["folds"].append(dict(outer="splitA", fold=ch, test=n_test, train=n_train, y1_test=sum(1 for r in cvi_gate if r["chrom"] == ch and r["level"] == "y1")))

    # ---- split B: groups of clusters
    group_rows = []
    if cvi_gate:
        gi = build_groups(cvi_all)
        groups, of = gi["groups"], gi["of"]
        gid_of = lambda r: of[r["cluster_uid"]]                                                    # noqa: E731
        counts: dict[int, int] = defaultdict(int)
        y1c: dict[int, int] = defaultdict(int)
        for r in cvi_gate:
            counts[gid_of(r)] += 1
            y1c[gid_of(r)] += int(r["level"] == "y1")
        ranked = [g for g in rank_groups(counts, groups) if counts[g] > 0]
        test_groups = ranked[:N_TEST_GROUPS]
        rank_of = {g: k + 1 for k, g in enumerate(test_groups)}
        for g, info in groups.items():
            group_rows.append(dict(group=g, clusters=";".join(info["clusters"]), lowest_cluster=info["lowest"], gate_rows=counts.get(g, 0),
                                   y1_rows=y1c.get(g, 0), test_rank=rank_of.get(g, "")))
        for g in test_groups:
            test_members = [r for r in cvi_all if gid_of(r) == g]
            pos = defaultdict(list)
            for r in test_members:
                pos[(r["run"], r["chrom"])].append(r["bL"])
            for v in pos.values():
                v.sort()

            def near_test(r):
                v = pos.get((r["run"], r["chrom"]))
                if not v:
                    return False
                k = bisect.bisect_left(v, r["bL"] - NEAR_BP)
                return k < len(v) and v[k] <= r["bL"] + NEAR_BP

            train = []
            n_test = n_drop = 0
            for r in cvi_gate:
                if gid_of(r) == g:
                    role("splitB", f"G{rank_of[g]}", r, "test")
                    n_test += 1
                elif near_test(r):
                    role("splitB", f"G{rank_of[g]}", r, "dropped")
                    n_drop += 1
                else:
                    train.append(r)
            inner = inner_roundrobin(train, gid_of, groups)
            for r in train:
                role("splitB", f"G{rank_of[g]}", r, "train", inner[r["row_id"]])
            summary["folds"].append(dict(outer="splitB", fold=f"G{rank_of[g]}", group=g, clusters=groups[g]["clusters"], test=n_test, train=len(train),
                                         dropped=n_drop, y1_test=sum(1 for r in cvi_gate if gid_of(r) == g and r["level"] == "y1"),
                                         y1_train=sum(1 for r in train if r["level"] == "y1")))

    # ---- leave one species out
    species = sorted({r["species"] for r in rows})
    no_cand = []
    for sp in species:
        test = [r for r in gate if r["species"] == sp]
        train = [r for r in gate if r["species"] != sp]
        if not test:
            no_cand.append(sp)
        for r in test:
            role("loso", sp, r, "test")
        for r in train:
            role("loso", sp, r, "train", r["species"])
        summary["folds"].append(dict(outer="loso", fold=sp, test=len(test), train=len(train), no_candidates=not test,
                                     y1_test=sum(1 for r in test if r["level"] == "y1"), y1_train=sum(1 for r in train if r["level"] == "y1")))
    summary["no_candidates"] = no_cand

    # ---- final fit
    for r in gate:
        role("final", "all", r, "train", r["species"])
    summary["folds"].append(dict(outer="final", fold="all", test=0, train=len(gate), y1_train=sum(1 for r in gate if r["level"] == "y1")))
    return dict(roles=roles, groups=group_rows, summary=summary)


def write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True, help="the *.rows.tsv.gz files of build_features.py (all species)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ath-species", default="A. thaliana")
    ap.add_argument("--ath-sample", default="Cvi-0")
    ap.add_argument("--chroms", default="Chr1,Chr2,Chr3,Chr4,Chr5", help="chromosomes of split A, in order")
    a = ap.parse_args(argv)
    rows = read_rows(a.rows)
    res = make_folds(rows, a.ath_species, a.ath_sample, a.chroms.split(","))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "fold_roles.tsv", res["roles"], ["outer", "fold", "row_id", "species", "sample", "role", "inner_fold"])
    write_tsv(out / "groups.tsv", res["groups"], ["group", "clusters", "lowest_cluster", "gate_rows", "y1_rows", "test_rank"])
    (out / "folds.json").write_text(json.dumps(res["summary"], indent=1))
    for f in res["summary"]["folds"]:
        print(f)
    return 0


if __name__ == "__main__":
    sys.exit(main())
