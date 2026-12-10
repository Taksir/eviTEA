#!/usr/bin/env python3
"""Organelle check of the admitted rows (analysis freeze v4, section 13.2, table T8).

For each arm, lseg and rseg of every admitted row go against the organelle genomes of the species as two queries, with
``blastn -task megablast`` (all other settings at their defaults, ``-outfmt "6 qseqid sseqid pident qstart qend qlen"``). The database is built
with ``makeblastdb -dbtype nucl`` from the organelle records of the species' own reference FASTA (``--organelle "A. thaliana=ChrM,ChrC"``). A hit
is one HSP with pident >= 90 and a query span (qend - qstart + 1) of at least 50% of the query length. A row has a hit when either query hits.
A missing segment gives no query. "Admitted rows" are the added calls of an arm after the later steps (``score_arms.arm_rows``), in the units
of T2 to T4: split A pooled, split B pooled and each leave-one-species-out fold. The same check runs on the current calls of the species given by
``--current-species`` (A. thaliana and Z. tritici: the code's numt test was off there). The segments come from the run's segments FASTA
(``lf_common.read_segments``, key chrom, bL, cluster) of the feature manifest. ``blastn -version`` is recorded in ``T8.md``.

Output (``--out``): ``T8.tsv`` (arm, unit, species, rows, rows_with_hit, share) and ``T8.md``.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import objective as O  # noqa: E402
import score_arms as S  # noqa: E402

MIN_PIDENT = Decimal("90")
MIN_COVER = 0.5
OUTFMT = "6 qseqid sseqid pident qstart qend qlen"
COLS = ["arm", "unit", "species", "rows", "rows_with_hit", "share"]
ARMS = ("junction", "hand", "lgbm", "cnn")


def is_hit(pident: str, qstart: int, qend: int, qlen: int) -> bool:
    """One HSP: pident of at least 90 and a query span of at least 50% of the query length (exact: 2 x span >= length)."""
    return Decimal(pident) >= MIN_PIDENT and 2 * (qend - qstart + 1) >= qlen


def parse_outfmt6(lines) -> set[str]:
    """The query ids that have a hit."""
    hit = set()
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 6:
            continue
        if is_hit(f[2], int(f[3]), int(f[4]), int(f[5])):
            hit.add(f[0])
    return hit


def query_ids(key: str) -> tuple[str, str]:
    return f"{key}|l", f"{key}|r"


def build_queries(items: dict[str, dict], seg_lookup) -> dict[str, str]:
    """query id -> sequence for the items (key -> dict(run, scan, chrom, bL, cluster)). A missing or empty segment gives no query."""
    out = {}
    for key, it in items.items():
        d = seg_lookup(it)
        for qid, side in zip(query_ids(key), ("lseg", "rseg")):
            seq = (d or {}).get(side, "")
            if seq:
                out[qid] = seq
    return out


def rows_with_hit(items: dict[str, dict], queries: dict[str, str], hits: set[str]) -> set[str]:
    return {k for k in items if any(q in hits for q in query_ids(k) if q in queries)}


def run_blast(blastn: str, makeblastdb: str, organelle_fa: Path, queries: dict[str, str], work: Path) -> set[str]:
    work.mkdir(parents=True, exist_ok=True)
    db = work / "organelle_db"
    subprocess.run([makeblastdb, "-in", str(organelle_fa), "-dbtype", "nucl", "-out", str(db)], check=True, capture_output=True)
    qf = work / "queries.fa"
    qf.write_text("".join(f">{q}\n{s}\n" for q, s in queries.items()))
    res = subprocess.run([blastn, "-task", "megablast", "-query", str(qf), "-db", str(db), "-outfmt", OUTFMT], check=True, capture_output=True, text=True)
    return parse_outfmt6(res.stdout.splitlines())


def write_organelle_fasta(reference: str, names: list[str], out: Path) -> Path:
    refs = L.read_fasta(reference)
    missing = [n for n in names if n not in refs]
    if missing:
        raise SystemExit(f"{reference}: organelle records {missing} not found")
    out.write_text("".join(f">{n}\n{refs[n]}\n" for n in names))
    return out


def item_key(it: dict) -> str:
    return f"{it['run']}|{it['scan']}|{it['chrom']}|{it['bL']}|{it['cluster']}"


def summary_rows(groups: list[tuple], hit_keys: set[str]) -> list[dict]:
    out = []
    for arm, unit, species, items in groups:
        n = len(items)
        k = sum(1 for key in items if key in hit_keys)
        out.append(dict(arm=arm, unit=unit, species=species, rows=n, rows_with_hit=k, share=(k / n if n else float("nan"))))
    return out


def make_seg_lookup(manifest: dict):
    cache: dict[str, dict] = {}

    def lookup(it):
        run = next((r for r in manifest[it["species"]]["runs"] if r["run"] == it["run"]), None)
        if run is None:
            return None
        path = run["segments"] if it["scan"] == "first" else run.get("second_segments", "")
        if not path:
            return None
        if path not in cache:
            cache[path] = L.read_segments(path)
        return cache[path].get((it["chrom"], str(it["bL"]), str(it["cluster"])))

    return lookup


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--layer", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--constants", default=None)
    ap.add_argument("--folds", required=True)
    ap.add_argument("--decisions", nargs="+", required=True, help="hand=path lgbm=path cnn=path")
    ap.add_argument("--manifest", required=True, help="feature manifest (reference and segments of each run)")
    ap.add_argument("--organelle", nargs="+", required=True, help='"species=record1,record2" (the organelle records of the reference FASTA)')
    ap.add_argument("--current-species", nargs="*", default=["A. thaliana", "Z. tritici"])
    ap.add_argument("--blastn", default=O.BLASTN_PATH)
    ap.add_argument("--makeblastdb", default=None, help="default: makeblastdb next to blastn")
    ap.add_argument("--outer", nargs="*", default=["splitA", "splitB", "loso"])
    ap.add_argument("--pool", nargs="*", default=["splitA", "splitB"])
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    blastn = a.blastn
    makeblastdb = a.makeblastdb or str(Path(blastn).with_name("makeblastdb"))
    version = subprocess.run([blastn, "-version"], check=True, capture_output=True, text=True).stdout.strip()
    man = BF.read_manifest(inp.path(a.manifest))
    lookup = make_seg_lookup(man)
    ctx, rows = O.build_context(inp.paths(a.rows), inp.path(a.layer), inp.path(a.truth), a.constants)
    layer, truth = O.read_layer(a.layer), O.read_truth_scoped(a.truth)
    roles = O.read_roles(inp.path(a.folds))
    decisions = {}
    for kv in a.decisions:
        k, _, p = kv.partition("=")
        decisions[k] = S.read_decisions(inp.path(p))
    groups: list[tuple] = []
    for unit, outer, fold in S.build_units(rows, layer, truth, roles, set(a.outer), set(a.pool), full=False):
        arms = S.arm_rows(unit, ctx, rows, decisions, outer, fold)
        for arm in ARMS:
            if arm in arms:
                items = {item_key(r): r for r in arms[arm][1]}
                groups.append((arm, unit.name, unit.species, items))
    for sp in a.current_species:
        items = {}
        for r in layer:
            if r["species"] == sp and r["status"] in O.CALL_STATUSES and r["in_scope"]:
                items[item_key(r)] = r
        groups.append(("current", f"full:{sp}", sp, items))
    org = dict(kv.split("=", 1) for kv in a.organelle)
    all_hits: set[str] = set()
    work = Path(a.work)
    for sp, names in org.items():
        items = {k: it for _, _, s, g in groups if s == sp for k, it in g.items()}
        if not items:
            continue
        queries = build_queries(items, lookup)
        fa = write_organelle_fasta(man[sp]["reference"], names.split(","), work / f"{sp.replace(' ', '_').replace('.', '')}_organelle.fa")
        hits = run_blast(blastn, makeblastdb, fa, queries, work / sp.replace(" ", "_").replace(".", ""))
        all_hits |= rows_with_hit(items, queries, hits)
    table = summary_rows(groups, all_hits)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "T8.tsv", COLS, table)
    lines = [f"blastn: {version}", f"Settings: megablast, outfmt `{OUTFMT}`, hit = pident >= 90 over >= 50% of the query, either segment.", ""]
    lines += [f"- {t['arm']} {t['unit']}: {t['rows_with_hit']} of {t['rows']} rows with a hit" for t in table]
    R.write_md(out / "T8.md", "Organelle check (T8)", lines, inp)
    return 0


if __name__ == "__main__":
    sys.exit(main())
