#!/usr/bin/env python3
"""Phase 5 tables T1 to T7, T14 and the reference lines (analysis freeze v4, section 14).

T1 counts from the row tables (all rows, not only gate rows). T2, T3 and T4 are the rows of ``arm_scores.tsv`` and ``pair_diffs.tsv`` of units
``splitA:*``, ``splitB:*`` and ``loso:*``, with the three differences (to current, to junction check only, gate minus hand rule), each with
precision and recall change, a 95% CI and a tier. A unit without test rows is marked ``no_candidates``. T5 is arm ``junction_ab`` of the full
units with the set (b) check counts. T6 and T7 rebuild the units with ``score_arms.build_units`` and the arms with ``score_arms.arm_rows``, so
they use the same units as T2 to T4 plus the full units for the current layer. T6 joins the matched sites of ``Unit.count(...)["tp_pts"]`` to
the ``class`` of the truth table. A class below 20 sites in the species gets counts only (no rate). The "RC/Helitron?" class stands alone and is
not in the Helitron total. L5 counts come from column ``not:L5`` of the P3 loss table. T7 splits the admitted rows into "at ground truth"
(level y1 or already called), "middle" by the status of the assembly insertions within 500 bp, and "none". T14 parses a sacct file written with

    sacct -P -j <ids> --format=JobID,JobName,Elapsed,MaxRSS,AllocCPUS,State

Decisions where the freeze is silent
* "Calls added" is the number of rows that survive the later steps (``survived`` of ``arm_scores.tsv``). "At ground truth" is added_y1 + already
  called, "not at ground truth" is added_y0, "middle" is added_middle.
* T6 "added calls not at ground truth" per unit and arm = added calls - (matched sites of the arm - matched sites of current), one row per unit
  with class "(not at ground truth)".
* T6 and T7 use the preset pads of ``score_arms.PRESETS``; a run of ``score_arms.py`` with ``--truth-pad`` or ``--call-pad`` overrides needs
  the same overrides here (``--preset`` only).

Output: ``T1.tsv`` to ``T7.tsv``, ``T14.tsv``, ``reference_lines.tsv`` and ``phase5_tables.md``.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import objective as O  # noqa: E402
import score_arms as SA  # noqa: E402
import sealed_subsets as SS  # noqa: E402

FLOOR = 20
REFERENCE_ARMS = ("admit_all", "gate_ceiling", "seta_ceiling", "gate_ceiling_desk", "junction_desk")
LEARNED_ARMS = ("hand", "lgbm", "cnn")
STATUS_COLUMNS = ("status", "class", "type", "label", "kind")

T1_COLS = ["section", "species", "scan", "set", "two_sided", "level", "gate", "check", "in_scope", "class", "status", "rows"]
ARM_COLS = ["unit", "species", "preset", "arm", "no_candidates", "test_rows", "added", "at_ground_truth", "not_at_ground_truth", "middle",
            "calls", "sites", "tp", "precision", "recall", "f1", "f1_lo", "f1_hi"]
DIFFS = (("cur", "current"), ("junc", "junction"), ("hand", "hand"))
T6_COLS = ["unit", "species", "arm", "class", "sites", "matched_current", "matched_arm", "recall_current", "recall_arm", "added_not_at_truth",
           "floor", "l5", "no_tsd"]
T7_COLS = ["unit", "species", "arm", "category", "rows", "admitted"]


def fnum_or_blank(x) -> float | str:
    f = L.fnum(x)
    return f if f == f else ""


# ------------------------------------------------------------------------------------------------ T1
def t1_rows(all_rows: list[dict], assembly: dict[str, dict[str, BF.Sites]] | None = None) -> list[dict]:
    cells: Counter = Counter()
    cls: Counter = Counter()
    for r in all_rows:
        two = r.get("two_sided", "unknown")
        key = (r["species"], r["scan"], r.get("set", ""), two, r["level"], r["gate"], fnum_or_blank(r.get("check")), int(r["in_scope"]))
        cells[key] += 1
        if r["level"] in ("y1", "already_called"):
            for c in dict.fromkeys(x for x in (r.get("truth_classes") or "").split(";") if x):
                cls[(r["species"], c, r["level"], r["gate"])] += 1
    out = [dict(section="cells", species=k[0], scan=k[1], **{"set": k[2]}, two_sided=k[3], level=k[4], gate=k[5], check=k[6], in_scope=k[7], rows=n)
           for k, n in sorted(cells.items(), key=lambda kv: tuple(str(x) for x in kv[0]))]
    out += [dict(section="class", species=k[0], **{"class": k[1]}, level=k[2], gate=k[3], rows=n)
            for k, n in sorted(cls.items(), key=lambda kv: tuple(str(x) for x in kv[0]))]
    for sp, per in sorted((assembly or {}).items()):
        st: Counter = Counter()
        for s in per.values():
            for ch in s.by.values():
                for r in ch["rows"]:
                    st[status_of(r)] += 1
        out += [dict(section="assembly", species=sp, status=k, rows=n) for k, n in sorted(st.items())]
        out.append(dict(section="assembly", species=sp, status="(all)", rows=sum(st.values())))
    return out


def status_of(r: dict) -> str:
    for c in STATUS_COLUMNS:
        if r.get(c):
            return str(r[c])
    return "(no status)"


# ------------------------------------------------------------------------------------------------ T2 to T5
def pair_index(pairs: list[dict]) -> dict[tuple, dict]:
    return {(p["unit"], p["preset"], p["a"], p["b"]): p for p in pairs}


def arm_table(scores: list[dict], pairs: list[dict], prefixes: tuple[str, ...], arms: tuple | None = None, drop: tuple = ()) -> list[dict]:
    """One row per (unit, preset, arm) of the units that start with one of ``prefixes``."""
    pi = pair_index(pairs)
    out = []
    for s in scores:
        if not s["unit"].startswith(prefixes) or s["arm"] in drop or (arms is not None and s["arm"] not in arms):
            continue
        at = int(s["added_y1"]) + int(s["added_called"])
        row = dict(unit=s["unit"], species=s["species"], preset=s["preset"], arm=s["arm"], no_candidates=int(int(s["test_rows"]) == 0),
                   test_rows=s["test_rows"], added=s["survived"], at_ground_truth=at, not_at_ground_truth=s["added_y0"], middle=s["added_middle"],
                   calls=s["calls"], sites=s["sites"], tp=s["tp"], precision=s["precision"], recall=s["recall"], f1=s["f1"], f1_lo=s["f1_lo"],
                   f1_hi=s["f1_hi"])
        for tag, b in DIFFS:
            p = pi.get((s["unit"], s["preset"], s["arm"], b))
            row.update({f"d_{tag}": p["diff"] if p else "", f"d_{tag}_lo": p["lo"] if p else "", f"d_{tag}_hi": p["hi"] if p else "",
                        f"d_{tag}_tier": p["tier"] if p else "",
                        f"d_{tag}_prec": (_diff(p, "prec_a", "prec_b") if p else ""), f"d_{tag}_rec": (_diff(p, "rec_a", "rec_b") if p else "")})
        out.append(row)
    return out


def _diff(p: dict, a: str, b: str) -> float | str:
    try:
        return float(p[a]) - float(p[b])
    except (TypeError, ValueError):
        return ""


def arm_cols() -> list[str]:
    cols = list(ARM_COLS)
    for tag, _ in DIFFS:
        cols += [f"d_{tag}", f"d_{tag}_lo", f"d_{tag}_hi", f"d_{tag}_tier", f"d_{tag}_prec", f"d_{tag}_rec"]
    return cols


def set_b_counts(all_rows: list[dict]) -> list[dict]:
    """Set (b) rows per species: all, with check = 1, and in scope with check = 1, with the number of clusters (section 4.2)."""
    out = []
    by: dict[str, list[dict]] = defaultdict(list)
    for r in all_rows:
        if r.get("set") == "b":
            by[r["species"]].append(r)
    for sp, rs in sorted(by.items()):
        c1 = [r for r in rs if L.fnum(r.get("check")) == 1.0]
        out.append(dict(species=sp, set_b_rows=len(rs), set_b_clusters=len({r["cluster_uid"] for r in rs}), check1_rows=len(c1),
                        check1_clusters=len({r["cluster_uid"] for r in c1}), check1_in_scope_rows=sum(1 for r in c1 if int(r["in_scope"]))))
    return out


def t5_rows(scores: list[dict], pairs: list[dict], all_rows: list[dict]) -> list[dict]:
    t = arm_table(scores, pairs, ("full:",), arms=("junction", "junction_ab"))
    counts = {c["species"]: c for c in set_b_counts(all_rows)}
    for r in t:
        c = counts.get(r["species"], {})
        r.update({k: c.get(k, 0) for k in ("set_b_rows", "set_b_clusters", "check1_rows", "check1_clusters", "check1_in_scope_rows")})
    return t


def reference_rows(scores: list[dict]) -> list[dict]:
    cols = ["unit", "species", "preset", "arm", "calls", "sites", "tp", "precision", "recall", "f1", "f1_lo", "f1_hi"]
    return [{c: s[c] for c in cols} for s in scores if s["unit"].startswith("full:") and s["arm"] in REFERENCE_ARMS]


# ------------------------------------------------------------------------------------------------ T6 and T7
def read_loss_l5(path: str) -> dict[tuple[str, str], int]:
    out = {}
    for r in R.read_tsv(path):
        v = r.get("not:L5", "")
        out[(r["species"], r["class"])] = int(float(v)) if v not in ("", "NA", "nan") else 0
    return out


def truth_classes(truth: list[dict]) -> dict[tuple, str]:
    return {(r["species"], r["sample"], r["chrom"], r["start"]): r.get("class", "") for r in truth if r["in_scope"]}


def helitron_total(classes) -> set[str]:
    return {c for c in classes if "helitron" in c.lower() and "?" not in c}


def pads_of(over: dict[str, str]):
    def pads(species):
        pn = over.get(species) or SA.preset_for(species)
        return {k: int(SA.PRESETS[pn].get(k, SA.PAD_DEFAULT[k])) for k in SA.PAD_DEFAULT}

    return pads


def class_rows(unit: SA.Unit, arms: dict[str, tuple], tclass: dict, l5: dict, no_tsd: set[str]) -> list[dict]:
    sites = [(s, c, a) for s in unit.samples for c, a, _ in unit.sites[s]]
    kind = {x: tclass.get((unit.species, *x), "") for x in sites}
    totals = Counter(kind.values())
    cnt = {a: unit.count(sv) for a, (_, sv) in arms.items()}

    def matched(a):
        return Counter(tclass.get((unit.species, *p), "") for p in cnt[a]["tp_pts"])

    cur = matched("current")
    out = []
    ht = helitron_total(totals)
    for arm in [a for a in arms if a in ("current",) + LEARNED_ARMS or a == "junction"]:
        m = matched(arm)
        names = sorted(totals) + (["Helitron (total)"] if ht else [])
        for c in names:
            n = sum(totals[x] for x in ht) if c == "Helitron (total)" else totals[c]
            mc = sum(cur[x] for x in ht) if c == "Helitron (total)" else cur[c]
            ma = sum(m[x] for x in ht) if c == "Helitron (total)" else m[c]
            floor_ok = n >= FLOOR
            out.append(dict(unit=unit.name, species=unit.species, arm=arm, **{"class": c}, sites=n, matched_current=mc, matched_arm=ma,
                            recall_current=mc / n if floor_ok else "", recall_arm=ma / n if floor_ok else "", added_not_at_truth="",
                            floor="rate" if floor_ok else "counts only", l5=l5.get((unit.species, c), ""),
                            no_tsd=int(SS.is_no_tsd("Helitron" if c == "Helitron (total)" else c, no_tsd))))
        if arm != "current":
            added = len(arms[arm][1])
            gain = cnt[arm]["tp"] - cnt["current"]["tp"]
            out.append(dict(unit=unit.name, species=unit.species, arm=arm, **{"class": "(not at ground truth)"}, sites="", matched_current="",
                            matched_arm="", recall_current="", recall_arm="", added_not_at_truth=added - gain, floor="", l5="", no_tsd=""))
    return out


def t7_rows(unit: SA.Unit, arms: dict[str, tuple], assembly: dict[str, dict[str, BF.Sites]]) -> list[dict]:
    per = assembly.get(unit.species, {})
    out = []
    for arm, (adm, _) in arms.items():
        if arm not in LEARNED_ARMS:
            continue
        cat: Counter = Counter()
        for r in adm:
            if r["level"] in ("y1", "already_called"):
                cat["at_ground_truth"] += 1
            elif r["level"] == "middle":
                s = per.get(r["sample"])
                sts = sorted({status_of(x) for x in s.near(r["chrom"], r["bL"])}) if s else []
                cat["middle:" + ("+".join(sts) if sts else "(no list)")] += 1
            else:
                cat["none"] += 1
        for k, n in sorted(cat.items()):
            out.append(dict(unit=unit.name, species=unit.species, arm=arm, category=k, rows=n, admitted=len(adm)))
        if not cat:
            out.append(dict(unit=unit.name, species=unit.species, arm=arm, category="none", rows=0, admitted=0))
    return out


# ------------------------------------------------------------------------------------------------ T14
_RSS = re.compile(r"^\s*([0-9]*\.?[0-9]+)\s*([KMGT]?)\s*$", re.I)
_SCALE = {"": 1 / 1024 ** 2, "K": 1 / 1024 ** 2, "M": 1 / 1024, "G": 1.0, "T": 1024.0}


def rss_gib(text: str) -> float | str:
    """MaxRSS as sacct prints it (123456K, 4.5G, 2048M) in GiB. K means KiB. Empty stays empty."""
    if not text or not text.strip():
        return ""
    m = _RSS.match(text)
    if not m:
        raise ValueError(f"cannot read MaxRSS {text!r}")
    return float(m.group(1)) * _SCALE[m.group(2).upper()]


def parse_sacct(text: str) -> list[dict]:
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []
    head = lines[0].split("|")
    need = ["JobID", "JobName", "Elapsed", "MaxRSS", "AllocCPUS", "State"]
    if any(h not in head for h in need):
        raise ValueError(f"the sacct file needs the columns {need}; it has {head}")
    jobs: dict[str, dict] = {}
    order = []
    for ln in lines[1:]:
        r = dict(zip(head, ln.split("|") + [""] * (len(head) - len(ln.split("|")))))
        base = r["JobID"].split(".")[0].split("_")[0] if "." in r["JobID"] else r["JobID"]
        j = jobs.get(base)
        if j is None:
            j = jobs[base] = dict(job=base, name="", elapsed="", cpus="", state="", max_rss_gib="", max_rss_text="")
            order.append(base)
        if r["JobID"] == base:
            j.update(name=r["JobName"], elapsed=r["Elapsed"], cpus=r["AllocCPUS"], state=r["State"])
        rss = rss_gib(r["MaxRSS"])
        if rss != "" and (j["max_rss_gib"] == "" or rss > j["max_rss_gib"]):
            j["max_rss_gib"], j["max_rss_text"] = rss, r["MaxRSS"].strip()
        if not j["elapsed"]:
            j["elapsed"], j["cpus"], j["name"] = r["Elapsed"], r["AllocCPUS"], r["JobName"]
    return [jobs[b] for b in order]


# ------------------------------------------------------------------------------------------------ main
def read_assembly(specs: list[str], inp: R.Inputs) -> dict[str, dict[str, BF.Sites]]:
    out = {}
    for kv in specs:
        sp, _, p = kv.partition("=")
        out[sp] = BF.read_sites(inp.path(p))
    return out


def add_two_sided(rows: list[dict], feature_paths: list[str]) -> None:
    if not feature_paths:
        return
    feats = O.read_feature_table(feature_paths, {r["row_id"] for r in rows})
    k = L.FEATURE_COLUMNS.index("S18_two_sided")
    for r in rows:
        v = feats.get(r["row_id"])
        x = float(v[k]) if v is not None else float("nan")
        r["two_sided"] = "unknown" if x != x else ("yes" if x >= 0.5 else "no")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", nargs="+", required=True)
    ap.add_argument("--features", nargs="*", default=[], help="feature tables (only for the two-sidedness column of T1)")
    ap.add_argument("--folds", required=True)
    ap.add_argument("--scores", required=True, help="arm_scores.tsv")
    ap.add_argument("--pairs", required=True, help="pair_diffs.tsv")
    ap.add_argument("--layer", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--constants", default=None)
    ap.add_argument("--decisions", nargs="*", default=[], help="hand=path lgbm=path cnn=path")
    ap.add_argument("--loss-table", required=True)
    ap.add_argument("--assembly", nargs="*", default=[], help="species=path of the assembly lists")
    ap.add_argument("--tsd-note", required=True)
    ap.add_argument("--sacct", default=None)
    ap.add_argument("--preset", nargs="*", default=[], help="species=preset overrides (as for score_arms.py)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    inp = R.Inputs()
    ctx, rows = O.build_context(inp.paths(a.rows), inp.path(a.layer), inp.path(a.truth), a.constants)
    layer, truth = O.read_layer(a.layer), O.read_truth_scoped(a.truth)
    roles = O.read_roles(inp.path(a.folds))
    scores, pairs = R.read_tsv(inp.path(a.scores)), R.read_tsv(inp.path(a.pairs))
    decisions = {}
    for kv in a.decisions:
        k, _, p = kv.partition("=")
        decisions[k] = SA.read_decisions(inp.path(p))
    assembly = read_assembly(a.assembly, inp)
    add_two_sided(rows, inp.paths(a.features))
    l5 = read_loss_l5(inp.path(a.loss_table))
    no_tsd = SS.no_tsd_names(Path(inp.path(a.tsd_note)).read_text(encoding="utf-8"))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    R.write_tsv(out / "T1.tsv", T1_COLS, t1_rows(rows, assembly))
    for name, pre in (("T2", ("splitA:",)), ("T3", ("splitB:",)), ("T4", ("loso:",))):
        R.write_tsv(out / f"{name}.tsv", arm_cols(), arm_table(scores, pairs, pre, drop=SA_REFERENCE))
    t5 = t5_rows(scores, pairs, rows)
    R.write_tsv(out / "T5.tsv", arm_cols() + ["set_b_rows", "set_b_clusters", "check1_rows", "check1_clusters", "check1_in_scope_rows"], t5)
    R.write_tsv(out / "reference_lines.tsv", ["unit", "species", "preset", "arm", "calls", "sites", "tp", "precision", "recall", "f1", "f1_lo", "f1_hi"],
                reference_rows(scores))

    over = dict(kv.split("=", 1) for kv in a.preset)
    tclass = truth_classes(truth)
    t6, t7 = [], []
    for unit, outer, fold in SA.build_units(rows, layer, truth, roles, {"splitA", "splitB", "loso"}, {"splitA", "splitB"}, full=True,
                                            pads=pads_of(over)):
        arms = SA.arm_rows(unit, ctx, rows, decisions if unit.kind != "full" else None, outer, fold)
        t6 += class_rows(unit, arms, tclass, l5, no_tsd)
        if unit.kind != "full":
            t7 += t7_rows(unit, arms, assembly)
    R.write_tsv(out / "T6.tsv", T6_COLS, t6)
    R.write_tsv(out / "T7.tsv", T7_COLS, t7)

    jobs = parse_sacct(Path(inp.path(a.sacct)).read_text(encoding="utf-8")) if a.sacct else []
    R.write_tsv(out / "T14.tsv", ["job", "name", "elapsed", "max_rss_gib", "max_rss_text", "cpus", "state"], jobs)
    lines = [f"T1 rows: {len(rows)} (all species). T2 to T4 rows: " + ", ".join(
        f"{n} {sum(1 for s in scores if s['unit'].startswith(p))}" for n, p in (("splitA", "splitA:"), ("splitB", "splitB:"), ("loso", "loso:"))),
        f"T6 class rows: {len(t6)}. T7 rows: {len(t7)}. T14 jobs: {len(jobs)}."]
    R.write_md(out / "phase5_tables.md", "Phase 5 tables T1 to T7, T14 and reference lines", lines, inp)
    print("\n".join(lines))
    return 0


SA_REFERENCE = REFERENCE_ARMS + ("junction_ab",)

if __name__ == "__main__":
    sys.exit(main())
