#!/usr/bin/env python3
"""The sealed look (analysis freeze v4, sections 12.3 step 4, 12.4, 12.5 and table T15).

``prepare`` (step 4.1): one species per call. One truth file ``truth_<tag>.tsv`` (the tag is the species name with each run of characters that
are not letters or digits turned into "_": ``A_thaliana``, ``B_rapa``, ``B_mori``) with the rows of every accession (the ``sample`` column
tells them apart), the assembly insertion list ``assembly_<tag>.tsv`` when the truth build kept one (all accessions or none), and
``manifest_sealed.tsv``. Inputs per accession: ``TRUTH.tsv``, ``MASK.bed``, the optional assembly list, and one manifest-format table that
names the "off" runs (``--runs``: the columns of ``build_features.MANIFEST_COLUMNS`` for the run files, plus a column ``setting``). A run whose
``setting`` is not "off" stops the script: the setting "on" is stored and never scored. ``called`` = one-to-one matching
(``objective.match_one_to_one``, 500 bp) of the current calls of the accession (family-table status ADDED or NEAR_EVITEA, in scope) to the in-scope
sites. Scope = the accession's own ``MASK.bed`` as the list of scored windows (the ``scope_include`` file of the manifest, as for Cvi-0: despite its
name it is not a mask) and the contigs of ``--contigs`` (default Chr1 to Chr5; written as ``scope_contigs_<acc>.txt``; one list per call, so one call
per species). The class of a site comes from the ``family`` column of ``TRUTH.tsv``. "A. thaliana" takes ``--family-table``
(``ath_Cvi0_te_families.tsv``, the P2b rule). "B. rapa" and "B. mori" take ``--library`` (``truth_lib.fa``, freeze 12.5): the header
``>name#Class/Superfamily`` gives the class (``library_class``), and a family that the library lacks stops the script. The site is the point
start = end = the truth start. ``--expect-helitron ACC=n`` stops the script (before it writes anything) when the Helitron sites in scope of the
accession differ from n. With ``--truth-template`` or ``--assembly-template`` (a Cvi-0 file of ``data/features_inputs/``) the new files take
that file's column order.

``classes``: the class and the sites in scope of every accession of one species (``classes.tsv``, ``classes.md``). Same functions as ``prepare``;
it reads no run file and no call.

``score`` (step 4.4, once): the arms current, junction check only, the hand rule and the chosen learned gate, scored with the machinery of
``score_arms.py`` (``Unit``, ``Blocks``, the draw matrix W of the preset, ``f1_draws``, ``ci``, ``tier``). Units: each accession and the
accessions pooled. A. thaliana runs the presets ``ath`` and ``ath_chrom``, B. rapa ``brapa``, B. mori ``bmori``. A. thaliana also gets
* the tool lines (``--tool temp2:<acc>=file``, ``temp2_ge5:<acc>=file``, ``teforest:<acc>=file``). Each is a ``Unit`` whose base calls are
  the tool's calls (an interval [start, end], as ``score_ath.py`` reads a call), scored on the same blocks and the same W as the arms.
  ``insurveyor:<acc>=out.pass.vcf.gz`` (Addendum 2: the G3 fly rule, see ``read_insurveyor``). Taksir accepted INSurVeyor for the look on
  10 December 2026, 7:50 PM EST.
* the Far report: sites cut to ``far_sites.tsv`` and every call set (base calls, added calls, tool calls) cut to the calls more than 500 bp
  from every point of ``cvi0_points.tsv``, before matching. The block universe and W stay those of the uncut unit (the script stops when the
  block keys differ).
* the New ends report: candidate-row precision, recall and F1 (as ``choose_arm.py``, on the gate rows with level y1 or y0 and the admit
  decision before the later steps) of the gate rows in clusters that ``newends_clusters.tsv`` marks "not matched". No CI. Junction check only
  admits every gate row, the current layer gets no value. The count of gate rows and clusters "not judged" is given.
Held-out species (everything but A. thaliana) get the "All" report, the per-class table and T15 only. Every tool line of A. thaliana (TEMP2 default,
TEMP2 support>=5, TEforest, INSurVeyor) also gets rows in the per-class table: the sites and matched sites of each class (the tool's matched sites
next to the current layer's), the 20-site floor, and one row "(not at ground truth)" with the tool's calls that match no site. The ``.md`` lists
each tool's precision next to its Helitron recall.
Differences (each with precision change, recall change, 95% CI and tier): every arm and tool line minus current, hand and chosen gate minus
junction check only, and chosen gate minus hand.

Output in ``--out``: ``P7_SEALED_<date>.tsv`` (section ``line`` and ``diff``), ``P7_SEALED_<date>_classes.tsv`` (per-class table with the 20-site
floor and the no-TSD flag), ``P7_SEALED_<date>_newends.tsv``, ``P7_SEALED_<date>.md`` (the pooled Far report is listed first, the title rule
reads it) and ``T15.tsv``.
"""

from __future__ import annotations

import argparse
import copy
import datetime
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import choose_arm as CA  # noqa: E402
import lf_common as L  # noqa: E402
import lf_report as R  # noqa: E402
import objective as O  # noqa: E402
import phase5_tables as PT  # noqa: E402
import score_arms as SA  # noqa: E402
import sealed_subsets as SS  # noqa: E402

DEFAULT_CONTIGS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
HELD_OUT_SPECIES = {"B. rapa", "B. mori"}
MAIN_SPECIES = "A. thaliana"
TOOLS = {"temp2": "TEMP2 default", "temp2_ge5": "TEMP2 support>=5", "teforest": "TEforest", "insurveyor": "INSurVeyor"}
INSURVEYOR_MIN_SIZE = 50
TEMP2_DEFAULT_CLASSES = {"1p1", "2p"}
TEMP2_CLASS_COLUMNS = ("Type", "classification", "class", "type", "category", "insertion_type")
SUPPORT_COLUMNS = ("SupportReads", "support", "total_support", "reads", "n_support", "supporting_reads")
FAR_BP = SS.FAR_BP
LINE_COLS = ["section", "report", "unit", "species", "preset", "name", "kind", "admitted", "survived", "calls", "sites", "tp", "precision", "recall",
             "f1", "f1_lo", "f1_hi", "a", "b", "diff", "lo", "hi", "tier", "prec_diff", "rec_diff", "blocks", "draws", "seed"]
NEW_COLS = ["unit", "species", "arm", "gate_rows_in_not_matched", "labelled", "y1", "admitted", "tp", "precision", "recall", "f1",
            "gate_rows_not_judged", "clusters_not_judged", "gate_rows_matched"]
T15_COLS = ["unit", "species", "preset", "sites", "helitron_sites", "scored_mb", "arm", "calls", "tp", "precision", "recall", "f1", "f1_lo", "f1_hi",
            "d_cur", "d_cur_lo", "d_cur_hi", "d_cur_tier", "d_cur_prec", "d_cur_rec", "d_junc", "d_junc_lo", "d_junc_hi", "d_junc_tier",
            "d_junc_prec", "d_junc_rec", "d_hand", "d_hand_lo", "d_hand_hi", "d_hand_tier", "d_hand_prec", "d_hand_rec"]


# ------------------------------------------------------------------------------------------------ prepare
def read_header_rows(path: str) -> tuple[list[str], list[dict]]:
    rows = []
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            rows.append(dict(zip(head, f + [""] * (len(head) - len(f)))))
    return head, rows


def template_header(path: str | None, default: list[str]) -> list[str]:
    if not path:
        return default
    with open(path, encoding="utf-8") as fh:
        return fh.readline().rstrip("\r\n").split("\t")


def check_off(runs: list[dict]) -> None:
    bad = [(r.get("sample", ""), r.get("run", ""), r.get("setting", "<no setting column>")) for r in runs if str(r.get("setting", "")).strip().lower() != "off"]
    if bad:
        raise SystemExit(f"prepare: only runs of setting 'off' are read; refused: {bad}")


def called_flags(calls: list[tuple], sites: list[tuple]) -> list[int]:
    """1 for each site that one-to-one matching at 500 bp gives a call (the Cvi-0 rule)."""
    pairs, _ = O.match_one_to_one(calls, sites)
    hit = {j for _, j in pairs}
    return [int(j in hit) for j in range(len(sites))]


LIBRARY_NO_TSD_SUPERFAMILIES = {"dirs", "ngaro", "viper"}
TIR_CODES = {"dta": "hAT", "dtc": "CACTA", "dth": "Harbinger", "dtm": "Mutator", "dtt": "Tc1-Mariner"}
NO_TSD_TOKENS = {"helitron", "crypton", "dirs", "ngaro", "viper"}
FAMILY_TABLE_SPECIES = {MAIN_SPECIES}


def species_tag(species: str) -> str:
    """File tag of a species: each run of characters that are not letters or digits becomes "_", with no "_" at the end ("A. thaliana" -> A_thaliana)."""
    return re.sub(r"[^A-Za-z0-9]+", "_", species).rstrip("_")


def library_class(class_text: str) -> str:
    """Class of a label-library header (freeze 12.5). ``class_text`` is the part of the header after the first "#" (Class/Superfamily)."""
    cls, _, sup = class_text.partition("/")
    if sup.split("-")[0].lower() in LIBRARY_NO_TSD_SUPERFAMILIES:
        return "other no-TSD (DIRS/Crypton)"
    sup = TIR_CODES.get(sup.lower(), sup)
    return SS.norm_class(cls, sup, "")


def read_library(path: str) -> dict[str, str]:
    """``truth_lib.fa`` -> family name -> class. The name is the header text up to the first space or tab, cut at the first "#"; the part after the
    "#" is the class text (``library_class``). A header with no "#" stops, and so does one name with two different class texts."""
    texts: dict[str, str] = {}
    out: dict[str, str] = {}
    with L.open_text(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            tok = line[1:].strip().split(None, 1)
            tok = tok[0] if tok else ""
            if "#" not in tok:
                raise SystemExit(f"{path}: the header {line.rstrip()!r} has no '#' (name#Class/Superfamily)")
            name, text = tok.split("#", 1)
            if not name:
                raise SystemExit(f"{path}: the header {line.rstrip()!r} has no family name")
            if name in texts and texts[name] != text:
                raise SystemExit(f"{path}: the family {name} has two class texts: {texts[name]!r} and {text!r}")
            texts[name] = text
            out[name] = library_class(text)
    if not out:
        raise SystemExit(f"{path}: no FASTA header found")
    return out


def class_source(inp: R.Inputs, species: str, family_table: str | None, library: str | None) -> tuple[dict[str, str], bool]:
    """(family -> class map, strict). A. thaliana takes the family table (P2b rule, name rule as a fallback); B. rapa and B. mori take the library
    (strict: a family that the library lacks stops the script)."""
    if bool(family_table) == bool(library):
        raise SystemExit("give --family-table or --library, one of them (not both, not neither)")
    if species in FAMILY_TABLE_SPECIES:
        if not family_table:
            raise SystemExit(f"{species} takes --family-table, not --library")
        return SS.read_family_map(inp.path(family_table)), False
    if species in HELD_OUT_SPECIES:
        if not library:
            raise SystemExit(f"{species} takes --library, not --family-table")
        return read_library(inp.path(library)), True
    raise SystemExit(f"unknown species {species!r}: use one of {sorted(FAMILY_TABLE_SPECIES | HELD_OUT_SPECIES)}")


def one_species(accs: list[str], species_of: dict[str, str]) -> str:
    for acc in accs:
        if acc not in species_of:
            raise SystemExit(f"no --species for accession {acc}")
    names = sorted({species_of[acc] for acc in accs})
    if len(names) != 1:
        raise SystemExit(f"one species per call; got {names} (accessions: {', '.join(f'{x}={species_of[x]}' for x in accs)})")
    return names[0]


def load_sites(inp: R.Inputs, acc: str, truth: str, mask: str, contigs: list[str], fam_map: dict[str, str], strict: bool) -> tuple[list[dict], list[bool], dict]:
    """Sites of one accession with their class and in-scope flag. With a library (``strict``) every family of ``truth`` must be in it."""
    truth = inp.path(truth)
    if strict:
        fams = [SS.pick(r, "family") for r in O._read_tsv_rows(truth)]
        if any(f is None for f in fams):
            raise SystemExit(f"{truth}: the class comes from the family column and the file has none")
        missing = sorted({f for f in fams if f not in fam_map})
        if missing:
            raise SystemExit(f"{truth}: {len(missing)} family names are not in the library ({sum(f not in fam_map for f in fams)} sites). "
                             f"First 10: {', '.join(missing[:10])}")
    sc = dict(contigs=set(contigs), include=L.read_bed(inp.path(mask)), mask=None)
    sites = SS.read_sealed_truth(truth, acc, fam_map)
    ins = [BF.in_scope(sc, s["chrom"], s["start"]) for s in sites]
    return sites, ins, sc


def helitron_in_scope(sites: list[dict], ins: list[bool]) -> int:
    ht = PT.helitron_total({s["cls"] for s in sites})
    return sum(1 for s, i in zip(sites, ins) if i and s["cls"] in ht)


def prepare(a) -> dict:
    inp = R.Inputs()
    head, runs = read_header_rows(inp.path(a.runs))
    check_off(runs)
    accs = sorted({r["sample"] for r in runs})
    paths = {k: dict(kv.split("=", 1) for kv in getattr(a, k)) for k in ("truth", "mask", "assembly", "species", "reference")}
    contigs = list(a.contigs)
    species = one_species(accs, paths["species"])
    run_species = sorted({r.get("species", "").strip() for r in runs if r.get("species", "").strip()})
    if len(run_species) > 1:
        raise SystemExit(f"one species per call; the runs table has the species {run_species}")
    for acc in accs:
        for k in ("truth", "mask", "reference"):
            if acc not in paths[k]:
                raise SystemExit(f"prepare: no --{k} for accession {acc}")
    names = [r.get("run", "") for r in runs]
    dup = sorted({x for x in names if names.count(x) > 1})
    if dup:
        raise SystemExit(f"prepare: a run name is used twice in the runs table ({dup}); build_features.read_manifest needs one name per run of a species, "
                         "also across accessions (for example Sha_R1 and Kyo_R1)")
    refs = sorted({str(Path(paths["reference"][acc]).resolve()) for acc in accs})
    if len(refs) != 1:
        raise SystemExit(f"prepare: one reference per species (build_features.read_manifest reads it at the species level); got {refs}")
    fam_map, strict = class_source(inp, species, a.family_table, a.library)
    no_asm = [acc for acc in accs if not paths["assembly"].get(acc)]
    if no_asm and len(no_asm) != len(accs):
        raise SystemExit(f"prepare: assembly lists are all or none per species; no --assembly for: {', '.join(no_asm)}")
    expect = {}
    for kv in a.expect_helitron:
        k, _, v = kv.partition("=")
        if k not in accs or not v.strip().isdigit():
            raise SystemExit(f"--expect-helitron {kv!r}: use ACC=n with an accession of the runs table ({', '.join(accs)})")
        expect[k] = int(v)
    tag = species_tag(species)
    t_head = template_header(a.truth_template, ["sample", "chrom", "start", "end", "site_id", "class", "called"])
    a_head = template_header(a.assembly_template, ["sample", "chrom", "start", "end"])
    base = Path(a.runs).resolve().parent
    trows_all, arows_all, lines, per_acc, hel = [], [], [], {}, {}
    asm_cols = None
    for acc in accs:
        sites, ins, sc = load_sites(inp, acc, paths["truth"][acc], paths["mask"][acc], contigs, fam_map, strict)
        calls = []
        for r in runs:
            if r["sample"] != acc:
                continue
            fam = r["family_table"] if Path(r["family_table"]).is_absolute() else str(base / r["family_table"])
            for fr in O._read_tsv_rows(inp.path(fam)):
                if fr.get("status") in O.CALL_STATUSES and BF.in_scope(sc, fr["chrom"], int(fr["bL"])):
                    calls.append((fr["chrom"], *L.call_span(fr["bL"], fr.get("bR"))) if L.call_interval_species(species) else (fr["chrom"], int(fr["bL"])))
        flags = [0] * len(sites)
        sel = [i for i, x in enumerate(ins) if x]
        for i, f in zip(sel, called_flags(calls, [(sites[i]["chrom"], sites[i]["start"], sites[i]["end"]) for i in sel])):
            flags[i] = f
        trows_all += [dict(sample=acc, chrom=s["chrom"], start=s["start"], end=s["end"], site_id=s["site_id"], **{"class": s["cls"]}, called=flags[i])
                      for i, s in enumerate(sites)]
        if not no_asm:
            ah, arows = read_header_rows(inp.path(paths["assembly"][acc]))
            cols = [c for c in ah if c != "sample"]
            if asm_cols is not None and set(cols) != set(asm_cols[1]):
                raise SystemExit(f"prepare: the assembly lists have different columns ({asm_cols[0]}: {asm_cols[1]}; {acc}: {cols})")
            asm_cols = asm_cols or (acc, cols)
            arows_all += [dict(r, sample=acc) for r in arows]
        hel[acc] = helitron_in_scope(sites, ins)
        per_acc[acc] = len(sites)
        lines.append(f"{acc}: {len(sites)} sites ({sum(ins)} in scope, {sum(flags)} called, {hel[acc]} Helitron in scope), {len(calls)} current calls in scope, "
                     f"assembly list {'none (no middle level)' if no_asm else 'written'}.")
    for acc, n in expect.items():
        if hel[acc] != n:
            raise SystemExit(f"prepare: {acc} has {hel[acc]} Helitron sites in scope, expected {n}; nothing was written")
    # everything is checked: write
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    truth_name = f"truth_{tag}.tsv"
    asm_name = "" if no_asm else f"assembly_{tag}.tsv"
    R.write_tsv(out / truth_name, t_head, [{c: r.get(c, "") for c in t_head} for r in trows_all])
    if asm_name:
        cols = [c for c in a_head if c in asm_cols[1] or c == "sample"] if a.assembly_template else (["sample"] + asm_cols[1])
        R.write_tsv(out / asm_name, cols, arows_all)
    man_rows = []
    for acc in accs:
        scope_file = out / f"scope_contigs_{acc}.txt"
        scope_file.write_text("\n".join(contigs) + "\n", encoding="utf-8")
        for r in runs:
            if r["sample"] != acc:
                continue
            m = {c: r.get(c, "") for c in BF.MANIFEST_COLUMNS}
            m.update(species=species, reference=paths["reference"][acc], truth=truth_name, assembly=asm_name,
                     scope_mask="", scope_contigs=scope_file.name, scope_include=str(Path(paths["mask"][acc]).resolve()))
            man_rows.append(m)
    # the species-level paths must agree between the runs of a species (read_manifest checks it)
    R.write_tsv(out / "manifest_sealed.tsv", BF.MANIFEST_COLUMNS, man_rows)
    BF.read_manifest(str(out / "manifest_sealed.tsv"))
    R.write_md(out / "prepare.md", "Sealed look: prepare", [f"Species: {species}. Truth file: {truth_name}. Assembly file: {asm_name or 'none'}.", ""] + lines
               + ["The setting 'on' was not read."], inp)
    print("\n".join(lines))
    return dict(accessions=accs, lines=lines)


def classes(a) -> dict:
    """``classes``: the class of every truth site and the count of sites in scope, per accession. Reads no run file and no call. It uses the same
    functions as ``prepare`` (``one_species``, ``class_source``, ``load_sites``)."""
    inp = R.Inputs()
    paths = {k: dict(kv.split("=", 1) for kv in getattr(a, k)) for k in ("truth", "mask", "species")}
    accs = sorted(paths["truth"])
    for acc in accs:
        if acc not in paths["mask"]:
            raise SystemExit(f"classes: no --mask for accession {acc}")
    species = one_species(accs, paths["species"])
    fam_map, strict = class_source(inp, species, a.family_table, a.library)
    contigs = list(a.contigs)
    names = {t for t in NO_TSD_TOKENS}
    rows, lines = [], []
    for acc in accs:
        sites, ins, _ = load_sites(inp, acc, paths["truth"][acc], paths["mask"][acc], contigs, fam_map, strict)
        count_all, count_in = defaultdict(int), defaultdict(int)
        for s, i in zip(sites, ins):
            count_all[s["cls"]] += 1
            count_in[s["cls"]] += int(i)
        for c in sorted(count_all):
            rows.append(dict(accession=acc, **{"class": c}, sites_in_scope=count_in[c], no_tsd="yes" if SS.is_no_tsd(c, names) else "no"))
        lines.append(f"{acc}: {len(sites)} sites, {sum(ins)} in scope, {helitron_in_scope(sites, ins)} Helitron in scope.")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / "classes.tsv", ["accession", "class", "sites_in_scope", "no_tsd"], rows)
    R.write_md(out / "classes.md", "Sealed look: classes", [f"Species: {species}. Contigs: {', '.join(contigs)}."] + lines, inp)
    print("\n".join(lines))
    return dict(accessions=accs, rows=rows, lines=lines)


# ------------------------------------------------------------------------------------------------ tool calls
def _split(line: str) -> list[str]:
    line = line.rstrip("\r\n")
    return line.split("\t") if "\t" in line else line.split()


def _find(head: list[str], names: tuple, given: str | None = None) -> int | None:
    """Index of the first of ``names`` (or of ``given``) in ``head``: an exact match first, then a match that ignores case."""
    low = [h.lower() for h in head]
    for n in ((given,) if given else names):
        if n in head:
            return head.index(n)
        if n.lower() in low:
            return low.index(n.lower())
    return None


def _column(head: list[str], names: tuple, given: str | None, what: str, path: str) -> int:
    i = _find(head, names, given)
    if i is not None:
        return i
    if given:
        raise SystemExit(f"{path}: column {given} not found (columns: {head})")
    raise SystemExit(f"{path}: no {what} column (looked for {list(names)}; columns: {head}). Name it with --temp2-class-col or --support-col.")


def _info(text: str) -> dict[str, str]:
    """VCF INFO column -> key -> value; a bare flag gets the value "" (the key is in the dict)."""
    out: dict[str, str] = {}
    if text in ("", "."):
        return out
    for item in text.split(";"):
        if item:
            k, _, v = item.partition("=")
            out[k] = v
    return out


def read_insurveyor(path: str) -> tuple[list[tuple[str, int, int]], dict]:
    """Calls of an INSurVeyor VCF (plain or bgzip), by the G3 fly rule (Addendum 2 section 4): the file is ``out.pass.vcf.gz``.
    1. FILTER must be PASS on every record; any other value stops the script (the message names the file and the value, never a position).
    2. SVTYPE other than INS: dropped and counted. No SVTYPE: INS.
    3. svlen = |SVLEN|; with no SVLEN, len(ALT) - 1. A record stays when svlen >= 50 or INFO has the flag INCOMPLETE_ASSEMBLY (in real files
       these records have ALT ``<INS>`` and no SVLEN, so only the flag keeps them: the G3 behaviour).
    4. The call is the point [POS - 1, POS), as (chrom, POS - 1, POS). END and GT are not read.
    Returns (calls, stats). ``stats``: records, pass, non_ins_dropped, size_dropped, kept. The reader prints nothing: at the look it reads sealed files."""
    stats = dict(records=0, passed=0, non_ins_dropped=0, size_dropped=0, kept=0)
    calls: list[tuple[str, int, int]] = []
    seen_header = False
    with L.open_text(path) as fh:
        for line in fh:
            if line.startswith("##") or not line.strip():
                continue
            if line.startswith("#"):
                seen_header = line.startswith("#CHROM")
                continue
            if not seen_header:
                raise SystemExit(f"{path}: a record comes before the #CHROM header line")
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 8:
                raise SystemExit(f"{path}: a record has {len(f)} columns; a VCF record has 8 or more")
            stats["records"] += 1
            if f[6] != "PASS":
                raise SystemExit(f"{path}: FILTER is {f[6]!r}, not PASS; the INSurVeyor call file must be out.pass.vcf.gz")
            stats["passed"] += 1
            info = _info(f[7])
            if info.get("SVTYPE", "INS") != "INS":
                stats["non_ins_dropped"] += 1
                continue
            if info.get("SVLEN", "") != "":
                try:
                    svlen = abs(int(info["SVLEN"]))
                except ValueError:
                    raise SystemExit(f"{path}: a record has an SVLEN that is not an integer") from None
            else:
                svlen = len(f[4]) - 1
            if svlen < INSURVEYOR_MIN_SIZE and "INCOMPLETE_ASSEMBLY" not in info:
                stats["size_dropped"] += 1
                continue
            try:
                pos = int(f[1])
            except ValueError:
                raise SystemExit(f"{path}: a record has a POS that is not an integer") from None
            calls.append((f[0], pos - 1, pos))
            stats["kept"] += 1
    return calls, stats


def read_tool_calls(path: str, kind: str, class_col: str | None = None, support_col: str | None = None, stats: dict | None = None) -> list[tuple[str, int, int]]:
    """Calls (chrom, start, end) of a tool file. The header is the first line when it starts with "#" (TEMP2 ``insertion.bed``:
    ``#Chr Start End Transposon:Start:End:Strand Frequency Strand Type SupportReads ...``; the "#" is stripped) or when it does not hold two
    integers in columns 2 and 3; a file with neither is a BED without a header. Column names are matched ignoring case. TEMP2 default keeps
    the types 1p1 and 2p with no support cutoff (the G3 rule), ``temp2_ge5`` keeps the same rows with SupportReads >= 5 (it can be a fraction),
    TEforest is read as shipped, INSurVeyor is a VCF (``read_insurveyor``; ``stats`` gets its counts). Column names that the file does not give need ``class_col`` or ``support_col``."""
    if kind not in TOOLS:
        raise SystemExit(f"unknown tool kind {kind}")
    if kind == "insurveyor":
        calls, st = read_insurveyor(path)
        if stats is not None:
            stats.update(st)
        return calls
    lines = []
    with L.open_text(path) as fh:
        for line in fh:
            if line.strip():
                lines.append(line)
    if not lines:
        return []
    hash_head = lines[0].startswith("#")
    rows = [_split(x) for x in lines[1:] if not x.startswith("#")] if hash_head else [_split(x) for x in lines if not x.startswith("#")]
    if hash_head:
        has_head, head, body = True, [h.strip() for h in _split(lines[0].lstrip("#"))], rows
    else:
        if not rows:
            return []
        first = rows[0]
        has_head = not (len(first) >= 3 and first[1].lstrip("-").isdigit() and first[2].lstrip("-").isdigit())
        head = [h.strip() for h in first] if has_head else []
        body = rows[1:] if has_head else rows

    def ix(names, default):
        if has_head:
            i = _find(head, names)
            return default if i is None else i
        return default

    ic = ix(("chrom", "chr", "contig", "seqname", "chromosome"), 0)
    is_ = ix(("start", "begin", "chromStart"), 1)
    ie = ix(("end", "stop", "chromEnd"), 2)
    icl = isu = None
    if kind in ("temp2", "temp2_ge5"):
        if not has_head:
            raise SystemExit(f"{path}: a TEMP2 file needs a header with a class column (Type: 1p1, 2p) and a support column (SupportReads)")
        icl = _column(head, TEMP2_CLASS_COLUMNS, class_col, "TEMP2 class", path)
        if kind == "temp2_ge5":
            isu = _column(head, SUPPORT_COLUMNS, support_col, "support", path)
    out = []
    for f in body:
        if icl is not None and f[icl].strip().lower() not in TEMP2_DEFAULT_CLASSES:
            continue
        if isu is not None:
            try:
                if float(f[isu]) < 5:
                    continue
            except ValueError:
                raise SystemExit(f"{path}: support value {f[isu]!r} is not a number")
        s, e = int(float(f[is_])), int(float(f[ie]))
        out.append((f[ic], min(s, e), max(s, e)))
    return out


def scope_filter(calls: list[tuple], sc: dict) -> list[tuple]:
    """As ``score_ath.py`` (``c in CH and inmask(c, midpoint)``), with the freeze scope: scored contigs, outside the masked windows."""
    return [c for c in calls if BF.in_scope(sc, c[0], (c[1] + c[2]) // 2)]


def tool_layer(species: str, sample: str, calls: list[tuple]) -> list[dict]:
    return [dict(species=species, sample=sample, status="ADDED", in_scope=1, chrom=c, bL=s, bR=e) for c, s, e in calls]


def tool_class_rows(unit: SA.Unit, cur: dict, tool: str, cnt: dict, tclass: dict, no_tsd: set[str]) -> list[dict]:
    """Per-class rows of one tool line, in the form of ``phase5_tables.class_rows`` for an arm (Addendum 2 section 7). ``cur`` and ``cnt`` are the
    ``Unit.count`` results of the current layer and of the tool. A tool call has no class, so the last row "(not at ground truth)" holds the tool's
    calls that match no site (calls - tp)."""
    sites = [(s, c, a) for s in unit.samples for c, a, _ in unit.sites[s]]
    totals = Counter(tclass.get((unit.species, *x), "") for x in sites)
    mc = Counter(tclass.get((unit.species, *p), "") for p in cur["tp_pts"])
    ma = Counter(tclass.get((unit.species, *p), "") for p in cnt["tp_pts"])
    ht = PT.helitron_total(totals)
    out = []
    for c in sorted(totals) + (["Helitron (total)"] if ht else []):
        tot = c == "Helitron (total)"
        n = sum(totals[x] for x in ht) if tot else totals[c]
        a_cur = sum(mc[x] for x in ht) if tot else mc[c]
        a_arm = sum(ma[x] for x in ht) if tot else ma[c]
        ok = n >= PT.FLOOR
        out.append(dict(unit=unit.name, species=unit.species, arm=tool, **{"class": c}, sites=n, matched_current=a_cur, matched_arm=a_arm,
                        recall_current=a_cur / n if ok else "", recall_arm=a_arm / n if ok else "", added_not_at_truth="",
                        floor="rate" if ok else "counts only", l5="", no_tsd=int(SS.is_no_tsd("Helitron" if tot else c, no_tsd))))
    out.append(dict(unit=unit.name, species=unit.species, arm=tool, **{"class": "(not at ground truth)"}, sites="", matched_current="", matched_arm="",
                    recall_current="", recall_arm="", added_not_at_truth=cnt["calls"] - cnt["tp"], floor="", l5="", no_tsd=""))
    return out


def tool_md_line(unit: SA.Unit, tool: str, rows: list[dict], cnt: dict) -> str:
    """One ``.md`` line: the tool's Helitron recall with its precision (calls and tp from the same count)."""
    h = [r for r in rows if r["class"] == "Helitron (total)"]
    p = cnt["tp"] / cnt["calls"] if cnt["calls"] else float("nan")
    prec = f"calls {cnt['calls']}, tp {cnt['tp']}, precision {p:.4f}"
    if not h:
        return f"- {unit.name}: {tool}: no Helitron sites in this unit; {prec}"
    h = h[0]
    rec = f"{h['recall_arm']:.4f}" if h["floor"] == "rate" else "counts only (under 20 sites)"
    return f"- {unit.name}: {tool}: Helitron recall {h['matched_arm']}/{h['sites']} = {rec}; {prec}"


# ------------------------------------------------------------------------------------------------ cuts
def read_points(path: str) -> SS.Points:
    return SS.Points([(r["chrom"], int(r["start"]), int(r["end"])) for r in R.read_tsv(path)])


def read_far_sites(path: str) -> set[tuple]:
    return {(r["accession"], r["chrom"], int(r["start"]), int(r["end"])) for r in R.read_tsv(path)}


def far_call(call: tuple, points: SS.Points) -> bool:
    """A call is far when its position (the midpoint of an interval) is more than 500 bp from every point."""
    pos = call[1] if len(call) == 2 else (call[1] + call[-1]) // 2
    return not points.min_gap_at_most(call[0], pos, pos, FAR_BP)


def far_cut(unit: SA.Unit, far_sites: set[tuple], points: SS.Points) -> SA.Unit:
    cut = copy.copy(unit)
    cut.sites = {s: [x for x in v if (s, *x) in far_sites] for s, v in unit.sites.items()}
    cut.base = {s: [c for c in v if far_call(c, points)] for s, v in unit.base.items()}
    cut.n_sites = sum(len(v) for v in cut.sites.values())
    return cut


def far_rows(unit: SA.Unit, rows: list[dict], points: SS.Points) -> list[dict]:
    return [r for r in rows if far_call(unit.call_of(r), points)]


# ------------------------------------------------------------------------------------------------ scoring of lines
def score_counts(unit: SA.Unit, counts: dict[str, dict], presets: list[str], sizes, warnings: list[str], pairs: list[tuple], meta: dict,
                 draws: int | None = None, same_blocks_as: SA.Unit | None = None) -> tuple[list[dict], list[dict]]:
    """Scores call sets on the blocks and the draw matrix W of each preset (one W for all lines), as ``score_arms.score_unit``.
    ``counts``: line -> ``Unit.count`` result. ``meta``: name -> dict(kind, admitted, survived). ``same_blocks_as``: the uncut unit of a Far
    report; its block keys must equal those of ``unit``."""
    rows, prs = [], []
    for pn in presets:
        preset = SA.PRESETS[pn]
        all_counts = counts
        blocks = SA.Blocks(unit, preset, sizes, warnings, all_counts)
        if same_blocks_as is not None:
            ref = SA.Blocks(same_blocks_as, preset, sizes, warnings, all_counts)
            if ref.keys != blocks.keys:
                raise SystemExit(f"{unit.name}: the Far report does not have the block universe of the All report (preset {pn})")
        nd = draws or preset["draws"]
        W = blocks.draws(nd, preset["seed"])
        vec = {a: blocks.vectors(c) for a, c in counts.items()}
        f1d = {a: SA.f1_draws(W, tp, cl, blocks.sites_vec) for a, (tp, cl) in vec.items()}
        for a, c in counts.items():
            p, r, f = SA.prf(c["tp"], c["calls"], c["sites"])
            lo, hi = SA.ci(f1d[a], preset["ci"])
            m = meta.get(a, {})
            rows.append(dict(section="line", unit=unit.name, species=unit.species, preset=pn, name=a, kind=m.get("kind", "arm"),
                             admitted=m.get("admitted", ""), survived=m.get("survived", ""), calls=c["calls"], sites=c["sites"], tp=c["tp"],
                             precision=p, recall=r, f1=f, f1_lo=lo, f1_hi=hi, blocks=blocks.n, draws=nd, seed=preset["seed"]))
        for a, b in pairs:
            if a not in counts or b not in counts:
                continue
            pa, ra, fa = SA.prf(counts[a]["tp"], counts[a]["calls"], counts[a]["sites"])
            pb, rb, fb = SA.prf(counts[b]["tp"], counts[b]["calls"], counts[b]["sites"])
            lo, hi = SA.ci(f1d[a] - f1d[b], preset["ci"])
            prs.append(dict(section="diff", unit=unit.name, species=unit.species, preset=pn, name=f"{a} minus {b}", a=a, b=b, f1=fa, diff=fa - fb,
                            lo=lo, hi=hi, tier=SA.tier(lo, hi), prec_diff=pa - pb, rec_diff=ra - rb, calls=counts[a]["calls"], sites=counts[a]["sites"],
                            tp=counts[a]["tp"], blocks=blocks.n, draws=nd, seed=preset["seed"]))
    return rows, prs


def pair_spec(lines: list[str], chosen: str) -> list[tuple]:
    pairs = [(x, "current") for x in lines if x != "current"]
    pairs += [("hand", "junction"), (chosen, "junction"), (chosen, "hand")]
    return list(dict.fromkeys(pairs))


# ------------------------------------------------------------------------------------------------ new ends
def read_newends(path: str) -> dict[tuple, str]:
    return {(r["accession"], r["run"], r["scan"], r["cluster"]): r["status"] for r in R.read_tsv(path)}


def newends_rows(unit: SA.Unit, gate_rows: list[dict], decisions: dict[str, dict], status: dict[tuple, str]) -> list[dict]:
    """``decisions``: arm -> {row_id: admit}. Junction check only admits every gate row. The current layer has no value."""
    keyed = []
    missing = []
    for r in gate_rows:
        k = (r["sample"], r["run"], r["scan"], r["cluster"])
        if k not in status:
            missing.append(k)
        keyed.append((r, status.get(k, "")))
    if missing:
        raise SystemExit(f"{unit.name}: {len(missing)} gate-row clusters are not in newends_clusters.tsv (first: {missing[0]})")
    nm = [r for r, s in keyed if s == "not matched"]
    nj_rows = [r for r, s in keyed if s == "not judged"]
    nj_clusters = {(r["sample"], r["run"], r["scan"], r["cluster"]) for r in nj_rows}
    out = []
    for arm in ["current", "junction"] + [a for a in decisions]:
        lab = [r for r in nm if r["level"] in ("y1", "y0")]
        base = dict(unit=unit.name, species=unit.species, arm=arm, gate_rows_in_not_matched=len(nm), gate_rows_not_judged=len(nj_rows),
                    clusters_not_judged=len(nj_clusters), gate_rows_matched=sum(1 for _, s in keyed if s == "matched"))
        if arm == "current":
            out.append(dict(base, labelled="", y1="", admitted="", tp="", precision="", recall="", f1=""))
            continue
        adm = [r for r in lab if arm == "junction" or decisions[arm].get(r["row_id"])]
        tp = sum(1 for r in adm if r["level"] == "y1")
        c = dict(labelled_y1=sum(1 for r in lab if r["level"] == "y1"), admitted=len(adm), tp=tp)
        p, rr, f = CA.f1_of(c)
        out.append(dict(base, labelled=len(lab), y1=c["labelled_y1"], admitted=len(adm), tp=tp, precision=p, recall=rr, f1=f))
    return out


# ------------------------------------------------------------------------------------------------ units
def make_units(species: str, rows: list[dict], layer, truth, pads) -> list[SA.Unit]:
    samples = sorted({r["sample"] for r in rows if r["species"] == species})
    mk = lambda name, sm: SA.Unit(name, species, layer, truth, set(sm),  # noqa: E731
                                  [dict(r, fold_name=r["sample"]) for r in rows if r["species"] == species and r["sample"] in sm and r["gate"] == 1],
                                  kind="pooled", **pads(species))
    units = [mk(s, [s]) for s in samples]
    if len(samples) > 1:
        units.append(mk("+".join(samples) + " pooled", samples))
    return units


def t15_rows(unit: SA.Unit, lines: list[dict], diffs: list[dict], sizes: list[dict] | None, tclass: dict) -> list[dict]:
    classes = [tclass.get((unit.species, s, c, a), "") for s in unit.samples for c, a, _ in unit.sites[s]]
    mb = sum(int(x["length"]) for x in (sizes or []) if x["species"] == unit.species and x["sample"] in unit.samples
             and str(x["scored"]) in ("1", "True", "true")) / 1e6
    di = {(d["preset"], d["a"], d["b"]): d for d in diffs}
    out = []
    for ln in lines:
        row = dict(unit=unit.name, species=unit.species, preset=ln["preset"], sites=unit.n_sites, helitron_sites=sum(1 for c in classes if c in PT.helitron_total(set(classes))),
                   scored_mb=mb, arm=ln["name"], calls=ln["calls"], tp=ln["tp"], precision=ln["precision"], recall=ln["recall"], f1=ln["f1"],
                   f1_lo=ln["f1_lo"], f1_hi=ln["f1_hi"])
        for tag, b in PT.DIFFS:
            d = di.get((ln["preset"], ln["name"], b))
            row.update({f"d_{tag}": d["diff"] if d else "", f"d_{tag}_lo": d["lo"] if d else "", f"d_{tag}_hi": d["hi"] if d else "",
                        f"d_{tag}_tier": d["tier"] if d else "", f"d_{tag}_prec": d["prec_diff"] if d else "", f"d_{tag}_rec": d["rec_diff"] if d else ""})
        out.append(row)
    return out


def score(a) -> dict:
    inp = R.Inputs()
    ctx, rows = O.build_context(inp.paths(a.rows), inp.path(a.layer), inp.path(a.truth), a.constants)
    layer, truth = O.read_layer(a.layer), O.read_truth_scoped(a.truth)
    sizes = O._read_tsv_rows(inp.path(a.sizes)) if a.sizes else None
    choice = json.loads(Path(inp.path(a.choice)).read_text(encoding="utf-8"))
    chosen = choice["chosen"]
    dec_paths = dict(kv.split("=", 1) for kv in a.decisions)
    for need in ("hand", chosen):
        if need not in dec_paths:
            raise SystemExit(f"score: --decisions needs {need}=<decisions file> (the chosen learned arm is {chosen})")
    decisions = {k: SA.read_decisions(inp.path(dec_paths[k])) for k in ("hand", chosen)}
    far_sites = read_far_sites(inp.path(a.far)) if a.far else None
    points = read_points(inp.path(a.points)) if a.points else None
    status = read_newends(inp.path(a.newends)) if a.newends else None
    no_tsd = SS.no_tsd_names(Path(inp.path(a.tsd_note)).read_text(encoding="utf-8")) if a.tsd_note else set()
    manifest = BF.read_manifest(inp.path(a.manifest)) if a.manifest else {}
    scopes = {run["sample"]: O._read_scope(run) for cfg in manifest.values() for run in cfg["runs"]}
    tool_files: dict[str, dict[str, str]] = defaultdict(dict)
    for kv in a.tool:
        k, _, p = kv.partition("=")
        kind, _, acc = k.partition(":")
        tool_files[kind][acc] = inp.path(p)
    over = dict(kv.split("=", 1) for kv in a.preset)
    tclass = PT.truth_classes(truth)
    warnings: list[str] = []
    lines_out, diffs_out, class_out, new_out, t15 = [], [], [], [], []
    far_summary = []
    tool_md: list[str] = []
    reader_notes: dict[tuple, dict] = {}
    for species in sorted({r["species"] for r in rows}):
        main_p = over.get(species) or SA.preset_for(species)
        presets = [main_p] + SA.EXTRA_PRESETS.get(main_p, [])
        is_main = species == MAIN_SPECIES
        for unit in make_units(species, rows, layer, truth, PT.pads_of(over)):
            arms = SA.arm_rows(unit, ctx, rows, decisions, "sealed", None)
            keep = {"current", "junction", "hand", chosen}
            arms = {k: v for k, v in arms.items() if k in keep}
            counts = {k: unit.count(sv) for k, (_, sv) in arms.items()}
            meta = {k: dict(kind="arm", admitted=len(adm), survived=len(sv)) for k, (adm, sv) in arms.items()}
            tool_units: dict[str, SA.Unit] = {}
            if is_main:
                for kind, per_acc in sorted(tool_files.items()):
                    lay = []
                    for s in unit.samples:
                        if s not in per_acc:
                            raise SystemExit(f"score: no {kind} file for {s}")
                        st: dict = {}
                        raw = read_tool_calls(per_acc[s], kind, a.temp2_class_col, a.support_col, stats=st)
                        kept = scope_filter(raw, scopes.get(s, dict(contigs=None, include=None, mask=None)))
                        if kind == "insurveyor":
                            reader_notes[(kind, s)] = dict(st, in_scope=len(kept))
                        lay += tool_layer(species, s, kept)
                    tu = SA.Unit(TOOLS[kind], species, lay, truth, set(unit.samples), [], kind="pooled", call_interval=1,
                                 **{k: v for k, v in PT.pads_of(over)(species).items() if k != "call_interval"})
                    tool_units[TOOLS[kind]] = tu
                    counts[TOOLS[kind]] = tu.count([])
                    meta[TOOLS[kind]] = dict(kind="tool", admitted="", survived="")
            pairs = pair_spec(list(counts), chosen)
            sc, pr = score_counts(unit, counts, presets, sizes, warnings, pairs, meta, a.draws)
            for r in sc + pr:
                r["report"] = "All"
            lines_out += sc
            diffs_out += pr
            class_out += PT.class_rows(unit, arms, tclass, {}, no_tsd)
            for name in tool_units:
                trs = tool_class_rows(unit, counts["current"], name, counts[name], tclass, no_tsd)
                class_out += trs
                tool_md.append(tool_md_line(unit, name, trs, counts[name]))
            if not is_main:
                t15 += t15_rows(unit, sc, pr, sizes, tclass)
                continue
            if far_sites is not None and points is not None:
                cut = far_cut(unit, far_sites, points)
                far_arms = {k: (adm, far_rows(unit, sv, points)) for k, (adm, sv) in arms.items()}
                fcounts = {k: cut.count(sv) for k, (_, sv) in far_arms.items()}
                fmeta = {k: dict(kind="arm", admitted=len(adm), survived=len(sv)) for k, (adm, sv) in far_arms.items()}
                for name, tu in tool_units.items():
                    fcounts[name] = far_cut(tu, far_sites, points).count([])
                    fmeta[name] = dict(kind="tool", admitted="", survived="")
                fs, fp = score_counts(cut, fcounts, presets, sizes, warnings, pairs, fmeta, a.draws, same_blocks_as=unit)
                for r in fs + fp:
                    r["report"] = "Far"
                lines_out += fs
                diffs_out += fp
                far_summary.append((unit.name, fs, fp))
            if status is not None:
                gate = [r for r in unit.test_rows]
                dec = {k: {rid: v for (o, f, rid), v in d.items() if o == "sealed"} for k, d in decisions.items() if k in ("hand", chosen)}
                new_out += newends_rows(unit, gate, dec, status)
    stem = f"P7_SEALED_{a.date}"
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    R.write_tsv(out / f"{stem}.tsv", LINE_COLS, lines_out + diffs_out)
    R.write_tsv(out / f"{stem}_classes.tsv", PT.T6_COLS, class_out)
    R.write_tsv(out / f"{stem}_newends.tsv", NEW_COLS, new_out)
    R.write_tsv(out / "T15.tsv", T15_COLS, t15)
    md = [f"Chosen learned arm: {chosen}. Units: " + ", ".join(sorted({r['unit'] for r in lines_out})) + ".", ""]
    if far_summary:
        md.append("Far report, pooled unit first (the title rule reads it):")
        for unit_name, fs, fp in sorted(far_summary, key=lambda t: (not t[0].endswith("pooled"), t[0])):
            for d in fp:
                if d["preset"] == "ath" and d["name"] in (f"{chosen} minus junction", f"{chosen} minus hand", f"{chosen} minus current"):
                    md.append(f"- {unit_name}: {d['name']} {d['diff']:+.4f} [{d['lo']:+.4f}, {d['hi']:+.4f}] {d['tier']}")
    if tool_md:
        md += ["", "Tool lines, All report: Helitron recall with the tool's precision (a tool call has no class):"] + tool_md
    if reader_notes:
        md += ["", "INSurVeyor reader counts per accession (records of out.pass.vcf.gz, all FILTER PASS):"]
        md += [f"- {s}: {n['records']} records, {n['non_ins_dropped']} non-INS dropped, {n['size_dropped']} dropped by size, {n['kept']} kept, "
               f"{n['in_scope']} kept in scope" for (_, s), n in sorted(reader_notes.items())]
    md += ["", f"Warnings: {len(warnings)}"] + [f"- {w}" for w in warnings]
    R.write_md(out / f"{stem}.md", "Sealed look P7", md, inp)
    print("\n".join(md))
    return dict(lines=lines_out, diffs=diffs_out, classes=class_out, newends=new_out, t15=t15)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--runs", required=True, help="manifest-format table of the 'off' runs with a column setting")
    p.add_argument("--truth", nargs="+", required=True, help="ACC=TRUTH.tsv")
    p.add_argument("--mask", nargs="+", required=True, help="ACC=MASK.bed (despite its name, the SCORED windows of the accession)")
    p.add_argument("--family-table", default=None, help="A. thaliana only: ath_Cvi0_te_families.tsv, the class of a truth family by the P2b rule")
    p.add_argument("--library", default=None, help="B. rapa and B. mori only: truth_lib.fa, the class of a family from its header (name#Class/Superfamily)")
    p.add_argument("--expect-helitron", action="append", default=[], help="ACC=n (repeatable): stop when the Helitron sites in scope differ")
    p.add_argument("--assembly", nargs="*", default=[], help="ACC=assembly list (20 bp or more, all statuses)")
    p.add_argument("--species", nargs="+", required=True, help="ACC=A. thaliana | B. rapa | B. mori (one species per call)")
    p.add_argument("--reference", nargs="+", required=True, help="ACC=reference FASTA")
    p.add_argument("--contigs", nargs="+", default=DEFAULT_CONTIGS)
    p.add_argument("--truth-template", default=None, help="a Cvi-0 truth file (column order)")
    p.add_argument("--assembly-template", default=None, help="a Cvi-0 assembly file (column order)")
    p.add_argument("--out", required=True)
    c = sub.add_parser("classes", help="class counts of sealed truth files; no run file, no call")
    c.add_argument("--truth", nargs="+", required=True, help="ACC=TRUTH.tsv")
    c.add_argument("--mask", nargs="+", required=True, help="ACC=MASK.bed (the scored windows)")
    c.add_argument("--species", nargs="+", required=True, help="ACC=A. thaliana | B. rapa | B. mori (one species per call)")
    c.add_argument("--contigs", nargs="+", default=DEFAULT_CONTIGS)
    c.add_argument("--family-table", default=None)
    c.add_argument("--library", default=None)
    c.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--rows", nargs="+", required=True)
    s.add_argument("--layer", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("--sizes", default=None)
    s.add_argument("--constants", default=None)
    s.add_argument("--decisions", nargs="+", required=True, help="hand=decisions_hand.tsv and <arm>=decisions_<arm>.tsv")
    s.add_argument("--choice", required=True)
    s.add_argument("--far", default=None, help="far_sites.tsv")
    s.add_argument("--points", default=None, help="cvi0_points.tsv")
    s.add_argument("--newends", default=None, help="newends_clusters.tsv")
    s.add_argument("--tool", nargs="*", default=[], help="temp2:ACC=file temp2_ge5:ACC=file teforest:ACC=file insurveyor:ACC=out.pass.vcf.gz")
    s.add_argument("--temp2-class-col", default=None)
    s.add_argument("--support-col", default=None)
    s.add_argument("--manifest", default=None, help="manifest_sealed.tsv (scope of the tool calls)")
    s.add_argument("--tsd-note", default=None)
    s.add_argument("--preset", nargs="*", default=[])
    s.add_argument("--date", default=datetime.date.today().isoformat())
    s.add_argument("--draws", type=int, default=None, help="tests only")
    s.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "prepare":
        prepare(a)
    elif a.cmd == "classes":
        classes(a)
    else:
        score(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
