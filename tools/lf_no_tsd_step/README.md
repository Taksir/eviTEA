# lf_no_tsd_step: feature, fold and hand-rule scripts (Phase 4 and 5 of the no-TSD step)

Scripts written to the analysis freeze v4 PRE-FREEZE file (sections 4 to 10 and 15). They fit no model and read no sealed (Sha, Kyo) data.

| File | Job |
|---|---|
| `lf_common.py` | Shared helpers: file readers, pair sampling, 8-mer end scores, dust, hairpin, Smith-Waterman. Holds the 54 feature names. |
| `build_features.py` | The Sycamore feature job. One row per site, 54 features, set (a) or (b), check, scope, label level. Writes `<species>.features.parquet`, `<species>.rows.tsv.gz`, `<species>.qc.json`. |
| `make_folds.py` | Split A, split B, leave-one-species-out and final folds, plus inner folds, from the row tables. |
| `hand_rule.py` | The hand rule of section 7: admit mask, threshold grids, the fit with the tie-break. The objective J of section 9 is passed in (it lives in `objective.py`, not in this thread). |
| `tests/` | 39 unit tests on small made-up inputs (`PYTHONPATH=<repo>/src python3 -m pytest tools/lf_no_tsd_step/tests`). |
| `fly_scope_rows.py` | Text-only helper. Writes the fly manifest rows with per-strain scope (GIM-024 and MUN-009 on 2L and 2R, SLA-001 and JUT-011 on all five arms). Computes nothing else. |
| `diag_c22.py` | Diagnostic for the C22 control: members, pairs and c under five readings for named clusters. Computes only those clusters. |
| `feature_job.sbatch` | Template for the feature job. Not submitted. |
| `SCRIPT_HASHES.sha256` | sha256 of each script, for section 15. |

`build_features.py` imports `calling.py` and `_p4_lib.py` from `src/evitea/library_free/` of the same repository (read only, never edited). It reuses
`calling.pair_identity` and the pair choice of `calling.feat_c`. C22 follows reading R4 (the run's own rule): members come from `priority.cluster_members` with `first_pass_priority` on, and `assemble._judged` applies `identity_min_comparisons` (default 3, NaN below it, fall back to all members). Options `--c-priority on|off` and `--c-min-comparisons N` (defaults on and 3) switch this. C22 then equals the stored `c` of the family table. The job prints the largest difference and writes the rule in the QC file (`c22_rule`). C23 and C24 stay on all members.

## Manifest of the feature job

A TSV with one row per run. Paths are absolute or relative to the manifest. A species-level path (`reference`, `truth`, `assembly`,
`setb_check`) is given on one row of the species, or repeated on every row (same value). The three scope columns are read per run (a strain can
have its own scope): a run with an empty cell takes the species' value when all non-empty cells of the species agree (the first behaviour); with
several different values an empty cell is an error; `-` means "no scope file" for that run. The QC file lists `gate_rows_by_run`.

| Column | Meaning |
|---|---|
| species, sample, run | names. `run` is unique (CC055 has 20 runs, one per chromosome). `sample` is Cvi-0, CC055, ... |
| reference | reference FASTA of the species |
| places, segments | first-scan places table and segments FASTA of the run |
| second_places, second_segments | the same for the second scan (empty if none) |
| family_table | extended family table of the run (columns `chrom bL cluster status scan check e c`; `scan` defaults to first) |
| truth | species-level TSV `sample chrom start end site_id class called` (ground-truth sites, `called` = 1 when a current call matches) |
| assembly | species-level TSV `sample chrom start end` (assembly insertions) |
| scope_include / scope_mask / scope_contigs | BED of the only allowed windows (fly euchromatin), BED of masked windows, text file of scored contigs |
| setb_check | TSV `sample scan chrom bL cluster check`: the offline R16 check of set (b) rows. Recomputing it for CC055 took 9,837 s, so it is read from a file. |

## What the scripts decide (where the freeze file is silent)

These are choices of this thread. Taksir can reverse any of them, and all of them need to be hashed with the script.

1. A site is a non-dup `S4_pass` member with a cluster number. Its row id is `sample|scan|chrom|bL|cluster`. A cluster uid is `run:scan:cluster`.
2. Set (a) is the family-table status `DROPPED_RULE_C`. Set (b) is `track == family` and `fam_vtsd == 0`. Gate = set (a), check = 1, in scope.
3. Label level y1: any ground-truth site within 500 bp that no current call matches. already_called: sites within 500 bp, all matched. middle: no site, an assembly insertion within 500 bp. y0: none.
4. Flank features S13 and S14 use 100 bp on each side of bL. The dinucleotide shares (C9 to C18) use the first 64 bp of lseg and the last 64 bp of rseg. Dust is NaN under 2 triplets.
5. The hairpin count (S7, C31) allows one mismatch; the innermost and outermost pair must match; stems of 4 to 15 pairs, loops of 3 to 12 letters. A mismatch inside the stem still counts toward its length.
6. A share is taken over the members for which the value exists.
7. Split B group ids run in the order of the smallest cluster number. A group with no training gate row gets no inner fold. Because groups join all members within 500 bp, the rule that drops training rows within 500 bp of a test-group member never fires; it stays in the code as a guard.
8. Percentile grids use numpy's linear interpolation, over the outer-training gate rows only, NaN skipped.

## Seeds

Pair sampling 20261214 (per cluster and per stream, so the order of work never changes a result). C22 uses the code's own seed (`C_SEED`, 20261003) so that it matches `feat_c`. The tests check that one worker and two workers give equal tables.
