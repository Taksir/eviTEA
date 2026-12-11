# lf_no_tsd_step: feature, fold and hand-rule scripts (Phase 4 and 5 of the no-TSD step)

Scripts written to the analysis freeze v4 PRE-FREEZE file (sections 4 to 10 and 15). They fit no model and read no sealed (Sha, Kyo) data.

| File | Job |
|---|---|
| `lf_common.py` | Shared helpers: file readers, pair sampling, 8-mer end scores, dust, hairpin, Smith-Waterman. Holds the 54 feature names. |
| `build_features.py` | The Sycamore feature job. One row per site, 54 features, set (a) or (b), check, scope, label level. Writes `<species>.features.parquet`, `<species>.rows.tsv.gz`, `<species>.qc.json`. |
| `make_folds.py` | Split A, split B, leave-one-species-out and final folds, plus inner folds, from the row tables. |
| `hand_rule.py` | The hand rule of section 7: admit mask, threshold grids, the fit with the tie-break. The objective J of section 9 is passed in (it lives in `objective.py`, not in this thread). |
| `objective.py` | Objective J (section 9), the later steps (heterozygous-site guard through `het_guard.apply`, NEAR_FIRST_PASS), one-to-one matching, the threshold t, the nested inner/outer procedure for any learner, the hand rule in every outer fold. Subcommands: `layer` (writes `layer.tsv.gz`, `truth_scoped.tsv.gz`, `chrom_sizes.tsv` from the feature-job manifest), `constants`, `hand-fit`, `env`. |
| `train_lgbm.py` | LightGBM gate (sections 8.1 and 8.3) on top of `objective.run_outer`. |
| `train_cnn.py` | CNN gate (sections 8.2 and 8.3): window store from the manifest, network, training, two-orientation scoring, deterministic model file. |
| `score_arms.py` | Arms, reference lines, one-to-one scoring, paired block bootstrap, tiers (sections 5, 10 and 11). Writes `arm_scores.tsv`, `pair_diffs.tsv`, `units.json`. |
| `mde_sim.py` | Smallest detectable F1 difference (section 11, table T13), labels only. |
| `environment_lock.txt` | Pinned and still-to-record versions (section 15). |
| `tests/` | 215 unit tests (3 skipped: two torch tests and the blastn test, no binaries here) on small made-up inputs (`PYTHONPATH=<repo>/src python3 -m pytest tools/lf_no_tsd_step/tests`). |
| `fly_scope_rows.py` | Text-only helper. Writes the fly manifest rows with per-strain scope (GIM-024 and MUN-009 on 2L and 2R, SLA-001 and JUT-011 on all five arms). Computes nothing else. |
| `insurveyor_job.sbatch` | One INSurVeyor job per accession, the G3 fly pipeline (Addendum 2): bwa mem, sort, picard FixMateInformation, tag check, `insurveyor.py` with defaults, hashes and row counts only. Never run in tests except with stub tools. |
| `insurveyor_reader_check.py` | Helper (not a freeze script) for the dry check: `fly` compares the reader with the G3 fly `calls.tsv`; `count` prints the counts of one VCF (Cvi-0). Counts only. |
| `diag_c22.py` | Diagnostic for the C22 control: members, pairs and c under five readings for named clusters. Computes only those clusters. |
| `feature_job.sbatch` | Template for the feature job. Not submitted. |
| `lf_report.py` | Helper of the Phase 5 and sealed-look scripts: half-up rounding (`Decimal`, never Python `round`), sha256 of every input file, TSV and `.md` writers, TSV reader. |
| `check_repro.py` | Phase 5 step 2: the five G3 species of job K3 against the G3 values (section 3). |
| `choose_arm.py` | Phase 5 step 5, table T11: M of each learned gate (mean of split A and B candidate-row F1, 4 decimals, halves up), the CNN only when the gap is at least .0100. Writes `choice.json`. |
| `apply_frozen.py` | `freeze` (Phase 5 step 6) and `apply` (sealed look step 4.3): hashes of the final fits, then the frozen gates on the sealed rows. |
| `sealed_subsets.py` | Look steps 2 and 3: the Far sites (more than 500 bp from every Cvi-0 point), the New ends clusters (seed 20261218, cap 200), the no-TSD flag. |
| `sealed_score.py` | `prepare` (step 4.1, one species per call, one truth and one assembly file per species), `classes` (class counts, no run file) and `score` (step 4.4): the look per accession and pooled, tool lines (TEMP2, TEMP2 support >= 5, TEforest, INSurVeyor), Far and New ends reports, per-class table (also per tool line), T15. |
| `organelle_check.py` | Table T8: lseg and rseg of admitted rows against the organelle genomes (megablast, pident 90 or more over 50% of the query). |
| `h3_test.py` | Table T9: the H3 test (A. thaliana rows, `ath` preset seed 20261210). |
| `shortcut_check.py` | Table T10: Spearman correlations, the refit without the flagged features, the label shuffle (seed 20261215). |
| `phase5_tables.py` | Tables T1 to T7, T14 and the reference lines. |
| `save_fold_models.py` | Phase 6: refits the LightGBM gate of every leave-one-species-out fold (seed 20261211, `objective.run_outer`), saves `model_lgbm_loso_<tag>.bin` and `threshold_lgbm_loso_<tag>.json`, writes `thresholds_hand_loso_<tag>.json` from `folds_hand.json`, and checks thresholds and every decision against the Phase 5 files. Writes `loso_hashes.json` (the `--gate-hashes` form) and `loso_check.json`. |
| `gate_check.py` | Phase 6 go/stop check: `library_free_gate_decisions.tsv` of a layer run against the Phase 5 decisions of the same arm and fold (hand, lgbm: admit flags and scores as text) or the gate = 1 rows of the row table (junction). |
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


## Part 2 scripts: order of use (no job has been run)

1. `objective.py layer --manifest <manifest_v2> --out ctx/` once. Then `objective.py constants --layer ... --truth ... --out ctx/constants.json` (it prints the check of TP0 against the truth file's `called` column).
2. `objective.py hand-fit`, `train_lgbm.py`, `train_cnn.py` take `--rows --features --folds --layer --truth --out` (the CNN also `--manifest`). Each writes `decisions_<arm>.tsv`, `folds_<arm>.json`, `environment_at_run.json`. The final fit also writes the model, the threshold file and their sha256 (section 12.2).
3. `score_arms.py --rows ... --layer ... --truth ... --sizes ctx/chrom_sizes.tsv --folds ... --decisions hand=... lgbm=... cnn=... --out scores/`.
4. `mde_sim.py --rows ... --layer ... --truth ... --sizes ctx/chrom_sizes.tsv --out sim/` (a few minutes on one core), and again with `--subsample-rows N` at step 2 of section 12.3.

## What objective.py, train_*.py, score_arms.py and mde_sim.py decide (where the freeze file is silent)

1. A current call is a family-table record with status ADDED or NEAR_EVITEA in scope. `objective.py constants` checks TP0 against the truth file's `called` flag.
2. Admitted rows that survive the later steps: the guard keeps them and, in the second scan, no first-pass family-table record and no admitted first-scan row lies within 500 bp. DROPPED_CHECK cannot fire for a gate row. NEAR_EVITEA has no effect.
3. U_s counts the distinct, uncalled ground-truth sites within 500 bp of a surviving admitted y = 1 row. Candidate thresholds are the distinct inner out-of-fold scores (admitting nothing is not a candidate). Ties go to the higher t.
4. k of section 8.3 counts species with at least one labelled row. An inner training set with one class gives the validation rows the share of y = 1 and no model is fitted.
5. LightGBM weights are multiplied by the number of training rows (mean weight 1). Only the scale changes.
6. CNN: W_R and the right reference flank use bR (a one-sided site has no bR, so those 20 positions are padding). The cluster context is the mean over a fixed sample of at most 200 members, plus the site itself if it is not in the sample. Flip: each site independently with probability .5 in training. The early-stopping loss is the species-balanced weighted BCE on the two-orientation mean score. Inner fits return the weights of the best epoch. The outer fit keeps the last epoch of the fixed number. The model file is a JSON header plus float32 bytes (not `torch.save`) so its hash is stable.
7. Scorer (fixed 10 Dec to the G3 draw code): each preset has its own block universe, draw and CI points, as in the G3 scorer of the species. Fly: occupied blocks, `default_rng(20261004).integers(0, nb, (2000, nb))`, CI `d[49]` and `d[1949]`. Mouse: occupied blocks, multinomial of `fam_score.py` line 85, `np.percentile`. Z. tritici: occupied blocks, integer draw, `d[int(.025 n)]` and `d[int(.975 n) - 1]`. Yeast: strain x chromosome blocks, one `random.Random(20261111)` stream that first makes the per-strain draws and then the pooled ones (needs `--yeast-names` and `--yeast-chroms` in the G3 order). A. thaliana (1 Mb, all blocks, multinomial, seed 20261210) is unchanged. Held-out species (freeze sections 11 and 12.5): `brapa` and `bmori` copy the `ath` preset exactly (1 Mb, 5,000 draws, multinomial over all blocks, `keyed=False`, point bL calls, no call interval) with seed 20261216 and 20261217. `keyed=False` is the Sha and Kyo rule: one draw takes a block together with the sites and calls of every accession of the species (B. rapa has TU1 and OI1 on the CC1 reference). They have no extra comparison preset. Species prefixes: "b. rapa" and "brassica" give `brapa`; "b. mori", "bombyx" and "silkworm" give `bmori`. The `ath_chrom` comparison CI now uses the G3 `score_ath.py` draw (`random.Random(20261028)`, `[rng.choice(ids) for _ in ids]` over the 5 chromosomes, `np.percentile`). Occupied blocks = blocks with a site or an unmatched call of any arm of the unit. Fly matching reads a site as `[start, max(end, start + 1)]` (`--truth-pad`, `--call-pad` change this) and a call as the interval `[min(bL, bR), max(bL, bR)]`, as the G3 fly scorer does (`--call-interval fly=0` switches this off; the unmatched calls of fly go in the block of the interval midpoint). `objective.py constants` reads fly calls the same way (TP0). Other species keep the point bL. See the module text of `score_arms.py`.
8. Reference lines run only on the `full:<species>` units. Gate ceiling and junction check only are also given without later steps (`*_desk`) to compare with the desk values.
9. `mde_sim.py`: stream order per pair is the X uniforms, the Y uniforms, then the multinomial draws. The second run (`--subsample-rows N`) reads "subsamples Cvi-0 rows" as: only N random gate rows can be admitted. This reading is open.


## Part 3 scripts: Phase 5 and the sealed look (nothing here has been run on real data)

Order of use (arguments are in each script's module text; every script writes TSV tables, a short `.md` and the sha256 of each input file):

1. `check_repro.py` on `arm_scores.tsv` of the K3 run (step 2).
2. After the learners and `score_arms.py`: `phase5_tables.py` (T1 to T7, T14), `choose_arm.py` (T11), `organelle_check.py` (T8), `h3_test.py` (T9), `shortcut_check.py` (T10).
3. `apply_frozen.py freeze` (step 6), then the section 15 hashes.
4. The look: `sealed_subsets.py far`, `sealed_score.py prepare`, `sealed_subsets.py newends`, `apply_frozen.py apply`, `sealed_score.py score` (once).

`sealed_score.py prepare` refuses any run whose `setting` is not `off`. It takes one species per call: `--family-table` for A. thaliana, `--library` (`truth_lib.fa`) for B. rapa and B. mori; `--expect-helitron ACC=n` stops it when a Helitron count in scope differs. The runs table needs one run name per run across the accessions of a species, and one reference path per species. `sealed_score.py classes` writes the class counts of the same inputs and reads no run file. No script reads `data/sealed_sha_kyo/` or `data/heldout_species/` in tests.

## What the Part 3 scripts decide (where the freeze file or the brief is silent)

1. The label shuffle (T10) permutes the whole label bundle (level, sites, truth ids, called flags, classes) once per species, species in sorted order, from one `default_rng(20261215)` stream. With one training species this is the single permutation of the brief.
2. H3 reads A. thaliana rows only (`--species`).
3. The R10 join key tries the row's `run` as contig run, then an empty value.
4. T2 to T4 use the units that `arm_scores.tsv` holds (split A and B pooled per species, leave-one-species-out folds). T6 "added calls not at ground truth" = added calls minus the matched gain. T6 and T7 use the preset pads of `score_arms.py`; other species names need `--preset species=name`.
5. The Far cut is applied to sites and to every call set before matching; the block keys of the cut unit must equal those of the uncut unit, or the script stops. New ends: candidate-row P/R/F1 on gate rows of "not matched" clusters, no CI; the current layer has no value.
6. Tool lines are scored with the same blocks and draw matrix as the arms. Tool call files are read by a flexible reader (header with chrom, start, end, or a BED), not by `score_ath.py`. TEMP2 default keeps classes 1p1 and 2p; the support line adds support of 5 or more. INSurVeyor (`--tool insurveyor:ACC=out.pass.vcf.gz`) is read as a VCF by the G3 fly rule: FILTER PASS on every record, SVTYPE INS (none counts as INS), |SVLEN| >= 50 or the flag INCOMPLETE_ASSEMBLY (no SVLEN: len(ALT) - 1), call = [POS - 1, POS). Each tool line also gets rows in the per-class table and a precision line in the `.md`.
7. `prepare` reads one manifest-format table with a `setting` column. `MASK.bed` is read as the SCORED windows (manifest column `scope_include`, `scope_mask` empty), as for Cvi-0. The class of a Sha or Kyo site comes from the `family` column by the P2b rule (`--family-table ath_Cvi0_te_families.tsv`); the site is the point start = end. TEMP2 files: header line starting with `#`, columns `Type` (1p1, 2p) and `SupportReads` (>= 5). `called` = one-to-one matching at 500 bp of the current calls in scope.
8. T15 holds the held-out species only (B. rapa, B. mori).

Open until a dry check on Sycamore with the real files: the Sha and Kyo `TRUTH.tsv` column names, the tool file formats, the sealed run folder layout, the assembly list status column, and the blastn path (the integration test is skipped here).

## The step in the layer (Phase 6)

`src/evitea/library_free/gate.py` runs the gate inside `evitea library-free` (flag `--gate current|junction|hand|lgbm`, default `current`,
which changes nothing). It loads `build_features.py`, `lf_common.py` and `hand_rule.py` from this folder (or `--gate-tools`) and refuses
them unless their sha256 equals the Phase 5 files. The features of a gate row are computed from the places tables and segment files the
run writes, so `--gate-run`, `--gate-sample` and `--gate-species` must be the names of the Phase 5 manifest (the run name is part of the
pair sampling seeds). A training species uses the loso files of `save_fold_models.py`; Sha, Kyo and the held-out species use the final
files. Check each run with `gate_check.py`.
