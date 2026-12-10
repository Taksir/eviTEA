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
| `tests/` | 96 unit tests on small made-up inputs (`PYTHONPATH=<repo>/src python3 -m pytest tools/lf_no_tsd_step/tests`). |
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
