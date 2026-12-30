# p53 Y220D–HLA-A*02:01 Minibinder LocalFold MSA-Search Report

**Date:** 2026-12-30  
**Branch:** `impl/localfold-msa-minibinder` (created from `plan/rfd4-pmhc-minibinder` at `d0f2c10`)  
**Plan:** `docs/superpowers/plans/2026-12-30-p53-y220d-pmhc-minibinder-localfold-msa.md`  
**Design spec:** `docs/superpowers/specs/2026-12-29-p53-y220d-pmhc-minibinder-design.md` (original workflow; Tasks 1–6 unchanged)

## Executive summary

- Replaced the post-Task-6 validation protocol with LocalFold native CUDA `cf-af3 --search` (ColabFold MMseqs2 MSA, no templates, empty-MSA/no-template JSON inputs). Old `binder/af3/` and `binder/af3_template/` outputs were not modified.
- **36/36 MT screen folds** completed (3 seeds each); **3 MT passers**: `A_s203_r30`, `A_s205_r09`, `B_s301_r06`.
- **9 WT/AA/apo counter-screen folds** completed for the 3 passers; **45/45 MSA provenance rows `status=ok`** (A3M rows 2–16,358, median 13,084; total recorded search time 2,921 s).
- **PyRosetta**: 3/3 passers scored `status=ok`.
- **Final ranking/panel: 0 Tier A, 0 Tier B, 0/12 panel** (`226` designs ranked). All 3 MT passers were rejected by documented gates; none promoted.
- **No 5-seed confirmation or PyMOL sessions were generated** because the panel is empty. LocalFold `--layout localfold` PyMOL support and its test were implemented and committed for future panels.
- Verification: `py_compile` OK; **23/23 unit tests passed**; panel/FASTA/handoff/shortfall/MSA-stats consistency verified for the zero-panel outcome.

## Step-by-step purpose, actions, and results

### Task 7 — LocalFold inputs, runner, and smoke test

**Purpose:** Establish the LocalFold MSA-search execution path, generate template-free inputs from the original Task 6 selection, and prove the workflow on one MT job.

**Actions:** Verified `cf-af3`, weights, GPU (`NVIDIA A40-16Q, 16384 MiB`), and Task 6 tables. Generated 144 empty-MSA/no-template JSONs into `binder/localfold/in/` (36 candidates × MT/WT/AA/apo, seeds 11/37/71; validated chain IDs and empty templates/MSA). Implemented `binder/run_localfold_binder.sh` with `--search`, `--accept-model-terms=alphafold3`, no-overwrite/skip-complete behavior, incomplete-directory abort, one retry, logs, and manifest. Smoke-tested `A_s204_r22_MT`.

**Result:** Input check `LOCALFOLD_INPUTS_OK 36 144`; runner guard tests passed; smoke job exit 0 in **23 s** with 3 seed PDBs, `fold.a3m` 7.8 MB, and `has_clash=0`. Commit `8f40852`.

### Task 8 — MT MSA-search screen and provenance

**Purpose:** Run LocalFold MSA-search for all selected MT candidates and preserve A3M provenance.

**Actions:** Added tests and implemented `bin/binder_localfold_msa_stats.py` (A3M row count, query-length validation against job sequences, SHA-256, manifest wall time; query-only allowed for single-chain apo, rejected for target complexes). Ran all 36 MT jobs sequentially with the guarded runner.

**Result:** 36/36 MT outputs verified (3 per-seed PDB/JSON sets + `fold.a3m` each); `msa_tags=36 errors=0`, median A3M rows 13,084; tests passing (17 at task time). Commit `d2e14bd`.

### Task 9 — LocalFold-aware AF3 QC and MT screen table

**Purpose:** Parse LocalFold PDB/JSON outputs into the existing QC schema and compute MT screen passers.

**Actions:** Added `parse_model_pdb`, `parse_model`, `localfold_seed_models`, `localfold_summary_fields`, `--layout localfold`, extra chain-level summary fields, and `--screen-min-ipae-max` to `bin/binder_af3_qc.py`; added unit tests. Ran QC with `--screen-min-ipae-max 20.0`.

**Result:** QC `models=108 summaries=36 candidates=36 mt_pass=3`. Passers and MT metrics: `A_s203_r30` pLDDT 90.92, ipTM 0.87, min_ipae 9.03 Å, RMSD 2.28 Å, P4/P5 1.0/1.0; `A_s205_r09` 93.45, 0.91, 4.52 Å, 1.99 Å, 1.0/1.0; `B_s301_r06` 87.21, 0.82, 15.52 Å, 2.96 Å, 1.0/1.0. Tests 20/20 passed. Commit `66fb586`.

### Task 10 — WT/AA/apo counter-screens and final specificity scores

**Purpose:** Obtain MT-vs-WT/AA contrast and apo foldability for MT passers.

**Actions:** Ran WT/AA/apo MSA-search jobs for the 3 passers, refreshed `msa_stats.tsv`, and reran LocalFold QC.

**Result:** 9 additional jobs completed; `msa_tags=45 errors=0`; QC `models=135 summaries=45 candidates=36 mt_pass=3`. Scores:
- `A_s203_r30`: AF3-CIS_MT 86.34, WT 85.04, AA 36.50, Specificity 47.23; WT P4 retained.
- `A_s205_r09`: AF3-CIS_MT 87.82, WT 89.23, AA 33.93, Specificity 20.00; WT P4 retained.
- `B_s301_r06`: AF3-CIS_MT 75.63, WT 46.34, AA 37.66, Specificity 29.18; WT P4 fraction 0.33.
All 3 passers have complete state rows and finite scores. Commit `04fab34`.

### Task 11 — PyRosetta rescoring

**Purpose:** Independently rescore MT/WT interfaces and P4 Asp→Tyr destabilization on LocalFold PDB models.

**Actions:** Ran `bin/binder_rosetta.py` on `binder/localfold/analysis/qc/qc_models.tsv` (PyRosetta `pose_from_file` reads LocalFold PDBs directly).

**Result:** `rosetta candidates=3 ok=3`; `ddG_WT_minus_MT` = 190.48 (`A_s203_r30`), 100.76 (`A_s205_r09`), 533.00 REU (`B_s301_r06`); all `P4Y_min_dist` finite. Commit `cb4c52b`.

### Task 12 — Ranking, calibration, and panel selection

**Purpose:** Apply hard filters, calibrated native-PAE gate, tiering, clustering, and panel selection.

**Actions:** Added failing test then implemented `--min-ipae-max` in `bin/binder_rank.py` (default 1.5; preserves old `--rescue` for template rescue). Ran ranking with `--min-ipae-max 20.0` and wrote final ranking, panel, FASTA, shortfall.

**Result:** `ranked=226 tierA=0 tierB=0 rejected=226 panel=0`; 23/23 tests passed. Rejections:
- `A_s203_r30`: cys_count=2 fails developability; WT high-confidence retention with P4 contact; also AF3-Specificity 47.23 and WT P4 not lost.
- `A_s205_r09`: N-glyc motif fails developability; WT high-confidence retention with P4 contact; also AF3-Specificity 20.00 and WT P4 not lost.
- `B_s301_r06`: MT binder RMSD 2.96 Å > 2.5 Å; also AF3-Specificity 29.18, WT P4 not lost, AA-loss condition not met.
Panel shortfall: 0 of 12 requested. Commit `ef74a3e`.

### Task 13 — Zero-panel handoff and LocalFold PyMOL support

**Purpose:** Complete confirmation/PyMOL/handoff path or, for an empty panel, document the shortfall without fabricating evidence.

**Actions:** Per plan, skipped confirmation input generation, 5-seed folds, and PyMOL session generation because the panel is empty. Wrote `binder/localfold/final/handoff.md`, updated `binder/localfold/README.md`, and committed tested `--layout localfold` support in `bin/binder_pymol_sessions.py` (test picks highest-ranking per-seed LocalFold PDB and ignores `fold.pdb`).

**Result:** Zero-panel handoff and shortfall documented; PyMOL test passes; no confirmation tables or `.pse` files fabricated. Commit `3d101a7`.

### Task 14 — Final verification and report

**Purpose:** Verify code, tests, artifacts, and document the execution.

**Actions:** Ran `py_compile` on all pipeline scripts, full unittest suite, and artifact consistency checks.

**Result:** `PY_COMPILE_OK`; **23/23 tests passed**; panel/FASTA/handoff/shortfall/MSA stats present and consistent (FASTA records 0 = panel rows 0 for the zero-panel outcome; `VERIFY_ZERO_PANEL_OK msa_jobs 45 panel_rows 0`). This report committed.

## Protocol notes and limitations

- **MSA search:** `--search` sent protein-chain sequences to `https://api.colabfold.com`; `fold.a3m` files remain untracked in `binder/localfold/out/`, with row counts/bytes/SHA-256 in `msa_stats.tsv`.
- **PAE calibration:** LocalFold native AF3 `min_ipae_binder_to_target` on positive control `A_s204_r22` MT was 15.42 Å (median 18.02 Å), so the original 1.5/2.5 Å gates are unattainable on this native scale. The campaign used explicit `--screen-min-ipae-max 20.0` and `--min-ipae-max 20.0` and recorded the calibration in `missing_evidence`; all other gates were unchanged and `--rescue` was not used.
- **No experimental validation:** AF3/LocalFold confidence, PAE, contacts, and PyRosetta scores are computational prioritization only, not measured binding affinity or specificity. WT p53–HLA-A*02:01 is the primary computational off-target control.
- **Zero-panel outcome:** No candidate was promoted. This is a valid outcome of the documented gates, not a preprocessing failure.
- Existing unrelated TCR deletions and the pre-existing `.gitignore` modification remain untouched and uncommitted.

## Deliverables

- Plan: `docs/superpowers/plans/2026-12-30-p53-y220d-pmhc-minibinder-localfold-msa.md`
- Report: `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-localfold-msa-report.md`
- Runner and inputs: `binder/run_localfold_binder.sh`, `binder/localfold/in/`, `binder/localfold/README.md`
- MSA provenance: `binder/localfold/analysis/msa_stats.tsv`
- Screen QC: `binder/localfold/analysis/qc/` (`qc_models.tsv`, `qc_summary.tsv`, `mt_wt_contrast.tsv`, `af3_cofold_scores.tsv`, `mt_screen_pass.tsv`)
- Rosetta: `binder/localfold/analysis/rosetta_scores.tsv`
- Ranking/panel: `binder/localfold/analysis/final_ranking.tsv`, `binder/localfold/final/panel.tsv`, `panel.fasta` (empty), `panel_shortfall.txt`, `handoff.md`

## Post-review fix

Whole-branch review found one Important issue: LocalFold summary pair metrics for apo rows were populated from the 1×1 D–D diagonal because chain-ID ordering was not consulted. Fixed test-first (`test_localfold_summary_fields_apo_absent_chains_none`), regenerated `qc_models.tsv`/`qc_summary.tsv` (apo `pair_*_D_A/B/C` now `NA`; MT pair metrics preserved), and confirmed **23/23 tests pass**. Minor review items (runner retry provenance, HETATM parsing, confirm-tag selection by path substring, zero-model warning, TSV CRLF `git diff --check` noise) were deferred and logged.
