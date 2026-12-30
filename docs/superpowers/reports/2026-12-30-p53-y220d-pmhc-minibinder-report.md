# p53 Y220D–HLA-A*02:01 Minibinder Campaign Report

**Date:** 2026-12-30  
**Branch:** `plan/rfd4-pmhc-minibinder`  
**Working directory:** `/home/ubuntu/Public/djy-pd10-proj`  
**Executable plan:** `docs/superpowers/plans/2026-12-29-p53-y220d-pmhc-minibinder.md`  
**Design spec:** `docs/superpowers/specs/2026-12-29-p53-y220d-pmhc-minibinder-design.md`

## Executive summary

- **RFD4-Proteina production:** 160 Arm A designs (seeds 201–205) and 64 Arm B designs (seeds 301–302), 32 CIFs per seed; plus 2 smoke designs.
- **Prefilter:** 226 generated CIFs parsed, 203 structurally valid, 160 with strict P4+P5 hotspot contacts, 36 diverse candidates selected (24 Arm A, 12 Arm B).
- **Planned empty-MSA AF3 screen:** 8-candidate MT pilot failed because pMHC misfolded (HLA pLDDT ~39, ipTM 0.12–0.32, no P4/P5 contacts). This matches the project’s earlier TCR empty-MSA AF3 behavior.
- **Rescue validation:** target-templated AF3 rescue was used (target A/B/C templated from 9LLU/21EX; binder untemplated; empty MSA). All 36 MT candidates were screened; one candidate had strong MT binding evidence.
- **Final panel:** 0 Tier A, 1 Tier B backup (`B_s301_r06`), 225 rejected; panel shortfall 1/12.
- **Confirmation:** 5-seed MT/WT/AA/apo confirmation and PyMOL session completed for `B_s301_r06`.
- **Main caveat:** `B_s301_r06` is an MT-binding backup with WT cross-reactivity risk (AF3-Specificity 27.7, WT retains P4/P5 contacts); it is not a validated selective binder and requires experimental testing.
- **Verification:** `py_compile` succeeded; 15/15 unit tests passed; panel/FASTA/handoff non-empty and consistent.

## Step-by-step purpose, actions, and results

### Step 1 — Branch, skills, and RFD4 preflight

**Purpose:** Establish an isolated working branch, preserve user-owned TCR work, vendor the BT1054-scoped RFD4 skills, and confirm the RFD4 runtime/GPU/checkpoints.

**Actions:** Confirmed branch `plan/rfd4-pmhc-minibinder`; copied the nine `.opencode/skills/rfd4-proteina-*` directories; activated `/home/ubuntu/Code/RFD4-Proteina/.venv` and ran `skills/rfd4-proteina-setup/scripts/preflight.sh`, logging to `binder/logs/rfd4_preflight.log`.

**Result / lesson:** Preflight printed `PREFLIGHT PASSED` (GPU NVIDIA A40-16Q, checkpoints present). Running preflight without `.venv` activation failed with `ModuleNotFoundError: atomworks`; the plan was updated to include activation.

### Step 2 — Freeze pMHC reference structures and validation interfaces

**Purpose:** Create clean, validated A/B/C-only references for MT, apo-MT, and WT pMHC, and define AF3 input generation.

**Actions:** Implemented `bin/binder_prepare.py` and `binder/tests/test_binder_pipeline.py` with TDD. `refs` reads `prep/B.pdb` (9LLU), `prep/U_D.pdb` (21GJ), `prep/U_Y.pdb` (21EX), drops TCR D/E/water, validates A=275 aa, B=100 aa, C=9 aa, verifies raw peptide sequences, and requires ASP C4 / GLU C5 / GLU C8 hotspot atoms on MT. `af3-inputs` writes single-sequence empty-MSA JSONs.

**Result:** Produced `binder/prep/target_MT_9LLU.pdb`, `target_MT_21GJ.pdb`, `target_WT_21EX.pdb`, `ref.json` (A/B/C sequences, label ranges, roles, hotspots) and `hotspots.json`. Tests cover valid/invalid references, hotspot atom failure, AF3 JSON chain/MSA/template/seeds settings; final suite 15/15 passed.

### Step 3 — Author and validate RFD4-Proteina condition specs

**Purpose:** Encode the binder design problem: 55–90 aa fresh binder, rigid target A/B/C backbone geometry via `C_CRDGRP`, full target `C_SEQ`, and peptide hotspot atoms.

**Actions:** Wrote three YAML specs (Arm A P4/P5; Arm B P4/P5/P8; optional Arm C 21GJ). Initially binder-first contig failed RFD4 validation because the expandable placeholder inherited a colliding entity ID with chain B. Changed to target-first contig (`A/B/C then /0, 55-90`) and materialized annotated CIFs with `scripts/write_condition_spec_cifs.py`.

**Result:** All three annotated CIFs passed `check_annotated_cif.sh` with 0 errors. Arm A/B show target A/B/C + collapsed binder D (55–90), 6 or 9 hotspot atoms as expected. Raw 21GJ has A=274, B=99 residues; optional Arm C was later skipped.

### Step 4 — RFD4 smoke test

**Purpose:** Confirm RFD4 generation succeeds without OOM and produces valid target + binder structures and metrics.

**Actions:** Ran `rfd4-generate` with 2 replicates, `batch_size=1`, `seed=101`, `recycle_strategy=low/front_loaded`, design/hotspot/interchain metrics.

**Result:** Exit 0; 2 generated CIFs with A/B/C + binder D of 77 and 87 aa; hotspot obedience 1.0, clash fraction 0.0; P4/P5 minimum distances 3.31/3.30 Å; wall time ~3m4s.

### Step 5 — Production RFD4 campaigns

**Purpose:** Generate 160 Arm A and 64 Arm B designs.

**Actions:** Ran seeds 201–205 (Arm A) and 301–302 (Arm B), 32 replicates each, `batch_size=1`, `num_workers=1`, `medium/front_loaded`. Host RAM is only 15 GiB; RFD4 defaults to 4 DataLoader workers (~15 GB total per job), so parallel workers/orphan workers caused host OOM. Switched to single sequential jobs with `num_workers=1`; resumed seed 201 with `skip_existing=true`. Skipped optional Arm C to conserve GPU time and recorded it in `binder/analysis/README.md`.

**Result:** All 7 primary runs completed with 32/32 generated CIFs (160 + 64). Wall time ~1.7 min/design. Seed 201 `per_example_metrics.csv` ended with 21/32 rows after resume, but all 32 CIFs existed and downstream summary computed clash/properties directly. Every other run had 32 metric rows.

### Step 6 — Parse RFD4 designs, triage, cluster, and select AF3 screen set

**Purpose:** Validate generated structures, compute contacts/properties/clashes, filter, deduplicate, cluster, and select a diverse AF3 screen set.

**Actions:** Implemented `bin/binder_rfd4_summary.py`; parsed all `*_generated.cif` under `binder/rfd4/runs` (including smoke), validated target sequences/chain identity, binder length/canonical sequence, computed hotspot distances (≤4.5 Å), sequence properties (GRAVY, net charge, Cys, N-glyc, low complexity), 1.5 Å inter-residue clash counts (excluding adjacent backbone bonds), clustering at 70% sequence identity, and diversity-aware selection.

**Result:** 226 parsed, 203 valid, 160 strict P4/P5 designs, 154 unique after deduplication, 36 selected: 24 Arm A + 12 Arm B; no Arm C. Outputs committed as `binder/analysis/rfd4_designs.tsv` and `binder/analysis/rfd4_selected.tsv`.

### Step 7 — AF3 input generation and planned empty-MSA MT pilot

**Purpose:** Prepare single-sequence AF3 inputs and test MT co-folding before running all candidates.

**Actions:** Generated 144 JSONs (36 candidates × MT/WT/AA/apo; seeds 11,37,71; empty MSA, no templates). Implemented guarded `binder/run_af3_binder.sh` with no-overwrite guard, `--run_data_pipeline=False --num_diffusion_samples=1`, logging. Ran first MT job (~2m12s for 3 seeds) and 8-candidate MT pilot.

**Result:** AF3 jobs completed cleanly (no OOM; ~14 GB GPU per job, one job at a time). AF3 writes nested output `<out>/<tag>/<tag>/seed-*` and each tag has 3 seeds. **Pilot failure:** HLA chain A pLDDT ~39, binder pLDDT 37–79, ipTM 0.12–0.32, min_ipae ~26–29 Å, P4/P5 contact fractions 0. This is the same empty-MSA artifact seen in earlier TCR AF3 runs. Remaining 28 planned empty-MSA MT jobs were not run after the protocol ruling.

### Step 8 — Target-templated AF3 rescue validation

**Purpose:** Obtain interpretable AF3 validation when the empty-MSA protocol cannot fold pMHC.

**Actions:** Implemented `bin/binder_af3_templates.py` to generate single-chain target templates from 9LLU (MT A/B/C) and 21EX (WT A/B/C); AA uses MT A/B templates only; binder D is never templated. All chains remain empty-MSA; same AF3 runner and model seeds. The runner now supports `AF3_OUT_ROOT`/`AF3_LOG_DIR`. Ran MT rescue jobs for all 36 selected candidates (3 seeds), then WT/AA/apo rescue jobs for the one strong MT candidate. Template mmCIFs required `_pdbx_audit_revision_history.revision_date`, `_entity_poly_seq`, and proper `label_seq_id` metadata.

**Result:** Target folds restored (MT target pLDDT ~97). Of 36 candidates, only `B_s301_r06` reproduced the designed binding pose with both P4/P5 contacts: MT pLDDT 89.25, ipTM 0.83, RMSD 2.44 Å, P4/P5 contact frac 1.0/1.0, interface pLDDT 85.40, apo pLDDT 97.05, apo-holo RMSD 0.24 Å. The template-rescue AF3 PAE remained high (min_ipae 16.4 Å), so that metric was recorded as non-comparable and the ranking script gained a documented `--rescue` flag.

### Step 9 — AF3 QC, AF3-CIS, AF3-Specificity, and counter-screen contrast

**Purpose:** Compute per-model confidence, PAE, contacts, RMSD/geometry metrics, aggregate per candidate/state, and score interaction/specificity.

**Actions:** Implemented `bin/binder_af3_qc.py` (header-aware mmCIF parsing, nested seed-dir discovery, PAE/contact/RMSD metrics, pLDDT/PAE plots, contacts TSVs, `AF3-CIS` and `AF3-Specificity`). Added target-templated QC configuration; screen and confirm tag families are separated by output directory name (`af3_template_qc` vs `af3_confirm_qc`).

**Result (screen rescue):** `B_s301_r06`: AF3-CIS_MT 82.52, AF3-CIS_WT 64.84, AF3-CIS_AA 50.38, AF3-Specificity 28.73. WT retained P4/P5 contacts (1.0/1.0); AA retained P4 contact 0.667 and lost P5 (0.0). Outputs: `binder/analysis/af3_template_qc/qc_summary.tsv`, `mt_wt_contrast.tsv`, `af3_cofold_scores.tsv`, `mt_screen_pass.tsv`.

### Step 10 — PyRosetta interface and P4 Asp→Tyr specificity rescoring

**Purpose:** Independently rescore MT/WT interfaces and test P4 Asp→Tyr mutation destabilization.

**Actions:** Implemented `bin/binder_rosetta.py`: selects highest-ranking MT and WT QC models, runs `InterfaceAnalyzerMover` (`D_ABC`), mutates peptide C4 ASP→TYR on MT, repacks interface neighbors within 8 Å, and computes ddG and P4Y min distance. Ran on `binder/analysis/af3_template_qc/qc_models.tsv`.

**Result:** `B_s301_r06`: interface dG MT 15.88, WT 43.36, ddG_WT_minus_MT 56.94 REU, SC 0.5802/0.5388, BSA 1090.30/864.56 Å², interface H-bonds 6/3, P4Y min distance 1.652 Å. Positive absolute interface dG and short P4Y distance indicate static-model strain/clash; ddG supports MT preference but is not an affinity measurement. Output: `binder/analysis/rosetta_scores.tsv`.

### Step 11 — Ranking, tiering, and panel selection

**Purpose:** Apply hard filters, Tier A/B criteria, composite scoring, clustering, and arm balance to produce a panel.

**Actions:** Implemented `bin/binder_rank.py` with strict gates, 70% clustering (max two per cluster), composite score (`0.40*AF3-CIS + 0.30*AF3-Specificity + 0.15*Rosetta_specificity + 0.15*Developability`), explicit shortfall note, and documented `--rescue` PAE handling. Ran with rescue QC tables and Rosetta scores.

**Result:** Ranked 226 rows: 0 Tier A, 1 Tier B, 225 rejected. Panel: 1 row (`B_s301_r06`, score 71.63 provisional / 69.24 after confirmation), cluster `c64`, developability pass. Missing evidence note explicitly lists template PAE scale, AF3-Specificity<60, WT P4 contact not lost, AA-loss condition not met. Wrote `binder/final/panel.tsv`, `panel.fasta`, `panel_shortfall.txt` (1 of 12).

### Step 12 — 5-seed confirmation, PyMOL sessions, and handoff

**Purpose:** Confirm the candidate across 5 seeds and package figures/handoff for experimental colleagues.

**Actions:** Generated confirmation inputs with seeds 11,23,37,53,71 and `_confirm` suffix (MT/WT/AA/apo, target-templated rescue). Ran all four jobs; reran `bin/binder_af3_qc.py` with `af3_confirm_qc`; reran `binder_rank.py` with confirmation tables; generated PyMOL session via `bin/binder_pymol_sessions.py`; wrote `binder/final/handoff.md`.

**Result:** Confirmed `B_s301_r06` as Tier B (`confirmation_B`): MT pLDDT 89.22, ipTM 0.82, min_ipae 18.21 Å, design RMSD 2.44 Å, P4/P5 contacts 4/5 seeds (0.80/0.80), interface pLDDT 85.40, apo pLDDT 97.05, apo-holo RMSD 0.296 Å, AF3-CIS_MT 77.30. WT remained high-confidence with P4/P5 contacts 0.80/0.80 and AF3-Specificity 27.73; AA P4/P5 0.40/0.20. PyMOL metrics: target-alignment RMSDs 0.568/0.482/0.459 Å (MT/WT/AA), peptide RMSDs 0.474/1.039/0.989 Å, flag `ok`. Session: `binder/final/candidates/B_s301_r06/B_s301_r06.pse`.

### Step 13 — Final verification, reporting, and commit

**Purpose:** Ensure reproducible code, passing tests, consistent artifacts, and a clear record for colleagues.

**Actions:** Ran `py_compile` on all authored scripts; ran `unittest` suite; checked panel/FASTA/handoff non-empty; verified FASTA record count equals panel row count; verified Tier-B missing evidence, target preservation, and no TCR chains. Updated the plan with working commands, troubleshooting, and rescue protocol; committed essential authored artifacts and this report.

**Result:** `py_compile` OK; 15/15 tests passed; 1 FASTA record = 1 panel row; Tier-B missing evidence non-empty; target preserved and clash-free. Existing external TCR deletions and `.gitignore` modification were left untouched and not committed.

## Deliverables

- Working plan: `docs/superpowers/plans/2026-12-29-p53-y220d-pmhc-minibinder.md`
- Design spec: `docs/superpowers/specs/2026-12-29-p53-y220d-pmhc-minibinder-design.md`
- Report: `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-report.md`
- Handoff: `binder/final/handoff.md`
- Panel: `binder/final/panel.tsv`
- FASTA: `binder/final/panel.fasta`
- Shortfall note: `binder/final/panel_shortfall.txt`
- Ranking: `binder/analysis/final_ranking.tsv`
- RFD4 tables: `binder/analysis/rfd4_designs.tsv`, `binder/analysis/rfd4_selected.tsv`
- Template-rescue AF3 QC: `binder/analysis/af3_template_qc/`
- Confirmation QC: `binder/analysis/af3_confirm_qc/`
- Rosetta scores: `binder/analysis/rosetta_scores.tsv`
- PyMOL: `binder/final/candidates/B_s301_r06/B_s301_r06.pse`, `binder/final/candidates/pymol_metrics.tsv`

## Key lessons for the next run

1. Activate the RFD4 `.venv` before preflight; otherwise `atomworks` import fails.
2. Use target-first RFD4 contigs; binder-first contigs trigger expandable-placeholder entity-ID collisions.
3. Always use `num_workers=1` and one RFD4 job at a time on this 15 GiB host; clean orphaned `multiprocessing.spawn` workers after kills.
4. Empty-MSA AF3 cannot fold the ~384 aa pMHC target in this environment; target-templated rescue is the practical fallback, but it can bias target conformation and elevate PAE.
5. AF3 outputs are nested (`<out>/<tag>/<tag>/seed-*`); use recursive seed discovery.
6. Treat `min_ipae` thresholds cautiously under target-templated rescue; keep all other confidence/contact/RMSD evidence and document any gate waiver.
7. Confirm WT/AA counter-screens before calling a candidate specific; `B_s301_r06` is MT-binding but retains WT P4/P5 contacts and is only a Tier B backup.
