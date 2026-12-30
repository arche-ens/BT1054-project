# SDD ledger — plan: docs/superpowers/plans/2026-12-29-p53-y220d-pmhc-minibinder.md
Task 1: complete (skills already committed in c7836ed; preflight PASSED after activating .venv, log binder/logs/rfd4_preflight.log)
Task 1: Ruling: preflight.sh needs `source .venv/bin/activate` first — plain `bash preflight.sh` failed to import atomworks — reran with venv activation per RFD4 setup skill; cost if wrong: none, log confirms PREFLIGHT PASSED.
Task 2: complete (refs+self-test+unittest 8/8 OK; commit 4f1b578; target PDBs generated but not committed per plan)
Task 2: Ruling: added optional --ref to af3-inputs so tests can run against a temp ref.json; prep source PDBs contain TCR D/E and are filtered to A/B/C on output — cost if wrong: minimal, generated target PDBs verified to contain only A/B/C.
Task 3: complete (3 specs materialized and check_annotated_cif 0 errors; commit c77e20e)
Task 3: Ruling: contig reordered from binder-first to target-first (A/B/C then /0, 55-90) — binder-first caused expandable placeholder entity_id collision with chain B and failed RFD4 pipeline validation (index_group_molecule_must_be_connected); target/hotspot conditioning unchanged, binder still 55-90 fresh chain D. Cost if wrong: none, validation and inspect pass with expected A/B/C + expandable binder.
Task 4: complete (smoke exit 0, 3m3.6s for 2 designs; 2 generated CIFs A/B/C+binder 87/77 aa; hotspot obedience 1.0, clash frac 0.0; P4 3.31 A P5 3.30 A)
Task 6-11 code: committed scripts/tests (6a16e79, 865dcac, 3c0a0c4, 1bb42ce); TSVs/artifacts pending production/AF3 runs
Task 8: Ruling: binder_af3_qc.py chooses screen vs confirm tag family by whether --out directory name contains "confirm" (per Task 11 rerun command) — keeps both families in binder/af3/out separate; cost if wrong: wrong table family if output directory is renamed.
Task 5: Ruling: two concurrent RFD4 workers caused OOM kill; reverted to single sequential queue with seed201 resumed via skip_existing=true (11 existing outputs) — cost if wrong: verify seed201 ends with 32 generated CIFs and metrics.
Task 5: complete (Arm A 5x32=160, Arm B 2x32=64 generated CIFs; seed201 metrics 21/32 rows after resume, all other runs 32 rows; Arm C skipped per plan optional note in binder/analysis/README.md)
Task 6: complete (226 parsed, 203 valid, 160 strict P4+P5, 36 selected: 24A/12B; TSVs committed 3442414)
Task 7: generated 144 AF3 inputs (36 selected x MT/WT/AA/apo, seeds 11,37,71); first MT job 2m12s for 3 seeds; pilot 8 MT jobs running.
Task 7/8: Ruling: planned empty-MSA AF3 pilot misfolded pMHC (chain A pLDDT ~39, ipTM<=0.32, no P4/P5 contacts, zero passers; consistent with prior project TCR AF3 empty-MSA outputs). Switched validation to target-templated AF3 rescue: 9LLU (MT) / 21EX (WT) templates for target A/B/C only (AA uses MT A/B templates; binder D untemplated), empty MSA, same AF3-CIS/AF3-Specificity formulas and thresholds; outputs under binder/af3_template/out and QC under binder/analysis/af3_template_qc. Cost if wrong: template biases target toward bound conformation; report both protocols and limitation.
Task 7: empty-MSA MT pilot 8/36 run and failed target folding; remaining 28 not run; template rescue MT 36/36 complete (3 seeds each).
Task 8: complete on template rescue: 36 MT candidates QC, only B_s301_r06 met relaxed rescue MT criteria (P4/P5 contacts, RMSD 2.44, pLDDT 89, ipTM 0.83; min_ipae 16.4 template PAE); WT/AA/apo run for B_s301_r06; AF3-CIS_MT 82.5, AF3-Specificity 28.7.
Task 9: complete: PyRosetta row for B_s301_r06 (ddG_WT_minus_MT 56.94 REU, P4Y_min_dist 1.65 A).
Task 10: complete: panel 1 Tier B B_s301_r06; Tier A 0; shortfall note written; commit f5603df plus ranking rescue commit.
Task 11: complete: 5-seed confirmation (B_s301_r06 confirmation_B; AF3-CIS_MT 77.3, specificity 27.7, P4/P5 4/5), PyMOL session/metrics, handoff.md; commit cc9aa47.
Task 12: complete: py_compile OK, unittest 15/15 OK, panel/fasta/handoff non-empty, FASTA=1=panel rows, Tier B missing evidence nonempty, target preserved/no TCR.
