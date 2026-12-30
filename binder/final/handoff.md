# p53 Y220D–HLA-A*02:01 Minibinder Handoff

## Target and provenance

- Primary target: p53 Y220D–HLA-A*02:01 (MT peptide `VVPDEPPEV`), derived from `raw/9LLU.cif` chains A/B/C (TCR chains D/E discarded) and frozen in `binder/prep/target_MT_9LLU.pdb`.
- Mutant apo control: `raw/21GJ.cif` → `binder/prep/target_MT_21GJ.pdb`.
- WT off-target: p53 WT–HLA-A*02:01 (`VVPYEPPEV`), `raw/21EX.cif` → `binder/prep/target_WT_21EX.pdb`.
- AA negative control peptide: `VVPAAPPEV` (P4A/P5A), used in AF3 counter-screen inputs.

## Validation protocol note (important)

The planned empty-MSA AF3 screen (`binder/af3/out`, 8-candidate pilot) failed to fold the pMHC target: HLA chain A pLDDT was ~39, ipTM 0.12–0.32, and no P4/P5 contacts were present. This matches the earlier TCR AF3 empty-MSA outputs in this project. To obtain an interpretable binder validation, a documented rescue protocol was used: target chains A/B/C were templated from the 9LLU (MT) or 21EX (WT) reference structures (AA used MT A/B templates only), while the binder chain D was untemplated and all chains kept empty MSAs. Rescue outputs are under `binder/af3_template/out` and QC under `binder/analysis/af3_template_qc`; confirmation QC is in `binder/analysis/af3_confirm_qc`. Template guidance can bias the target toward the reference conformation and is not equivalent to the originally planned single-sequence protocol.

## Final panel (shortfall: 1 of 12 requested)

| candidate_id | arm | tier | binder_sequence | length | AF3-CIS_MT (5-seed) | AF3-Specificity | MT pLDDT / ipTM / min_ipae / RMSD | MT P4 / P5 contact frac | WT pLDDT / ipTM / P4 / P5 | AA pLDDT / ipTM / P4 / P5 | apo pLDDT / apo-holo RMSD | Rosetta ddG (REU) | developability |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B_s301_r06 | B | B | LREEVKTFLEMLTEKLTDTATQIAKTLYKEAEDSTTVEQFAQDLVTKFTSLGYSTSADIVKETYDEYLAN | 70 | 77.30 | 27.73 | 89.22 / 0.82 / 18.21 Å / 2.44 Å | 0.80 / 0.80 | 87.29 / 0.79 / 0.80 / 0.80 | 86.38 / 0.79 / 0.40 / 0.20 | 97.05 / 0.30 Å | 56.94 | pass (GRAVY -0.44, charge -7, Cys 0, no N-glyc, no low-complexity) |

- Clone-ready FASTA: `binder/final/panel.fasta` (`>B_s301_r06|B|B|c64`).
- Full ranking: `binder/analysis/final_ranking.tsv`; panel: `binder/final/panel.tsv`.
- Confirmation status: `confirmation_B` (5-seed confirmation, MT P4/P5 contacts in 4/5 seeds; 5-seed AF3-CIS_MT 77.3). It remains Tier B because WT retains P4/P5 contacts (WT P4/P5 frac 0.80), AA retains partial P4 contact (0.40), AF3-Specificity is 27.7 (<60), and the template-rescue PAE remains high (18.2 Å). These are explicit missing-evidence/limitations for Tier A.
- Rosetta rescoring (screen models): interface_dG MT 15.88, WT 43.36, ddG_WT_minus_MT 56.94 REU, sc MT/WT 0.58/0.54, BSA 1090/865 Å², interface H-bonds 6/3, P4Y_min_dist 1.65 Å. The positive absolute interface_dG and short P4Y distance indicate strain/clash in the static PyRosetta model; the large ddG favors MT but is not an affinity measurement.
- PyMOL session: `binder/final/candidates/B_s301_r06/B_s301_r06.pse`; metrics in `binder/final/candidates/pymol_metrics.tsv` (target-alignment RMSDs 0.46–0.57 Å; flag `ok`).

## Caveats and recommended experimental order

- No Tier A candidate was obtained. The single Tier B candidate `B_s301_r06` has strong MT folding/interface evidence (AF3-CIS 77.3, P4/P5 contacts 4/5 seeds, binder pLDDT 89, apo pLDDT 97) but shows WT cross-reactivity risk in AF3 and retains P4 contact in WT; treat it as a backup/optimization starting point rather than a validated specific binder.
- AF3 confidence/contacts and PyRosetta ddG are computational prioritization metrics, not affinity or cellular specificity measurements. Experimental SPR, yeast display, or T-cell assays are required.
- Recommended experimental order: test `B_s301_r06` first (only Tier B candidate) against MT pMHC, WT pMHC, and P4A/P5A (AA) pMHC controls; include HLA-A*02:01-only and irrelevant-peptide pMHC controls. If WT binding is confirmed, use the candidate as an MT-binding scaffold for specificity maturation rather than advancing it as a selective binder.
- Optional Arm C (21GJ conformation-control RFD4 campaign) was skipped to conserve GPU time; the 21GJ spec and prepared CIF remain available (`binder/rfd4/specs/p53_y220d_pmhc_21gj_armA.yaml`, `binder/rfd4/prepared/`).
- Empty-MSA pilot outputs remain under `binder/af3/out`; they are retained as evidence of the target-folding failure and were not used for the final panel.

## Additional documentation

- Step-by-step task report and lessons: `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-report.md`
- Updated workflow plan with troubleshooting and rescue commands: `docs/superpowers/plans/2026-12-29-p53-y220d-pmhc-minibinder.md`
