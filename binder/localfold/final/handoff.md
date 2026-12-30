# p53 Y220D–HLA-A*02:01 Minibinder LocalFold MSA-Search Handoff

## Outcome

- **Final panel: 0 candidates (0 Tier A, 0 Tier B; 0/12 requested).**
- 36 selected RFD4 designs were screened by LocalFold native `cf-af3 --search` (ColabFold MMseqs2 MSA, no templates, empty-MSA/no-template JSON inputs).
- 3 candidates passed the MT 3-seed screen gate (`A_s203_r30`, `A_s205_r09`, `B_s301_r06`) and received WT/AA/apo counter-screens.
- All 3 were rejected by the documented ranking gates; no candidate is promoted.

## Target definition and provenance

- Target: p53 Y220D–HLA-A*02:01 pMHC; chains **A** = HLA-A*02:01 heavy chain (275 aa), **B** = β2m (100 aa), **C** = peptide, **D** = binder.
- Peptides: MT `VVPDEPPEV`, WT `VVPYEPPEV`, AA `VVPAAPPEV` (P4A/P5A control); apo is binder D only.
- Reference PDBs: `binder/prep/target_MT_9LLU.pdb` (9LLU), `binder/prep/target_MT_21GJ.pdb` (21GJ), `binder/prep/target_WT_21EX.pdb` (21EX). TCR chains D/E are never used.

## Protocol

- Engine: `/home/ubuntu/Code/localfold/cuda/cf-af3 --search --weights-dir=/home/ubuntu/Code/localfold/test/weights --accept-model-terms=alphafold3`.
- `--search` sent the protein-chain sequences to `https://api.colabfold.com`; A3M provenance is in `binder/localfold/analysis/msa_stats.tsv` (45/45 jobs `status=ok`; A3M rows 2–16,358, median 13,084; total recorded search time 2,921 s).
- Screen: MT for all 36 selected candidates with seeds 11/37/71; WT/AA/apo only for the 3 MT passers. One diffusion sample per seed.
- LocalFold native PAE calibration: positive control `A_s204_r22` MT + `--search` gives `min_ipae_binder_to_target=15.42 Å` (median 18.02 Å), so the old 1.5 Å/2.5 Å gates are unattainable. This campaign used `--screen-min-ipae-max 20.0` and `--min-ipae-max 20.0` and recorded the calibration in `missing_evidence`; the old template-rescue `--rescue` flag was not used.
- Every number below is computational confidence/geometry, not experimental binding affinity or specificity.

## MT screen passers and rejection evidence

| candidate | arm | MT pLDDT | MT ipTM | MT min_ipae (Å) | MT RMSD (Å) | MT P4/P5 frac | WT ipTM / intf pLDDT / P4 frac | AF3-CIS_MT | AF3-CIS_WT | AF3-CIS_AA | AF3-Specificity | Rosetta ddG (REU) | Developability | Rejection reason |
|---|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---|---|
| A_s203_r30 | A | 90.92 | 0.87 | 9.03 | 2.28 | 1.0 / 1.0 | 0.83 / 86.91 / 1.0 | 86.34 | 85.04 | 36.50 | 47.23 | 190.48 | FAIL (Cys=2) | developability gate failed; WT high-confidence retention with P4 contact |
| A_s205_r09 | A | 93.45 | 0.91 | 4.52 | 1.99 | 1.0 / 1.0 | 0.93 / 96.20 / 1.0 | 87.82 | 89.23 | 33.93 | 20.00 | 100.76 | FAIL (N-glyc motif) | developability gate failed; WT high-confidence retention with P4 contact |
| B_s301_r06 | B | 87.21 | 0.82 | 15.52 | 2.96 | 1.0 / 1.0 | 0.79 / 76.37 / 0.33 | 75.63 | 46.34 | 37.66 | 29.18 | 533.00 | PASS | MT binder RMSD 2.96 Å > 2.5 Å; also AF3-Specificity<60, WT P4 contact not lost, AA-loss condition not met |

All three have `target_preserved=True` and `clash_count=0` in the RFD4 design table. Full 226-row ranking: `binder/localfold/analysis/final_ranking.tsv`.

## Shortfall and recommended next steps

- Panel shortfall: selected 0 of requested 12 candidates (`binder/localfold/final/panel_shortfall.txt`).
- No confirmation inputs, 5-seed confirmation folds, or PyMOL `.pse` sessions were generated because the panel is empty (the LocalFold `--layout localfold` PyMOL code/test is implemented and committed for future panels).
- Recommended: do not experimentally advance any candidate from this campaign. If the project wants a rescue round, generate additional RFD4 designs (more replicates or adjusted developability filters), or explicitly revisit the WT-specificity/design-RMSD gates with a pre-registered protocol; none of these were relaxed here.
