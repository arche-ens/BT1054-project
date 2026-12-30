# LocalFold MSA-search validation root

This directory holds the post-Task-6 validation workflow using the LocalFold native CUDA `cf-af3` binary with ColabFold MMseqs2 MSA search (`--search`). It is separate from the older empty-MSA/target-templated AF3 outputs under `binder/af3/` and `binder/af3_template/`; those are not modified.

## Protocol

- Inputs: `binder/localfold/in/<candidate>_{MT,WT,AA,apo}.json`, generated from `binder/analysis/rfd4_selected.tsv` with `bin/binder_prepare.py af3-inputs --states MT,WT,AA --seeds 11,37,71 --include-apo`. They contain no templates and empty MSA fields.
- Fold command per job: `cf-af3 --job=<json> --search --weights-dir=/home/ubuntu/Code/localfold/test/weights --accept-model-terms=alphafold3 --out=<out>/<tag>/fold.pdb`, run sequentially through `binder/run_localfold_binder.sh`.
- `--search` sends all protein-chain sequences to `https://api.colabfold.com`; `fold.a3m` is kept in each output directory (large, untracked) and its row count/hash is recorded in `binder/localfold/analysis/msa_stats.tsv`.
- LocalFold output layout per tag: `fold.pdb` (best sample), `fold_summary_confidences.json`, `fold_confidences.json`, `fold_ranking_scores.csv`, per-seed `fold_seed<S>_sample<K>.pdb` + confidences/summary JSON, and `fold.a3m`.
- Screen seeds 11,37,71; confirmation seeds 11,23,37,53,71 (tags suffixed `_confirm` in the same `out/` root). Apo is binder chain D only.

## Smoke test

`A_s204_r22_MT` completed in 23 s with 7.8 MB `fold.a3m`, three seed PDBs, and `has_clash=0`. LocalFold native PAE on this known control has `min_ipae_binder_to_target=15.42 A` (median 18.02 A), which is why the campaign uses explicit calibrated gates (`--screen-min-ipae-max 20.0`, `--min-ipae-max 20.0`) recorded in `missing_evidence` instead of the old template-rescue `--rescue` flag.

## Results (2026-12-30 run)

- MT screen: 36/36 selected candidates completed with MSA search; QC produced 108 MT models and `mt_screen_pass.tsv` contained 3 passers (`A_s203_r30`, `A_s205_r09`, `B_s301_r06`).
- Counter-screens: 9 WT/AA/apo jobs completed for the 3 passers; 45/45 jobs in `msa_stats.tsv` have `status=ok`.
- Ranking: 226 designs ranked with `--min-ipae-max 20.0`; **0 Tier A, 0 Tier B, panel 0/12**. See `final/handoff.md` and `final/panel_shortfall.txt`. No 5-seed confirmation or PyMOL sessions were generated because the panel is empty.
