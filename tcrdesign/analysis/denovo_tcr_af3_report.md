# De novo TCR generation and AlphaFold 3 co-folding report

Branch: `feat/denovo-tcr-af3`

## TcrDesign

Parent 4414A single-sample scores (TcrDesign-B pan model):
- MT `VVPDEPPEV`: binding_score = 0.3791, rank_score = 13.4
- WT `VVPYEPPEV`: binding_score = 0.2288, rank_score = 12.6

Generation (`tcrdesign.py -epitope VVPDEPPEV -mhc HLA-A02:01 -gen_beta_num 30 -gen_alpha_num 100 -seed 3407`):
3000 rows -> 2946 unique paired V/J+CDR3 designs -> 36 paired-CDR3 clusters
(normalized edit distance <= 0.30). Five diverse clusters were shortlisted;
all were reconstructed with stitchr 1.3.1 on mature extracellular boundaries
with the parent's constant-region background (TRAC / TRBC2). Parent
reconstruction reproduces the 9LLU alpha/beta sequences exactly.

Shortlist and batch rescoring:

| id | alphaV/J | alphaCDR3 | betaV/J | betaCDR3 | TcrDesign MT score/rank | WT score/rank |
|---|---|---|---|---|---|---|
| denovo1 | TRAV8-4/TRAJ26 | CAVSGGYGQNFVF | TRBV9/TRBJ2-7 | CASSVAGGSYEQYF | 0.9326 / 0.1 | 0.8936 / 0.1 |
| denovo2 | TRAV16/TRAJ26 | CALREHDNYGQNFVF | TRBV2/TRBJ2-1 | CASREGSSYNEQFF | 0.8576 / 0.6 | 0.8550 / 0.4 |
| denovo3 | TRAV19/TRAJ45 | CALSELYSGGGADGLTF | TRBV2/TRBJ2-7 | CASREGSSYNEQYF | 0.8322 / 0.9 | 0.8449 / 0.5 |
| denovo4 | TRAV12-1/TRAJ45 | CVTGPLYSGGGADGLTF | TRBV5-1/TRBJ2-7 | CASSLVAGSYYEQYF | 0.6574 / 4.8 | 0.5403 / 4.3 |
| denovo5 | TRAV12-2/TRAJ13 | CAGGGGYQKVTF | TRBV2/TRBJ1-4 | CASREGSSYEQYFF | 0.6337 / 5.6 | 0.4979 / 5.1 |

The pan model scores both peptides highly; it does not establish selectivity.
Exact search in released TcrDesign data: WT peptide `VVPYEPPEV` is present in
`data/I_natural_peptide.csv`; MT `VVPDEPPEV` was not found there; parent CDR3s
were not found as exact matches in `all_tcrs.csv` or `healthy_tcrs.csv`.
Nearest-neighbor / training-split leakage cannot be fully verified from the
released files.

## AlphaFold 3 co-folding

Top three distinct designs (denovo1, denovo2, denovo3) plus parent 4414A were
co-folded with MT and WT pMHCs using single-sequence mode (all five chains empty
MSA/templates, `version: 3`, seeds 11/23/37/53/71, 1 diffusion sample/seed).
Medians across the five seeds (per-model files under `analysis/af3_qc/`):

| tag | mean pLDDT | A/B/C/D/E pLDDT | P4/P5/P8 pLDDT | CDR3a/CDR3b pLDDT | P4/P5/P8 contacts | PAE C45->DE / DE->C45 | iptm | ptm | ranking_score |
|---|---|---|---|---|---|---|---|---|---|
| parent_MT | 35.03 | 29.7/74.2/26.9/30.5/36.5 | 30.9/29.7/26.1 | 35.7/32.6 | 0 | 30.7 / 30.3 | 0.13 | 0.21 | 0.17 |
| parent_WT | 34.47 | 30.2/73.9/22.4/30.3/35.8 | 22.9/24.2/22.5 | 34.9/32.2 | 0 | 30.8 / 30.8 | 0.13 | 0.21 | 0.16 |
| denovo1_MT | 45.33 | 31.8/81.1/27.4/54.0/52.8 | 30.7/29.7/24.8 | 63.2/63.9 | 0 | 30.2 / 30.2 | 0.15 | 0.26 | 0.19 |
| denovo1_WT | 44.31 | 30.8/77.0/17.2/50.0/52.4 | 18.5/18.2/18.2 | 61.0/67.0 | 0 | 30.2 / 29.9 | 0.12 | 0.24 | 0.16 |
| denovo2_MT | 36.54 | 31.1/76.5/27.8/29.3/41.6 | 33.7/31.9/27.6 | 34.1/44.5 | 0 | 30.2 / 30.0 | 0.13 | 0.22 | 0.17 |
| denovo2_WT | 36.24 | 29.5/76.7/20.9/29.4/42.3 | 21.8/23.0/21.0 | 34.9/45.1 | 0 | 30.0 / 30.2 | 0.13 | 0.24 | 0.18 |
| denovo3_MT | 30.28 | 30.0/79.2/26.6/25.0/32.7 | 30.8/29.3/24.3 | 27.4/36.5 | 0 | 30.8 / 30.4 | 0.13 | 0.22 | 0.17 |
| denovo3_WT | 30.19 | 29.5/77.7/17.5/25.7/32.8 | 17.5/19.8/17.2 | 27.8/33.1 | 0 | 30.6 / 30.7 | 0.12 | 0.21 | 0.16 |

PyMOL HLA-platform alignment medians (5 seeds each):

| tag | HLA A CA RMSD (A) | peptide CA RMSD (A) | CDR3a/CDR3b CA RMSD (A) |
|---|---|---|---|
| parent_MT | 16.83 | 43.31 | 37.08 / 40.69 |
| parent_WT | 16.64 | 37.75 | 39.12 / 43.25 |
| denovo1_MT | 16.92 | 67.64 | 65.23 / 48.15 |
| denovo1_WT | 18.45 | 54.40 | 49.86 / 49.48 |
| denovo2_MT | 16.53 | 54.57 | 49.64 / 45.27 |
| denovo2_WT | 18.18 | 46.45 | 46.39 / 55.21 |
| denovo3_MT | 16.27 | 43.27 | 48.31 / 41.92 |
| denovo3_WT | 16.36 | 41.07 | 56.65 / 45.79 |

Interpretation: all models are low confidence; even the parent MT/WT controls
fail to reproduce the 9LLU HLA platform/peptide interface (HLA RMSD >16 A,
PAE ~30 A, zero P4/P5/P8 contacts). denovo1 is the relatively best design
(mean pLDDT 45.3, TCR chains ~50-54, CDR3 pLDDT ~64, iptm 0.15, ranking 0.19),
but it has no 4 A P4/P5/P8 contacts and its WT models still fail structural
checks. Therefore these AF3 single-sequence scores indicate structural
uncertainty and cannot establish binding or selectivity; denovo1 is at most the
first candidate for experimental testing after fixed-backbone/PyRosetta or
multimer-aware validation.
