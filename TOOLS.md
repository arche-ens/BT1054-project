# Tools for de novo protein design

Working directory: `/home/ubuntu/Public/djy-pd10-proj`
Host: Ubuntu 20.04, NVIDIA A40-16Q (16 GB), CUDA available.

## Ready and verified

### 1. RFdiffusion (`~/Code/RFdiffusion`, conda env: `SE3nv`)
- Role: de novo backbone generation (unconditional monomers, motif scaffolding, PPI/binder scaffolds).
- Models: all 9 checkpoints present in `models/` (`Base`, `Complex_*`, `InpaintSeq_*`, `ActiveSite`, `RF_structure_prediction`).
- Verification: `rfdiffusion 1.1.0` installed; `torch 2.4.0+cu124`, `dgl 2.4.0+cu124` and `hydra 1.3.2` import OK, `CUDA` True.
- Functional smoke test: 50-residue unconditional design, 1 design finished in ~30 s.
  Output: `smoke/rf/test_0.pdb` (+ `.trb`, `traj/`).

### 2. ProteinMPNN (`~/Code/ProteinMPNN`, conda env: `mlfold`)
- Role: sequence design and inverse folding for a given backbone (pairs with RFdiffusion).
- Weights: `vanilla`, `soluble`, `ca-only` model weights present.
- Verification: `torch 2.9.0+cu128`, `CUDA` True; `protein_mpnn_run.py --help` OK.
- Functional smoke test: sequence design on the RFdiffusion smoke-test backbone succeeded (2 seqs in 0.34 s).
  Output: `smoke/mpnn/seqs/test_0.fa`.

### 3. AlphaFold3 (`~/Code/alphafold3`, conda env: `alphafold3`)
- Role: structure prediction and validation of designed sequences or complexes.
- Weights: `models/af3.bin` (1.1 GB). No MSA database shipped; `inference.sh` uses `--run_data_pipeline=False` (single-sequence mode).
- Verification: `alphafold3 3.0.1` installed, `jax 0.4.34` with `CudaDevice(0)`.
- Functional smoke test: 30-residue sequence folded successfully in ~57 s, 5 samples.
  Output: `smoke/af3/out/smoke/smoke_model.cif` (+ confidences, ranking scores).

### 4. ESM & ESMFold (`~/Code/esm`, conda env: `esm`)
- Role: structure prediction and validation (fast alternative to AF3). Local weights: `esmfold_v1` (7.9 GB).
- Verification: `torch 2.9.0+cu128`, `CUDA` True, `transformers 4.57.1`, `HF EsmForProteinFolding` OK; local `import esm` OK with `PYTHONPATH=~/Code/esm`.
- Functional smoke test: 48-residue sequence folded in ~35 s, mean pLDDT 0.716, `smoke/esm/smoke.pdb`.
- NOTE: ESM2 de novo design examples exist in `examples/lm-design` and `examples/protein-programming-language`, but are NOT runnable as-is: `hydra` is not installed (also `nltk`, `py3Dmol` listed in `additional_requirements.txt`) and no ESM2 pretrained weights are cached locally. Would require installing deps and downloading ESM2 weights.

### 5. PyRosetta (`~/Code/pyrosetta` is tutorial materials, conda env: `pyrosetta`)
- Role: Rosetta-based protein design / relax / scoring / analysis (also a dependency of BindCraft).
- Verification: `PyRosetta-4 2025` (python314 build) initializes successfully with `init(silent=True)`.
- Folder contains tutorial notebook, not a standalone repo.

### 6. PyMOL (conda env: `pymol`) - visualization only
- Verification: import pymol OK. Used in tutorial for inspecting designs and pLDDT coloring.

## Not available & not relevant

### BindCraft (`~/Code/BindCraft`) - NOT ready
- Source code only (de novo binder design pipeline using AF2 backprop + MPNN + PyRosetta).
- No bindcraft conda env exists; colabdesign is missing from `base/SE3nv/mlfold/pyrosetta`; `base` has no `jax`; AF2 weights (`params_model*.npz`) are absent. Needs `bash install_bindcraft.sh` (network, ~5+ GB weights).
- GPU here is 16 GB; BindCraft recommends >=32 GB for larger targets/complexes.

### dynamo (~/Code/dynamo, conda env: dynamo) - unrelated
- Single-cell transcriptomics / RNA velocity package, not protein design.

## Recommended de novo design stack on this machine
RFdiffusion (backbone) -> ProteinMPNN (sequence) -> AlphaFold3 or ESMFold (validation) -> PyMOL (visualisation), with PyRosetta for Rosetta refinement/scoring.
