# p53 Y220D–HLA-A*02:01 Minibinder Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Design, computationally validate, and rank de novo 55–90 aa minibinders that engage p53 Y220D–HLA-A*02:01 (VVPDEPPEV) while discriminating against wild-type p53–HLA-A*02:01 (VVPYEPPEV), using RFD4-Proteina as the core design engine.

**Architecture:** RFD4-Proteina generates binder backbones and sequences against the 9LLU pMHC target (chains A/B/C) with a rigid target-backbone internal-coordinate group and atom-level P4 Asp/P5 Glu hotspots. Generated designs are prefiltered, then independently co-folded with the project's AlphaFold 3 single-sequence pipeline on MT, WT, and P4A/P5A (AA) pMHC plus a binder-only apo state; AF3-CIS and AF3-Specificity scores quantify interaction quality and selectivity, PyRosetta supplies interface/specificity rescoring, and a deterministic ranking script produces the final panel.

**Tech Stack:** RFD4-Proteina (`.venv`, CUDA 12, BT1054), Gemmi/PyMOL Python for structural parsing, AlphaFold 3 (`af3` conda env, empty MSA single-sequence mode), PyRosetta 4 (`pyrosetta` conda env), Python 3 + NumPy/matplotlib; optional ProteinMPNN (`mlfold`) only for sequence rescue.

**Spec:** `docs/superpowers/specs/2026-12-29-p53-y220d-pmhc-minibinder-design.md`

## Global Constraints

- All commands run on **BT1054** from `/home/ubuntu/Public/djy-pd10-proj` (or the RFD4 repo where explicitly stated), with the persistent SSH session.
- Work on branch `plan/rfd4-pmhc-minibinder`. Do not commit unrelated untracked TCR outputs, `papers/`, or the pre-existing modification to `.gitignore`.
- Target is 9LLU chains A/B/C only: HLA-A*02:01 heavy chain (275 aa), β2m (100 aa), MT peptide `VVPDEPPEV` (9 aa). Never include TCR chains D/E in a binder design or AF3 validation input.
- Core generation uses RFD4-Proteina. The BT1054 RFD4 install has no OpenFold3/AF3 oracle container; do not enable `*_refolding` metrics in RFD4 runs.
- Independent validation uses the project's AF3 installation in empty-MSA, single-sequence mode: every chain JSON entry has `"templates": []`, `"unpairedMsa": ""`, `"pairedMsa": ""`, and CLI uses `--run_data_pipeline=False --num_diffusion_samples=1`.
- AF3 co-folding is the independent interaction test: run MT (`VVPDEPPEV`), WT (`VVPYEPPEV`), AA negative control (`VVPAAPPEV`, P4A/P5A), and binder-only apo states; compute the `AF3-CIS` interaction score and `AF3-Specificity` score defined in the spec. These scores prioritize candidates and are not affinity measurements.
- No mutation of existing TCR scripts/outputs. New work lives under `binder/`, `bin/binder_*.py`, and `docs/superpowers/`.
- Use `$P`/`$PYMPL_PY`/`$PYROSETTA_PY`/`$AF3_PY` from `source /home/ubuntu/Public/djy-pd10-proj/env.sh`; RFD4 commands run from `/home/ubuntu/Code/RFD4-Proteina` with `.venv` activated.
- Large generated structures/logs stay out of git unless explicitly named below. Commit authored scripts, specs, small TSV summaries, and final panel files only.

## Review Focus

- **Target-chain identity:** a generated CIF that silently drops/reorders A, B, or C, or includes TCR D/E, must fail before AF3. Check chain roles, sequences, and hotspot residue identities, not just atom counts.
- **HLA-only binding:** high interface confidence or large buried surface alone is not success. Require direct P4 Asp and P5 Glu side-chain contacts in MT models and test their loss in WT.
- **Wrong peptide geometry:** P4 Asp→Tyr changes P5 Glu position. Compare against 21EX WT and keep the optional 21GJ apo-MT control; do not treat a single 9LLU-model score as proof of cellular cross-reactivity.
- **AF3 single-sequence artifacts:** a low WT confidence alone does not prove no binding. Record MT, WT, and AA confidence, contacts, PAE, apo foldability, and PyRosetta mutation evidence; a candidate with high WT/AA confidence and retained P4/P5 contacts is rejected. The same binder must be used across MT, WT, AA, and apo runs.
- **Score arithmetic and missing states:** `AF3-CIS` requires a valid apo model and `AF3-Specificity` requires both WT and AA models. A missing/failed co-fold state must make that score missing and fail Tier A; it must never be imputed as zero or as a pass.
- **Memory/throughput on 16 GB:** pMHC + binder is a ~450-residue complex. Run `batch_size=1`, verify the smoke run, and abort/scale down rather than allowing OOM or silent partial outputs.
- **Diversity collapse:** do not fill the panel with near-identical sequences from one cluster. Cluster binder sequences/structures before selecting the final 12 and keep at most two per cluster.
- **Host RAM / RFD4 throughput lesson (2026-12):** BT1054 has only 15 GiB host RAM. RFD4 defaults to `num_workers=4`, using ~15 GB per job and causing host OOM when run concurrently. Always pass `num_workers=1`, run one RFD4 job at a time, and clean orphaned `multiprocessing.spawn` workers (`ps -eo pid,ppid,cmd | awk '$2==1 && /multiprocessing.spawn/ {print $1}'`) after any interrupted run. Measured throughput ~1.6–1.7 min/design.
- **AF3 empty-MSA lesson (2026-12):** The planned empty-MSA single-sequence AF3 pilot misfolded pMHC (HLA pLDDT ~39, no P4/P5 contacts), matching earlier project TCR AF3 runs. Keep empty-MSA results for audit, but for usable validation use target-templated rescue AF3 (`bin/binder_af3_templates.py`): templates only for target chains A/B/C, binder D untemplated, empty MSA; outputs under `binder/af3_template/out`. Record this as a protocol deviation. AF3 uses ~14 GB GPU, so run one AF3 job at a time. AF3 output paths are nested: `<out>/<tag>/<tag>/seed-*_sample-*/`.

## File Structure

- `binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml` — primary RFD4 condition spec: P4D/P5E hotspots, 55–90 aa binder.
- `binder/rfd4/specs/p53_y220d_pmhc_9llu_armB.yaml` — secondary spec: P4D/P5E/P8E hotspots.
- `binder/rfd4/specs/p53_y220d_pmhc_21gj_armA.yaml` — optional 21GJ apo-MT conformation-control spec.
- `binder/af3/in/` — screen AF3 JSONs for MT, WT, AA, and apo states; `binder/af3/confirm_in/` — 5-seed confirmation JSONs.
- `binder/rfd4/prepared/<spec>.cif` — materialized, validated annotated CIFs.
- `binder/rfd4/runs/<batch>/` — generated CIFs, `per_example_metrics.csv`, chain-of-interest CIFs.
- `binder/prep/` — frozen target reference PDBs, `ref.json`, `hotspots.json` generated by `bin/binder_prepare.py`.
- `bin/binder_prepare.py` — reference extraction/validation, AF3 JSON generation, optional CIF inspection.
- `bin/binder_af3_templates.py` — build target-templated AF3 rescue inputs and template CIFs.
- `bin/binder_rfd4_summary.py` — parse RFD4 runs, compute design contacts/properties, deduplicate/cluster, select AF3 screen set.
- `binder/run_af3_binder.sh` — sequential AF3 runner with mandatory single-sequence flags and new-output-dir guard.
- `bin/binder_af3_qc.py` — AF3 pLDDT/PAE/contact/interface/RMSD QC, MT/WT/AA contrast, apo-vs-holo consistency, and `AF3-CIS`/`AF3-Specificity` scoring.
- `bin/binder_rosetta.py` — PyRosetta interface and P4 Asp→Tyr specificity rescoring.
- `bin/binder_rank.py` — hard filters, composite score, clusters, tiering, final panel.
- `bin/binder_pymol_sessions.py` — PyMOL target-aligned sessions and RMSD table for final candidates.
- `binder/analysis/` — TSVs and QC plots; `binder/final/` — panel, FASTA, handoff, report.
- `binder/af3_template/` — target-templated AF3 rescue inputs/outputs/confirm inputs (empty-MSA pilot remains in `binder/af3/`).
- `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-report.md` — step-by-step execution report.
- `binder/tests/test_binder_pipeline.py` — lightweight self-tests for reference and ranking logic.

---

### Task 1: Verify branch, vendor RFD4 skills, and pass the RFD4 preflight

**Files:**
- Create/verify: `.opencode/skills/` (copies of the nine BT1054-scoped RFD4 skill directories)
- Create: `binder/logs/rfd4_preflight.log`

**Interfaces:**
- Consumes: `/home/ubuntu/Code/RFD4-Proteina/.opencode/skills/`
- Produces: `.opencode/skills/rfd4-proteina-*/SKILL.md` (9 directories), preflight log with `PREFLIGHT PASSED`

- [ ] **Step 1: Confirm branch and preserve user changes**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
git branch --show-current
git status --short --branch
```
Expected: branch is `plan/rfd4-pmhc-minibinder`; untracked TCR/papers work and existing `.gitignore` modification remain untouched.

- [ ] **Step 2: Copy the BT1054-scoped RFD4 skills if not already present**

Run:
```bash
mkdir -p .opencode/skills
cp -a /home/ubuntu/Code/RFD4-Proteina/.opencode/skills/. .opencode/skills/

find .opencode/skills -maxdepth 1 -mindepth 1 -type d | sort
```
Expected: nine `rfd4-proteina-*` directories, including `rfd4-proteina-generate`, `rfd4-proteina-annotated-cif`, and `rfd4-proteina-evaluate`.

- [ ] **Step 3: Run RFD4 preflight through its own runtime**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
bash skills/rfd4-proteina-setup/scripts/preflight.sh \
  > /home/ubuntu/Public/djy-pd10-proj/binder/logs/rfd4_preflight.log 2>&1
tail -30 /home/ubuntu/Public/djy-pd10-proj/binder/logs/rfd4_preflight.log
```
Expected: `PREFLIGHT PASSED`; GPU/CUDA and checkpoint checks pass. If the unsupported-A40 metadata warning appears but smoke capability passes, continue and record it in the log.

- [ ] **Step 4: Commit only the vendored skills**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
git add -- .opencode/skills
git commit -m "vendor RFD4-Proteina skills for BT1054" -- .opencode/skills
```

---

### Task 2: Freeze pMHC reference structures and validation interfaces

**Files:**
- Create: `bin/binder_prepare.py`
- Create: `binder/tests/test_binder_pipeline.py`
- Output: `binder/prep/target_MT_9LLU.pdb`, `binder/prep/target_MT_21GJ.pdb`, `binder/prep/target_WT_21EX.pdb`, `binder/prep/ref.json`, `binder/prep/hotspots.json`

**Interfaces:**
- Consumes: `raw/9LLU.cif`, `raw/21GJ.cif`, `raw/21EX.cif` (sequence/geometry provenance) and the standardized assembled PDBs `prep/B.pdb`, `prep/U_D.pdb`, `prep/U_Y.pdb` (source for clean A/B/C reference PDBs)
- Produces:
  - `python bin/binder_prepare.py refs --out-dir binder/prep`
  - `python bin/binder_prepare.py af3-inputs --selected <tsv> --states MT,WT,AA --seeds 11,37,71 --out-dir binder/af3/in [--tag-suffix _confirm] [--include-apo]`
  - `python bin/binder_prepare.py self-test`

`ref.json` must contain chain roles, target sequences, label residue ranges, and hotspot descriptors (`C:4 ASP`, `C:5 GLU`, `C:8 GLU`). `target_*.pdb` contain only chains A/B/C with those exact chain ids and residue numbering.

- [ ] **Step 1: Add failing reference self-tests first**

In `binder/tests/test_binder_pipeline.py`, add `unittest.TestCase` assertions (the project environments have no pytest) that:
- MT peptide is `VVPDEPPEV` and WT peptide is `VVPYEPPEV`;
- target A/B/C lengths are 275/100/9, chain C residues 4/5/8 are ASP/GLU/GLU;
- 9LLU-derived target has no D/E chains;
- an MT/WT/AA AF3 JSON has chains A/B/C/D (AA peptide `VVPAAPPEV`), all four protein entries have empty MSA and no templates, and `modelSeeds` equals the requested list;
- an apo AF3 JSON has only chain D and the same single-sequence/template-empty settings.

Run it before implementation:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
```
Expected: FAIL because `bin/binder_prepare.py`/its CLI does not exist yet.

- [ ] **Step 2: Implement reference extraction and validation**

Implement `bin/binder_prepare.py` with Gemmi (run under `$PYMPL_PY`) and subcommands `refs`, `af3-inputs`, `self-test`:
- `refs` reads the standardized prepared PDBs (`prep/B.pdb` for 9LLU, `prep/U_D.pdb` for 21GJ, `prep/U_Y.pdb` for 21EX), selects only chains A/B/C, drops TCR D/E and solvent, renumbers output chains contiguously if needed so A/B/C are 275/100/9 aa with peptide C1–C9, verifies the peptide sequences against the raw structures, and writes the three target PDBs plus `ref.json` and `hotspots.json`.
- It must fail loudly if any required hotspot atom is missing (`C:4 ASP` OD1/OD2, `C:5 GLU` OE1/OE2, `C:8 GLU` OE1/OE2) or if the peptide sequence differs.
- `af3-inputs` reads a TSV with columns `candidate_id,binder_sequence` and writes one JSON per candidate/state with chain A = 9LLU target HLA sequence (275 aa), B = β2m (100 aa), C = MT (`VVPDEPPEV`), WT (`VVPYEPPEV`), or AA (`VVPAAPPEV`) peptide, D = binder; `dialect="alphafold3"`, `version=3`, `name=<candidate>_<state><tag_suffix>` (default suffix empty), and each protein entry has `templates=[]`, `unpairedMsa=""`, `pairedMsa=""`. With `--include-apo`, also write `<candidate>_apo` containing only chain D. The optional `--tag-suffix _confirm` prevents confirmation runs from colliding with screen output directories.

- [ ] **Step 3: Run reference generation and self-tests**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" bin/binder_prepare.py refs --out-dir binder/prep
"$PYMPL_PY" bin/binder_prepare.py self-test
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
```
Expected: `REFERENCE SELF-TEST PASSED`; unittest reports all tests passed; `binder/prep/ref.json` exists and lists `A: 275 aa`, `B: 100 aa`, `C: 9 aa`.

- [ ] **Step 4: Commit the preparation code and reference metadata**

```bash
git add -- bin/binder_prepare.py binder/tests/test_binder_pipeline.py binder/prep/ref.json binder/prep/hotspots.json
git commit -m "freeze pMHC reference structures for minibinder design" -- bin/binder_prepare.py binder/tests/test_binder_pipeline.py binder/prep/ref.json binder/prep/hotspots.json
```

---

### Task 3: Author and validate RFD4-Proteina condition specs

**Files:**
- Create: `binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml`
- Create: `binder/rfd4/specs/p53_y220d_pmhc_9llu_armB.yaml`
- Create: `binder/rfd4/specs/p53_y220d_pmhc_21gj_armA.yaml`
- Output: `binder/rfd4/prepared/<spec>.cif`

**Interfaces:**
- Consumes: raw CIFs and `binder/prep/hotspots.json`
- Produces: materialized annotated CIFs, each with one expandable binder chain (55–90 aa) plus rigid target chains A/B/C.

**Spec content (Arm A):**
```yaml
p53_y220d_pmhc_9llu_armA:
  input: /home/ubuntu/Public/djy-pd10-proj/raw/9LLU.cif
  contig: "A2-276, /0, B1-100, /0, C1-9, /0, 55-90"
  conditions:
    C_CRDGRP:
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
        - select: "sel('B/*/*/[N,CA,C,O]') and not has_nan_coord()"
        - select: "sel('C/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:
      true:
        - select: "sel('A')"
        - select: "sel('B')"
        - select: "sel('C')"
    C_HOT:
      true:
        - select: "sel('C/*/4/[CG,OD1,OD2]')"
        - select: "sel('C/*/5/[CD,OE1,OE2]')"
```

**Arm B difference:** add the P8 Glu hotspot:
```yaml
        - select: "sel('C/*/8/[CD,OE1,OE2]')"
```

**Optional Arm C (21GJ) difference:** `input` is `raw/21GJ.cif` and `contig` is `"55-90, /0, A2-275, /0, B2-100, /0, C1-9"`; verify actual label ranges with `inspect_cif.sh` before running.

- [ ] **Step 1: Write the three YAML files**

Use design keys `p53_y220d_pmhc_9llu_armA`, `p53_y220d_pmhc_9llu_armB`, and `p53_y220d_pmhc_21gj_armA`. Put target chains first and the binder token last (`A/B/C, /0, 55-90`), with `/0` between every chain. Binder-first contigs triggered an expandable-placeholder entity-ID collision with chain B in RFD4 validation; target-first CIFs pass validation. Do not add `C_CRD` absolute coordinates.

- [ ] **Step 2: Materialize and inspect the annotated CIFs**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
python scripts/write_condition_spec_cifs.py \
  /home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml \
  --out-dir /home/ubuntu/Public/djy-pd10-proj/binder/rfd4/prepared
bash skills/rfd4-proteina-annotated-cif/scripts/inspect_cif.sh \
  /home/ubuntu/Public/djy-pd10-proj/binder/rfd4/prepared/p53_y220d_pmhc_9llu_armA.cif
bash skills/rfd4-proteina-annotated-cif/scripts/check_annotated_cif.sh \
  /home/ubuntu/Public/djy-pd10-proj/binder/rfd4/prepared/p53_y220d_pmhc_9llu_armA.cif
```
Expected: one CIF written; chain inventory shows the target A/B/C plus one fresh binder chain; expandable binder length is 55–90; coordinate group 1 covers target A/B/C backbone N/CA/C/O; `C_SEQ` covers A/B/C; `C_HOT` covers only peptide C4/C5 (Arm A) or C4/C5/C8 (Arm B); no TCR D/E. Repeat for Arm B and optional Arm C.

- [ ] **Step 3: Commit only the specs**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
git add -- binder/rfd4/specs
git commit -m "add RFD4-Proteina condition specs for p53 Y220D pMHC" -- binder/rfd4/specs
```

---

### Task 4: Run and gate the RFD4 smoke test

**Files:**
- Output: `binder/rfd4/runs/smoke_9llu_armA_seed101/`
- Log: `binder/logs/rfd4_smoke_9llu_armA.log`

**Interfaces:**
- Consumes: `binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml`
- Produces: 2 generated annotated CIFs, `*_input.cif`, `per_example_metrics.csv`, chain-of-interest CIFs.

- [ ] **Step 1: Run the 2-design smoke batch**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
rfd4-generate \
  inputs=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml \
  num_replicates=2 batch_size=1 num_workers=1 seed=101 \
  recycle_strategy=low/front_loaded compile_lengths=null \
  save_chain_of_interest=true \
  out_dir=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/runs/smoke_9llu_armA_seed101 \
  metrics_tags='[design,hotspot_conditioning,interchain_interactions]' \
  > /home/ubuntu/Public/djy-pd10-proj/binder/logs/rfd4_smoke_9llu_armA.log 2>&1
```
Expected: exit code 0, no CUDA OOM; two generated CIFs and `per_example_metrics.csv` exist. If OOM occurs, stop and report the log tail; do not start production.

- [ ] **Step 2: Verify structure and metric outputs**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
find binder/rfd4/runs/smoke_9llu_armA_seed101/inference_samples -name '*_generated.cif' | wc -l
bash /home/ubuntu/Code/RFD4-Proteina/skills/rfd4-proteina-annotated-cif/scripts/inspect_cif.sh \
  "$(find binder/rfd4/runs/smoke_9llu_armA_seed101/inference_samples -name '*_generated.cif' | head -1)"
head -3 binder/rfd4/runs/smoke_9llu_armA_seed101/inference_metrics/per_example_metrics.csv
```
Expected: count `2`; each design has target A/B/C plus one binder chain; binder sequence is canonical and 55–90 aa; metrics CSV has hotspot/design/interchain columns; at least one design shows a P4/P5 hotspot contact ≤4.5 Å and no inter-residue 1.5 Å clash. Record wall time and memory behavior in the log.

- [ ] **Step 3: Commit no generated structures**

Do not `git add` the run directory. The smoke gate is complete when the checks above pass and the log is retained under `binder/logs/`.

---

### Task 5: Run production RFD4 campaigns

**Files:**
- Output: `binder/rfd4/runs/9llu_armA_seed201` … `seed205`, `9llu_armB_seed301` … `seed302`, optional `21gj_armA_seed401` … `seed402`
- Logs: `binder/logs/rfd4_*.log`

**Interfaces:**
- Consumes: validated YAML specs and Task 4 smoke gate
- Produces: 160 Arm A designs, 64 Arm B designs, optional 48 Arm C designs; each run has CIFs and `per_example_metrics.csv`.

- [ ] **Step 1: Run Arm A production batches**

Run five batches sequentially (one output directory per seed):
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
for seed in 201 202 203 204 205; do
  rfd4-generate \
    inputs=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml \
    num_replicates=32 batch_size=1 num_workers=1 seed=$seed \
    recycle_strategy=medium/front_loaded compile_lengths=null \
    save_chain_of_interest=true \
    out_dir=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/runs/9llu_armA_seed${seed} \
    metrics_tags='[design,hotspot_conditioning,interchain_interactions]' \
    > /home/ubuntu/Public/djy-pd10-proj/binder/logs/rfd4_9llu_armA_seed${seed}.log 2>&1
done
```
Expected: 160 generated CIFs total (32 per seed), no OOM. After each batch check `find ... -name '*_generated.cif' | wc -l` equals 32.

**Execution note:** Run one RFD4 job at a time on this 15 GiB host. Do not launch parallel seeds. To resume a partial seed, reuse the same `out_dir` with `skip_existing=true` and `num_workers=1`; do not delete existing CIFs. Seed 201 in the actual run was resumed this way and ended with all 32 generated CIFs.

- [ ] **Step 2: Run Arm B production batches**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
for seed in 301 302; do
  rfd4-generate \
    inputs=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/p53_y220d_pmhc_9llu_armB.yaml \
    num_replicates=32 batch_size=1 num_workers=1 seed=$seed \
    recycle_strategy=medium/front_loaded compile_lengths=null \
    save_chain_of_interest=true \
    out_dir=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/runs/9llu_armB_seed${seed} \
    metrics_tags='[design,hotspot_conditioning,interchain_interactions]' \
    > /home/ubuntu/Public/djy-pd10-proj/binder/logs/rfd4_9llu_armB_seed${seed}.log 2>&1
done
```
Expected: 64 generated CIFs total.

- [ ] **Step 3: Run the optional 21GJ conformation-control arm when time permits**

Run seeds 401 and 402 with the Arm A control spec, 24 replicates each, `medium/front_loaded`, same flags. Expected: 48 CIFs. If skipped, record `Arm C skipped` in the analysis README; do not silently omit it from the final report.

- [ ] **Step 4: Check completeness before analysis**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
for d in binder/rfd4/runs/9llu_armA_seed* binder/rfd4/runs/9llu_armB_seed*; do
  printf '%s\t' "$d"; find "$d" -name '*_generated.cif' | wc -l
done
```
Expected: Arm A totals 160 and Arm B totals 64; no zero-output or failed batch. Do not commit generated CIFs.

---

### Task 6: Parse RFD4 designs and select the AF3 screen set

**Files:**
- Create: `bin/binder_rfd4_summary.py`
- Output: `binder/analysis/rfd4_designs.tsv`, `binder/analysis/rfd4_selected.tsv`

**Interfaces:**
- Consumes: `binder/rfd4/runs/`, `binder/prep/ref.json`, `binder/prep/hotspots.json`
- Produces: `python bin/binder_rfd4_summary.py --runs-dir binder/rfd4/runs --ref binder/prep/ref.json --out binder/analysis/rfd4_designs.tsv --selected-out binder/analysis/rfd4_selected.tsv --max-screen 40`

`candidate_id` format: `<arm>_s<seed>_r<replicate>` (for example `A_s201_r07`). `rfd4_selected.tsv` has columns `candidate_id,arm,seed,replicate,cif,binder_chain,binder_sequence,binder_length,cluster_id`.

- [ ] **Step 1: Add a failing ranking/validation test**

Extend `binder/tests/test_binder_pipeline.py` with a synthetic case that asserts:
- a CIF with target chains A/B/C plus one new binder chain is accepted and the binder sequence is extracted;
- a CIF containing TCR D/E or a mutated target peptide is rejected;
- P4/P5 contacts are computed as non-hydrogen heavy-atom distance ≤4.5 Å to the hotspot side-chain atoms.

Run unittest; expected: FAIL until `bin/binder_rfd4_summary.py` is implemented.

- [ ] **Step 2: Implement parsing, properties, filters, and diversity selection**

Script behavior:
- Walk every `*_generated.cif` under `--runs-dir`; identify the binder chain as the chain not in `{A,B,C}`. Fail a design if there is not exactly one binder chain or if target sequences/chain ids differ from `ref.json`.
- Validate binder sequence is canonical 20-aa protein, length 55–90, and has no chain break. Compute `gravy` (Kyte–Doolittle), `net_charge` at pH 7.4, `cys_count`, `n_glyc_motif` (`N[^P][ST]`), and `low_complexity_flag` (single-residue repeat >8 or Shannon entropy <2.0).
- Compute minimum heavy-atom distances from binder residues to the side-chain atoms of C4 ASP, C5 GLU, and C8 GLU; set `hotspot_P4_contact`, `hotspot_P5_contact`, `hotspot_P8_contact` true when distance ≤4.5 Å. Parse `clash_metrics.*` from the matching `per_example_metrics.csv` when present; otherwise compute a 1.5 Å heavy-atom clash count.
- Write one row per design to `rfd4_designs.tsv` with at least: `candidate_id,arm,seed,replicate,cif,binder_chain,binder_sequence,binder_length,target_preserved,clash_count,hotspot_P4_min_A,hotspot_P5_min_A,hotspot_P8_min_A,hotspot_P4_contact,hotspot_P5_contact,hotspot_P8_contact,gravy,net_charge,cys_count,n_glyc_motif,low_complexity_flag,cluster_id,selected_for_af3`.
- Prefilter: target preserved, canonical sequence, length 55–90, no 1.5 Å clash, and both P4 and P5 contacted (if this leaves fewer than 20 designs, allow P4 or P5 and mark the arm as relaxed).
- Deduplicate identical binder sequences. Cluster with 70% pairwise sequence identity (or Foldseek TM-score 0.5 if `FOLDSEEK_EXEC` is configured). Select at most 40: up to 24 Arm A, 12 Arm B, and 4 Arm C, with at most two per cluster, preferring P4+P5 contacts, smallest max hotspot distance, lowest clashes, and best sequence-property triage.

- [ ] **Step 3: Run and verify the summary**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" bin/binder_rfd4_summary.py \
  --runs-dir binder/rfd4/runs \
  --ref binder/prep/ref.json \
  --out binder/analysis/rfd4_designs.tsv \
  --selected-out binder/analysis/rfd4_selected.tsv \
  --max-screen 40
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
```
Expected: unittest passes; `rfd4_designs.tsv` has one row per generated design; `rfd4_selected.tsv` has ≤40 rows, unique binder sequences, and no design with `hotspot_P4_contact`/`hotspot_P5_contact` false unless the relaxed-arm flag is documented.

- [ ] **Step 4: Commit the summary script and small TSV artifacts**

```bash
git add -- bin/binder_rfd4_summary.py binder/tests/test_binder_pipeline.py binder/analysis/rfd4_designs.tsv binder/analysis/rfd4_selected.tsv
git commit -m "summarize and select RFD4 minibinder designs" -- bin/binder_rfd4_summary.py binder/tests/test_binder_pipeline.py binder/analysis/rfd4_designs.tsv binder/analysis/rfd4_selected.tsv
```

---

### Task 7: Generate AF3 inputs and run the MT screen

**Files:**
- Create: `binder/run_af3_binder.sh`
- Inputs: `binder/af3/in/<candidate>_{MT,WT,AA,apo}.json`
- Outputs: `binder/af3/out/<candidate>_{MT,WT,AA,apo}/`, `binder/logs/<candidate>_<state>.af3.log`

**Interfaces:**
- Consumes: `binder/analysis/rfd4_selected.tsv`, `binder/prep/ref.json`, AF3 env variables
- Produces: `python bin/binder_prepare.py af3-inputs ...`; `bash binder/run_af3_binder.sh <json_path> [<json_path> ...]`

- [ ] **Step 1: Generate MT, WT, AA, and apo JSONs for all selected candidates**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" bin/binder_prepare.py af3-inputs \
  --selected binder/analysis/rfd4_selected.tsv \
  --states MT,WT,AA --seeds 11,37,71 --include-apo \
  --out-dir binder/af3/in
ls binder/af3/in/*.json | wc -l
"$PYMPL_PY" bin/binder_prepare.py self-test
```
Expected: `4 × selected_count` JSON files (MT, WT, AA, apo); MT/WT/AA use chains A/B/C/D, apo uses chain D only, all have empty MSA/templates, and seeds 11/37/71; self-test passes.

- [ ] **Step 2: Implement the guarded AF3 runner**

`binder/run_af3_binder.sh` accepts one or more JSON paths, sources `$P/env.sh`, and for each tag:
- refuses to overwrite an existing `binder/af3/out/<tag>` directory;
- runs from `$AF3_HOME` with `PATH="$AF3_HOME/hmmer/bin:$PATH"`, `XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"`, `XLA_PYTHON_CLIENT_PREALLOCATE=true`, `XLA_CLIENT_MEM_FRACTION=0.95`;
- invokes `"$AF3_PY" run_alphafold.py --json_path=<abs> --model_dir="$AF3_MODEL_DIR" --db_dir="$AF3_DB_DIR" --output_dir="$P/binder/af3/out/<tag>" --max_template_date=9999-01-01 --run_data_pipeline=False --num_diffusion_samples=1`;
- writes stdout/stderr to `$P/binder/logs/<tag>.af3.log`.

- [ ] **Step 3: Run an 8-candidate MT pilot first**

Run the first eight MT JSONs:
```bash
for j in $(ls binder/af3/in/*_MT.json | head -8); do
  bash binder/run_af3_binder.sh "$j"
done
find binder/af3/out -name '*_confidences.json' | wc -l
```
Expected: 24 confidence JSONs (8 candidates × 3 seeds), ranking CSVs exist, and each output directory contains one model CIF per seed/sample. Check logs for OOM or failed seeds. If the pilot is clean, run the remaining MT JSONs with the same runner.

- [ ] **Step 4: Run remaining MT jobs and verify completeness**

Expected: every selected candidate has 3 model CIFs and 3 confidence JSONs under `binder/af3/out/<candidate>_MT/`; no failed/empty output directory. Do not run WT, AA, or apo for a candidate until Task 8 identifies it as an MT screen passer.

- [ ] **Step 5: Commit the runner and small input metadata**

```bash
git add -- binder/run_af3_binder.sh binder/af3/in
git commit -m "add guarded AF3 runner and binder input specs" -- binder/run_af3_binder.sh binder/af3/in
```
If generated JSONs make the commit noisy, commit only `binder/run_af3_binder.sh` and the generation command is reproducible from `rfd4_selected.tsv`.

---

### Task 8: QC AF3 co-folded complexes, compute AF3-CIS/AF3-Specificity, and run WT/AA/apo counter-screens

**Files:**
- Create: `bin/binder_af3_qc.py`
- Output: `binder/analysis/af3_qc/qc_models.tsv`, `qc_summary.tsv`, `mt_wt_contrast.tsv`, `af3_cofold_scores.tsv`, `mt_screen_pass.tsv`, per-model `plddt.png`, `pae.png`, `contacts.tsv`

**Execution notes:** AF3 writes nested output `out/<tag>/<tag>/seed-*_sample-*/...`; use recursive `rglob("seed-*_sample-*")`. Per-model `ptm`, `iptm`, `ranking_score`, `has_clash`, `fraction_disordered` are in `_summary_confidences.json`; PAE, pLDDT tokens, and contact probabilities are in `_confidences.json`. When rerunning for confirmation with `--out binder/analysis/af3_confirm_qc`, the script must select only `_confirm` tag directories (auto-detected by `confirm` in the output directory name).

**Interfaces:**
- Consumes: `binder/af3/out`, `binder/prep/ref.json`, `binder/prep/target_MT_9LLU.pdb`
- Produces: `"$PYROSETTA_PY" bin/binder_af3_qc.py --af3-out binder/af3/out --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb --out binder/analysis/af3_qc`

- [ ] **Step 1: Implement the AF3 QC script**

For every `seed-*_sample-*` under each tag directory ending in `_MT`, `_MT_confirm`, `_WT`, `_WT_confirm`, `_AA`, `_AA_confirm`, `_apo`, or `_apo_confirm` (parse the candidate id, state, and confirmation flag from the suffix):
- Parse the model CIF with header-aware mmCIF fields; use chain ids A (HLA), B (β2m), C (peptide), D (binder) for MT/WT/AA, and chain D only for apo; CA B-factor is pLDDT. Parse the companion `_confidences.json` for `ptm`, `iptm`, `ranking_score`, `has_clash`, `fraction_disordered`, and the PAE matrix.
- Per-model columns: `candidate_id,state,seed,sample,model_path,plddt_A,plddt_B,plddt_C,plddt_D,binder_plddt,peptide_plddt,binder_plddt_min,ptm,iptm,ranking_score,has_clash,fraction_disordered,interface_plddt,pae_median_binder_to_target,pae_median_target_to_binder,min_ipae_binder_to_target,binder_rmsd_to_design,binder_rmsd_to_design_apo,peptide_rmsd_to_ref,P4_CA_deviation,P5_CA_deviation,P8_CA_deviation,contact_P4,contact_P5,contact_P8,min_dist_P4,min_dist_P5,min_dist_P8,binder_peptide_contacts,binder_HLA_contacts`. For apo, interface/target-derived columns are NA and `binder_plddt` is the single-chain D pLDDT; `binder_rmsd_to_design_apo` is apo-vs-holo binder CA RMSD after aligning binder chain D of apo to chain D of the representative MT model.
- Contact criterion: non-hydrogen heavy atoms within 4.0 Å; `contact_P4/P5/P8` refer to binder–peptide side-chain contacts. `binder_rmsd_to_design` is CA RMSD of binder after aligning target A/B/C CA atoms to the RFD4 design CIF; `peptide_rmsd_to_ref` and P4/P5/P8 CA deviations are after aligning A/B/C CA atoms to `target_MT_9LLU.pdb`. For WT and AA models, use reference target_MT_9LLU for alignment and interpret peptide RMSD as WT/AA-vs-MT geometry. For AA, P4/P5 contacts are to the alanine side chains and are expected to be lost.
- `min_ipae_binder_to_target` is the minimum over binder residues of mean PAE to all A/B/C target residues; report directions separately. `interface_plddt` is mean pLDDT over binder residues having any target heavy atom within 8 Å.
- Aggregate per candidate/state across seeds (median and contact fractions) into `qc_summary.tsv`. Write `mt_wt_contrast.tsv` with `delta_interface_plddt`, `delta_iptm`, `delta_min_ipae`, `MT_contact_P4_frac`, `WT_contact_P4_frac`, `AA_contact_P4_frac`, `MT_contact_P5_frac`, `WT_contact_P5_frac`, `AA_contact_P5_frac`, `wt_P4_contact_lost`, `aa_P4_lost`, `aa_P5_lost`, `af3_specificity_score`, and the component values.
- Compute `AF3-CIS_MT` exactly from the spec (interface confidence 40 + design agreement 20 + hotspot engagement 25 + apo self-consistency 15) and write one row per candidate to `af3_cofold_scores.tsv` with every component, `AF3-CIS_MT`, `AF3-CIS_WT`, `AF3-CIS_AA`, and `AF3-Specificity`. `AF3-CIS_WT`/`AF3-CIS_AA` use the same formula with the corresponding state's interface metrics/contacts (apo term comes from the candidate's apo run). If a required state is missing, leave the affected score NA and record the missing state.

Screen pass definition for MT (`mt_screen_pass.tsv`): binder median pLDDT ≥75, ipTM ≥0.70, min_ipae_binder_to_target ≤2.5 Å, binder RMSD to design ≤3.0 Å, and both P4 and P5 contacted in at least one of three seeds, with no more than one clash-flagged seed. Full `AF3-CIS_MT` and `AF3-Specificity` are evaluated after the WT/AA/apo co-folds for MT passers.

- [ ] **Step 2: Run MT QC and verify the screen table**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYROSETTA_PY" bin/binder_af3_qc.py \
  --af3-out binder/af3/out --ref-json binder/prep/ref.json \
  --ref-pdb binder/prep/target_MT_9LLU.pdb \
  --out binder/analysis/af3_qc
```
Expected: `qc_models.tsv` has rows for every MT seed/sample, `qc_summary.tsv` has one row per candidate/state, `mt_screen_pass.tsv` lists candidates meeting the screen definition; all non-NA fields are finite. Inspect at least one `plddt.png`, `pae.png`, and `contacts.tsv` from the pilot.

- [ ] **Step 3: Run WT, AA, and apo AF3 only for MT screen passers

Generate the JSONs if needed and run:
```bash
for id in $(tail -n +2 binder/analysis/af3_qc/mt_screen_pass.tsv | cut -f1); do
  for state in WT AA apo; do
    bash binder/run_af3_binder.sh "binder/af3/in/${id}_${state}.json"
  done
done
```
Expected: one WT, one AA, and one apo output directory per MT passer; each has 3 model/confidence files (apo is single-chain D). Rerun `bin/binder_af3_qc.py`; confirm `mt_wt_contrast.tsv` has one row per candidate with all states and `af3_cofold_scores.tsv` has finite `AF3-CIS_MT` and `AF3-Specificity` (or explicit missing-state NA, which fails Tier A).

- [ ] **Step 4: Commit the QC script and summary tables**

```bash
git add -- bin/binder_af3_qc.py binder/analysis/af3_qc/qc_summary.tsv binder/analysis/af3_qc/mt_wt_contrast.tsv binder/analysis/af3_qc/af3_cofold_scores.tsv binder/analysis/af3_qc/mt_screen_pass.tsv
git commit -m "add binder AF3 co-fold QC and interaction scoring" -- bin/binder_af3_qc.py binder/analysis/af3_qc/qc_summary.tsv binder/analysis/af3_qc/mt_wt_contrast.tsv binder/analysis/af3_qc/af3_cofold_scores.tsv binder/analysis/af3_qc/mt_screen_pass.tsv
```
---

### Task 9: PyRosetta interface and P4 Asp→Tyr specificity rescoring

**Files:**
- Create: `bin/binder_rosetta.py`
- Output: `binder/analysis/rosetta_scores.tsv`

**Interfaces:**
- Consumes: `binder/analysis/af3_qc/qc_models.tsv`
- Produces: `"$PYROSETTA_PY" bin/binder_rosetta.py --qc-models binder/analysis/af3_qc/qc_models.tsv --out binder/analysis/rosetta_scores.tsv`

- [ ] **Step 1: Implement PyRosetta rescoring**

For each candidate with both MT and WT QC models, select the highest-`ranking_score` MT model and highest-`ranking_score` WT model. Initialize PyRosetta (`pyrosetta.init(silent=True)`), load the AF3 model CIF, and:
- score the MT complex with `InterfaceAnalyzerMover` (`dG_separated`, `dSASA`, `sc`, interface H-bonds; record as `interface_dG_MT, bsa_MT, sc_MT, interface_hbonds_MT`);
- score the WT AF3 model the same way (`interface_dG_WT, bsa_WT, sc_WT, interface_hbonds_WT`);
- on the MT AF3 model, mutate peptide residue C:4 ASP→TYR, repack residues within 8 Å of the mutation (interface only), and recompute the interface score; record `ddG_WT_minus_MT = interface_dG_mut - interface_dG_MT` and `P4Y_min_dist`.
- Output one row per candidate with `candidate_id,mt_model,wt_model,interface_dG_MT,interface_dG_WT,ddG_WT_minus_MT,sc_MT,sc_WT,bsa_MT,bsa_WT,interface_hbonds_MT,interface_hbonds_WT,P4Y_min_dist`. If PyRosetta fails for a model, keep a row with `status` set to the error; never silently drop it.

- [ ] **Step 2: Run and verify**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYROSETTA_PY" bin/binder_rosetta.py \
  --qc-models binder/analysis/af3_qc/qc_models.tsv \
  --out binder/analysis/rosetta_scores.tsv
```
Expected: one row per MT-passing candidate with WT model; numeric scores finite where `status=ok`; `ddG_WT_minus_MT > 0` means WT interface is less favorable than MT. Check at least one candidate visually in PyMOL for P4 Tyr clash/compatibility.

- [ ] **Step 3: Commit the script and small score table**

```bash
git add -- bin/binder_rosetta.py binder/analysis/rosetta_scores.tsv
git commit -m "score binder interface and P4 specificity with PyRosetta" -- bin/binder_rosetta.py binder/analysis/rosetta_scores.tsv
```

---

### Task 10: Rank candidates, assign tiers, and select the final panel

**Files:**
- Create: `bin/binder_rank.py`
- Output: `binder/analysis/final_ranking.tsv`, `binder/final/panel.tsv`, `binder/final/panel.fasta`

**Interfaces:**
- Consumes: `binder/analysis/rfd4_designs.tsv`, `binder/analysis/af3_qc/qc_summary.tsv`, `mt_wt_contrast.tsv`, `af3_cofold_scores.tsv`, `binder/analysis/rosetta_scores.tsv`
- Produces: ranked table, up to 12 panel rows, FASTA with headers `>candidate_id|arm|tier|cluster_id`

- [ ] **Step 1: Add unit tests for tier logic first**

Extend `binder/tests/test_binder_pipeline.py` with synthetic metric rows that assert:
- all Tier-A criteria → tier A;
- MT passes but WT contrast/ΔΔG fails → tier B;
- MT confidence fails, target not preserved, or P4/P5 contact missing → rejected (not in panel);
- more than two members of one cluster are never all selected.

Run unittest; expected: FAIL until `bin/binder_rank.py` exists.

- [ ] **Step 2: Implement hard filters, composite score, and clustering**

Implement `bin/binder_rank.py` with CLI:
```bash
"$PYMPL_PY" bin/binder_rank.py \
  --rfd4 binder/analysis/rfd4_designs.tsv \
  --af3 binder/analysis/af3_qc/qc_summary.tsv \
  --contrast binder/analysis/af3_qc/mt_wt_contrast.tsv \
  --cofold binder/analysis/af3_qc/af3_cofold_scores.tsv \
  --rosetta binder/analysis/rosetta_scores.tsv \
  --out binder/analysis/final_ranking.tsv \
  --panel binder/final/panel.tsv \
  --fasta binder/final/panel.fasta --panel-size 12
```

Provisional criteria (3-seed screen; final tiers are updated after 5-seed confirmation in Task 11):
- **Tier A (provisional):** binder pLDDT ≥80, ipTM ≥0.80, min_ipae ≤1.5 Å, binder RMSD to design ≤2.5 Å, P4 and P5 side-chain contacts in ≥2 of 3 screen seeds; `AF3-CIS_MT ≥70`; WT loses P4 contact and `AF3-Specificity ≥60`; AA loses P4/P5 contacts and meets the AA-loss condition; `ddG_WT_minus_MT ≥2 REU`; developability gates (GRAVY ≤0.1, −10 ≤ charge ≤+10, Cys ≤1, no N-glyc motif, no low-complexity flag); no clash.
- **Tier B (provisional):** passes MT criteria and developability/clash, but AF3 specificity or ΔΔG is incomplete. Keep as backup only.
- **Rejected:** fails target preservation, MT criteria, P4/P5 contact, clash, AF3-CIS/specificity gates, or has WT/AA high-confidence retention with P4 contact.

Composite score (0–100):
```text
AF3_CIS_MT          = 0-100 co-folding interaction score from Task 8 (not rescaled)
AF3_Specificity     = 0-100 MT-vs-WT/AA specificity score from Task 8
Rosetta_specificity = 100 * clip(ddG_WT_minus_MT / 4.0, 0, 1)
Developability      = 100 * mean(gravy_ok, charge_ok, cys_ok, no_n_glyc, no_low_complexity)
score = 0.40*AF3_CIS_MT + 0.30*AF3_Specificity
      + 0.15*Rosetta_specificity + 0.15*Developability
```
The panel score is computed only for candidates passing the hard filters; it ranks candidates within Tier A/B and does not override the Tier A gates.
Cluster at 70% sequence identity; select up to 12, max two per cluster, preferring higher score and arm balance (at least 6 Arm A when available). If fewer than 12 Tier A/B pass, write the smaller panel and an explicit shortfall note; never promote rejected candidates. For target-templated rescue validation, pass `--rescue` to waive the non-comparable template-rescue `min_ipae` gate and record the waiver in the row's `missing_evidence`; also pass `--confirm-af3/--confirm-contrast/--confirm-cofold` after 5-seed confirmation.

- [ ] **Step 3: Run, test, and inspect the panel**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" bin/binder_rank.py --rfd4 binder/analysis/rfd4_designs.tsv \
  --af3 binder/analysis/af3_qc/qc_summary.tsv \
  --contrast binder/analysis/af3_qc/mt_wt_contrast.tsv \
  --cofold binder/analysis/af3_qc/af3_cofold_scores.tsv \
  --rosetta binder/analysis/rosetta_scores.tsv \
  --out binder/analysis/final_ranking.tsv \
  --panel binder/final/panel.tsv --fasta binder/final/panel.fasta --panel-size 12
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
head -15 binder/final/panel.tsv
```
Expected: unittest passes; `panel.tsv` has ≤12 rows, unique sequences, ≤2 per cluster; every panel row has a provisional tier (finalized in Task 11), AF3-CIS/AF3-Specificity/MT/WT/Rosetta/developability evidence or an explicit Tier-B missing-evidence note.

- [ ] **Step 4: Commit ranking code and panel tables**

```bash
git add -- bin/binder_rank.py binder/tests/test_binder_pipeline.py binder/analysis/final_ranking.tsv binder/final/panel.tsv binder/final/panel.fasta
git commit -m "rank p53 Y220D pMHC minibinder candidates and select panel" -- bin/binder_rank.py binder/tests/test_binder_pipeline.py binder/analysis/final_ranking.tsv binder/final/panel.tsv binder/final/panel.fasta
```

---

### Task 11: 5-seed confirmation, PyMOL sessions, and handoff

**Files:**
- Create: `bin/binder_pymol_sessions.py`
- Outputs: `binder/af3/confirm_in/`, `binder/af3/out/<candidate>_{MT,WT,AA,apo}_confirm/`, `binder/analysis/af3_confirm_qc/`, `binder/final/candidates/`, `binder/final/handoff.md`

**Interfaces:**
- Consumes: final panel top 8, AF3/QC scripts, PyMOL environment
- Produces: 5-seed confirmation metrics, per-candidate PyMOL `.pse` and `pymol_metrics.tsv`, final handoff document.

- [ ] **Step 1: Generate and run 5-seed confirmation for the top 8**

Create a top-8 TSV from `binder/final/panel.tsv` (columns `candidate_id,binder_sequence`), then:
```bash
"$PYMPL_PY" bin/binder_prepare.py af3-inputs \
  --selected binder/final/top8.tsv --states MT,WT,AA \
  --seeds 11,23,37,53,71 --tag-suffix _confirm --include-apo \
  --out-dir binder/af3/confirm_in
for j in binder/af3/confirm_in/*.json; do bash binder/run_af3_binder.sh "$j"; done
```
Expected: 32 output directories (8 candidates × MT/WT/AA/apo), 5 model/confidence files each (apo is single-chain D), no failed seeds. Rerun `bin/binder_af3_qc.py` with `--af3-out binder/af3/out --out binder/analysis/af3_confirm_qc` (the script must include the `_confirm` tag family and keep it separate from the 3-seed screen tables) and compare the 5-seed summary with the 3-seed screen. Update `binder/final/panel.tsv` with final tiers: Tier A requires all Task 10 criteria plus 5-seed P4/P5 contacts in ≥3/5 seeds, binder pLDDT ≥80, ipTM ≥0.80, min_ipae ≤1.5 Å, `AF3-CIS_MT ≥70`, and `AF3-Specificity ≥60`; downgrade any regression to Tier B or remove it and record `confirmation_status`/`downgrade_reason`.

- [ ] **Step 2: Generate PyMOL sessions for the final candidates**

Implement `bin/binder_pymol_sessions.py` with CLI:
```bash
"$PYMPL_PY" bin/binder_pymol_sessions.py \
  --panel binder/final/panel.tsv --af3-out binder/af3/out \
  --ref binder/prep/target_MT_9LLU.pdb \
  --out binder/final/candidates
```
For each panel candidate, load representative MT, WT, and AA models (and optionally the apo binder), align target A/B/C Cα atoms to `target_MT_9LLU.pdb`, color chains A/B/C/D distinctly, show peptide P4/P5/P8 as sticks, save `<candidate>/<candidate>.pse`, and write `binder/final/candidates/pymol_metrics.tsv` with target-alignment RMSD, peptide RMSD, and P4/P5/P8 CA deviations. Expected: one session and one metrics row per panel candidate; all target-alignment RMSDs <1.5 Å or flagged for review.

- [ ] **Step 3: Write the handoff document**

Create `binder/final/handoff.md` containing:
- target definition and PDB provenance (`9LLU`, `21GJ`, `21EX`);
- final panel table with candidate id, binder sequence, tier, `AF3-CIS_MT`, `AF3-Specificity`, MT/WT/AA AF3 metrics, apo foldability/self-consistency, P4/P5 contacts, Rosetta ddG, developability flags, and clone-ready FASTA pointer;
- confirmation status for each candidate (5-seed pass/regression), PyMOL session path, and caveats (AF3 is not affinity; WT and AA counter-screens are computational);
- recommended experimental order: Tier A first, Tier B backups; include a short list of controls (MT pMHC, WT pMHC) and note that experimental SPR/yeast-display specificity is required.
Expected: every panel row has a corresponding FASTA record, candidate directory, and explicit evidence or missing-evidence note.

- [ ] **Step 4: Commit the handoff artifacts**

```bash
git add -- bin/binder_pymol_sessions.py binder/final/panel.tsv binder/final/panel.fasta binder/final/handoff.md binder/final/candidates/pymol_metrics.tsv binder/analysis/af3_confirm_qc/qc_summary.tsv binder/analysis/af3_confirm_qc/af3_cofold_scores.tsv
git commit -m "confirm and package p53 Y220D pMHC minibinder panel" -- bin/binder_pymol_sessions.py binder/final/panel.tsv binder/final/panel.fasta binder/final/handoff.md binder/final/candidates/pymol_metrics.tsv binder/analysis/af3_confirm_qc/qc_summary.tsv binder/analysis/af3_confirm_qc/af3_cofold_scores.tsv
```

---

### Task 12: Final verification and delivery

**Files:**
- Verify: scripts, specs, panel, summary tables, handoff
- Modify: none unless a check fails

**Interfaces:**
- Consumes: all Task 1–11 artifacts
- Produces: verified branch state and concise final report.

- [ ] **Step 1: Run syntax, tests, and artifact checks**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" -m py_compile bin/binder_prepare.py bin/binder_rfd4_summary.py bin/binder_af3_qc.py bin/binder_rosetta.py bin/binder_rank.py bin/binder_pymol_sessions.py
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
test -s binder/final/panel.tsv && test -s binder/final/panel.fasta && test -s binder/final/handoff.md
grep -c '^>' binder/final/panel.fasta
git status --short --branch
```
Expected: py_compile succeeds; unittest passes; panel/FASTA/handoff non-empty; FASTA record count equals panel row count; no unrelated TCR files show as modified by this work.

- [ ] **Step 2: Check scientific gates against the final panel**

Verify for every Tier-A row: binder length 55–90, MT binder pLDDT ≥80, MT ipTM ≥0.80, MT min_ipae ≤1.5 Å, P4/P5 contacts in ≥3/5 confirmation seeds, `AF3-CIS_MT ≥70`, `AF3-Specificity ≥60`, AA P4/P5 contact loss, WT P4 contact lost, `ddG_WT_minus_MT ≥2`, developability gates pass, and ≤2 per cluster. Verify every Tier-B row has an explicit missing-evidence note. Verify no panel candidate fails target preservation or includes TCR D/E.

- [ ] **Step 3: Report result and stop without modifying existing TCR work**

Final report must list: branch name, RFD4 run totals, number passing RFD4 prefilter, AF3 screen passers, final number of Tier A/Tier B candidates, panel file paths, and the main limitations (no experimental validation; AF3 not affinity; WT is primary off-target; optional Arm C status). Do not claim binding or specificity beyond the computed evidence.

---

## Execution addendum (2026-12-30): working commands, results, and troubleshooting

This addendum records what actually worked on BT1054. Colleagues should follow these commands; the task sections above remain the scientific rationale and step checklist.

### Actual status

- RFD4 production: Arm A seeds 201-205 = 160 CIFs, Arm B seeds 301-302 = 64 CIFs; all runs 32/32 CIFs. Optional Arm C skipped and documented.
- RFD4 prefilter: 226 parsed (224 production + 2 smoke), 203 valid, 160 strict P4/P5, 36 selected (24 Arm A, 12 Arm B).
- Empty-MSA AF3 pilot: 8/36 MT candidates run; target HLA pLDDT ~39 and no P4/P5 contacts; zero passers. Remaining 28 empty-MSA MT jobs were not run after the rescue protocol ruling.
- Target-templated rescue: all 36 selected candidates screened on MT (3 seeds); `B_s301_r06` was the only candidate reproducing the design pose with both P4/P5 contacts. WT/AA/apo rescue runs were then executed for `B_s301_r06`.
- Final panel: 0 Tier A, 1 Tier B (`B_s301_r06`), 225 rejected; 1/12 shortfall. The Tier B missing-evidence note records template-rescue PAE scale, AF3-Specificity<60, WT P4 contact not lost, and AA-loss condition not met.
- Report: `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-report.md`.

### Recommended order for a rerun

1. Setup: `cd /home/ubuntu/Public/djy-pd10-proj && source env.sh`; ensure branch and preflight as Task 1, with RFD4 `.venv` activated.
2. References: run Task 2 `refs`, `self-test`, and unittest.
3. Specs: keep target-first contigs; materialize and validate three CIFs.
4. RFD4: smoke with `num_workers=1`; production sequential with `num_workers=1`, one seed at a time. Do not parallelize.
5. Summary/selection: `bin/binder_rfd4_summary.py`. With Arm C skipped, expect up to 36 selected (24 Arm A + 12 Arm B).
6. AF3 empty-MSA audit (optional if templates acceptable): run only the pilot or all 36 with `binder/run_af3_binder.sh`; expect target folding failure in this environment.
7. Target-templated rescue (actual usable validation):

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
"$PYMPL_PY" bin/binder_af3_templates.py --selected binder/analysis/rfd4_selected.tsv   --states MT,WT,AA --seeds 11,37,71 --include-apo   --out-dir binder/af3_template/in --template-dir binder/prep
export AF3_OUT_ROOT="$P/binder/af3_template/out"
export AF3_LOG_DIR="$P/binder/logs_template"
for j in binder/af3_template/in/*_MT.json; do bash binder/run_af3_binder.sh "$j"; done
"$PYROSETTA_PY" bin/binder_af3_qc.py --af3-out binder/af3_template/out   --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb   --designs binder/analysis/rfd4_designs.tsv --out binder/analysis/af3_template_qc
# Run WT/AA/apo rescue only for MT passers; in the actual run only B_s301_r06:
for st in WT AA apo; do bash binder/run_af3_binder.sh "binder/af3_template/in/B_s301_r06_${st}.json"; done
"$PYROSETTA_PY" bin/binder_af3_qc.py --af3-out binder/af3_template/out   --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb   --designs binder/analysis/rfd4_designs.tsv --out binder/analysis/af3_template_qc
```

   Each template AF3 job takes ~2m10s for 3 seeds and uses ~14 GB GPU; run one at a time. Template CIFs must include `_pdbx_audit_revision_history.revision_date`, `_entity_poly_seq`, and proper `label_seq_id` columns; `bin/binder_af3_templates.py` now generates these correctly and writes absolute `mmcifPath` values.

8. PyRosetta: `"$PYROSETTA_PY" bin/binder_rosetta.py --qc-models binder/analysis/af3_template_qc/qc_models.tsv --out binder/analysis/rosetta_scores.tsv`.
9. Ranking: use rescue tables plus `--rescue`; in the actual run only one candidate had both MT and WT models. Ranking produced 1 Tier B and wrote `panel_shortfall.txt`.
10. Confirmation: generate 5-seed `_confirm` template inputs (`--seeds 11,23,37,53,71 --tag-suffix _confirm`), run MT/WT/AA/apo, run QC to `binder/analysis/af3_confirm_qc`, rerun `binder_rank.py` with `--confirm-af3/--confirm-contrast/--confirm-cofold --rescue`, then generate PyMOL sessions with `--af3-out binder/af3_template/out` and write `handoff.md` and the report.

### Troubleshooting quick reference

| Symptom | Cause | Fix |
| --- | --- | --- |
| `ModuleNotFoundError: atomworks` in preflight | RFD4 `.venv` not active | `source /home/ubuntu/Code/RFD4-Proteina/.venv/bin/activate` before preflight |
| RFD4 condition-spec validation `index_group_molecule_must_be_connected` | Binder-first contig entity-ID collision | Put target segments first and `55-90` last; materialize CIFs and run `check_annotated_cif.sh` |
| RFD4 killed rc=137 / orphan workers | Host RAM 15 GiB; `num_workers=4` + concurrency | `num_workers=1`, one RFD4 job at a time, kill orphan `multiprocessing.spawn` workers |
| AF3 `FileNotFoundError` template mmcif | Relative template path resolved vs JSON | Use absolute `mmcifPath`; `bin/binder_af3_templates.py` resolves paths |
| AF3 template parse error (release date / entity poly / `.` seq id) | Minimal CIF lacks required categories | Use `bin/binder_af3_templates.py` generated template CIFs |
| AF3 QC zero models | Nested output `out/tag/tag/seed-*` not searched | Recursive `rglob("seed-*_sample-*")` (already in script) |
| Empty-MSA AF3 all zero passers | pMHC target misfolds without MSA/template | Use target-templated rescue; report protocol deviation |
| `min_ipae` remains ~10–30 Å under rescue | Template-induced PAE scale | Use `binder_rank.py --rescue` and record waiver; require contact/RMSD/ipTM/pLDDT evidence |
| Confirmation mixes screen tables | Both tag families under same output root | `--out binder/analysis/af3_confirm_qc` auto-selects `_confirm` tags |
| Wrong contrast columns blank | Name mismatch between `comp_AA_loss` and `AA_loss` | `binder_af3_qc.py` now writes both component names consistently |

### Files added during execution beyond the original task list

- `bin/binder_af3_templates.py`, target template CIFs `binder/prep/template_{MT,WT}_{A,B,C}.cif`, rescue JSONs under `binder/af3_template/in/` and `confirm_in/`.
- `binder/analysis/af3_template_qc/`, `binder/analysis/af3_confirm_qc/` summary tables.
- `docs/superpowers/reports/2026-12-30-p53-y220d-pmhc-minibinder-report.md`.
- `binder/final/report.md` is not duplicated; the report of record is the `docs/superpowers/reports/` file above.

