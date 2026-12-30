# p53 Y220D–HLA-A*02:01 Minibinder Iterative RFD4 & LocalFold MSA-Search Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Run repeated RFD4-Proteina design turns validated by LocalFold native `cf-af3 --search` MSA-search co-folding, archiving only Tier A/B ("good") binder dossiers and deleting rejected bulk outputs after every turn, until **3 confirmed Tier A designs** are accumulated.

**Architecture:** One shared scripts/prep/spec layer (`bin/`, `binder/prep/`, `binder/rfd4/specs/`) plus numbered round directories under `binder/rounds/round-NN/`. Each round generates fresh RFD4 designs with fresh seed ranges, screens selected designs by LocalFold MSA-search (no templates), counter-screens MT passers on WT/AA/apo, rescores with PyRosetta, ranks/tiers, confirms top candidates over 5 seeds, writes a round report, archives Tier A/B binder dossiers, and deletes rejected raw designs/outputs. A seed ledger prevents reuse; an accumulated panel tracks confirmed Tier A/B binders across rounds.

**Tech Stack:** RFD4-Proteina (`/home/ubuntu/Code/RFD4-Proteina`, `.venv`), LocalFold native CUDA `cf-af3` (`/home/ubuntu/Code/localfold/cuda/cf-af3`, weights `/home/ubuntu/Code/localfold/test/weights`), ColabFold MMseqs2 API (`api.colabfold.com`), PyRosetta, PyMOL, existing project Python environment (`env.sh`).

**Spec:** `docs/superpowers/specs/2026-12-29-p53-y220d-pmhc-minibinder-design.md`, LocalFold protocol `/home/ubuntu/Code/localfold/skills/pmhc-minibinder-localfold/SKILL.md`, and the prior post-Task-6 implementation `docs/superpowers/plans/2026-12-30-p53-y220d-pmhc-minibinder-localfold-msa.md`.

**Legacy round-00:** The earlier template-rescue/LocalFold work is retained only as summary tables and the Tier-B dossier under `binder/final/`, `binder/analysis/`, and `binder/localfold/analysis/`; its raw outputs/input JSONs were removed. Do not modify those legacy summaries.

## Global Constraints

- Branch: `plan/rfd4-localfold-msa-iterative`. Do not modify/commit unrelated TCR files, `papers/`, or the pre-existing `.gitignore` change.
- New round data lives only under `binder/rounds/`; shared code/specs/prep remain in `bin/`, `binder/prep/`, `binder/rfd4/specs/`. Never overwrite legacy `binder/final`, `binder/analysis`, or `binder/localfold/analysis` summaries.
- Work on BT1054 only via `rem` SSH (`BT1054`); project root `/home/ubuntu/Public/djy-pd10-proj`.
- RFD4: activate `/home/ubuntu/Code/RFD4-Proteina/.venv`; always target-first contigs (`A/B/C, /0, 55-90`); always `batch_size=1 num_workers=1`; run one RFD4 job at a time (15 GiB host); resume partial seeds with `skip_existing=true`, never delete existing CIFs. Smoke once per branch/config before production.
- Round seed schedule (fresh, never reused): for round `R` (1-based), Arm A seeds = `601 + 10*(R-1)` and `602 + 10*(R-1)`; Arm B seed = `701 + 10*(R-1)`. Default `REPS=32` per seed → 64 Arm A + 32 Arm B = **96 designs per round**. Record every seed/run in `binder/rounds/seed_ledger.tsv`; abort if a seed/run directory already exists for another round.
- LocalFold: empty-MSA/no-template JSONs generated from `rfd4_selected.tsv`; invoke `cf-af3 --search --weights-dir=/home/ubuntu/Code/localfold/test/weights --accept-model-terms=alphafold3` sequentially through `binder/run_localfold_binder.sh`; `--search` sends protein sequences to `https://api.colabfold.com`. Never silently fall back to empty-MSA/templates; MSA failures must be recorded `status=error` and fixed before continuing.
- Chain order A = HLA-A*02:01 heavy chain (275 aa), B = β2m (100 aa), C = peptide (MT `VVPDEPPEV`, WT `VVPYEPPEV`, AA `VVPAAPPEV`), D = binder; apo is D only. Screen seeds `11,37,71`; confirmation seeds `11,23,37,53,71`; one diffusion sample per seed.
- PAE calibration: native LocalFold AF3 `min_ipae_binder_to_target` on the known control `A_s204_r22` MT is 15.42 Å; use explicit `--screen-min-ipae-max 20.0` and `--min-ipae-max 20.0` with calibration recorded in `missing_evidence`; never use the legacy `--rescue` flag. All other gates are unchanged.
- **Good binder definition:** Tier A or Tier B from `bin/binder_rank.py`; only these retain a dossier. Tier A requires 5-seed confirmation; screen-A downgraded on confirmation is Tier B/Rejected as scripted. Stop the whole campaign only when the accumulated panel contains **3 confirmed Tier A** candidates; `MAX_ROUNDS` defaults to `10` and stops with an explicit shortfall report if reached.
- After every round: write `round_report.md`, archive Tier A/B dossiers, update the accumulated panel, and delete rejected designs/bulk outputs via `bin/binder_round_archive.py --delete-junk`. Never delete a good dossier or summary/report; archive script must fail closed before deleting anything.
- Do not commit raw RFD4 CIFs, LocalFold `fold.a3m`/PDB/JSON outputs, logs, or per-model plots; commit scripts/tests, round reports, summary tables, good-binder dossiers (PSE/representative PDBs/sequences), and accumulated panel.
- Computational confidence is not experimental affinity/specificity; WT and AA counter-screens are computational. Never claim binding/specificity beyond computed evidence.

## Review Focus

- **Seed/candidate reuse across rounds:** reusing a seed or writing into an existing round directory can silently mix designs from different turns. Pinned by seed-ledger checks and refusing an existing round/run directory.
- **Loop termination:** the campaign can stop early (0 new Tier A) or run forever; only confirmed Tier A counts toward 3, and `MAX_ROUNDS` must produce a shortfall report rather than looping indefinitely.
- **Cleanup data loss:** archiving/deleting raw outputs must never remove a Tier A/B dossier, legacy summaries/reports, or metadata needed to reconstruct the good binder. Pinned by round-archive tests that assert copy-before-delete, keep summaries, and fail closed on copy error.
- **MSA-search failure or truncation:** failed/network-empty `fold.a3m` must fail the runner/provenance check, not continue as empty-MSA validation.
- **Tier/confirmation mismatch:** screen Tier A downgraded to Tier B after 5 seeds must not count toward the 3 Tier A target; accumulated panel must use final confirmation status.

## File Structure

- Shared existing: `bin/binder_prepare.py`, `bin/binder_rfd4_summary.py`, `bin/binder_af3_qc.py`, `bin/binder_rosetta.py`, `bin/binder_rank.py`, `bin/binder_pymol_sessions.py`, `bin/binder_localfold_msa_stats.py`, `binder/run_localfold_binder.sh`, `binder/prep/`, `binder/rfd4/specs/`, `binder/tests/test_binder_pipeline.py`.
- Create `bin/binder_round_archive.py` — archive good binders, update accumulated panel, delete junk safely; add tests to `binder/tests/test_binder_pipeline.py`.
- Per round `binder/rounds/round-NN/`:
  - `rfd4/runs/<run_dir>/` — RFD4 outputs (deleted after round archive)
  - `localfold/in/`, `localfold/confirm_in/` — template-free AF3 JSONs (deleted after archive)
  - `localfold/out/`, `localfold/logs/` — LocalFold folds/logs (deleted after archive)
  - `analysis/qc/{qc_models.tsv,qc_summary.tsv,mt_wt_contrast.tsv,af3_cofold_scores.tsv,mt_screen_pass.tsv}` — kept summary tables; per-model plot/tag subdirs deleted
  - `analysis/confirm_qc/` — same for 5-seed confirmation; kept TSVs, tag subdirs deleted
  - `analysis/msa_stats.tsv`, `analysis/rosetta_scores.tsv`, `analysis/final_ranking.tsv`, `analysis/rfd4_designs.tsv`, `analysis/rfd4_selected.tsv`
  - `final/panel.tsv`, `panel.fasta`, `panel_shortfall.txt`, `top8.tsv`, `handoff.md`, `round_summary.tsv`
  - `final/candidates/<cid>/` — good-binder dossier: `metadata.tsv`, `metrics.tsv`, `sequence.fasta`, representative `<cid>_MT/WT/AA/apo.pdb`, `<cid>.pse` (if generated), `dossier.md`
  - `round_report.md`
- Cross-round: `binder/rounds/seed_ledger.tsv`, `binder/rounds/accumulated_panel.tsv`, `binder/rounds/accumulated_panel.fasta`, `binder/rounds/rounds_status.tsv`.

---

### Task 1: Verify shared environment, references, specs, and seed ledger

**Files:**
- Verify: `binder/prep/ref.json`, `binder/prep/hotspots.json`, `binder/prep/target_*.pdb`, `binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml`, `binder/rfd4/specs/p53_y220d_pmhc_9llu_armB.yaml`
- Create: `binder/rounds/seed_ledger.tsv`, `binder/rounds/rounds_status.tsv`, `binder/rounds/accumulated_panel.tsv` (header only)

**Interfaces:**
- Consumes: branch `plan/rfd4-localfold-msa-iterative`, project `env.sh`
- Produces: seed ledger header `round\tarm\tseed\treplicates\trun_dir\tstatus`; rounds status header `round\tstarted_utc\tstatus\trfd4_designs\tselected\tmt_pass\tcounter_screen_ok\ttierA_new\ttierB_new\ttierA_total\tnotes`

- [ ] **Step 1: Verify branch and tool environments**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
git branch --show-current
source env.sh
test -s binder/prep/ref.json && test -s binder/prep/hotspots.json
test -s binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml
test -s binder/rfd4/specs/p53_y220d_pmhc_9llu_armB.yaml
test -x /home/ubuntu/Code/localfold/cuda/cf-af3
test -d /home/ubuntu/Code/localfold/test/weights
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
```
Expected: branch is `plan/rfd4-localfold-msa-iterative`; all prep/spec/LocalFold files exist; GPU `NVIDIA A40-16Q, 16384 MiB`. If prep files are missing, rerun `"$PYMPL_PY" bin/binder_prepare.py refs --out-dir binder/prep` and `"$PYMPL_PY" bin/binder_prepare.py self-test`; if specs missing, restore from git.

- [ ] **Step 2: Run shared unit-test and RFD4 preflight gates**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
"$PYMPL_PY" -m py_compile bin/binder_prepare.py bin/binder_rfd4_summary.py bin/binder_af3_qc.py \
  bin/binder_rosetta.py bin/binder_rank.py bin/binder_pymol_sessions.py bin/binder_localfold_msa_stats.py
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
bash skills/rfd4-proteina-setup/scripts/preflight.sh > /tmp/rfd4_preflight_round.log 2>&1
tail -3 /tmp/rfd4_preflight_round.log
```
Expected: compile OK; all existing tests PASS; preflight says `PREFLIGHT PASSED` (activate `.venv` first or `atomworks` import fails).

- [ ] **Step 3: Initialize round ledgers (idempotent) and enforce no seed reuse**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
mkdir -p binder/rounds
[ -s binder/rounds/seed_ledger.tsv ] || printf 'round\tarm\tseed\treplicates\trun_dir\tstatus\n' > binder/rounds/seed_ledger.tsv
[ -s binder/rounds/rounds_status.tsv ] || printf 'round\tstarted_utc\tstatus\trfd4_designs\tselected\tmt_pass\tcounter_screen_ok\ttierA_new\ttierB_new\ttierA_total\tnotes\n' > binder/rounds/rounds_status.tsv
[ -s binder/rounds/accumulated_panel.tsv ] || cp binder/final/panel.tsv binder/rounds/accumulated_panel.tsv
[ -s binder/rounds/accumulated_panel.fasta ] || cp binder/final/panel.fasta binder/rounds/accumulated_panel.fasta
```
Expected: ledgers exist; `accumulated_panel.tsv` starts with the legacy `B_s301_r06` Tier-B row (if kept) or header; no legacy seed (101, 201–205, 301–302, 401–402) may be reused for new rounds. Check:
```bash
awk -F'\t' 'NR>1 {print $3}' binder/rounds/seed_ledger.tsv | sort -n | tr '\n' ' '; echo
```

---

### Task 2: One-time RFD4 smoke gate per branch/configuration

**Files:**
- Output: `binder/rounds/smoke_9llu_armA_seed101/` (scratch, deleted after verification)
- Log: `/tmp/rfd4_smoke_round.log`

**Interfaces:**
- Consumes: `binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml`
- Produces: verified RFD4 runtime/no-OOM confirmation.

- [ ] **Step 1: Run 2-design smoke batch with `num_workers=1`**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
rfd4-generate \
  inputs=/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/p53_y220d_pmhc_9llu_armA.yaml \
  num_replicates=2 batch_size=1 num_workers=1 seed=101 \
  recycle_strategy=low/front_loaded compile_lengths=null save_chain_of_interest=true \
  out_dir=/home/ubuntu/Public/djy-pd10-proj/binder/rounds/smoke_9llu_armA_seed101 \
  metrics_tags='[design,hotspot_conditioning,interchain_interactions]' \
  > /tmp/rfd4_smoke_round.log 2>&1
find /home/ubuntu/Public/djy-pd10-proj/binder/rounds/smoke_9llu_armA_seed101/inference_samples -name '*_generated.cif' | wc -l
```
Expected: exit 0; `2` generated CIFs; target A/B/C + binder D 55–90 aa; metrics CSV exists; no OOM. If OOM, stop and report log tail. Delete scratch smoke dir after verification (`rm -rf binder/rounds/smoke_9llu_armA_seed101`) and do not commit it.

---

### Task 3: Start round `R` — initialize directory and run RFD4 production

**Files:**
- Create: `binder/rounds/round-NN/{rfd4/runs,localfold/in,localfold/out,localfold/logs,analysis,analysis/qc,final,logs}`
- Outputs: `binder/rounds/round-NN/rfd4/runs/9llu_armA_seed<SA1>`, `..._seed<SA2>`, `..._armB_seed<SB1>`; logs in `binder/rounds/round-NN/logs/`

**Interfaces:**
- Consumes: Task 1 seed ledger, Task 2 smoke gate, shared specs
- Produces: `REPS` designs per seed run (default 32 each; 96 designs/round), RFD4 run directories and logs, seed-ledger rows.

- [ ] **Step 1: Compute round variables and refuse collisions**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"
REPS="${REPS:-32}"
ARM_A1=$((601 + 10*(ROUND-1)))
ARM_A2=$((602 + 10*(ROUND-1)))
ARM_B1=$((701 + 10*(ROUND-1)))
RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
echo "ROUND=$ROUND REPS=$REPS seeds A=$ARM_A1,$ARM_A2 B=$ARM_B1 RDIR=$RDIR"
test ! -e "$RDIR" || { echo "ERROR round directory exists: $RDIR"; false; }
for s in "$ARM_A1" "$ARM_A2" "$ARM_B1"; do
  ! awk -F'\t' -v s="$s" 'NR>1 && $3==s {found=1} END{exit !found}' binder/rounds/seed_ledger.tsv \
    || { echo "ERROR seed already used: $s"; false; }
done
mkdir -p "$RDIR"/{rfd4/runs,localfold/in,localfold/out,localfold/logs,analysis/qc,final,logs}
```
Expected: new `RDIR` created only if round dir absent and no seed appears in `seed_ledger.tsv`. For round 1, seeds are A `601,602`, B `701`.

- [ ] **Step 2: Run Arm A and Arm B production sequentially**

Run:
```bash
cd /home/ubuntu/Code/RFD4-Proteina
source .venv/bin/activate
REPS="${REPS:-32}"
ROUND="${ROUND:-1}"
ARM_A1=$((601 + 10*(ROUND-1)))
ARM_A2=$((602 + 10*(ROUND-1)))
ARM_B1=$((701 + 10*(ROUND-1)))
RDIR="/home/ubuntu/Public/djy-pd10-proj/binder/rounds/round-$(printf '%02d' "$ROUND")"
for spec_seed in "p53_y220d_pmhc_9llu_armA.yaml:$ARM_A1:armA" "p53_y220d_pmhc_9llu_armA.yaml:$ARM_A2:armA" "p53_y220d_pmhc_9llu_armB.yaml:$ARM_B1:armB"; do
  IFS=: read -r spec seed arm <<< "$spec_seed"
  rfd4-generate \
    inputs="/home/ubuntu/Public/djy-pd10-proj/binder/rfd4/specs/$spec" \
    num_replicates="$REPS" batch_size=1 num_workers=1 seed="$seed" \
    recycle_strategy=medium/front_loaded compile_lengths=null save_chain_of_interest=true \
    out_dir="$RDIR/rfd4/runs/9llu_${arm}_seed${seed}" \
    metrics_tags='[design,hotspot_conditioning,interchain_interactions]' \
    > "$RDIR/logs/rfd4_9llu_${arm}_seed${seed}.log" 2>&1
done
```
Expected: all three runs exit 0; `find "$RDIR/rfd4/runs" -name '*_generated.cif' | wc -l` equals `3*REPS` (96 default); no OOM. Run one job at a time; if a seed is partial, rerun that seed with `skip_existing=true` and never delete existing CIFs.

- [ ] **Step 3: Verify completeness and record seeds**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
ROUND="${ROUND:-1}"; REPS="${REPS:-32}"
ARM_A1=$((601 + 10*(ROUND-1))); ARM_A2=$((602 + 10*(ROUND-1))); ARM_B1=$((701 + 10*(ROUND-1)))
RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
for d in "$RDIR"/rfd4/runs/*; do echo "$(basename "$d") $(find "$d/inference_samples" -name '*_generated.cif' | wc -l)"; done
test "$(find "$RDIR/rfd4/runs" -name '*_generated.cif' | wc -l)" -eq $((3*REPS))
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ROUND" "A" "$ARM_A1" "$REPS" "$RDIR/rfd4/runs/9llu_armA_seed${ARM_A1}" "done" >> binder/rounds/seed_ledger.tsv
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ROUND" "A" "$ARM_A2" "$REPS" "$RDIR/rfd4/runs/9llu_armA_seed${ARM_A2}" "done" >> binder/rounds/seed_ledger.tsv
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ROUND" "B" "$ARM_B1" "$REPS" "$RDIR/rfd4/runs/9llu_armB_seed${ARM_B1}" "done" >> binder/rounds/seed_ledger.tsv
```
Expected: each run reports `REPS` CIFs; ledger has three new `done` rows; commit only ledger + logs/status (not CIFs):
```bash
git add -- binder/rounds/seed_ledger.tsv "$RDIR/logs"
git commit -m "start round ${ROUND}: RFD4 production logs and seed ledger" -- binder/rounds/seed_ledger.tsv "$RDIR/logs"
```

---

### Task 4: Parse RFD4 designs, filter, cluster, and select round screen set

**Files:**
- Output: `binder/rounds/round-NN/analysis/rfd4_designs.tsv`, `binder/rounds/round-NN/analysis/rfd4_selected.tsv`

**Interfaces:**
- Consumes: `binder/rounds/round-NN/rfd4/runs`, shared `binder/prep/ref.json`
- Produces: `"$PYMPL_PY" bin/binder_rfd4_summary.py --runs-dir "$RDIR/rfd4/runs" --ref binder/prep/ref.json --out "$RDIR/analysis/rfd4_designs.tsv" --selected-out "$RDIR/analysis/rfd4_selected.tsv" --max-screen 40`

- [ ] **Step 1: Run summary/selection and verify strict filters**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" bin/binder_rfd4_summary.py --runs-dir "$RDIR/rfd4/runs" --ref binder/prep/ref.json \
  --out "$RDIR/analysis/rfd4_designs.tsv" --selected-out "$RDIR/analysis/rfd4_selected.tsv" --max-screen 40
"$PYMPL_PY" - <<'PY'
import csv, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
rows = list(csv.DictReader(open(rdir + '/analysis/rfd4_selected.tsv'), delimiter='\t'))
assert rows, 'no selected candidates: report failed round and regenerate with fresh seeds'
assert all(r['target_preserved'] == 'True' and r['clash_count'] == '0' for r in rows)
for r in rows:
    assert 55 <= int(r['binder_length']) <= 90
    assert r['hotspot_P4_contact'] == 'True' and r['hotspot_P5_contact'] == 'True'
print('RFD4_SELECTED_OK', len(rows))
PY
```
(If custom selection filters reject all designs, write a failed-round report under `binder/rounds/round-NN/round_report.md`, clean junk, and start the next round — do not proceed with empty input.)

- [ ] **Step 2: Commit summary tables and update round status**

```bash
git add -- "$RDIR/analysis/rfd4_designs.tsv" "$RDIR/analysis/rfd4_selected.tsv"
git commit -m "summarize and select RFD4 designs for round ${ROUND}" -- "$RDIR/analysis/rfd4_designs.tsv" "$RDIR/analysis/rfd4_selected.tsv"
```
Expected: selected rows 1–40, unique candidates, strict P4/P5 hotspots, zero clash, target preserved.

---

### Task 5: LocalFold MSA-search inputs, MT screen, and MSA provenance

**Files:**
- Outputs: `binder/rounds/round-NN/localfold/in/`, `localfold/out/<tag>/`, `localfold/logs/`, `analysis/msa_stats.tsv`

**Interfaces:**
- Consumes: `analysis/rfd4_selected.tsv`, `binder/run_localfold_binder.sh`, `bin/binder_localfold_msa_stats.py`
- Produces: `"$PYMPL_PY" bin/binder_prepare.py af3-inputs ... --out-dir "$RDIR/localfold/in"`; `LOCALFOLD_OUT_ROOT="$RDIR/localfold/out" LOCALFOLD_LOG_DIR="$RDIR/localfold/logs" bash binder/run_localfold_binder.sh "$RDIR"/localfold/in/*_MT.json`

- [ ] **Step 1: Generate template-free LocalFold inputs**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" bin/binder_prepare.py af3-inputs --selected "$RDIR/analysis/rfd4_selected.tsv" \
  --states MT,WT,AA --seeds 11,37,71 --include-apo --out-dir "$RDIR/localfold/in"
"$PYMPL_PY" - <<'PY'
import csv, glob, json, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
n = sum(1 for _ in open(rdir + '/analysis/rfd4_selected.tsv')) - 1
files = sorted(glob.glob(rdir + '/localfold/in/*.json'))
assert len(files) == 4 * n, (len(files), n)
for p in files:
    d = json.load(open(p))
    assert d['modelSeeds'] == [11, 37, 71]
    prots = [s['protein'] for s in d['sequences'] if 'protein' in s]
    assert all(pr.get('templates', []) == [] and pr.get('unpairedMsa','') == '' and pr.get('pairedMsa','') == '' for pr in prots)
print('LOCALFOLD_INPUTS_OK', n, len(files))
PY
```
Expected: `4*N` JSONs (N selected), no templates/MSA. If N==0 handled in Task 4.

- [ ] **Step 2: Run all MT MSA-search jobs sequentially**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="$PWD/binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
LOCALFOLD_OUT_ROOT="$RDIR/localfold/out" LOCALFOLD_LOG_DIR="$RDIR/localfold/logs" \
  bash binder/run_localfold_binder.sh "$RDIR"/localfold/in/*_MT.json
```
Expected: every selected candidate has `localfold/out/<candidate>_MT/` with 3 per-seed PDBs, confidences, `fold.a3m`; ~1 min/job; exit 0. If a job fails, inspect `localfold/logs/<tag>.log`; fix network/endpoint and rerun (runner skips complete tags and aborts incomplete directories; move aside an incomplete failed directory before rerun if needed). Do not proceed with missing MT outputs.

- [ ] **Step 3: Validate MSA provenance**

Run:
```bash
"$PYMPL_PY" bin/binder_localfold_msa_stats.py --out-root "$RDIR/localfold/out" \
  --inputs "$RDIR/localfold/in" --manifest "$RDIR/localfold/out/run_manifest.tsv" \
  --out "$RDIR/analysis/msa_stats.tsv"
"$PYMPL_PY" - <<'PY'
import csv, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
rows = list(csv.DictReader(open(rdir + '/analysis/msa_stats.tsv'), delimiter='\t'))
assert rows and all(r['status'] == 'ok' for r in rows), [r for r in rows if r['status'] != 'ok'][:3]
assert all(int(r['a3m_rows']) > 1 for r in rows)
print('MSA_STATS_OK', len(rows))
PY
```
Expected: one row per MT job, all `status=ok`, `a3m_rows>1`, query length matches each job JSON. Commit small metadata/summary (not raw outputs/logs):
```bash
git add -- "$RDIR/analysis/msa_stats.tsv"
git commit -m "add round ${ROUND} LocalFold MSA provenance" -- "$RDIR/analysis/msa_stats.tsv"
```

---

### Task 6: LocalFold-aware QC and MT screen table

**Files:**
- Output: `binder/rounds/round-NN/analysis/qc/{qc_models.tsv,qc_summary.tsv,mt_wt_contrast.tsv,af3_cofold_scores.tsv,mt_screen_pass.tsv}`

**Interfaces:**
- Consumes: `localfold/out`, shared `binder/prep/ref.json`, `binder/prep/target_MT_9LLU.pdb`, `analysis/rfd4_designs.tsv`
- Produces: `"$PYROSETTA_PY" bin/binder_af3_qc.py --layout localfold --af3-out "$RDIR/localfold/out" --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb --designs "$RDIR/analysis/rfd4_designs.tsv" --screen-min-ipae-max 20.0 --out "$RDIR/analysis/qc"`

- [ ] **Step 1: Run QC and verify MT models**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYROSETTA_PY" bin/binder_af3_qc.py --layout localfold --af3-out "$RDIR/localfold/out" \
  --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb \
  --designs "$RDIR/analysis/rfd4_designs.tsv" --screen-min-ipae-max 20.0 --out "$RDIR/analysis/qc"
"$PYMPL_PY" - <<'PY'
import csv, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
n = sum(1 for _ in open(rdir + '/analysis/rfd4_selected.tsv')) - 1
mt = [r for r in csv.DictReader(open(rdir + '/analysis/qc/qc_models.tsv'), delimiter='\t') if r['state'] == 'MT']
assert len(mt) == 3 * n and all(not r['error'] for r in mt)
for r in mt:
    for k in ('binder_plddt','iptm','ranking_score','min_ipae_binder_to_target','binder_rmsd_to_design'):
        float(r[k])
print('QC_MT_OK', len(mt), 'passers', sum(1 for _ in open(rdir + '/analysis/qc/mt_screen_pass.tsv')) - 1)
PY
```
Expected: `models=3*N`, all MT rows error-free and finite; `mt_screen_pass.tsv` lists MT passers (threshold includes `--screen-min-ipae-max 20.0`). If 0 MT passers, write failed-round report, archive nothing, cleanup via Task 11, and start next round.

- [ ] **Step 2: Commit QC code is already shared; commit round summary tables**

```bash
git add -- "$RDIR/analysis/qc/qc_models.tsv" "$RDIR/analysis/qc/qc_summary.tsv" \
  "$RDIR/analysis/qc/mt_wt_contrast.tsv" "$RDIR/analysis/qc/af3_cofold_scores.tsv" \
  "$RDIR/analysis/qc/mt_screen_pass.tsv"
git commit -m "add round ${ROUND} LocalFold MT screen QC" -- \
  "$RDIR/analysis/qc/qc_models.tsv" "$RDIR/analysis/qc/qc_summary.tsv" \
  "$RDIR/analysis/qc/mt_wt_contrast.tsv" "$RDIR/analysis/qc/af3_cofold_scores.tsv" \
  "$RDIR/analysis/qc/mt_screen_pass.tsv"
```

---

### Task 7: WT/AA/apo counter-screens for MT passers

**Files:**
- Outputs: `binder/rounds/round-NN/localfold/out/<cid>_{WT,AA,apo}/`, updated `analysis/qc/*`, updated `analysis/msa_stats.tsv`

**Interfaces:**
- Consumes: `analysis/qc/mt_screen_pass.tsv`
- Produces: counter-screen folds and complete scoring tables.

- [ ] **Step 1: Run counter-screens sequentially only for MT passers**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="$PWD/binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
passers=$(tail -n +2 "$RDIR/analysis/qc/mt_screen_pass.tsv" | cut -f1)
test -n "$passers" || { echo "No MT passers: write round report, clean, next round"; false; }
for id in $passers; do
  for st in WT AA apo; do
    LOCALFOLD_OUT_ROOT="$RDIR/localfold/out" LOCALFOLD_LOG_DIR="$RDIR/localfold/logs" \
      bash binder/run_localfold_binder.sh "$RDIR/localfold/in/${id}_${st}.json"
  done
done
```
Expected: one WT/AA/apo output directory per MT passer; 3 seeds each; `fold.a3m` present; apo search may return query-only (allowed by provenance checker). If apo search fails, inspect log; only if unusable, move failed dir aside, rerun with `LOCALFOLD_SEARCH=0` and document `single-sequence-apo` in report (never silent).

- [ ] **Step 2: Refresh MSA stats, rerun QC, verify scores**

Run:
```bash
"$PYMPL_PY" bin/binder_localfold_msa_stats.py --out-root "$RDIR/localfold/out" \
  --inputs "$RDIR/localfold/in" --manifest "$RDIR/localfold/out/run_manifest.tsv" \
  --out "$RDIR/analysis/msa_stats.tsv"
"$PYROSETTA_PY" bin/binder_af3_qc.py --layout localfold --af3-out "$RDIR/localfold/out" \
  --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb \
  --designs "$RDIR/analysis/rfd4_designs.tsv" --screen-min-ipae-max 20.0 --out "$RDIR/analysis/qc"
"$PYMPL_PY" - <<'PY'
import csv, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
passers = list(csv.DictReader(open(rdir + '/analysis/qc/mt_screen_pass.tsv'), delimiter='\t'))
scores = {r['candidate_id']: r for r in csv.DictReader(open(rdir + '/analysis/qc/af3_cofold_scores.tsv'), delimiter='\t')}
for r in passers:
    s = scores[r['candidate_id']]
    assert s['missing_states'] == ''
    for k in ('AF3-CIS_MT','AF3-CIS_WT','AF3-CIS_AA','AF3-Specificity'):
        float(s[k])
print('COUNTER_SCREEN_OK', len(passers))
PY
```
Expected: all passers have complete MT/WT/AA/apo rows, blank `missing_states`, finite scores; non-passers retain NA or are absent. Commit updated tables.

---

### Task 8: PyRosetta interface and P4 Asp→Tyr rescoring

**Files:**
- Output: `binder/rounds/round-NN/analysis/rosetta_scores.tsv`

**Interfaces:**
- Consumes: `analysis/qc/qc_models.tsv`
- Produces: `"$PYROSETTA_PY" bin/binder_rosetta.py --qc-models "$RDIR/analysis/qc/qc_models.tsv" --out "$RDIR/analysis/rosetta_scores.tsv"`

- [ ] **Step 1: Run PyRosetta on round PDB models and commit**

```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYROSETTA_PY" bin/binder_rosetta.py --qc-models "$RDIR/analysis/qc/qc_models.tsv" \
  --out "$RDIR/analysis/rosetta_scores.tsv"
"$PYMPL_PY" - <<'PY'
import csv, math, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
rows = list(csv.DictReader(open(rdir + '/analysis/rosetta_scores.tsv'), delimiter='\t'))
assert all(r['status'] == 'ok' for r in rows)
for r in rows:
    assert math.isfinite(float(r['ddG_WT_minus_MT'])) and math.isfinite(float(r['P4Y_min_dist']))
print('ROSETTA_OK', len(rows))
PY
git add -- "$RDIR/analysis/rosetta_scores.tsv"
git commit -m "add round ${ROUND} PyRosetta specificity scores" -- "$RDIR/analysis/rosetta_scores.tsv"
```
Expected: one row per candidate with MT+WT models, `status=ok`, finite scores; if a row has `status` error investigate/rely on ranking missing-evidence behavior—never silently drop.

---

### Task 9: Rank, assign tiers, and select round panel

**Files:**
- Output: `binder/rounds/round-NN/analysis/final_ranking.tsv`, `binder/rounds/round-NN/final/panel.tsv`, `panel.fasta`, `panel_shortfall.txt`

**Interfaces:**
- Consumes: round `rfd4_designs.tsv`, `analysis/qc/{qc_summary,mt_wt_contrast,af3_cofold_scores}.tsv`, `analysis/rosetta_scores.tsv`
- Produces: ranked rows, Tier A/B panel rows, shortfall note.

- [ ] **Step 1: Run ranking with native-PAE calibration**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" bin/binder_rank.py \
  --rfd4 "$RDIR/analysis/rfd4_designs.tsv" \
  --af3 "$RDIR/analysis/qc/qc_summary.tsv" \
  --contrast "$RDIR/analysis/qc/mt_wt_contrast.tsv" \
  --cofold "$RDIR/analysis/qc/af3_cofold_scores.tsv" \
  --rosetta "$RDIR/analysis/rosetta_scores.tsv" \
  --min-ipae-max 20.0 \
  --out "$RDIR/analysis/final_ranking.tsv" \
  --panel "$RDIR/final/panel.tsv" --fasta "$RDIR/final/panel.fasta" \
  --shortfall-out "$RDIR/final/panel_shortfall.txt" --panel-size 12
head -5 "$RDIR/final/panel.tsv" | cut -c1-240
```
Expected: all designs ranked; panel ≤12 rows of Tier A/B only; Tier B rows have explicit `missing_evidence`; never use `--rescue`; rejected candidates absent. If panel empty, still proceed with round report/cleanup and next round.

- [ ] **Step 2: Commit ranking tables**

```bash
git add -- "$RDIR/analysis/final_ranking.tsv" "$RDIR/final/panel.tsv" "$RDIR/final/panel.fasta" "$RDIR/final/panel_shortfall.txt"
git commit -m "rank round ${ROUND} candidates and select panel" -- "$RDIR/analysis/final_ranking.tsv" "$RDIR/final/panel.tsv" "$RDIR/final/panel.fasta" "$RDIR/final/panel_shortfall.txt"
```

---

### Task 10: 5-seed confirmation, PyMOL sessions, and round handoff

**Files:**
- Outputs: `binder/rounds/round-NN/localfold/confirm_in/`, `localfold/out/<cid>_{MT,WT,AA,apo}_confirm/`, `analysis/confirm_qc/`, updated `analysis/final_ranking.tsv` and `final/panel.tsv`, `final/top8.tsv`, `final/candidates/<cid>/<cid>.pse`, `final/candidates/pymol_metrics.tsv`, `final/handoff.md`

**Interfaces:**
- Consumes: `final/panel.tsv`, shared confirmation/PyMOL tools
- Produces: confirmed tiers/status, PyMOL sessions for panel candidates, round handoff.

- [ ] **Step 1: Create top-8 table and run 5-seed confirmation for panel candidates**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" - <<'PY'
import csv, os
rdir = os.environ.get('RDIR') or 'binder/rounds/round-01'
rows = list(csv.DictReader(open(rdir + '/final/panel.tsv'), delimiter='\t'))
if rows:
    with open(rdir + '/final/top8.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['candidate_id','binder_sequence'], delimiter='\t')
        w.writeheader()
        for r in rows[:8]:
            w.writerow({'candidate_id': r['candidate_id'], 'binder_sequence': r['binder_sequence']})
print('TOP8', min(8, len(rows)))
PY
if [ -s "$RDIR/final/top8.tsv" ]; then
  "$PYMPL_PY" bin/binder_prepare.py af3-inputs --selected "$RDIR/final/top8.tsv" \
    --states MT,WT,AA --seeds 11,23,37,53,71 --tag-suffix _confirm --include-apo \
    --out-dir "$RDIR/localfold/confirm_in"
  LOCALFOLD_OUT_ROOT="$PWD/$RDIR/localfold/out" LOCALFOLD_LOG_DIR="$PWD/$RDIR/localfold/logs" \
    bash binder/run_localfold_binder.sh "$PWD"/$RDIR/localfold/confirm_in/*.json
else
  echo "NO_PANEL_SKIP_CONFIRMATION"
fi
```
Expected: for a nonempty panel, `4*len(top8)` `_confirm` tags in `localfold/out/` with 5 per-seed PDB/JSON sets + `fold.a3m`; for empty panel, clear skip message (do not fabricate confirmation). If confirmation jobs fail, fix/retry before continuing.

- [ ] **Step 2: Confirmation QC and ranking update**

Run:
```bash
"$PYMPL_PY" bin/binder_localfold_msa_stats.py --out-root "$RDIR/localfold/out" \
  --inputs "$RDIR/localfold/in" "$RDIR/localfold/confirm_in" \
  --manifest "$RDIR/localfold/out/run_manifest.tsv" --out "$RDIR/analysis/msa_stats.tsv"
if [ -s "$RDIR/final/top8.tsv" ]; then
  "$PYROSETTA_PY" bin/binder_af3_qc.py --layout localfold --af3-out "$RDIR/localfold/out" \
    --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb \
    --designs "$RDIR/analysis/rfd4_designs.tsv" --screen-min-ipae-max 20.0 \
    --out "$RDIR/analysis/confirm_qc"
  "$PYMPL_PY" bin/binder_rank.py --rfd4 "$RDIR/analysis/rfd4_designs.tsv" \
    --af3 "$RDIR/analysis/qc/qc_summary.tsv" --contrast "$RDIR/analysis/qc/mt_wt_contrast.tsv" \
    --cofold "$RDIR/analysis/qc/af3_cofold_scores.tsv" \
    --confirm-af3 "$RDIR/analysis/confirm_qc/qc_summary.tsv" \
    --confirm-contrast "$RDIR/analysis/confirm_qc/mt_wt_contrast.tsv" \
    --confirm-cofold "$RDIR/analysis/confirm_qc/af3_cofold_scores.tsv" \
    --rosetta "$RDIR/analysis/rosetta_scores.tsv" --min-ipae-max 20.0 \
    --out "$RDIR/analysis/final_ranking.tsv" --panel "$RDIR/final/panel.tsv" \
    --fasta "$RDIR/final/panel.fasta" --shortfall-out "$RDIR/final/panel_shortfall.txt" \
    --panel-size 12
fi
cat "$RDIR/final/panel.tsv" | cut -f1-8
```
Expected: `confirm_qc/qc_models.tsv` has 5 models/state per confirmed candidate; screen and confirm tables remain separate; final panel tiers/confirmation statuses updated; only confirmed Tier A count toward the campaign target.

- [ ] **Step 3: Generate PyMOL sessions and handoff for nonempty panel**

Run:
```bash
if [ -s "$RDIR/final/panel.tsv" ] && [ "$(tail -n +2 "$RDIR/final/panel.tsv" | wc -l)" -gt 0 ]; then
  "$PYMPL_PY" bin/binder_pymol_sessions.py --layout localfold --panel "$RDIR/final/panel.tsv" \
    --af3-out "$RDIR/localfold/out" --ref binder/prep/target_MT_9LLU.pdb \
    --out "$RDIR/final/candidates"
fi
```
Expected: one `<cid>/<cid>.pse` and `pymol_metrics.tsv` row per panel candidate; target-alignment finite; `flag` ok/review. For empty panel, skip.

- [ ] **Step 4: Write `final/handoff.md` and commit confirmation/handoff artifacts**

Write `binder/rounds/round-NN/final/handoff.md` with target/protocol statement (RFD4 seeds, LocalFold `--search`, no templates, API privacy note, PAE calibration), panel table, MT/WT/AA/apo metrics, Rosetta ddG, confirmation status, PyMOL paths, caveats (computational only), and shortfall if <12. Commit panel/confirmation summaries/PSE/metrics/handoff (not raw folds/logs/per-model dirs):
```bash
git add -- "$RDIR/analysis/confirm_qc/qc_summary.tsv" "$RDIR/analysis/confirm_qc/mt_wt_contrast.tsv" \
  "$RDIR/analysis/confirm_qc/af3_cofold_scores.tsv" "$RDIR/analysis/confirm_qc/qc_models.tsv" \
  "$RDIR/analysis/msa_stats.tsv" "$RDIR/analysis/final_ranking.tsv" \
  "$RDIR/final/panel.tsv" "$RDIR/final/panel.fasta" "$RDIR/final/panel_shortfall.txt" \
  "$RDIR/final/top8.tsv" "$RDIR/final/handoff.md"
[ -d "$RDIR/final/candidates" ] && git add -- "$RDIR/final/candidates"
git commit -m "confirm and package round ${ROUND} panel and handoff" -- \
  "$RDIR/analysis/confirm_qc/qc_summary.tsv" "$RDIR/analysis/confirm_qc/mt_wt_contrast.tsv" \
  "$RDIR/analysis/confirm_qc/af3_cofold_scores.tsv" "$RDIR/analysis/confirm_qc/qc_models.tsv" \
  "$RDIR/analysis/msa_stats.tsv" "$RDIR/analysis/final_ranking.tsv" \
  "$RDIR/final/panel.tsv" "$RDIR/final/panel.fasta" "$RDIR/final/panel_shortfall.txt" \
  "$RDIR/final/top8.tsv" "$RDIR/final/handoff.md" "$RDIR/final/candidates"
```
Expected: commit succeeds; no raw LocalFold/RFD4 directories are staged.

---

### Task 11: Round archive, cleanup, accumulated panel, and round report

**Files:**
- Create: `bin/binder_round_archive.py`
- Modify: `binder/tests/test_binder_pipeline.py`
- Outputs: `binder/rounds/round-NN/final/candidates/<good-cid>/dossier.md` etc., `final/round_summary.tsv`, `round_report.md`, updated `binder/rounds/accumulated_panel.*`, `binder/rounds/rounds_status.tsv`
- Delete (via archive tool only): rejected raw designs/outputs and per-model plot dirs; never good dossiers/summaries/reports.

**Interfaces:**
- Consumes: `round_dir`, final panel, analysis tables, accumulated panel paths
- Produces: `"$PYMPL_PY" bin/binder_round_archive.py --round-dir "$RDIR" --accumulated-panel binder/rounds/accumulated_panel.tsv --accumulated-fasta binder/rounds/accumulated_panel.fasta --delete-junk`

- [ ] **Step 1: Write failing tests for archive/cleanup safety**

Add `TestRoundArchive` to `binder/tests/test_binder_pipeline.py` with a temp synthetic round containing `analysis/qc/qc_models.tsv` + `qc_summary.tsv`, `analysis/confirm_qc/qc_summary.tsv`, `analysis/rosetta_scores.tsv`, `final/panel.tsv` (one Tier A, one Tier B, one Rejected absent from panel), fake model PDB paths, fake per-model plot dirs, `rfd4/runs/junk.cif`, `localfold/out/junk/`, `localfold/in/junk.json`, `final/candidates/rejected.pse`. Tests assert after `main([...])`:
- Tier A and Tier B dossiers exist with `metadata.tsv`, `metrics.tsv`, `sequence.fasta`, representative PDBs, `dossier.md`; rejected dossier/raw dirs removed; summary TSVs and `final/round_summary.tsv` preserved.
- Accumulated panel/FASTA contain only good rows and deduplicate by candidate/sequence across two synthetic rounds.
- Calling without `--delete-junk` archives but leaves raw dirs intact.
- A missing/unreadable representative model for a good candidate raises and leaves all raw dirs intact (fail-closed copy-before-delete).
Run test first: expected import/load failure for missing script.

- [ ] **Step 2: Implement `bin/binder_round_archive.py`**

CLI as above. Exact behavior:
- Read `final/panel.tsv`; good = rows with `tier` in `{"A","B"}`. If panel header-only/empty, good list empty; still write `round_summary.tsv` header.
- For each good row: create `final/candidates/<cid>/`; write `metadata.tsv` (header+row), `sequence.fasta`, `metrics.tsv` subsets filtered by `candidate_id` from available round analysis TSVs (`qc_summary.tsv`, `mt_wt_contrast.tsv`, `af3_cofold_scores.tsv`, `confirm_qc/*`, `rosetta_scores.tsv`, `pymol_metrics.tsv`) with source column; copy highest-`ranking_score` per-state model PDB from round `qc_models.tsv` (prefer confirmation rows if `confirm` True) to `<cid>_<state>.pdb`; preserve existing `final/candidates/<cid>/<cid>.pse`; write `dossier.md` summarizing candidate, tier, sequence, metrics pointers, protocol/provenance. Any missing good candidate model raises before any deletion.
- Update accumulated panel TSV/FASTA: union existing rows + this round's good rows dedup by `candidate_id`/`binder_sequence`; prefer Tier A over Tier B and record `round` column if not present; write FASTA unique records.
- With `--delete-junk` and after all dossier copies/accumulated writes succeed: delete `round_dir/rfd4/runs`, `round_dir/localfold/in`, `round_dir/localfold/out`, `round_dir/localfold/logs`, `round_dir/logs`, per-model subdirectories under `round_dir/analysis/qc` and `round_dir/analysis/confirm_qc` (only directories; keep top-level `.tsv` files), any `round_dir/final/candidates/<cid>` not in good list, and per-model `qc_models.tsv`? Keep `qc_models.tsv` for audit? Keep all top-level summary TSVs. Never delete `round_report.md`, `final/handoff.md`, `final/panel*`, summary TSVs, or good dossiers. Print deleted paths and kept good count.
- Run tests: expected all PASS.

- [ ] **Step 3: Write round report and run archive/cleanup**

Write `binder/rounds/round-NN/round_report.md` covering: purpose, RFD4 seeds/design counts, selected count, MT passers, counter-screen scores, Rosetta, final ranking tiers/panel, confirmation changes, rejections with metrics, MSA stats, and cleanup summary. Then run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" bin/binder_round_archive.py --round-dir "$RDIR" \
  --accumulated-panel binder/rounds/accumulated_panel.tsv \
  --accumulated-fasta binder/rounds/accumulated_panel.fasta --delete-junk
du -sh "$RDIR" binder/rounds
```
Expected: good dossiers exist; rejected raw designs and bulk dirs deleted; `round_dir` shrinks to summary tables/report/good dossiers; accumulated panel/FASTA updated. Commit archive code/tests, report, round summary, accumulated panel, good dossiers; never commit deleted raw outputs:
```bash
git add -- bin/binder_round_archive.py binder/tests/test_binder_pipeline.py "$RDIR/round_report.md" "$RDIR/final" binder/rounds/accumulated_panel.tsv binder/rounds/accumulated_panel.fasta
git commit -m "archive good binders and clean round ${ROUND} junk" -- bin/binder_round_archive.py binder/tests/test_binder_pipeline.py "$RDIR/round_report.md" "$RDIR/final" binder/rounds/accumulated_panel.tsv binder/rounds/accumulated_panel.fasta
```

---

### Task 12: Loop decision, accumulated Tier-A check, and final delivery

**Files:**
- Update: `binder/rounds/rounds_status.tsv`
- Final deliverables after stopping: `binder/rounds/accumulated_panel.tsv`, `binder/rounds/accumulated_panel.fasta`, `binder/rounds/rounds_report.md` (or final campaign report under `docs/superpowers/reports/`)

**Interfaces:**
- Consumes: updated accumulated panel + round status
- Produces: next-round command or final stop report.

- [ ] **Step 1: Update round status and count confirmed Tier A in accumulated panel**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; RDIR="binder/rounds/round-$(printf '%02d' "$ROUND")"
export ROUND RDIR
"$PYMPL_PY" - <<'PY'
import csv, os
R = int(os.environ.get('ROUND', '1'))
rdir = 'binder/rounds/round-%02d' % R
acc = list(csv.DictReader(open('binder/rounds/accumulated_panel.tsv'), delimiter='\t'))
tierA = [r for r in acc if r.get('tier') == 'A']
tierB = [r for r in acc if r.get('tier') == 'B']
panel = list(csv.DictReader(open(rdir + '/final/panel.tsv'), delimiter='\t'))
print('ACCUMULATED', 'tierA', len(tierA), 'tierB', len(tierB), 'this_round_panel', len(panel))
assert len(tierA) >= 0
PY
```
Expected: `ACCUMULATED` counts reflect final confirmed tiers; Tier A total is the number that matters (add new Tier A only after confirmation; downgraded rows not counted).

- [ ] **Step 2: Decide continue or stop**

- **If accumulated Tier A < 3 and `ROUND < MAX_ROUNDS` (default 10):** append a row to `binder/rounds/rounds_status.tsv` for the completed round (`status=failed_to_reach_3_tierA` or `partial`), commit ledger/status, then run the next round by repeating Tasks 3–12 with `ROUND=$((ROUND+1))` and the next fresh seed range (`A=601+10*(R-1),602+10*(R-1)`; `B=701+10*(R-1)`). Do not reuse any seed; do not overwrite prior round dirs or archives.
- **If accumulated Tier A ≥ 3:** mark status `STOP_TARGET_REACHED`, stop launching new rounds, write `binder/rounds/rounds_report.md` summarizing all rounds, final accumulated Tier A/B table, deliverable paths, MSA calibration, and experimental caveats; commit report and accumulated files.
- **If `ROUND == MAX_ROUNDS` and Tier A < 3:** stop launching, mark `STOP_MAX_ROUNDS_SHORTFALL`, write an explicit shortfall report (counts, best Tier B backups, reasons) and do not claim success.

Run status/commit commands (replace `STATUS`/`NOTE` with the outcome from the decision above, e.g. `STATUS=partial NOTE=0_new_tierA`):
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
ROUND="${ROUND:-1}"; export ROUND
STATUS="${STATUS:-partial}"; NOTE="${NOTE:-}"; export STATUS NOTE
"$PYMPL_PY" - <<'PY'
import csv, datetime, os
R = int(os.environ.get('ROUND', '1'))
rdir = 'binder/rounds/round-%02d' % R
def nrows(p):
    try: return sum(1 for _ in open(p)) - 1
    except FileNotFoundError: return 0
def rows(p):
    try: return list(csv.DictReader(open(p), delimiter='\t'))
    except FileNotFoundError: return []
rfd4 = nrows(rdir + '/analysis/rfd4_designs.tsv')
selected = nrows(rdir + '/analysis/rfd4_selected.tsv')
mt_pass = nrows(rdir + '/analysis/qc/mt_screen_pass.tsv')
counter_ok = sum(1 for r in rows(rdir + '/analysis/qc/af3_cofold_scores.tsv') if r.get('missing_states') == '')
panel = rows(rdir + '/final/panel.tsv')
tierA_new = sum(1 for r in panel if r.get('tier') == 'A')
tierB_new = sum(1 for r in panel if r.get('tier') == 'B')
acc = rows('binder/rounds/accumulated_panel.tsv')
tierA_total = sum(1 for r in acc if r.get('tier') == 'A')
out = [str(R), datetime.datetime.utcnow().strftime('%Y-%m-%dT%H:%M:%SZ'),
       os.environ.get('STATUS', 'partial'), str(rfd4), str(selected), str(mt_pass),
       str(counter_ok), str(tierA_new), str(tierB_new), str(tierA_total), os.environ.get('NOTE', '')]
with open('binder/rounds/rounds_status.tsv', 'a') as fh:
    fh.write('\t'.join(out) + '\n')
print('STATUS_APPENDED', '\t'.join(out))
PY
git add -- binder/rounds/rounds_status.tsv binder/rounds/accumulated_panel.tsv binder/rounds/accumulated_panel.fasta
git commit -m "update round status and accumulated panel after round ${ROUND}" -- binder/rounds/rounds_status.tsv binder/rounds/accumulated_panel.tsv binder/rounds/accumulated_panel.fasta
```
Expected: for every completed round, `rounds_status.tsv` has one row; if stopping, final report exists and git history contains only plan/scripts/tests, reports, summary tables, and good-binder dossiers; rejected designs and bulk outputs are gone from the round directory.

- [ ] **Step 3: Final verification before handoff**

Run:
```bash
cd /home/ubuntu/Public/djy-pd10-proj
source env.sh
"$PYMPL_PY" -m py_compile bin/binder_prepare.py bin/binder_rfd4_summary.py bin/binder_af3_qc.py \
  bin/binder_rosetta.py bin/binder_rank.py bin/binder_pymol_sessions.py \
  bin/binder_localfold_msa_stats.py bin/binder_round_archive.py
"$PYMPL_PY" -m unittest discover -s binder/tests -p 'test_binder_pipeline.py' -v
test -s binder/rounds/accumulated_panel.tsv && test -s binder/rounds/accumulated_panel.fasta
test -s binder/rounds/rounds_status.tsv
du -sh binder/rounds/*
git status --short --branch | head -30
```
Expected: compile OK; all tests PASS (including archive tests); accumulated panel/FASTA and round status non-empty; only intended round deliverables tracked; unrelated TCR/`papers/`/`.gitignore` changes untouched. Report branch name, rounds run, Tier A/B counts, good-binder dossier paths, cleanup size/results, and limitations (computational only; WT primary off-target; MSA API/privacy; PAE calibration).
