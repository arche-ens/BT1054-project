#!/usr/bin/env bash
# Guarded sequential AF3 runner for p53 Y220D binder co-folding.
set -euo pipefail
if [ "$#" -lt 1 ]; then
  echo "Usage: bash binder/run_af3_binder.sh <input.json> [<input.json> ...]" >&2
  exit 2
fi
source /home/ubuntu/Public/djy-pd10-proj/env.sh
P="${P:-/home/ubuntu/Public/djy-pd10-proj}"
OUT_ROOT="${AF3_OUT_ROOT:-$P/binder/af3/out}"
LOG_DIR="${AF3_LOG_DIR:-$P/binder/logs}"
mkdir -p "$OUT_ROOT" "$LOG_DIR"
for j in "$@"; do
  json_path=$(realpath "$j")
  if [ ! -f "$json_path" ]; then
    echo "ERROR: missing AF3 input JSON: $j" >&2
    exit 1
  fi
  tag=$(basename "$json_path" .json)
  outdir="$OUT_ROOT/$tag"
  if [ -e "$outdir" ]; then
    echo "ERROR: refusing to overwrite existing output directory: $outdir" >&2
    exit 1
  fi
  log="$LOG_DIR/${tag}.af3.log"
  echo "AF3 START $tag $(date -Iseconds)"
  (
    cd "$AF3_HOME"
    export PATH="$AF3_HOME/hmmer/bin:$PATH"
    export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
    export XLA_PYTHON_CLIENT_PREALLOCATE=true
    export XLA_CLIENT_MEM_FRACTION=0.95
    "$AF3_PY" run_alphafold.py \
      --json_path="$json_path" \
      --model_dir="$AF3_MODEL_DIR" \
      --db_dir="$AF3_DB_DIR" \
      --output_dir="$outdir" \
      --max_template_date=9999-01-01 \
      --run_data_pipeline=False \
      --num_diffusion_samples=1
  ) > "$log" 2>&1
  rc=$?
  if [ "$rc" -ne 0 ]; then
    echo "AF3 FAILED $tag rc=$rc log=$log" >&2
    exit "$rc"
  fi
  echo "AF3 DONE $tag $(date -Iseconds)"
done
