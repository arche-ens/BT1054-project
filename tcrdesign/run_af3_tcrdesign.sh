#!/bin/bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
run_af3_job() {
  local j tag
  j=$(realpath "$1")
  tag=$(basename "$j" .json)
  if [ -e "$P/tcrdesign/af3/out/$tag" ]; then echo "output directory exists: $P/tcrdesign/af3/out/$tag" >&2; return 1; fi
  ( cd "$AF3_HOME"
    export PATH="$AF3_HOME/hmmer/bin:$PATH"
    export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
    export XLA_PYTHON_CLIENT_PREALLOCATE=true
    export XLA_CLIENT_MEM_FRACTION=0.95
    "$AF3_PY" run_alphafold.py --json_path="$j" --model_dir="$AF3_MODEL_DIR" --db_dir="$AF3_DB_DIR" --output_dir="$P/tcrdesign/af3/out/$tag" --max_template_date="9999-01-01" --run_data_pipeline=False --num_diffusion_samples=1 )
}
# wait for parent_WT foreground job to finish
while pgrep -f "run_alphafold.py.*parent_WT.json" >/dev/null; do sleep 20; done
echo "queue start $(date)"
for tag in denovo1 denovo2 denovo3; do
  for st in MT WT; do
    echo "start ${tag}_${st} $(date)"
    run_af3_job "tcrdesign/af3/in/${tag}_${st}.json" > "$P/tcrdesign/logs/${tag}_${st}.af3.log" 2>&1
    echo "done ${tag}_${st} rc=$? $(date)"
  done
done
echo "queue complete $(date)"
