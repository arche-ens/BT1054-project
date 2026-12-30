#!/usr/bin/env bash
# Guarded sequential LocalFold cf-af3 MSA-search runner.
# Usage: bash binder/run_localfold_binder.sh <job.json> [<job.json> ...]
set -euo pipefail
P="/home/ubuntu/Public/djy-pd10-proj"
source "$P/env.sh"
CF="${LOCALFOLD_CF:-/home/ubuntu/Code/localfold/cuda/cf-af3}"
WEIGHTS="${LOCALFOLD_WEIGHTS:-/home/ubuntu/Code/localfold/test/weights}"
OUT_ROOT="${LOCALFOLD_OUT_ROOT:-$P/binder/localfold/out}"
LOG_DIR="${LOCALFOLD_LOG_DIR:-$P/binder/localfold/logs}"
MSA_SERVER="${LOCALFOLD_MSA_SERVER:-}"
SEARCH="${LOCALFOLD_SEARCH:-1}"
mkdir -p "$OUT_ROOT" "$LOG_DIR"
MANIFEST="$OUT_ROOT/run_manifest.tsv"
if [ ! -s "$MANIFEST" ]; then
  printf 'timestamp_utc\ttag\tstatus\twall_seconds\ta3m_bytes\ta3m_sha256\tlog_path\n' > "$MANIFEST"
fi
complete() {
  local d="$1"
  [ -f "$d/fold.pdb" ] && [ -f "$d/fold_summary_confidences.json" ] && [ -f "$d/fold_confidences.json" ] || return 1
  if [ "$SEARCH" = "1" ]; then [ -s "$d/fold.a3m" ] || return 1; fi
  compgen -G "$d/fold_seed*_sample*.pdb" >/dev/null || compgen -G "$d/fold_seed*_sample*.cif" >/dev/null || return 1
  return 0
}
record() {
  local tag="$1" status="$2" wall="$3" log="$4" a3m="$5"
  local ts bytes sha
  ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
  if [ -f "$a3m" ]; then bytes=$(stat -c %s "$a3m"); sha=$(sha256sum "$a3m" | awk '{print $1}'); else bytes=0; sha=NA; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ts" "$tag" "$status" "$wall" "$bytes" "$sha" "$log" >> "$MANIFEST"
}
failed=0
for job in "$@"; do
  if [ ! -f "$job" ]; then
    echo "ERROR missing job JSON: $job" >&2
    failed=1
    continue
  fi
  job=$(readlink -f "$job")
  tag=$(basename "$job" .json)
  outdir="$OUT_ROOT/$tag"
  log="$LOG_DIR/$tag.log"
  if [ -e "$outdir" ]; then
    if complete "$outdir"; then
      echo "SKIP $tag"
      record "$tag" skipped 0 "$log" "$outdir/fold.a3m"
      continue
    else
      echo "ERROR incomplete existing output directory: $outdir" >&2
      exit 1
    fi
  fi
  mkdir -p "$outdir"
  attempt=1
  status=failed
  wall=0
  while [ "$attempt" -le 2 ]; do
    start=$(date +%s)
    args=(--job="$job" --weights-dir="$WEIGHTS" --accept-model-terms=alphafold3 --out="$outdir/fold.pdb")
    if [ "$SEARCH" = "1" ]; then args+=(--search); fi
    if [ -n "$MSA_SERVER" ]; then args+=(--msa-server="$MSA_SERVER"); fi
    if "$CF" "${args[@]}" > "$log" 2>&1 && complete "$outdir"; then
      status=ok
      wall=$(( $(date +%s) - start ))
      break
    fi
    wall=$(( $(date +%s) - start ))
    if [ "$attempt" -eq 1 ] && [ ! -f "$outdir/fold.pdb" ]; then
      echo "RETRY $tag after failed attempt (log: $log)" >&2
      sleep 30
    else
      break
    fi
    attempt=$((attempt + 1))
  done
  record "$tag" "$status" "$wall" "$log" "$outdir/fold.a3m"
  if [ "$status" = "ok" ]; then
    echo "OK $tag (${wall}s)"
  else
    echo "FAILED $tag (see $log)" >&2
    failed=1
  fi
done
exit "$failed"
