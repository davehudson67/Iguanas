#!/usr/bin/env bash
# Parallel follow-up queue, preserving the existing model and chain files.
# MAX_CHAINS controls the total number of simultaneous R processes in the pool.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs ModelRuns
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset NITER NBURN THIN SMOKE_ONLY AUDIT_ONLY
max_jobs="${MAX_CHAINS:-7}"
[[ "$max_jobs" =~ ^[1-9][0-9]*$ ]] || { echo "MAX_CHAINS must be a positive integer"; exit 1; }
exec 9>ModelRuns/.coauthor_followups.lock
flock -n 9 || { echo "Existing follow-up launcher is active. Do not start a second one."; exit 1; }
variants=("$@")
if (( ${#variants[@]} == 0 )); then
  variants=(FEED_RATE FEED_DETECTION NO_MNA FEED_RATE_DETECTION FEED_SEX TAXON AGE_SITE)
fi
for variant in "${variants[@]}"; do
  case "$variant" in NO_MNA|FEED_DETECTION|FEED_RATE|FEED_SEX|TAXON|AGE_SITE|FEED_RATE_DETECTION|TAXON_SEX|FEED_DETECTION_REFIT|FEED_RATE_DETECTION_REFIT) ;; *) echo "Unknown variant $variant"; exit 1;; esac
done
[[ "$(printf '%s\n' "${variants[@]}" | sort -u | wc -l)" -eq "${#variants[@]}" ]] || { echo "Duplicate variant names"; exit 1; }
Rscript 59_Test_Coauthor_Distribution.R >logs/coauthor_distribution_test.log 2>&1
MODEL_VARIANT=AUDIT Rscript 61_Model_Coauthor_LONG_1CHAIN.R >logs/coauthor_coverage.log 2>&1
declare -a pids=() labels=()
pool_failed=0
poll_pool() {
  local i pid
  local -a remaining_pids=() remaining_labels=()
  for i in "${!pids[@]}"; do
    pid="${pids[i]}"
    if kill -0 "$pid" 2>/dev/null; then
      remaining_pids+=("$pid")
      remaining_labels+=("${labels[i]}")
    else
      if wait "$pid"; then echo "COMPLETE ${labels[i]}"; else
        echo "FAILED ${labels[i]} (see its log)"
        pool_failed=1
      fi
    fi
  done
  pids=("${remaining_pids[@]}")
  labels=("${remaining_labels[@]}")
}
pool_slot() {
  poll_pool
  while (( ${#pids[@]} >= max_jobs && pool_failed == 0 )); do
    sleep 5
    poll_pool
  done
  (( pool_failed == 0 ))
}
pool_drain() {
  while (( ${#pids[@]} > 0 )); do
    sleep 5
    poll_pool
  done
  (( pool_failed == 0 ))
}
# Gate production on successful smoke tests, with the same concurrency cap.
echo "Smoke tests (up to $max_jobs concurrent processes)"
for variant in "${variants[@]}"; do
  out="ModelRuns/Coauthor_${variant}_LONG"
  mkdir -p "$out"
  if [[ -s "$out/Model_Coauthor_${variant}_LONG_CHAIN1.rds" || -s "$out/Model_Coauthor_${variant}_LONG_CHAIN2.rds" || -s "$out/Model_Coauthor_${variant}_LONG_CHAIN3.rds" ]]; then
    echo "Existing production chain found for $variant; retaining it"
    continue
  fi
  if ! pool_slot; then break; fi
  (
    MODEL_VARIANT="$variant" CHAIN_ID=1 SMOKE_ONLY=1 NITER=50 NBURN=10 THIN=2 Rscript 61_Model_Coauthor_LONG_1CHAIN.R &&
    echo "Smoke run completed"
  ) >"logs/coauthor_${variant,,}_smoke.log" 2>&1 &
  pids+=("$!"); labels+=("$variant smoke")
done
pool_drain || { echo "Smoke test failed; no new production chains started"; exit 1; }
echo "Production queue (up to $max_jobs concurrent chains)"
for variant in "${variants[@]}"; do
  out="ModelRuns/Coauthor_${variant}_LONG"
  for chain in 1 2 3; do
    f="$out/Model_Coauthor_${variant}_LONG_CHAIN${chain}.rds"
    if [[ -s "$f" ]]; then echo "Retaining $f"; continue; fi
    if ! pool_slot; then break 2; fi
    echo "START $variant chain $chain"
    MODEL_VARIANT="$variant" CHAIN_ID="$chain" Rscript 61_Model_Coauthor_LONG_1CHAIN.R >"logs/coauthor_${variant,,}_chain${chain}.log" 2>&1 &
    pids+=("$!"); labels+=("$variant chain $chain")
  done
done
pool_drain || { echo "Production chain failure; completed chain files retained"; exit 1; }
for variant in "${variants[@]}"; do
  MODEL_VARIANT="$variant" Rscript 62_Combine_Coauthor_LONG.R >"logs/coauthor_${variant,,}_combine.log" 2>&1
  echo "COMBINED $variant"
done
echo "ALL REQUESTED MODEL FITS COMPLETE."
