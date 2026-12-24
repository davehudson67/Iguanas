#!/usr/bin/env bash
# Run from the Iguanas checkout; max three MCMC chains at once.
# Default sequence: all six targeted extensions. Optional variants explicitly named.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# Ensure production runs cannot accidentally inherit short smoke settings.
unset NITER NBURN THIN SMOKE_ONLY AUDIT_ONLY
mkdir -p ModelRuns
exec 9>ModelRuns/.coauthor_followups.lock
flock -n 9 || { echo "Another follow-up launcher holds the lock"; exit 1; }
Rscript 59_Test_Coauthor_Distribution.R >logs/coauthor_distribution_test.log 2>&1
MODEL_VARIANT=AUDIT Rscript 61_Model_Coauthor_LONG_1CHAIN.R >logs/coauthor_coverage.log 2>&1
if [[ "${1:-}" == audit ]]; then exit 0; fi
variants=("$@")
if (( ${#variants[@]} == 0 )); then variants=(NO_MNA FEED_DETECTION FEED_RATE FEED_SEX TAXON AGE_SITE); fi
for variant in "${variants[@]}"; do
  case "$variant" in NO_MNA|FEED_DETECTION|FEED_RATE|FEED_SEX|TAXON|AGE_SITE|FEED_RATE_DETECTION|TAXON_SEX) ;; *) echo "Unknown variant $variant"; exit 1;; esac
  echo "===== $variant ====="
  out="ModelRuns/Coauthor_${variant}_LONG"
  mkdir -p "$out"
  # First time a variant is run, compile and run a short smoke chain (never saved).
  if [[ ! -s "$out/Model_Coauthor_${variant}_LONG_CHAIN1.rds" && ! -s "$out/Model_Coauthor_${variant}_LONG_CHAIN2.rds" && ! -s "$out/Model_Coauthor_${variant}_LONG_CHAIN3.rds" ]]; then
    MODEL_VARIANT="$variant" CHAIN_ID=1 SMOKE_ONLY=1 NITER=50 NBURN=10 THIN=2 Rscript 61_Model_Coauthor_LONG_1CHAIN.R >"logs/coauthor_${variant,,}_smoke.log" 2>&1
    grep -q "SMOKE COMPLETE" "logs/coauthor_${variant,,}_smoke.log"
  fi
  pids=()
  for chain in 1 2 3; do
    f="$out/Model_Coauthor_${variant}_LONG_CHAIN${chain}.rds"
    if [[ -s "$f" ]]; then echo "Retaining $f"; continue; fi
    MODEL_VARIANT="$variant" CHAIN_ID="$chain" Rscript 61_Model_Coauthor_LONG_1CHAIN.R >"logs/coauthor_${variant,,}_chain${chain}.log" 2>&1 &
    pids+=("$!")
  done
  failed=0
  for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
  if (( failed )); then echo "$variant: chain failure, see logs; stopping before next variant"; exit 1; fi
  MODEL_VARIANT="$variant" Rscript 62_Combine_Coauthor_LONG.R >"logs/coauthor_${variant,,}_combine.log" 2>&1
  echo "$variant complete"
done
echo "ALL REQUESTED MODEL FITS COMPLETE."
