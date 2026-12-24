#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
variants=("$@")
if (( ${#variants[@]} == 0 )); then variants=(PRIMARY FEED_DETECTION FEED_RATE); fi
for variant in "${variants[@]}"; do
  for scope in KNOWN ALL_RESOLVED; do
    MODEL_VARIANT="$variant" PPC_SCOPE="$scope" N_PPC=1000 PPC_CORES=3 Rscript 63_Coauthor_PPC.R >"logs/coauthor_ppc_${variant,,}_${scope,,}.log" 2>&1
  done
done
