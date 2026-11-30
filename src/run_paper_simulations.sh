#!/usr/bin/env bash
# Run from repository root. Full study: 6 CV runs + 12 pilot/fixed runs.
set -euo pipefail
for setting in 1 2 3; do
  for g in null linear; do
    Rscript run_simulation.R --mode cv_only --setting "$setting" --g_type "$g" \
      --n 2500 --n_tr 2500 --nsim 500 --bandwidth cv --outdir results_cv_ntr2500
    for ntr in 2500 10000; do
      Rscript run_simulation.R --mode pilot_fixed --setting "$setting" --g_type "$g" \
        --n 2500 --n_tr "$ntr" --nsim_pilot 50 --nsim 500 --outdir results
    done
  done
done
