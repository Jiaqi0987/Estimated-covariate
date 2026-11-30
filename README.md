# Regression with estimated covariates

Replication code for the JRSS-B manuscript: estimators, simulations, NLSY97
application analysis and figures. Run commands from this directory.

## Organization

| File or folder | Purpose |
|---|---|
| `run_simulation.R` | Run one simulation configuration |
| `data_analysis.R` | Prepare application inputs or fit effect curves |
| `process_simulation_outputs.R` | Generate simulation figures |
| `process_application_outputs.R` | Generate application effect and nuisance-loss figures |
| `src/` | Estimators, simulation functions, tuning helpers, plotting functions and checks |



## Simulations

```sh
# Accuracy: one configuration, 500 replications
Rscript run_simulation.R --mode cv_only --setting 1 --g_type linear \
  --n 2500 --n_tr 2500 --nsim 500 --bandwidth cv --outdir results_cv_ntr2500

# Coverage/interval length: 50 pilot + 500 final replications
Rscript run_simulation.R --mode pilot_fixed --setting 1 --g_type linear \
  --n 2500 --n_tr 2500 --nsim_pilot 50 --nsim 500 --outdir results

# Complete paper grid: M1–M3, null/linear, ntr=2500/10000 for inference
bash src/run_paper_simulations.sh
```

Slurm alternative: `mkdir -p logs`, then `sbatch src/submit_simulation.sbatch`
for the 12 pilot/fixed runs and
`MODE=cv_only sbatch --array=1-6 src/submit_simulation.sbatch` for accuracy.
Configure the R module for your cluster. `SLURM_CPUS_PER_TASK` controls workers.
Default final seeds are 100001–100500; pilot seeds are 1–50. New results record
session information and source checksums. Full-study runtime has not been benchmarked.

## NLSY97 application

The data source is the **National Longitudinal Survey of Youth 1997 (NLSY97)**,
U.S. Bureau of Labor Statistics. 

Set `data_file`, `results_dir`, `figures_dir` and `num_cores` at the top of
`data_analysis.R`, then run:

```sh
Rscript data_analysis.R
```

The full analysis code is in `data_analysis.R`; reusable tuning and plotting
functions are in `src/application_helpers.R`. The complete figure code is in
`process_application_outputs.R` and `process_simulation_outputs.R`.

This runs preparation, nuisance training, effect estimation and both application
figures in sequence. The input is the prepared Stata subset with `unempprop`,
`compcoll25` and the covariates listed in `data_analysis.R`. Intermediate
participant-level files stay in `results/application/`; figures go to `figures/`.
Use a new results directory for a new training run to preserve previous estimates.



## Figures

```sh
# All simulation figures (or select main, coverage, ci)
Rscript process_simulation_outputs.R all

# Application effect curves
Rscript process_application_outputs.R application /local/application_results.rds /local/figures

# Supplemental nuisance-loss figure
Rscript process_application_outputs.R nuisance /local/prepared/application.rds \
  /local/prepared/nuisances.rds /local/cv_nuisance_losses.pdf
```

Simulation inputs default to `results_cv_ntr2500/` and `results/`; outputs default
to `figures/`. Override them with `CV_RESULT_DIR`, `FIXED_RESULT_DIR` and `OUT_DIR`.
Scripts require 500 final replications and 50 pilot replications for inference.
Use one intended result file per configuration and a fresh output directory
when changing a DGP. Selection manifests are written with the figures.

| Figure files | Command | Implementation |
|---|---|---|
| `main_setting{1,2,3}_{linear,null}_ntr2500.pdf` | `process_simulation_outputs.R main` | `process_simulation_outputs.R` |
| `main_setting1_linear_ntr2500_upper.pdf`, `_lower.pdf` | `process_simulation_outputs.R main` | `process_simulation_outputs.R` |
| `coverage_smoothing_target_setting{1,2,3}_{linear,null}.pdf` | `process_simulation_outputs.R coverage` | `process_simulation_outputs.R` |
| `ci_length_setting{1,2,3}_{linear,null}_ntr2500.pdf` | `process_simulation_outputs.R ci` | `process_simulation_outputs.R` |
| `application_plot.pdf` | `process_application_outputs.R application` | `process_application_outputs.R` |
| `cv_nuisance_losses.pdf` | `process_application_outputs.R nuisance` | `process_application_outputs.R` |

M1/linear figures are used in the main manuscript; remaining simulation settings
are in the supplement. Figure numbering may change when the first figure is split.
PDFs are the submission files; PNGs are previews. Captions belong in the manuscript.
The existing palette, estimator labels and no-polynomial panel selection are retained.

