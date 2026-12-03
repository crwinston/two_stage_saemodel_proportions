# A Two-Stage Bayesian Small Area Estimation Approach for Proportions

This repository contains `R` and `stan` code for the analyses described in the manuscript "A Two-Stage Bayesian Small Area Estimation Approach for Proportions" by James Hogg, Jessica Cameron, Susanna Cramb, Peter Baade, and Kerrie Mengersen. The published article is available [here](https://onlinelibrary.wiley.com/doi/full/10.1111/insr.12572). 

## Simulation Study

In the `simulation_study` folder is the code to reproduce the simulation study. Note that the code was run using a HPC system at the Queensland University of Technology. The `figures_tables.R` is used to reproduce the tables and figures in the paper from the results found [here](https://drive.google.com/file/d/1_KBia2SH6IpqBiHLqDffwUaIKQieBDx5/view?usp=sharing). Please contact the corresponding author for details on how to use the simulation study code. 

### Run only the two-stage logistic-normal model

From the repository root, pass a scenario survey list produced by `createData.R`
and a directory for the results:

```sh
Rscript simulation_study/r_src/run_tsln.R simulation_study/r_src/data/1I.rds simulation_study/r_src/data/tsln-1I
```

This requires `tidyverse`, `rstan`, `tidybayes`, `loo`, and a working Stan
C++ toolchain. The runner uses the original stage scripts and saves one RDS
checkpoint per survey with both stages' estimates, draws, and diagnostics.
The `metrics` entry reports stage-two error, bias, interval width, and coverage
for sampled and unsampled areas. Rerun the same command to resume. The runner
skips completed surveys and reports an error after eight unsuccessful convergence
attempts on a survey.

Plot the completed checkpoints in that output directory with `ggplot2`:

```sh
Rscript simulation_study/plot_tsln.R simulation_study/r_src/data/tsln-1I
```

`tsln-areas.png` shows the first completed survey's estimated and true area proportions.
`tsln-metrics.png` compares error, bias, and coverage across all completed
surveys in the directory, grouped by sampling status.

## Case Study

In the `case_study` folder is the code to reproduce the case study plots using the model results found [here](https://drive.google.com/file/d/1_KBia2SH6IpqBiHLqDffwUaIKQieBDx5/view?usp=sharing). The unit record National Health Survey data cannot be released. The `summary_fit.R` file is used to summarize the raw posterior draws from the model fits. `figures_tables.R` is used to create the plots and tables. Note that `functions_ALL.R` includes many user-written functions required to reproduce the case study plots. 



