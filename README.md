# A Two-Stage Bayesian Small Area Estimation Approach for Proportions

This repository contains `R` and `stan` code for the analyses described in the manuscript "A Two-Stage Bayesian Small Area Estimation Approach for Proportions" by James Hogg, Jessica Cameron, Susanna Cramb, Peter Baade, and Kerrie Mengersen. The published article is available [here](https://onlinelibrary.wiley.com/doi/full/10.1111/insr.12572). 

## Simulation Study

In the `simulation_study` folder is the code to reproduce the simulation study. Note that the code was run using a HPC system at the Queensland University of Technology. The `figures_tables.R` is used to reproduce the tables and figures in the paper from the results found [here](https://drive.google.com/file/d/1_KBia2SH6IpqBiHLqDffwUaIKQieBDx5/view?usp=sharing). Please contact the corresponding author for details on how to use the simulation study code. 

### Group project setup for TSLN

This workflow fits the two-stage logistic-normal model (TSLN) to synthetic survey data. See [WORKFLOW.md](WORKFLOW.md) for what each file does.

#### 1. Install R and the dependencies

- Install R. The Windows run was verified with R 4.6.2. [Download R](https://cran.r-project.org/)
- Install a C++ toolchain for compiling Stan models. On Windows with R 4.6, use Rtools45. On macOS, install the Xcode Command Line Tools with `xcode-select --install`. On Linux, install `make` and a C++ compiler using your distribution's package manager. [Rtools](https://cran.r-project.org/bin/windows/Rtools/) · [RStan setup](https://mc-stan.org/rstan/)
- In the **R console**, install the packages below. Use your personal library if prompted. `tidyverse` includes `ggplot2`, used for plotting. JAGS and the VS Code R language server are optional for this workflow.

```r
install.packages(c("tidyverse", "rstan", "tidybayes", "loo"),
                 repos = "https://cloud.r-project.org")
```

Open a terminal in the repository root, the folder containing this README. Run `Rscript --version` to check your terminal can find R. If Windows cannot find it, use its full path. In PowerShell, the equivalent of `Rscript …` for the verified installation is `& 'C:/Program Files/R/R-4.6.2/bin/Rscript.exe' …`. Adjust the version in the path if your installation differs.

#### 2. Get one scenario's survey data

The repository ignores `data/`. A fresh clone needs you to generate or copy in the survey files.

**Use a shared survey file.** Create `simulation_study/r_src/data/` and put the shared `1I.rds` there. Continue to step 3.

**Generate your own survey.** Open [createData.R](simulation_study/createData.R) and make these changes for a quick first run:

| Find | Change to |
| --- | --- |
| `wd <- "C:/r_proj/..."` | `wd <- "simulation_study/r_src/"` (keep the trailing slash) |
| `nu_reps <- 10` | `nu_reps <- 1` for one survey per scenario |
| The outer loop over all six scenario IDs | `for (scen in "1I") {` to generate only `1I` |

Create `simulation_study/r_src/data/` before generating data. From the repository root, run:

```sh
Rscript simulation_study/createData.R
```

The script writes `simulation_study/r_src/data/1I.rds`. Re-running the generator for the same scenario path overwrites that input. To add scenarios, change the outer loop to the IDs you want, or use `sim_grid$scenario` for all six. To add surveys per scenario, increase `nu_reps`. Keep `sim_grid` and the model settings as supplied when following the paper's design. Use a new results directory when fitting a regenerated input.

#### 3. Fit TSLN

```sh
Rscript simulation_study/r_src/run_tsln.R simulation_study/r_src/data/1I.rds simulation_study/r_src/data/tsln-1I
```

The first argument is the survey list. The second is the results directory, which the runner creates. For another scenario, change both paths, for example to `data/3I.rds` and `data/tsln-3I` under `simulation_study/r_src/`.

The run compiles both Stan models and uses four chains, 4,000 iterations per chain, and 2,000 warmup iterations per chain. Allow several minutes per survey, plus compilation. Each completed survey produces a `survey-0001.rds`-style checkpoint. Rerun the same command with the same input and output directory to skip completed surveys and retry an interrupted survey. The runner stops if a survey fails its convergence checks eight times.

#### Run all six scenarios on Windows

To run all six TSLN scenarios on Windows, open PowerShell in the repository
root and run:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File simulation_study/run_all_tsln.ps1
```

The runner defaults to 10 surveys per scenario and two concurrent survey
workers, with four Stan chains per survey. It generates missing inputs and
saves checkpoints, plots, and worker logs under
`simulation_study/r_src/data/tsln-all-10/`. Repeat the command to resume.
Use `-Repetitions 30` for a separate 30-survey run, `-Workers 1` for
sequential fitting, or `-Scenario 3I` to run a single scenario.

#### 4. Make plots and inspect results

```sh
Rscript simulation_study/plot_tsln.R simulation_study/r_src/data/tsln-1I
```

- `tsln-areas.png` shows final TSLN estimates, 95% credible intervals, and the known true values for the first completed survey.
- `tsln-metrics.png` shows relative RMSE, absolute relative bias, and coverage across completed surveys, split by sampled and unsampled areas.
- Each checkpoint contains `metrics`, `estimates`, `draws`, `coefficients`, and `diagnostics`.

From R with the repository root as the working directory:

```r
fit <- readRDS("simulation_study/r_src/data/tsln-1I/survey-0001.rds")
fit$metrics
head(fit$estimates[c("area", "missing", "prop", "s1LN.median", "s2LN.median")])
```

#### Compare coverage with the paper

After scenarios `1I`, `3I`, and `5I` finish, run this from the repository root in PowerShell:

```powershell
& 'C:/Program Files/R/R-4.6.2/bin/Rscript.exe' simulation_study/plot_tsln_coverage.R
```

The script writes `simulation_study/r_src/data/tsln-all-10/tsln-coverage-comparison.png`.
The grouped bars compare coverage for balanced, rare, and common outcomes
with the published TSLN values in [Table 5](https://doi.org/10.1111/insr.12572).
The panels show sampled and unsampled areas separately, and the dashed line
marks 95% coverage. For a run in a different directory, pass that directory
as the first argument to the R script.

#### Windows compiler troubleshooting

If Stan cannot find `make` or `g++`, check that Rtools is installed for your R version and restart your terminal. If compilation fails with a C++ standard error or `too many sections`, use the tested [Windows Makevars file](simulation_study/Makevars.win). From the repository root, run this in the same PowerShell session before repeating the fit command:

```powershell
$env:R_MAKEVARS_USER = (Resolve-Path 'simulation_study/Makevars.win').Path
```

If you also need the full path to R, set both variables at once from the
repository root in PowerShell:

```powershell
. ./simulation_study/setup-r.ps1
& $Rscript --version
```

The leading dot and space load the settings into your current terminal.
Use `& $Rscript` in place of `Rscript` in the terminal commands above.
Run the setup script once in each new terminal that needs these settings.
If PowerShell says script execution is disabled, run
`Set-ExecutionPolicy -Scope Process -ExecutionPolicy RemoteSigned` in that
terminal before loading the setup script. This setting lasts for that session.

## Case Study

In the `case_study` folder is the code to reproduce the case study plots using the model results found [here](https://drive.google.com/file/d/1_KBia2SH6IpqBiHLqDffwUaIKQieBDx5/view?usp=sharing). The unit record National Health Survey data cannot be released. The `summary_fit.R` file is used to summarize the raw posterior draws from the model fits. `figures_tables.R` is used to create the plots and tables. Note that `functions_ALL.R` includes many user-written functions required to reproduce the case study plots. 



