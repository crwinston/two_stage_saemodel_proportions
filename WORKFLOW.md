# TSLN simulation workflow

The simulation fixes a synthetic population for each scenario, repeatedly samples from it, then checks how well the two-stage logistic-normal model (TSLN) estimates the known area proportions. See the [README](README.md#group-project-setup-for-tsln) for setup and commands.

```mermaid
flowchart TD
    A["createData.R: scenario settings"] --> B["generateCENSUS.R: fixed synthetic population"]
    B --> C["takeSAMPLE.R: one survey per repetition"]
    C --> D["Scenario survey list, e.g. 1I.rds"]
    D --> E["run_tsln.R calls stage 1"]
    E --> F["Stage 1: pseudo-direct estimates for sampled areas"]
    F --> G["Stage 2: final estimates for all areas"]
    C --> H["Known area proportions"]
    H --> I["Saved survey checkpoint with estimates and metrics"]
    G --> I
    I --> J["plot_tsln.R: area and performance plots"]
```

## 1. Generate the population and samples

| File | Role |
| --- | --- |
| [createData.R](simulation_study/createData.R) | Defines the scenario grid and the number of survey repetitions. For each selected scenario, it generates one fixed population, draws repeated surveys from it, and saves their survey objects as a list in a scenario RDS file. |
| [generateCENSUS.R](simulation_study/r_src/generateCENSUS.R) | Creates a synthetic population of 100 areas. Each person has a binary outcome `y`, a survey-only categorical predictor `x1`, and a census-available individual predictor `x2`. Each area has a predictor `k1`. Counting the outcomes in the full population gives the realized true proportions. |
| [takeSAMPLE.R](simulation_study/r_src/takeSAMPLE.R) | Selects 60 areas and then samples people within them. Selection probabilities depend on the outcome, so it computes and rescales survey weights. It also calculates direct area estimates from weighted observed outcomes and flags which estimates are stable. |

The six scenarios pair three outcome prevalence settings with two levels of predictive strength for `x1`.

| Scenario IDs | Outcome setting | Target probability range | Predictive strength of `x1` |
| --- | --- | --- | --- |
| `1I`, `2I` | Approximately balanced | 0.35–0.65 | Higher, then average |
| `3I`, `4I` | Rare | 0.10–0.40 | Higher, then average |
| `5I`, `6I` | Common | 0.60–0.90 | Higher, then average |

The target probabilities drive the synthetic binary outcomes. The realized proportion is calculated from the generated population and can differ from the target. Every survey within a scenario shares the same realized truth.

A file such as `simulation_study/r_src/data/1I.rds` contains a list of survey objects. Inside each object:

| Field | What it carries forward |
| --- | --- |
| `sample` | Sampled people, their outcomes and predictors, and survey weights |
| `sample_agg` | Respondent counts and weight totals by sampled area |
| `census`, `census_agg` | Synthetic population records and area-level information for all areas |
| `true_prop` | True proportions, direct estimates where available, and `missing`, which flags unsampled areas |
| `SPL`, `direct` | Simulation parameters and direct-estimate details |

`area` is the original area ID. `ps_area` is a survey-specific index that puts sampled areas first in the model arrays. Use `area` to match the same area across different surveys.

## 2. Fit TSLN

[run_tsln.R](simulation_study/r_src/run_tsln.R) reads the scenario survey list, compiles the two Stan models, and runs the stage scripts in order for each pending survey. The R scripts prepare inputs and collect results. The Stan files define the statistical models.

| Stage | R driver and Stan model | What comes out |
| --- | --- | --- |
| 1. Individual-level model | [s1LN_modelrun.R](simulation_study/r_src/s1LN_modelrun.R) and [s1LN_stan.stan](simulation_study/r_src/modelcode/s1LN_stan.stan) | Fits a survey-weighted logistic model to respondents. It averages their predicted probabilities within each sampled area using survey weights. These pseudo-direct estimates and their sampling-variance information pass to stage 2. |
| 2. Area-level model | [s2LN_modelrun.R](simulation_study/r_src/s2LN_modelrun.R) and [NORM_stan.stan](simulation_study/r_src/modelcode/NORM_stan.stan) | Uses a subset of the stage-one draws on the logit scale, their uncertainty, and the area predictor `k1`. The shared model produces final proportions for sampled and unsampled areas. |

[functions.R](simulation_study/r_src/functions.R) supplies helpers shared by data generation and model fitting. For example, `getRRMSE()` and `getARB()` compare posterior draws with known true proportions. The area truth is used to score the estimates after fitting.

## 3. Save, score, and plot

Each completed survey gets a checkpoint such as `survey-0001.rds`. The `estimates` table includes `prop` (truth), `s1LN.median` (the sampled-area estimate), and `s2LN.median` (the final TSLN estimate). It also includes credible interval bounds and area-level errors. The checkpoint holds posterior draws, coefficient summaries, and diagnostic results for both stages.

The `metrics` table has two rows per survey, one for sampled areas and one for unsampled areas.

| Metric | Meaning |
| --- | --- |
| `MRRMSE` | Mean across areas of posterior root mean squared error relative to the true proportion |
| `MARB` | Mean across areas of absolute posterior bias relative to the true proportion |
| `coverage` | Fraction of true area proportions inside their 95% credible intervals |
| `median_interval_width` | Median width of the 95% credible intervals |

[plot_tsln.R](simulation_study/plot_tsln.R) reads the completed checkpoints in one results directory. It writes `tsln-areas.png` for the first completed survey and `tsln-metrics.png` for per-survey error, bias, and coverage. Each scenario gets its own output directory and plot pair. A one-survey run checks the workflow. Repeated surveys show how performance varies.

## Other repository files

- [master.R](simulation_study/r_src/master.R) is the original full comparison runner. It fits TSLN alongside BETA, BIN, ELN, and LOG. [step4.R](simulation_study/r_src/step4.R) collects per-survey results and [step6.R](simulation_study/r_src/step6.R) aggregates repetitions.
- [figures_tables.R](simulation_study/figures_tables.R) in `simulation_study/` uses saved full-comparison results to recreate the paper's tables and figures. The group workflow uses `plot_tsln.R`.
- The `s1LN2` and `s2LN2` files contain alternate model versions. `checkHPCresources.R` relates to the original cluster runs. `case_study/` covers the separate Australian smoking application, and `deprec/` contains older plotting experiments.
