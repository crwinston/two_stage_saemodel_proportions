library(tidyverse)
library(rstan)
library(tidybayes)
library(loo)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 4L)) {
  stop("Usage: Rscript simulation_study/r_src/run_tsln.R <survey-list.rds> <output-directory> [worker-index worker-count]")
}

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
src <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
source(file.path(src, "functions.R"))
stage1 <- parse(file.path(src, "s1LN_modelrun.R"))
stage2 <- parse(file.path(src, "s2LN_modelrun.R"))

input <- normalizePath(args[1], mustWork = TRUE)
surveys <- readRDS(input)
stopifnot(is.list(surveys), length(surveys) > 0L)
input_hash <- unname(tools::md5sum(input))
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(out))

# Match master.R's TSLN sampling settings.
n.iter <- 4000L
n.warm <- 2000L
n.ch <- 4L
options(mc.cores = getOption("mc.cores", n.ch))
prop_draws <- 0.5

paths <- file.path(out, sprintf("survey-%04d.rds", seq_along(surveys)))
assigned <- rep(TRUE, length(paths))
if (length(args) == 4L) {
  worker <- suppressWarnings(as.integer(args[3:4]))
  if (anyNA(worker) || !all(grepl("^[1-9][0-9]*$", args[3:4])) || worker[1] > worker[2]) {
    stop("Worker index and count must be positive integers, with index <= count")
  }
  assigned <- (seq_along(paths) - 1L) %% worker[2] == worker[1] - 1L
}
pending <- assigned & !file.exists(paths)
for (index in which(assigned & !pending)) {
  saved <- readRDS(paths[index])
  if (!identical(saved$input_hash, input_hash) || !identical(saved$survey, index)) {
    stop("Checkpoint does not match the input: ", paths[index])
  }
  message("Skipping completed survey ", index)
}

if (any(pending)) {
  s1LN_comp <- stan_model(file = file.path(src, "modelcode", "s1LN_stan.stan"), auto_write = FALSE)
  NORM_comp <- stan_model(file = file.path(src, "modelcode", "NORM_stan.stan"), auto_write = FALSE)
}

fit_survey <- function(ss_list, index) {
  # The stage scripts index their results by JaS within this survey.
  JaS <- 1L
  ar <- list(s1LN = list(), s2LN = list())
  mpl <- list(s1LN = list(), s2LN = list())
  s1LN_convergence <- s2LN_convergence <- numeric()
  set.seed(44000L + index)
  for (attempt in seq_len(8L)) {
    message("Survey ", index, ", attempt ", attempt)
    eval(stage1)
    eval(stage2)

    estimates <- ss_list$true_prop |>
      left_join(s1LN_measures, by = "ps_area") |>
      left_join(s2LN_measures, by = "ps_area")
    metrics <- estimates |>
      group_by(missing) |>
      summarise(
        areas = n(),
        MRRMSE = mean(s2LN_RRMSE),
        MARB = mean(s2LN_ARB),
        coverage = mean(prop > s2LN.lower & prop < s2LN.upper),
        median_interval_width = median(s2LN_ci_size),
        .groups = "drop"
      )
    return(list(
      input_hash = input_hash,
      survey = index,
      attempts = attempt,
      metrics = metrics,
      estimates = estimates,
      draws = lapply(ar, `[[`, JaS),
      coefficients = lapply(mpl, `[[`, JaS),
      diagnostics = list(stage1 = s1LN_c, stage2 = s2LN_c,
                         divergences = c(stage1 = s1LN_div, stage2 = s2LN_div),
                         stage1_loo = s1LN_loo)
    ))
  }
  stop("TSLN failed convergence after eight attempts for survey ", index)
}

for (index in which(pending)) {
  result <- fit_survey(surveys[[index]], index)
  temporary <- tempfile(tmpdir = out, fileext = ".rds")
  saveRDS(result, temporary)
  if (!file.rename(temporary, paths[index])) {
    stop("Could not publish checkpoint: ", paths[index])
  }
  message("Saved ", paths[index])
}
