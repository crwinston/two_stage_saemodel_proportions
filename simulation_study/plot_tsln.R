library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript simulation_study/plot_tsln.R <TSLN output directory>")
}

directory <- args[1]
paths <- list.files(directory, "^survey-[[:digit:]]+[.]rds$", full.names = TRUE)
if (!length(paths)) stop("No completed TSLN surveys in ", directory)

results <- lapply(paths, readRDS)
estimates <- results[[1]]$estimates
estimates <- estimates[order(estimates$prop, estimates$area), ]
estimates$rank <- seq_len(nrow(estimates))
estimates$group <- ifelse(estimates$missing, "Unsampled", "Sampled")

area_plot <- ggplot(estimates, aes(rank, s2LN.median)) +
  geom_linerange(aes(ymin = s2LN.lower, ymax = s2LN.upper, colour = group),
                 alpha = 0.55) +
  geom_point(aes(colour = group), size = 1.2) +
  geom_point(aes(y = prop, shape = "True proportion"), size = 1.4) +
  scale_colour_manual(values = c(Sampled = "#007278", Unsampled = "#A14B21")) +
  scale_shape_manual(values = c("True proportion" = 4)) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(title = "TSLN estimates and 95% credible intervals",
       subtitle = paste0("Survey ", results[[1]]$survey, " (areas ordered by true proportion)"),
       x = "Area rank", y = "Proportion", colour = NULL, shape = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

metrics <- do.call(rbind, lapply(results, function(result) {
  transform(result$metrics, survey = result$survey)
}))
metrics$group <- ifelse(metrics$missing, "Unsampled", "Sampled")
metric_columns <- c(MRRMSE = "Mean relative RMSE", MARB = "Mean absolute relative bias",
                    coverage = "95% interval coverage")
series <- do.call(rbind, lapply(names(metric_columns), function(column) {
  data.frame(survey = metrics$survey, group = metrics$group,
             metric = unname(metric_columns[column]), value = metrics[[column]])
}))
reference <- data.frame(metric = "95% interval coverage", value = 0.95)
metric_plot <- ggplot(series, aes(survey, value, colour = group)) +
  geom_hline(data = reference, aes(yintercept = value),
             linetype = "dashed", colour = "grey50") +
  geom_point(position = position_dodge(width = 0.26), size = 2) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_x_continuous(breaks = if (nrow(metrics) <= 20L) unique(metrics$survey)
                     else scales::breaks_width(ceiling(max(metrics$survey) / 8))) +
  scale_y_continuous(labels = scales::label_percent()) +
  scale_colour_manual(values = c(Sampled = "#007278", Unsampled = "#A14B21")) +
  labs(title = "TSLN performance by survey", x = "Survey", y = NULL, colour = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(directory, "tsln-areas.png"), area_plot, width = 10, height = 5, dpi = 180)
ggsave(file.path(directory, "tsln-metrics.png"), metric_plot, width = 10, height = 4, dpi = 180)
