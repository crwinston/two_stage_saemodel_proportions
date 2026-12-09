library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
  stop("Usage: Rscript simulation_study/plot_tsln_coverage.R [run-directory] [output.png]")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
study <- dirname(normalizePath(script, mustWork = TRUE))
run <- if (length(args)) args[1] else file.path(study, "r_src", "data", "tsln-all-10")
output <- if (length(args) == 2L) args[2] else file.path(run, "tsln-coverage-comparison.png")

# Published TSLN coverage for Sc1, Sc3, and Sc5 in Table 5.
# https://doi.org/10.1111/insr.12572
scenarios <- c("1I", "3I", "5I")
labels <- c("Balanced (1I)", "Rare (3I)", "Common (5I)")
groups <- c("Sampled areas", "Unsampled areas")
published <- data.frame(
  scenario = rep(labels, each = 2),
  group = rep(groups, 3),
  coverage = c(0.94, 0.95, 0.86, 0.88, 0.98, 0.99),
  source = "Published Study"
)

read_coverage <- function(id, label) {
  directory <- file.path(run, id)
  input <- file.path(directory, paste0(id, ".rds"))
  if (!file.exists(input)) stop("Missing survey input for ", id, ": ", input)
  repetitions <- length(readRDS(input))
  if (repetitions < 1L) stop("No surveys in ", input)
  paths <- file.path(directory, "results", sprintf("survey-%04d.rds", seq_len(repetitions)))
  if (!all(file.exists(paths))) {
    stop(id, " has ", sum(file.exists(paths)), " of ", repetitions, " completed surveys")
  }
  areas <- do.call(rbind, lapply(paths, function(path) readRDS(path)$estimates))
  covered <- with(areas, prop > s2LN.lower & prop < s2LN.upper)
  coverage <- c(mean(covered[!areas$missing], na.rm = TRUE),
                mean(covered[areas$missing], na.rm = TRUE))
  if (any(!is.finite(coverage))) stop("Missing area coverage for ", id)
  data.frame(scenario = label, group = groups, coverage = coverage,
             source = "Our Simulation", repetitions = repetitions)
}

observed <- do.call(rbind, Map(read_coverage, scenarios, labels))
counts <- unique(observed$repetitions)
sample_note <- if (length(counts) == 1L) {
  paste(counts, "surveys per scenario")
} else {
  paste(paste0(scenarios, " (", observed$repetitions[c(1, 3, 5)], ")"), collapse = ", ")
}
comparison <- rbind(observed[names(published)], published)
comparison$scenario <- factor(comparison$scenario, levels = labels)
comparison$group <- factor(comparison$group, levels = groups)
comparison$source <- factor(comparison$source, levels = c("Our Simulation", "Published Study"))

dodge <- position_dodge(width = 0.76)
chart <- ggplot(comparison, aes(scenario, coverage, fill = source)) +
  geom_col(position = dodge, width = 0.68) +
  geom_hline(yintercept = 0.95, colour = "#263341", linetype = "dashed") +
  geom_text(aes(label = scales::percent(coverage, accuracy = 0.1)),
            position = dodge, vjust = -0.6, size = 3.6, show.legend = FALSE) +
  facet_wrap(~ group) +
  scale_fill_manual(values = c("Our Simulation" = "#087F83", "Published Study" = "#77869B")) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::label_percent(),
                     limits = c(0, 1.06), expand = expansion(mult = 0)) +
  labs(title = "TSLN Coverage in Our Simulation and the Published Study",
       subtitle = paste0("Our Run: ", sample_note, "  |  Published Study: 500 surveys per scenario"),
       x = NULL, y = "95% Credible Interval Coverage", fill = NULL,
       caption = "Dashed line: 95% target. Published values: Hogg et al., Table 5.") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"))

ggsave(output, chart, width = 10, height = 5, dpi = 240, bg = "white")
message("Saved ", output)
