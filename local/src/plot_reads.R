#!/usr/bin/env Rscript
# Usage: plot_reads.R <master_kraken_stats.csv> <normalized.png> <percentage.png>
# Unmapped reads of each sample split into human, contaminant, other taxa and unclassified.

library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: plot_reads.R <master_kraken_stats.csv> <normalized.png> <percentage.png>")
df <- read.csv(args[1], colClasses = c(name = "character"))

groups <- data.frame(
  "Unclassified" = df$kraken_unclassified_reads,
  "Human" = df$kraken_human_reads,
  "Assigned to other taxa" = df$kraken_classified_reads - df$kraken_human_reads - df$kraken_contaminant_reads,
  "Contaminant" = df$kraken_contaminant_reads,
  check.names = FALSE
)
stopifnot(all(groups >= 0), all(rowSums(groups) == df$kraken_input_reads))
colours <- c("Unclassified" = "#9e9e9e", "Human" = "#d32f2f", "Assigned to other taxa" = "#4682b4", "Contaminant" = "#fb8c00")

draw <- function(values, label, title, axis, path) {
  data <- data.frame(
    sample = factor(rep(df$name, ncol(values)), levels = df$name),
    group = factor(rep(names(values), each = nrow(values)), levels = names(values)),
    value = unlist(values, use.names = FALSE)
  )
  plot <- ggplot(data, aes(sample, value, fill = group)) +
    geom_col(width = 0.85) +
    scale_fill_manual(values = colours) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.02))) +
    labs(title = title, x = NULL, y = axis, fill = NULL) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(), legend.position = "top")
  # With many samples the numbers would cover each other. Parts too thin for a number do not get one.
  if (nrow(df) <= 40) {
    tallest <- max(rowSums(values))
    shown <- data$value >= 0.03 * tallest
    plot <- plot + geom_text(aes(label = ifelse(shown, label(value), "")), position = position_stack(vjust = 0.5),
                             colour = "white", fontface = "bold", size = 3)
  }
  ggsave(path, plot, width = min(48, max(8, 3 + 0.45 * nrow(df))), height = 8, dpi = 200, bg = "white")
}

draw(groups / df$sequencing_depth * 1e6, function(x) scales::comma(round(x)),
     "Unmapped reads by Kraken2 classification", "Reads per million sequenced reads", args[2])
draw(groups / pmax(df$kraken_input_reads, 1) * 100, function(x) sprintf("%.1f%%", x),
     "Unmapped reads by Kraken2 classification", "Percentage of the unmapped reads", args[3])
