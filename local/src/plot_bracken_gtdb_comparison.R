#!/usr/bin/env Rscript
# Usage: plot_bracken_gtdb_comparison.R <standard.txt> <gtdb.txt> <output_dir> [top_n]
# Compares the species found by Bracken in the same reads with two databases, from the merged Bracken tables.

suppressMessages({
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: plot_bracken_gtdb_comparison.R <standard.txt> <gtdb.txt> <output_dir> [top_n]")
output_dir <- args[3]
top_n <- if (length(args) >= 4) as.integer(args[4]) else 25
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Fractions of the reads assigned to species: one row per species, one column per sample. The two taxonomies number
# the taxa differently, so species are matched by name, without the s__ prefix of GTDB.
read_fractions <- function(path) {
  table <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  columns <- grep("\\.braken_frac$", names(table), value = TRUE)
  if (!length(columns)) stop(path, " has no .braken_frac columns")
  fractions <- as.matrix(table[columns])
  colnames(fractions) <- sub("\\.braken_frac$", "", columns)
  rowsum(fractions, trimws(sub("^s__", "", table$name)))
}
standard <- read_fractions(args[1])
gtdb <- read_fractions(args[2])
if (!setequal(colnames(standard), colnames(gtdb))) stop("The two tables do not have the same samples")
gtdb <- gtdb[, colnames(standard), drop = FALSE]

species <- union(rownames(standard), rownames(gtdb))
complete <- function(x) {
  full <- matrix(0, length(species), ncol(x), dimnames = list(species, colnames(x)))
  full[rownames(x), ] <- x
  full
}
standard <- complete(standard)
gtdb <- complete(gtdb)

stats <- data.frame(
  name = species,
  mean_fraction_standard = rowMeans(standard),
  mean_fraction_gtdb = rowMeans(gtdb),
  samples_standard = rowSums(standard > 0),
  samples_gtdb = rowSums(gtdb > 0)
)
stats$delta <- stats$mean_fraction_gtdb - stats$mean_fraction_standard
stats$found_in <- ifelse(stats$samples_standard > 0 & stats$samples_gtdb > 0, "both",
                         ifelse(stats$samples_gtdb > 0, "GTDB only", "standard only"))
stats <- stats[stats$samples_standard > 0 | stats$samples_gtdb > 0, ]
stats <- stats[order(-abs(stats$delta), stats$name), ]
write.table(stats, file.path(output_dir, "bracken_gtdb_vs_standard_species_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top <- head(stats, top_n)
found_colours <- c("both" = "#4682b4", "GTDB only" = "#1b9e77", "standard only" = "#d95f02")
both <- stats[stats$found_in == "both", ]
correlation <- if (nrow(both) >= 3) {
  sprintf("Spearman correlation of the species in both: %.2f",
          cor(both$mean_fraction_standard, both$mean_fraction_gtdb, method = "spearman"))
} else {
  "Too few species in both for a correlation"
}

# Species missing from one database are drawn along its axis, at a tenth of the smallest fraction.
smallest <- min(c(stats$mean_fraction_standard, stats$mean_fraction_gtdb)[
  c(stats$mean_fraction_standard, stats$mean_fraction_gtdb) > 0])
at_least <- function(x) pmax(x, smallest / 10)

scatter <- ggplot(stats, aes(at_least(mean_fraction_standard), at_least(mean_fraction_gtdb), colour = found_in)) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_point(alpha = 0.6, size = 2) +
  geom_text_repel(data = top, aes(label = name), size = 3, max.overlaps = Inf, show.legend = FALSE, seed = 1) +
  scale_x_log10() +
  scale_y_log10() +
  scale_colour_manual(values = found_colours) +
  labs(
    title = "Species found with the standard database and with GTDB",
    subtitle = sprintf("%d species in both, %d only with GTDB, %d only with the standard database. %s", nrow(both),
                       sum(stats$found_in == "GTDB only"), sum(stats$found_in == "standard only"), correlation),
    x = "Mean fraction, standard database", y = "Mean fraction, GTDB", colour = "Found in"
  ) +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "bracken_gtdb_vs_standard_scatter.png"), scatter, width = 11, height = 9, dpi = 300, bg = "white")

top$name <- factor(top$name, levels = rev(top$name))
delta <- ggplot(top, aes(delta, name, fill = found_in)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = found_colours) +
  labs(
    title = paste("The", nrow(top), "species that differ most between the two databases"),
    x = "Mean fraction with GTDB minus mean fraction with the standard database", y = NULL, fill = "Found in"
  ) +
  theme_minimal(base_size = 12)
ggsave(file.path(output_dir, "bracken_gtdb_vs_standard_delta_top.png"), delta, width = 11,
       height = max(4, 1.5 + 0.28 * nrow(top)), dpi = 300, bg = "white")
