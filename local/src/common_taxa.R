#!/usr/bin/env Rscript
# Usage: common_taxa.R <counts.txt> <fractions.txt> <output.csv>
# Taxa of the merged Bracken tables with at least one read in every sample, the most abundant first.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: common_taxa.R <counts.txt> <fractions.txt> <output.csv>")

read_table <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "")
counts <- read_table(args[1])
fractions <- read_table(args[2])
id_cols <- c("name", "taxonomy_id", "taxonomy_lvl")
samples <- setdiff(names(counts), id_cols)
fractions <- fractions[match(counts$taxonomy_id, fractions$taxonomy_id), samples, drop = FALSE]
if (anyNA(fractions)) stop("The two tables do not have the same taxa: ", args[1], ", ", args[2])

common <- data.frame(
  counts[id_cols],
  mean_fraction = rowMeans(fractions),
  min_fraction = do.call(pmin, fractions),
  min_reads = do.call(pmin, counts[samples]),
  total_reads = rowSums(counts[samples])
)[rowSums(counts[samples] > 0) == length(samples), ]
common <- common[order(-common$mean_fraction, common$name), ]

write.csv(common, args[3], row.names = FALSE)
message(nrow(common), " of ", nrow(counts), " taxa are in all ", length(samples), " samples")
