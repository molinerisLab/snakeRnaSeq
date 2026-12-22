#!/usr/bin/env Rscript
# Usage: filter_tmm.R <counts.tsv> <matrix.tsv> <factors.tsv> <min_cpm> <min_samples>
# Keeps the rows with CPM >= min_cpm in at least min_samples samples, then writes the CPM corrected with TMM.

suppressMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage: filter_tmm.R <counts.tsv> <matrix.tsv> <factors.tsv> <min_cpm> <min_samples>")
min_cpm <- as.numeric(args[4])
min_samples <- as.integer(args[5])

counts <- read.delim(args[1], check.names = FALSE, row.names = 1, quote = "", comment.char = "")
if (min_samples > ncol(counts)) {
  stop("DGE: MIN_NUM_OF_EXPRESSED_SAMPLE asks for ", min_samples, " samples and ", args[1], " has ", ncol(counts),
       ": lower it in config.yaml")
}

y <- DGEList(counts = counts)
keep <- rowSums(cpm(y) >= min_cpm) >= min_samples
if (!any(keep)) stop("No row of ", args[1], " has CPM >= ", min_cpm, " in ", min_samples, " samples")
message("Kept ", sum(keep), " of ", length(keep), " rows")
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")

write_table <- function(x, id, path) {
  x <- cbind(setNames(data.frame(rownames(x)), id), x)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_table(cpm(y, normalized.lib.sizes = TRUE), names(read.delim(args[1], check.names = FALSE, nrows = 1))[1], args[2])
write_table(y$samples, "sample", args[3])
