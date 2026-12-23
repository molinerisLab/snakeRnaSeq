#!/usr/bin/env Rscript
# Compare the genes (or species) of two groups of samples with the Wilcoxon rank-sum test, on log2(CPM) after TMM.
# Prints one row per gene, from the lowest p-value.
sink(stderr())   # only the table goes to stdout

suppressMessages({
  library(optparse)
  library(edgeR)
})

parser <- OptionParser(
  usage = "DEGWilcox.R [options] <expression_matrix> <sample_metadata>",
  description = paste(
    "<expression_matrix>: raw counts, already filtered, tab-separated, with samples as column names.",
    "<sample_metadata>: tab-separated, with the sample names in the first column."
  ),
  option_list = list(
    make_option("--condition", default = "condition", help = "Metadata column with the two groups [%default]"),
    make_option("--g1", default = "case", help = "Name of the first group [%default]"),
    make_option("--g2", default = "control", help = "Name of the second group [%default]"),
    make_option("--id_columns", type = "integer", default = 1,
                help = "First columns that describe the row, before the samples [%default]")
  )
)
args <- parse_args(parser, positional_arguments = 2)
opt <- args$options

read_table <- function(path) {
  read.delim(path, quote = "", comment.char = "", check.names = FALSE, colClasses = NA)
}
tab <- read_table(args$args[1])
metadata <- read_table(args$args[2])

if (!opt$condition %in% names(metadata)) stop("No column ", opt$condition, " in ", args$args[2])
if (nrow(tab) == 0) stop("No row to test in ", args$args[1])
id <- seq_len(opt$id_columns)
counts <- as.matrix(tab[-id])

empty <- colnames(counts)[colSums(counts) == 0]
if (length(empty) > 0) message("Left out, without counts: ", paste(empty, collapse = ", "))

# Samples are matched by name: the metadata can be in another order
samples_of <- function(group) {
  samples <- intersect(metadata[[1]][metadata[[opt$condition]] %in% group], setdiff(colnames(counts), empty))
  if (length(samples) < 2) stop("Fewer than two samples with ", opt$condition, " = ", group)
  samples
}
g1 <- samples_of(opt$g1)
g2 <- samples_of(opt$g2)
message(length(g1), " samples ", opt$g1, ", ", length(g2), " samples ", opt$g2)

y <- calcNormFactors(DGEList(counts = counts[, c(g1, g2), drop = FALSE]), method = "TMM")
logcpm <- cpm(y, log = TRUE)

median_of <- function(samples) apply(logcpm[, samples, drop = FALSE], 1, median)
p_value <- apply(logcpm, 1, function(x) suppressWarnings(wilcox.test(x[g1], x[g2])$p.value))

results <- data.frame(
  tab[id],
  log_median_change = median_of(g1) - median_of(g2),
  p_value = p_value,
  p_value_adjusted = p.adjust(p_value, method = "BH"),
  check.names = FALSE
)

sink()
write.table(results[order(results$p_value), ], stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
