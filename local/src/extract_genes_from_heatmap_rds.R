#!/usr/bin/env Rscript
# Usage: extract_genes_from_heatmap_rds.R <heatmap.Rds> <genes.txt>
# Genes of a pheatmap object, from top to bottom of the heatmap.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: extract_genes_from_heatmap_rds.R <heatmap.Rds> <genes.txt>")

p <- readRDS(args[1])
if (!inherits(p, "pheatmap")) stop(args[1], " is not a pheatmap object")

if (inherits(p$tree_row, "hclust")) {
  genes <- p$tree_row$labels[p$tree_row$order]
} else {
  # Without clusters the names are only in the drawing, if they are written there.
  row_names <- which(p$gtable$layout$name == "row_names")
  if (!length(row_names)) stop("The rows of ", args[1], " are not clustered and have no names")
  genes <- p$gtable$grobs[[row_names]]$label
}

writeLines(genes, args[2])
cat(length(genes), "genes\n")
