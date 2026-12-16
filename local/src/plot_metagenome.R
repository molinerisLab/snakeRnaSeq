#!/usr/bin/env Rscript
# Standalone, dependency-light plotting for the metagenomic branch.
# Rscript plot_metagenome.R community COUNTS META CLR COMPOSITION PCA DISTANCE COORDS AUDIT TOP_N PCA_SELECTED
# Rscript plot_metagenome.R differential COUNTS META DGE CLR VOLCANO MA CANDIDATES TABLE TOP_N CONTRAST PVAL_HIST HEATMAP
# Rscript plot_metagenome.R targets COUNTS META MATCHES RESOLUTION HEATMAP BY_SAMPLE SUMMARY
# Requires base R and recommended packages (stats/graphics/grDevices); no Bioconductor.

args <- commandArgs(trailingOnly = TRUE)
fail <- function(...) stop(paste(..., collapse = ""), call. = FALSE)
if (length(args) < 1L) fail("Supply a mode: community, differential, or targets")
mode <- args[[1]]
args <- args[-1]
expect_args <- function(n) if (length(args) != n) fail("Mode '", mode, "' needs ", n, " arguments; received ", length(args))

read_tsv <- function(path) {
  if (!file.exists(path)) fail("Input not found: ", path)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, sep = "\t", header = TRUE, check.names = FALSE,
             stringsAsFactors = FALSE, quote = "", comment.char = "", na.strings = c("NA", "NaN"))
}

write_tsv <- function(tab, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  write.table(tab, file = path, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE, na = "NA")
}

normalize_sample <- function(x) {
  # Bracken matrix columns may retain measurement suffixes.
  sub("(\\.bracken_num|_bracken_num|\\.bracken_frac|_bracken_frac|\\.num|_num)$",
      "", trimws(x))
}

numerical_matrix <- function(tab, offset, where) {
  if (ncol(tab) <= offset) fail("No sample columns in ", where)
  sam <- normalize_sample(names(tab)[-(seq_len(offset))])
  if (any(!nzchar(sam)) || anyDuplicated(sam)) fail("Duplicate/blank sample names in ", where)
  raw <- as.matrix(tab[, -(seq_len(offset)), drop = FALSE])
  suppressWarnings(storage.mode(raw) <- "double")
  if (any(!is.finite(raw))) fail("Missing or nonnumeric values in ", where)
  colnames(raw) <- sam
  raw
}

read_counts <- function(path) {
  tab <- read_tsv(path)
  if (ncol(tab) < 5L) fail("Selected count table needs three taxonomy columns and >=2 samples")
  if (!identical(names(tab)[1:2], c("name", "taxonomy_id"))) {
    fail("Expected count annotations 'name' and 'taxonomy_id'; found ",
         paste(names(tab)[1:3], collapse = ", "))
  }
  x <- numerical_matrix(tab, 3L, path)
  if (any(x < 0)) fail("Count matrix has negative values")
  if (any(colSums(x) <= 0)) fail("Count matrix has samples with zero selected reads")
  # Reproduce the exact collapse_taxid composite identifier: name_taxid_rank.
  ids <- paste(gsub(" ", "_", as.character(tab[[1]]), fixed = TRUE),
               as.character(tab[[2]]), as.character(tab[[3]]), sep = "_")
  if (anyNA(ids) || anyDuplicated(ids) || any(!nzchar(ids))) {
    fail("Invalid or duplicate composite GeneIDs in selected count matrix")
  }
  rownames(x) <- ids
  list(x = x, data = tab, ids = ids)
}

read_clr <- function(path) {
  tab <- read_tsv(path)
  if (ncol(tab) < 3L) fail("CLR matrix has too few columns")
  ids <- as.character(tab[[1]])
  if (anyNA(ids) || anyDuplicated(ids)) fail("Invalid or duplicate CLR taxon IDs")
  x <- numerical_matrix(tab, 1L, path)
  rownames(x) <- ids
  x
}

read_metadata <- function(path) {
  meta <- read_tsv(path)
  if (nrow(meta) < 1L) fail("Metadata is empty")
  names_lower <- tolower(names(meta))
  candidates <- c("sample", "sample_id", "sampleid", "sample_name", "id")
  choice <- match(candidates, names_lower)
  choice <- choice[!is.na(choice)]
  if (length(choice) == 0L) fail("Metadata needs a sample ID column")
  col <- names(meta)[choice[[1]]]
  meta$plot_sample <- trimws(as.character(meta[[col]]))
  if (anyNA(meta$plot_sample) || any(!nzchar(meta$plot_sample)) || anyDuplicated(meta$plot_sample)) {
    fail("Missing or duplicate sample IDs in metadata")
  }
  cond_col <- match("condition", names_lower)
  if (is.na(cond_col)) fail("Metadata needs a 'condition' column")
  meta$plot_condition <- trimws(as.character(meta[[cond_col]]))
  if (anyNA(meta$plot_condition) || any(!nzchar(meta$plot_condition))) fail("Missing condition values")
  batch_col <- match("batch", names_lower)
  meta$plot_batch <- if (!is.na(batch_col)) trimws(as.character(meta[[batch_col]])) else "Not recorded"
  meta$plot_batch[is.na(meta$plot_batch) | !nzchar(meta$plot_batch)] <- "Not recorded"
  meta
}

align <- function(mat, meta, name) {
  a <- colnames(mat)
  b <- meta$plot_sample
  if (!setequal(a, b)) {
    fail("Sample IDs do not agree (", name, "). Only in matrix: ",
         paste(setdiff(a, b), collapse = ", "), "; only in metadata: ",
         paste(setdiff(b, a), collapse = ", "))
  }
  meta[match(a, b), , drop = FALSE]
}

plot_pdf <- function(path, width, height, fn) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  grDevices::pdf(path, width = width, height = height, useDingbats = FALSE)
  tryCatch(fn(), finally = grDevices::dev.off())
}

colormap <- function(levels) {
  levels <- unique(as.character(levels))
  pal <- grDevices::hcl.colors(length(levels), palette = "Dark 3")
  setNames(pal, levels)
}

sample_order <- function(meta) order(meta$plot_batch, meta$plot_condition, meta$plot_sample)

if (mode == "community") {
  expect_args(10L)
  counts <- read_counts(args[1])
  meta <- read_metadata(args[2])
  meta <- align(counts$x, meta, "counts")
  clr <- read_clr(args[3])
  if (!setequal(colnames(clr), colnames(counts$x))) fail("CLR and counts have different samples")
  if (!all(rownames(clr) %in% rownames(counts$x))) fail("Some CLR taxa absent from selected counts")
  clr <- clr[, colnames(counts$x), drop = FALSE]
  if (nrow(clr) < 2L || ncol(clr) < 3L) fail("Need >=2 CLR taxa and >=3 samples")
  top_n <- as.integer(args[9])
  if (is.na(top_n) || top_n < 1L) fail("top_n must be positive")

  samples <- colnames(counts$x)
  ord <- sample_order(meta)
  reads <- colSums(counts$x)
  proportions <- sweep(counts$x, 2L, reads, "/")
  abundant <- order(rowSums(counts$x), decreasing = TRUE)
  keep <- head(abundant, min(top_n, nrow(counts$x)))
  selected <- proportions[keep, ord, drop = FALSE]
  taxon_labels <- as.character(counts$data[[1]][keep])
  if (anyDuplicated(taxon_labels)) {
    taxon_labels <- paste0(taxon_labels, " [", counts$data$taxonomy_id[keep], "]")
  }
  rownames(selected) <- make.unique(taxon_labels)
  other <- pmax(0, 1 - colSums(selected))
  selected <- rbind(selected, Other = other)
  composition_palette <- c(grDevices::hcl.colors(nrow(selected) - 1L, "Dynamic"), "#BBBBBB")

  plot_pdf(args[4], 17, 9, function() {
    op <- par(mar = c(9, 4, 5, 17), xpd = NA)
    on.exit(par(op), add = TRUE)
    bp <- barplot(selected * 100, col = composition_palette, border = NA,
                  names.arg = samples[ord], las = 2, cex.names = 0.82,
                  ylab = "Percentage of selected Bracken-estimated reads",
                  ylim = c(0, 100), main = "Community composition (QC-selected sample set)")
    abline(h = seq(0, 100, 20), col = "#DDDDDD", lty = 3)
    legend(max(bp) + 0.4, 100, legend = rownames(selected),
           fill = composition_palette, bty = "n", cex = 0.65, xjust = 0, yjust = 1)
    mtext("Taxa ranked using all QC-selected features; percentages use their total count as denominator",
          side = 1, line = 7.0, cex = 0.75)
  })

  ordination <- prcomp(t(clr), center = TRUE, scale. = FALSE)
  if (ncol(ordination$x) < 2L) fail("PCA needs at least two components")
  pc <- 100 * ordination$sdev^2 / sum(ordination$sdev^2)
  coords <- data.frame(sample = rownames(ordination$x),
                       PC1 = ordination$x[, 1], PC2 = ordination$x[, 2],
                       condition = meta$plot_condition, batch = meta$plot_batch,
                       stringsAsFactors = FALSE)
  # Direct 21-sample comparison: unfiltered selected features vs final features.
  logcounts <- log(counts$x + 0.5)
  raw_clr <- sweep(logcounts, 2L, colMeans(logcounts), "-")
  raw_pca <- prcomp(t(raw_clr), center = TRUE, scale. = FALSE)
  raw_pc <- 100 * raw_pca$sdev^2 / sum(raw_pca$sdev^2)
  raw_coords <- data.frame(sample = rownames(raw_pca$x),
                           PC1 = raw_pca$x[, 1], PC2 = raw_pca$x[, 2],
                           condition = meta$plot_condition, batch = meta$plot_batch,
                           stringsAsFactors = FALSE)
  coords$feature_set <- "final_filtered_rescued"
  raw_coords$feature_set <- "all_QC_selected_taxa"
  write_tsv(rbind(coords, raw_coords), args[7])
  condition_colors <- colormap(meta$plot_condition)
  batch_levels <- unique(meta$plot_batch)
  batch_shapes <- setNames(rep(c(16, 17, 15, 18, 8), length.out = length(batch_levels)), batch_levels)

  plot_pdf(args[5], 11, 8.5, function() {
    op <- par(mar = c(5, 5, 4, 9), xpd = NA)
    on.exit(par(op), add = TRUE)
    plot(coords$PC1, coords$PC2, col = condition_colors[coords$condition],
         pch = batch_shapes[coords$batch], cex = 1.4,
         xlab = sprintf("PC1 (%.1f%%)", pc[1]), ylab = sprintf("PC2 (%.1f%%)", pc[2]),
         main = "Final feature-set CLR PCA (QC-selected samples)")
    abline(h = 0, v = 0, lty = 3, col = "#DDDDDD")
    text(coords$PC1, coords$PC2, labels = coords$sample, pos = 3, cex = 0.68)
    legend("topright", inset = c(-0.27, 0), legend = names(condition_colors),
           pch = 16, col = condition_colors, title = "Condition", bty = "n", cex = 0.78)
    legend("bottomright", inset = c(-0.27, 0), legend = names(batch_shapes),
           pch = batch_shapes, title = "Batch", bty = "n", cex = 0.78)
    mtext("Exploratory ordination; neither significance nor batch correction is implied",
          side = 1, line = 3.1, cex = 0.7)
  })

  plot_pdf(args[10], 11, 8.5, function() {
    op <- par(mar = c(5, 5, 4, 9), xpd = NA)
    on.exit(par(op), add = TRUE)
    plot(raw_coords$PC1, raw_coords$PC2,
         col = condition_colors[raw_coords$condition],
         pch = batch_shapes[raw_coords$batch], cex = 1.4,
         xlab = sprintf("PC1 (%.1f%%)", raw_pc[1]), ylab = sprintf("PC2 (%.1f%%)", raw_pc[2]),
         main = "CLR PCA: all QC-selected taxa (same 21 samples)")
    abline(h = 0, v = 0, lty = 3, col = "#DDDDDD")
    text(raw_coords$PC1, raw_coords$PC2, labels = raw_coords$sample, pos = 3, cex = 0.68)
    legend("topright", inset = c(-0.27, 0), legend = names(condition_colors),
           pch = 16, col = condition_colors, title = "Condition", bty = "n", cex = 0.78)
    legend("bottomright", inset = c(-0.27, 0), legend = names(batch_shapes),
           pch = batch_shapes, title = "Batch", bty = "n", cex = 0.78)
    mtext("Pseudocount 0.5; no feature filter, same selected cohort as final PCA",
          side = 1, line = 3.1, cex = 0.7)
  })

  distance <- as.matrix(stats::dist(t(clr), method = "euclidean"))
  plot_pdf(args[6], 12, 11, function() {
    stats::heatmap(distance, scale = "none", margins = c(9, 9),
                   col = grDevices::hcl.colors(64, "YlOrRd"),
                   main = "Sample distances (Euclidean on final CLR = Aitchison)")
  })
  audit <- data.frame(sample = samples, condition = meta$plot_condition,
                      batch = meta$plot_batch, selected_estimated_reads = as.numeric(reads),
                      detected_taxa_selected = as.integer(colSums(counts$x > 0)),
                      feature_count_selected = nrow(counts$x),
                      feature_count_final_clr = nrow(clr), stringsAsFactors = FALSE)
  write_tsv(audit, args[8])
  message("[metagenome plots] community: ", ncol(counts$x), " samples, ", nrow(counts$x),
          " selected taxa, ", nrow(clr), " CLR taxa")

} else if (mode == "differential") {
  expect_args(12L)
  counts <- read_counts(args[1])
  meta <- align(counts$x, read_metadata(args[2]), "counts")
  dge <- read_tsv(args[3])
  clr <- read_clr(args[4])
  if (!setequal(colnames(clr), colnames(counts$x))) fail("DGE heatmap CLR and selected counts have different samples")
  clr <- clr[, colnames(counts$x), drop = FALSE]
  required <- c("contrast", "GeneID", "logFC", "Pvalue", "Pvalue_adj", "Control", "Resistant")
  if (!all(required %in% names(dge))) fail("DGE table missing: ", paste(setdiff(required, names(dge)), collapse = ", "))
  contrast <- args[10]
  dge <- dge[dge$contrast == contrast, , drop = FALSE]
  if (!nrow(dge)) fail("Contrast not found in DGE: ", contrast)
  if (anyNA(dge$GeneID) || anyDuplicated(dge$GeneID)) fail("DGE GeneIDs duplicated or missing for contrast")
  for (n in c("logFC", "Pvalue", "Pvalue_adj", "Control", "Resistant")) {
    dge[[n]] <- suppressWarnings(as.numeric(dge[[n]]))
  }
  if (anyNA(dge$logFC) || anyNA(dge$Pvalue) || anyNA(dge$Pvalue_adj)) fail("Missing/non-numeric DGE statistics")
  if (any(dge$Pvalue < 0 | dge$Pvalue > 1) || any(dge$Pvalue_adj < 0 | dge$Pvalue_adj > 1)) fail("Invalid p-values")
  if (anyNA(dge$Control) || anyNA(dge$Resistant)) fail("Missing condition means")
  missing_ids <- setdiff(dge$GeneID, counts$ids)
  if (length(missing_ids)) fail("DGE IDs missing from selected count matrix: ", paste(head(missing_ids, 5), collapse = ", "))
  top_n <- as.integer(args[9])
  if (is.na(top_n) || top_n < 1L) fail("top_n must be positive")
  dge <- dge[order(dge$Pvalue, dge$GeneID), , drop = FALSE]
  df <- dge
  df$neg_log_p <- -log10(pmax(df$Pvalue, .Machine$double.xmin))
  df$fdr_category <- ifelse(df$Pvalue_adj < 0.05, "FDR < 0.05",
                            ifelse(df$Pvalue_adj < 0.10, "0.05 <= FDR < 0.10", "FDR >= 0.10"))
  colors <- c("FDR >= 0.10" = "#BBBBBB", "0.05 <= FDR < 0.10" = "#D68A28",
              "FDR < 0.05" = "#B22222")
  plot_pdf(args[5], 11, 8.5, function() {
    op <- par(mar = c(5, 5, 4, 8), xpd = NA)
    on.exit(par(op), add = TRUE)
    plot(df$logFC, df$neg_log_p, pch = 16, cex = 0.8,
         col = colors[df$fdr_category],
         xlab = "Batch-adjusted edgeR log2 fold change (Resistant vs Control)",
         ylab = "-log10(nominal P-value)",
         main = sprintf("Differential abundance: %s (%d taxa)", contrast, nrow(df)))
    abline(h = -log10(0.05), col = "#777777", lty = 3)
    abline(v = c(-1, 1), col = "#777777", lty = 3)
    tolabel <- seq_len(min(8L, nrow(df)))
    text(df$logFC[tolabel], df$neg_log_p[tolabel],
         labels = df$GeneID[tolabel], pos = 3, cex = 0.48, offset = 0.45)
    legend("topright", inset = c(-0.26, 0), legend = names(colors),
           col = colors, pch = 16, bty = "n", cex = 0.75)
    mtext(sprintf("FDR < 0.05: %d; 0.05 <= FDR < 0.10: %d",
                  sum(df$Pvalue_adj < 0.05), sum(df$Pvalue_adj >= 0.05 & df$Pvalue_adj < 0.10)),
          side = 3, line = 0.2, cex = 0.72)
  })

  plot_pdf(args[6], 11, 8.5, function() {
    abundance_mean <- (df$Control + df$Resistant) / 2
    plot(abundance_mean, df$logFC, pch = 16, cex = 0.8,
         col = colors[df$fdr_category],
         xlab = "Average group mean TMM-normalized log2 CPM (descriptive)",
         ylab = "Batch-adjusted edgeR log2 fold change",
         main = "Abundance-vs-effect (MA-style; not edgeR's native MD plot)")
    abline(h = 0, col = "#777777", lty = 2)
    legend("topright", legend = names(colors), col = colors, pch = 16, bty = "n", cex = 0.75)
  })

  top <- head(df, min(top_n, nrow(df)))
  idx <- match(top$GeneID, counts$ids)
  if (anyNA(idx)) fail("Internal error: candidate taxon missing")
  selected <- counts$x[idx, , drop = FALSE]
  library_sizes <- colSums(counts$x)
  cpms <- sweep(selected, 2L, library_sizes, "/") * 1e6
  cond_levels <- c("Control", "Resistant")
  if (!all(cond_levels %in% meta$plot_condition)) fail("Missing Control or Resistant samples")
  cond <- factor(meta$plot_condition, levels = cond_levels)
  bcolors <- colormap(meta$plot_batch)
  set.seed(1)
  plot_pdf(args[7], 12, 11, function() {
    op <- par(mfrow = c(3, 2), mar = c(4, 4.5, 3.2, 1), oma = c(2, 1, 2, 1))
    on.exit(par(op), add = TRUE)
    for (i in seq_len(nrow(top))) {
      y <- log10(1 + cpms[i, ])
      boxplot(y ~ cond, outline = FALSE, xaxt = "n", xlab = "", ylab = "log10(CPM + 1)",
              col = c("#E3ECF5", "#F8E6D2"),
              main = sprintf("%s\nlogFC=%.2f, FDR=%.3g",
                             as.character(counts$data[[1]][idx[i]]), top$logFC[i], top$Pvalue_adj[i]),
              cex.main = 0.72)
      axis(1, at = 1:2, labels = cond_levels, cex.axis = 0.8)
      points(jitter(as.numeric(cond), amount = 0.13), y,
             col = bcolors[meta$plot_batch], pch = 16, cex = 0.75)
      if (i %% 6 == 0L || i == nrow(top)) {
        mtext("CPM denominator: all QC-selected Bracken taxa; batch shown by point color",
              outer = TRUE, side = 1, line = 0.5, cex = 0.75)
      }
    }
  })

  candidate_summary <- data.frame(
    contrast = top$contrast, GeneID = top$GeneID,
    name = as.character(counts$data[[1]][idx]),
    taxonomy_id = as.character(counts$data[[2]][idx]),
    logFC = top$logFC, Pvalue = top$Pvalue, Pvalue_adj = top$Pvalue_adj,
    Control_mean_log2CPM = top$Control, Resistant_mean_log2CPM = top$Resistant,
    Control_prevalence = vapply(seq_len(nrow(top)), function(i) sum(selected[i, cond == "Control"] > 0), integer(1)),
    Resistant_prevalence = vapply(seq_len(nrow(top)), function(i) sum(selected[i, cond == "Resistant"] > 0), integer(1)),
    stringsAsFactors = FALSE)
  write_tsv(candidate_summary, args[8])

  plot_pdf(args[11], 10, 7, function() {
    hist(df$Pvalue, breaks = seq(0, 1, by = 0.05), col = "#A5BCCC", border = "white",
         xlim = c(0, 1), main = "Nominal P-value distribution across tested taxa",
         xlab = "Nominal P-value", ylab = "Number of taxa")
    abline(h = nrow(df) / 20, col = "#B22222", lty = 2)
    legend("topright", legend = "Uniform-null reference (illustrative)",
           lty = 2, col = "#B22222", bty = "n", cex = 0.8)
  })

  heat_ids <- head(df$GeneID[df$GeneID %in% rownames(clr)], min(30L, nrow(df)))
  if (length(heat_ids) >= 2L) {
    heat <- clr[heat_ids, , drop = FALSE]
    heat <- sweep(heat, 1L, rowMeans(heat), "-")
    sdv <- apply(heat, 1L, stats::sd)
    sdv[!is.finite(sdv) | sdv <= 1e-12] <- 1
    heat <- sweep(heat, 1L, sdv, "/")
    rownames(heat) <- as.character(counts$data[[1]][match(heat_ids, counts$ids)])
    colnames(heat) <- colnames(clr)
    plot_pdf(args[12], 16, 12, function() {
      stats::heatmap(heat, scale = "none", margins = c(9, 16),
                     col = grDevices::colorRampPalette(c("#2C7BB6", "white", "#D7191C"))(101),
                     ColSideColors = unname(colormap(meta$plot_condition)[meta$plot_condition]),
                     cexRow = 0.68, cexCol = 0.7,
                     main = "Top-ranked taxa: row-standardized final CLR profiles")
    })
  } else {
    fail("Fewer than 2 DGE taxa found in the final CLR heatmap matrix")
  }
  message("[metagenome plots] differential: ", nrow(df), " tested taxa, ",
          sum(df$Pvalue_adj < 0.05), " FDR < 0.05; ", sum(df$Pvalue_adj < 0.10), " FDR < 0.10")

} else if (mode == "targets") {
  expect_args(7L)
  counts <- read_counts(args[1])
  meta <- align(counts$x, read_metadata(args[2]), "counts")
  matches <- read_tsv(args[3])
  resolution <- read_tsv(args[4])
  if (!all(c("target", "taxonomy_id") %in% names(matches))) fail("Target matches need target and taxonomy_id columns")
  if (!"target" %in% names(resolution)) fail("Target resolution needs a target column")
  targets <- unique(c(as.character(resolution$target), as.character(matches$target)))
  targets <- targets[!is.na(targets) & nzchar(targets)]
  if (!length(targets)) fail("No configured targets in resolution/matches")
  ord <- sample_order(meta)
  n <- ncol(counts$x)
  totals <- matrix(0, nrow = length(targets), ncol = n, dimnames = list(targets, colnames(counts$x)))
  taxids <- as.character(counts$data[[2]])
  n_matched <- integer(length(targets))
  for (i in seq_along(targets)) {
    tids <- unique(as.character(matches$taxonomy_id[matches$target == targets[i]]))
    tids <- tids[!is.na(tids) & nzchar(tids)]
    indices <- which(taxids %in% tids)
    n_matched[i] <- length(indices)
    if (length(indices)) {
      totals[i, ] <- colSums(counts$x[indices, , drop = FALSE])
    }
  }
  by_sample <- data.frame(
    target = rep(targets, each = n),
    sample = rep(colnames(counts$x), times = length(targets)),
    condition = rep(meta$plot_condition, times = length(targets)),
    batch = rep(meta$plot_batch, times = length(targets)),
    estimated_reads = as.vector(t(totals)),
    detected = as.vector(t(totals > 0)),
    stringsAsFactors = FALSE)
  write_tsv(by_sample, args[6])
  summary <- data.frame(target = targets, matched_taxa_in_selected = n_matched,
                        detected_samples = rowSums(totals > 0),
                        total_estimated_reads = rowSums(totals), stringsAsFactors = FALSE)
  if ("status" %in% names(resolution)) {
    m <- match(summary$target, as.character(resolution$target))
    summary$resolution_status <- as.character(resolution$status[m])
  }
  if ("category" %in% names(resolution)) {
    m <- match(summary$target, as.character(resolution$target))
    summary$category <- as.character(resolution$category[m])
  }
  write_tsv(summary, args[7])

  logmat <- log10(totals[, ord, drop = FALSE] + 1)
  plot_pdf(args[5], 17, max(8.5, 3 + 0.36 * nrow(logmat)), function() {
    op <- par(mar = c(9, max(11, 0.14 * max(nchar(rownames(logmat)))), 5, 3))
    on.exit(par(op), add = TRUE)
    image(x = seq_len(ncol(logmat)), y = seq_len(nrow(logmat)), z = t(logmat),
          col = grDevices::hcl.colors(64, "YlOrRd"),
          zlim = c(0, max(1, logmat)), axes = FALSE,
          xlab = "", ylab = "", main = "Configured target surveillance: estimated reads")
    axis(1, at = seq_len(ncol(logmat)), labels = colnames(logmat), las = 2, cex.axis = 0.77)
    axis(2, at = seq_len(nrow(logmat)), labels = rownames(logmat), las = 2, cex.axis = 0.75)
    box()
    mtext("Color: log10(estimated reads + 1); zero = not detected in selected sample", side = 1, line = 7, cex = 0.77)
  })
  message("[metagenome plots] target surveillance: ", length(targets), " configured targets; ",
          sum(rowSums(totals) > 0), " observed in >=1 sample")

} else {
  fail("Unknown mode: ", mode)
}
