# Shared input checks and PDF layout for the mosquito RNA-seq figure scripts.

fail <- function(...) stop(..., call. = FALSE)

read_tsv <- function(path) {
  if (!file.exists(path)) fail("Input file does not exist: ", path)
  connection <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }
  on.exit(close(connection))
  tab <- read.delim(connection, check.names = FALSE, stringsAsFactors = FALSE,
                    colClasses = "character", quote = "", comment.char = "")
  if (!nrow(tab)) fail("Input has no data rows: ", path)
  names(tab)[1L] <- sub("^\ufeff", "", names(tab)[1L])
  if (anyDuplicated(names(tab))) fail("Duplicate column names in: ", path)
  tab
}

require_columns <- function(tab, columns, label) {
  missing <- setdiff(columns, names(tab))
  if (length(missing)) fail(label, " is missing: ", paste(missing, collapse = ", "))
}

check_ids <- function(ids, label) {
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    fail(label, " must be nonempty and unique.")
  }
}

sample_metadata <- function(path) {
  tab <- read_tsv(path)
  require_columns(tab, c("sample", "condition", "batch"), "Metadata")
  check_ids(tab$sample, "Metadata sample IDs")
  if (anyNA(tab$batch) || anyNA(tab$condition) ||
      any(!nzchar(trimws(tab$batch))) || any(!nzchar(trimws(tab$condition)))) {
    fail("Every sample must have a condition and a batch/source.")
  }
  tab
}

sample_count_matrix <- function(tab, metadata, annotation_columns) {
  require_columns(tab, annotation_columns, "Count table")
  found <- setdiff(names(tab), annotation_columns)
  missing <- setdiff(metadata$sample, found)
  extra <- setdiff(found, metadata$sample)
  if (length(missing) || length(extra)) {
    fail("Count columns and metadata sample IDs differ. Missing in counts: ",
         paste(missing, collapse = ", "), ". Extra in counts: ",
         paste(extra, collapse = ", "), ".")
  }
  counts <- as.matrix(tab[metadata$sample])
  suppressWarnings(storage.mode(counts) <- "double")
  if (any(!is.finite(counts)) || any(counts < 0)) {
    fail("Counts must be finite, non-negative numbers.")
  }
  if (any(colSums(counts) <= 0)) fail("Every sample must have a positive total count.")
  counts
}

numeric_value <- function(input, label, low, high = Inf, integer_only = FALSE) {
  value <- suppressWarnings(as.numeric(input))
  if (!is.finite(value) || value < low || value > high ||
      (integer_only && value != floor(value))) {
    fail("Invalid ", label, ": ", input)
  }
  value
}

numeric_column <- function(values, label) {
  result <- suppressWarnings(as.numeric(values))
  if (any(is.na(result) & !is.na(values) & nzchar(trimws(values)))) {
    fail("Non-numeric value in ", label, ".")
  }
  result
}

write_pdf <- function(path, width, height, draw) {
  if (!grepl("\\.pdf$", path, ignore.case = TRUE)) fail("Output must end in .pdf.")
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  temporary <- tempfile(pattern = ".plot-", tmpdir = dirname(path), fileext = ".pdf")
  on.exit(unlink(temporary))
  grDevices::pdf(temporary, width = width, height = height, useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())
  if (!file.rename(temporary, path)) fail("Could not save PDF: ", path)
  message("Wrote ", path)
}

plot_pca <- function(path, scores, variance, title, subtitle) {
  conditions <- sort(unique(scores$condition))
  sources <- sort(unique(scores$batch))
  colours <- setNames(grDevices::hcl.colors(length(conditions), "Dark 3"), conditions)
  shapes <- setNames(rep(c(16, 17, 15, 18, 8, 3, 7, 9), length.out = length(sources)), sources)

  write_pdf(path, 8.5, 5.4, function() {
    layout(matrix(1:2, nrow = 1), widths = c(5.7, 2.8))
    par(mar = c(4.6, 4.8, 4.1, 0.5), las = 1, bty = "l")
    plot(scores$PC1, scores$PC2, type = "n",
         xlab = sprintf("PC1 (%.1f%% variance)", variance[1L]),
         ylab = sprintf("PC2 (%.1f%% variance)", variance[2L]))
    grid(col = "#E6EDF1", lty = 1)
    points(scores$PC1, scores$PC2, col = colours[scores$condition],
           pch = shapes[scores$batch], cex = 1.35)
    title(main = title, line = 2.1)
    mtext(subtitle, side = 3, line = 0.65, cex = 0.82, col = "#475968")

    par(mar = c(0.5, 0.2, 0.5, 0.2))
    plot.new()
    condition_legend <- legend("topleft", title = "Condition", legend = conditions,
                               pch = 16, col = colours, bty = "n", cex = 0.88)
    source_top <- condition_legend$rect$top - condition_legend$rect$h - 0.05
    legend(x = condition_legend$rect$left, y = source_top, title = "Batch / source",
           legend = sources, pch = shapes, col = "#475968", bty = "n", cex = 0.88)
  })
}
