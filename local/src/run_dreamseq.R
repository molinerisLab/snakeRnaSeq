#!/usr/bin/env Rscript
# Differential transcript usage with DRIMSeq, for the contrasts given as name=contrast.
# Example: run_dreamseq.R --counts transcripts_counts.tsv --tpm transcripts_tpm.tsv --metadata metadata.txt \
#            --new_transcripts new_transcripts.tsv --output results.tsv "KO_vs_WT=KO-WT"

suppressMessages({
  library(optparse)
  library(DRIMSeq)
  library(limma)
})

parser <- OptionParser(
  usage = "%prog [options] name=contrast ...",
  option_list = list(
    make_option("--counts", help = "Estimated counts of the transcripts, by sample"),
    make_option("--tpm", help = "TPM of the transcripts, by sample"),
    make_option("--new_transcripts", help = "Table with transcript_id, gene_id and gene_name of the new transcripts"),
    make_option("--metadata", help = "Sample sheet; the first column has the names of the samples"),
    make_option("--design", default = "~0+condition", help = "Formula of the design [default %default]"),
    make_option(c("-f", "--factorial"), default = "",
                help = "Two columns of the sample sheet, separated by a space, combined in place of the formula"),
    make_option("--min_count", type = "double", default = 10, help = "Counts needed by a transcript [default %default]"),
    make_option("--min_proportion", type = "double", default = 0.1,
                help = "Share of the gene needed by a transcript [default %default]"),
    make_option("--threads", type = "integer", default = 1),
    make_option("--output", help = "Table to write")
  )
)
arguments <- parse_args(parser, positional_arguments = c(1, Inf))
opt <- arguments$options
for (name in c("counts", "tpm", "new_transcripts", "metadata", "output")) {
  if (is.null(opt[[name]])) stop("--", name, " is needed")
}

read_matrix <- function(path) {
  as.matrix(read.delim(path, check.names = FALSE, row.names = 1, quote = "", comment.char = ""))
}

# ---- Samples, design and contrasts ----
metadata <- read.delim(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE)
samples <- as.character(metadata[[1]])
counts <- read_matrix(opt$counts)
tpm <- read_matrix(opt$tpm)[rownames(counts), colnames(counts), drop = FALSE]
missing <- setdiff(samples, colnames(counts))
if (length(missing)) stop("Samples of ", opt$metadata, " without counts: ", paste(missing, collapse = ", "))

if (nzchar(opt$factorial)) {
  factors <- strsplit(trimws(opt$factorial), " +")[[1]]
  group <- factor(do.call(paste, c(metadata[factors], sep = ".")))
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
} else {
  formula <- as.formula(opt$design)
  design <- model.matrix(formula, model.frame(formula, metadata, na.action = na.fail))
  # As in eset2toptable: the levels of the first column are named without the name of the column.
  first <- attr(terms(formula), "term.labels")[1]
  levels_of_first <- startsWith(colnames(design), first)
  colnames(design)[levels_of_first] <- substring(colnames(design)[levels_of_first], nchar(first) + 1)
}
rownames(design) <- samples

contrast_names <- sub("=.*", "", arguments$args)
contrasts <- makeContrasts(contrasts = sub("^[^=]*=", "", arguments$args), levels = design)

# ---- Genes of the transcripts ----
# GENCODE names are transcript|gene|...|...|transcript name|gene name|...; new transcripts have only their ID.
fields <- strsplit(rownames(counts), "|", fixed = TRUE)
field <- function(i) vapply(fields, function(x) if (length(x) >= i) x[i] else NA_character_, "")
annotation <- data.frame(transcript_id = field(1), gene_id = field(2), gene_name = field(6))
new <- read.delim(opt$new_transcripts, colClasses = "character")
row <- match(annotation$transcript_id, new$transcript_id)
is_new <- is.na(annotation$gene_id) & !is.na(row)
annotation$gene_id[is_new] <- new$gene_id[row[is_new]]
annotation$gene_name[is_new] <- new$gene_name[row[is_new]]
if (anyNA(annotation$gene_id)) {
  stop(sum(is.na(annotation$gene_id)), " transcripts have no gene, for example ",
       annotation$transcript_id[is.na(annotation$gene_id)][1])
}

# ---- Counts: TPM scaled to the size of each library (scaledTPM of tximport) ----
scaled <- sweep(tpm, 2, colSums(counts) / colSums(tpm), "*")[, samples, drop = FALSE]

d <- dmDSdata(
  counts = data.frame(gene_id = annotation$gene_id, feature_id = annotation$transcript_id, scaled, check.names = FALSE),
  samples = data.frame(sample_id = samples)
)

# Samples in the smallest group; with covariates, the smallest effective number of samples (as in edgeR).
n_small <- ceiling(1 / max(hat(design, intercept = FALSE)) - 1e-6)
d <- dmFilter(d,
  min_samps_gene_expr = n_small, min_gene_expr = opt$min_count,
  min_samps_feature_expr = n_small, min_feature_expr = opt$min_count,
  min_samps_feature_prop = n_small, min_feature_prop = opt$min_proportion
)
message("Testing ", length(d), " genes; thresholds reached in at least ", n_small, " samples")

# ---- Test ----
parallel <- if (opt$threads > 1) BiocParallel::MulticoreParam(opt$threads) else BiocParallel::SerialParam()
set.seed(1)
# add_uniform: otherwise a transcript that is absent in one condition gives no p-value.
d <- dmPrecision(d, design = design, add_uniform = TRUE, BPPARAM = parallel)
d <- dmFit(d, design = design, add_uniform = TRUE, verbose = 0, BPPARAM = parallel)

# Change of the usage: contrast of the mean observed shares, adjusted for the covariates of the design.
kept <- DRIMSeq::counts(d)
names(kept) <- c("gene_id", "feature_id", samples) # DRIMSeq changes names such as WT-1
usage <- as.matrix(kept[, samples])
usage <- usage / rowsum(usage, kept$gene_id)[kept$gene_id, , drop = FALSE]
coefficients <- lmFit(usage, design)$coefficients

results <- lapply(seq_along(contrast_names), function(i) {
  contrast <- contrasts[, i]
  used <- contrast != 0
  delta <- drop(coefficients[, used, drop = FALSE] %*% contrast[used])
  tested <- dmTest(d, contrast = contrast, verbose = 0, BPPARAM = parallel)
  genes <- DRIMSeq::results(tested)
  x <- DRIMSeq::results(tested, level = "feature")
  gene <- match(x$gene_id, genes$gene_id)
  x <- data.frame(
    contrast = contrast_names[i],
    gene_id = x$gene_id,
    gene_name = annotation$gene_name[match(x$gene_id, annotation$gene_id)],
    transcript_id = x$feature_id,
    delta_usage = delta[match(x$feature_id, kept$feature_id)],
    pvalue = x$pvalue,
    adj_pvalue = x$adj_pvalue,
    gene_pvalue = genes$pvalue[gene],
    gene_adj_pvalue = genes$adj_pvalue[gene]
  )
  x[order(x$gene_pvalue, x$gene_id, x$pvalue), ]
})
write.table(do.call(rbind, results), opt$output, sep = "\t", quote = FALSE, row.names = FALSE)
