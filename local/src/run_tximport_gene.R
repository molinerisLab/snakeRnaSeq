#!/usr/bin/env Rscript
# Usage: run_tximport_gene.R <transcript_to_gene.tsv> <counts.tsv> <tpm.tsv> <symbols.tsv> <sample,...> <abundance.h5,...>
# Sums the kallisto estimates of the transcripts by gene, with tximport.

suppressMessages({
  library(rhdf5)
  library(tximport)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop("Usage: run_tximport_gene.R <transcript_to_gene.tsv> <counts.tsv> <tpm.tsv> <symbols.tsv> <sample,...> <abundance.h5,...>")
}
files <- strsplit(args[6], ",", fixed = TRUE)[[1]]
names(files) <- strsplit(args[5], ",", fixed = TRUE)[[1]]

tx2gene <- read.delim(args[1], colClasses = "character", quote = "", comment.char = "")
ids <- as.character(h5read(files[1], "aux/ids"))
missing <- setdiff(ids, tx2gene$target_id)
if (length(missing)) stop(length(missing), " transcripts of ", files[1], " are not in ", args[1], ", for example ", missing[1])
tx2gene <- tx2gene[match(ids, tx2gene$target_id), ]
cat(sprintf("%d transcripts of %d genes\n", nrow(tx2gene), length(unique(tx2gene$gene_id))))

# "no" = raw estimated counts; correct for DESeq2, wrong for edgeR/voom without length offsets
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene[c("target_id", "gene_id")], countsFromAbundance = "no")

write_table <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
write_table(data.frame(Geneid = rownames(txi$counts), txi$counts, check.names = FALSE), args[2])
write_table(data.frame(Geneid = rownames(txi$abundance), txi$abundance, check.names = FALSE), args[3])

symbols <- unique(data.frame(Geneid = tx2gene$gene_id, Symbol = tx2gene$gene_name))
symbols <- symbols[order(symbols$Geneid, symbols$Symbol), ]
write_table(symbols[!duplicated(symbols$Geneid), ], args[4])
