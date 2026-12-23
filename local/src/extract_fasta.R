#!/usr/bin/env Rscript
# Usage: extract_fasta.R <names.txt> <transcript_to_gene.tsv> <transcriptome.fa> <output.fa>
# Sequences of the transcripts of the listed genes, in the order of the list. A name can be a gene symbol, a gene ID
# with or without version, or a transcript as named in the transcriptome.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: extract_fasta.R <names.txt> <transcript_to_gene.tsv> <transcriptome.fa> <output.fa>")

wanted <- unique(readLines(args[1]))
transcripts <- read.delim(args[2], colClasses = "character", quote = "", comment.char = "")
keys <- with(transcripts, data.frame(target_id, gene_name, gene_id, sub("\\.[0-9]+$", "", gene_id)))
position <- do.call(pmin, c(lapply(keys, match, wanted), na.rm = TRUE))
found <- transcripts$target_id[order(position, na.last = NA)]
absent <- setdiff(wanted, unlist(keys))
if (!length(found)) stop("None of the names in ", args[1], " is in ", args[2])
if (length(absent)) message(length(absent), " of ", length(wanted), " names have no transcript: ", toString(head(absent, 10)))

names_file <- tempfile()
writeLines(found, names_file)
status <- system2("samtools", c("faidx", "-r", shQuote(names_file), "-o", shQuote(args[4]), shQuote(args[3])))
if (status != 0) stop("samtools faidx failed")
cat(length(found), "transcripts of", length(wanted) - length(absent), "names\n")
