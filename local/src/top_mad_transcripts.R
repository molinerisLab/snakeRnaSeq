#!/usr/bin/env Rscript
# ============================================================================
# Isoform-switching ranking by transcript-vs-gene MAD difference
# ============================================================================
# Produces isoform_switching.rnk (protein-coding, gene-symbol ranked by
# MAD_diff) for SnakeGSEA, plus EnrichR input / background lists.
#

#   the edgeR expression filter (CPM >= MIN_CPM in >= MIN_SAMPLES samples) is
#   now applied to transcripts BEFORE the MAD is computed. The previous gate
#   (Transcript_MAD > 0, i.e. effectively no expression filter; "TMM > 1 su
#   tutta la riga") was too permissive.
#
# Metric unchanged: MAD_diff = Transcript_MAD - Gene_MAD on log2(TMM + 1).
# Gene_MAD is taken from the independently TMM-normalized gene matrix
# (tximport_genes_counts.tmm.tsv), exactly as before.
#
# NOTE: for the proportion-based "stable gene / variable isoform" analysis see
# the separate script stable_gene_variable_isoform.R. The two are complementary
# and intentionally kept apart.
# ----------------------------------------------------------------------------

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(edgeR)
})

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
RAW_TX_FILE   <- "transcripts_counts.tsv"          # raw counts (for the filter)
TMM_TX_FILE   <- "transcripts_counts.tmm.tsv"       # TMM-normalized tx (for MAD)
TMM_GENE_FILE <- "tximport_genes_counts.tmm.tsv"    # TMM-normalized gene (for MAD)
ANNO_FILE     <- "gene_id_to_symbol.tsv"
GTF_CANDIDATES <- c(
  "Resources/gencode.v46.primary_assembly.annotation.gtf",
  "../Resources/gencode.v46.primary_assembly.annotation.gtf",
  "../../dataset/v1/Resources/gencode.v46.primary_assembly.annotation.gtf"
)

MIN_CPM     <- 1     # edgeR expression filter: CPM threshold
MIN_SAMPLES <- 10    # ... in at least this many samples
N_ENRICHR   <- 500   # top-N symbols for the EnrichR input list

# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------
cat("Loading TMM-normalized data...\n")
genes <- fread(TMM_GENE_FILE)
tx    <- fread(TMM_TX_FILE)
setnames(genes, 1, "Gene_ID")
setnames(tx, 1, "Transcript_ID")

cat("Mapping transcripts to genes...\n")
split_names <- strsplit(tx$Transcript_ID, "\\|")
tx[, Gene_ID := sapply(split_names, function(x) {
  if (length(x) >= 2) return(x[2]) else return(x[1])
})]

sample_cols <- setdiff(names(tx), c("Transcript_ID", "Gene_ID"))

# ---------------------------------------------------------------------------
# FIX (review ~006): edgeR expression filter BEFORE computing the MAD.
# Applied on RAW counts (cpm() needs raw), then carried to the TMM matrix.
# ---------------------------------------------------------------------------
cat(sprintf("Applying edgeR expression filter: CPM >= %d in >= %d samples...\n",
            MIN_CPM, MIN_SAMPLES))
raw <- fread(RAW_TX_FILE)
setnames(raw, 1, "Transcript_ID")

# align raw to the TMM transcript rows and the same sample columns
stopifnot(all(sample_cols %in% names(raw)))
raw_mat <- as.matrix(raw[match(tx$Transcript_ID, raw$Transcript_ID), ..sample_cols])
rownames(raw_mat) <- tx$Transcript_ID
if (anyNA(raw_mat[, 1])) {
  n_missing <- sum(is.na(raw_mat[, 1]))
  stop(sprintf("%d transcripts in %s not found in %s — cannot filter.",
               n_missing, TMM_TX_FILE, RAW_TX_FILE))
}

dge  <- DGEList(counts = raw_mat)
keep <- rowSums(cpm(dge) >= MIN_CPM) >= MIN_SAMPLES
cat(sprintf("  Transcripts passing filter: %d / %d (dropped %d)\n",
            sum(keep), length(keep), sum(!keep)))

tx <- tx[keep]   # <-- the fix: MAD is computed only on filtered transcripts

# ---------------------------------------------------------------------------
# MAD on log2(TMM + 1)  (metric unchanged)
# ---------------------------------------------------------------------------
cat("Calculating log2(TMM + 1) and MAD...\n")
genes_mat <- as.matrix(genes[, ..sample_cols])
tx_mat    <- as.matrix(tx[, ..sample_cols])

genes_log <- log2(genes_mat + 1)
tx_log    <- log2(tx_mat + 1)
gene_mad_values <- rowMads(genes_log)
tx_mad_values   <- rowMads(tx_log)

genes_mad_dt <- data.table(Gene_ID = genes$Gene_ID, Gene_MAD = gene_mad_values)
tx_mad_dt    <- data.table(Transcript_ID = tx$Transcript_ID,
                           Gene_ID = tx$Gene_ID,
                           Transcript_MAD = tx_mad_values)
merged_dt <- merge(tx_mad_dt, genes_mad_dt, by = "Gene_ID", all.x = TRUE)
merged_dt <- merged_dt[Transcript_MAD > 0]

cat("\n=========================================\n")
cat("TOP 10 TRANSCRIPTS WITH HIGHEST MAD:\n")
cat("=========================================\n")
top10_high_tx <- merged_dt[order(-Transcript_MAD)][seq_len(min(10, .N))]
print(top10_high_tx)
dir.create("plots", showWarnings = FALSE)
fwrite(top10_high_tx, "plots/top10_highest_transcript_MAD.csv")

cat("\n=========================================\n")
cat("HIGH-VARIANCE TRANSCRIPT vs LOW-VARIANCE GENE (isoform switching):\n")
cat("=========================================\n")
# Largest (Transcript_MAD - Gene_MAD): a transcript noisier than its gene,
# which is stable because anti-correlated isoforms keep the total steady.
merged_dt[, MAD_diff := Transcript_MAD - Gene_MAD]
top1000_switchers <- merged_dt[order(-MAD_diff)][seq_len(min(1000, .N))]
fwrite(top1000_switchers, "plots/top1000_isoform_switching.csv")
fwrite(merged_dt[order(-MAD_diff)], "plots/all_MAD_diff.csv")

# ---------------------------------------------------------------------------
# .rnk export for SnakeGSEA  (protein-coding, symbol-collapsed)
# ---------------------------------------------------------------------------
cat("\n=========================================\n")
cat("PREPARING .rnk FILE FOR SnakeGSEA:\n")
cat("=========================================\n")
anno_map <- fread(ANNO_FILE)

cat("Extracting protein-coding gene symbols from GTF...\n")
gtf_file <- GTF_CANDIDATES[file.exists(GTF_CANDIDATES)][1]
if (!is.na(gtf_file)) {
  cmd <- sprintf("awk '$3 == \"gene\" && /protein_coding/ {match($0, /gene_name \"([^\"]+)\"/, arr); if (arr[1] != \"\") print arr[1]}' %s", gtf_file)
  pc_genes <- unique(system(cmd, intern = TRUE))
  cat(sprintf("Found %d protein-coding genes in GTF.\n", length(pc_genes)))
} else {
  cat("Warning: GTF file not found. Skipping protein-coding filter.\n")
  pc_genes <- NULL
}

gsea_data <- merge(merged_dt, anno_map, by.x = "Gene_ID", by.y = "Geneid", all.x = TRUE)
gsea_data <- gsea_data[Symbol != Gene_ID & !is.na(Symbol)]
if (!is.null(pc_genes)) gsea_data <- gsea_data[Symbol %in% pc_genes]

rnk_df <- gsea_data[, .(Symbol, MAD_diff)]
rnk_df <- rnk_df[, .(MAD_diff = max(MAD_diff, na.rm = TRUE)), by = Symbol]
rnk_df <- rnk_df[!is.infinite(MAD_diff) & !is.na(MAD_diff)]
rnk_df <- rnk_df[order(-MAD_diff)]
fwrite(rnk_df, "isoform_switching.rnk", sep = "\t", col.names = FALSE)
cat(sprintf("Exported isoform_switching.rnk (%d genes).\n", nrow(rnk_df)))

cat("\n=========================================\n")
cat("EXPORTING TOP-N VARIABLE GENES FOR ENRICHR:\n")
cat("=========================================\n")
enrichr_targets <- head(rnk_df$Symbol, N_ENRICHR)
write.table(enrichr_targets, "plots/EnrichR_input_list.txt",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(sprintf("EnrichR input list: %d symbols.\n", length(enrichr_targets)))

write.table(rnk_df$Symbol, "plots/EnrichR_background_list.txt",
            quote = FALSE, row.names = FALSE, col.names = FALSE)
cat(sprintf("EnrichR background list: %d genes.\n", nrow(rnk_df)))
cat("Done.\n")
