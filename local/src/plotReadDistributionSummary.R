#!/usr/bin/env Rscript
# Usage: plotReadDistributionSummary.R <output.pdf> <sample.read_distribution.txt> ...
# Share of the tags of each sample in exons, introns and intergenic regions, from read_distribution.py (RSeQC).

library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: plotReadDistributionSummary.R <output.pdf> <sample.read_distribution.txt> ...")
files <- args[-1]
samples <- sub("\\.read_distribution\\.txt$", "", basename(files))

read_one <- function(path) {
  lines <- readLines(path)
  total <- as.numeric(sub("^Total Tags +", "", grep("^Total Tags ", lines, value = TRUE)))
  rows <- strsplit(trimws(grep("^(CDS|5'UTR|3'UTR|Introns|TSS|TES)", lines, value = TRUE)), " +")
  tags <- setNames(as.numeric(vapply(rows, `[`, "", 3)), vapply(rows, `[`, "", 1))
  if (length(total) != 1 || length(tags) != 10) stop(path, " is not a table of read_distribution.py")
  # The 10 kb regions already contain those of 1 and 5 kb.
  regions <- c(
    "Coding exons" = tags[["CDS_Exons"]],
    "5' UTR" = tags[["5'UTR_Exons"]],
    "3' UTR" = tags[["3'UTR_Exons"]],
    "Introns" = tags[["Introns"]],
    "Within 10 kb of a gene" = tags[["TSS_up_10kb"]] + tags[["TES_down_10kb"]]
  )
  c(regions, "Other intergenic" = total - sum(regions)) / max(total, 1)
}

shares <- vapply(files, read_one, numeric(6))
data <- data.frame(
  sample = factor(rep(samples, each = nrow(shares)), levels = rev(samples)),
  region = factor(rep(rownames(shares), length(files)), levels = rev(rownames(shares))),
  share = as.vector(shares)
)

plot <- ggplot(data, aes(share, sample, fill = region)) +
  geom_col(width = 0.85) +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  scale_fill_manual(
    values = c("Coding exons" = "#08519c", "5' UTR" = "#4292c6", "3' UTR" = "#9ecae1", "Introns" = "#fd8d3c",
               "Within 10 kb of a gene" = "#bdbdbd", "Other intergenic" = "#737373"),
    breaks = rownames(shares)
  ) +
  labs(title = "Where the reads fall", x = "Tags (aligned blocks) of the sample", y = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), legend.position = "top", plot.margin = margin(5, 20, 5, 5))

ggsave(args[1], plot, width = 10, height = max(4, 1.5 + 0.22 * length(files)), limitsize = FALSE)
