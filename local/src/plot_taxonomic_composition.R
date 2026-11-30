
#!/usr/bin/env Rscript

# Taxonomic composition plot
#
# Snakemake:
#   rule plot_taxonomic_composition
#
# Standalone:
#   Rscript plot_taxonomic_composition.R \
#       counts.selected.tsv \
#       metadata.selected.tsv \
#       taxonomic_composition.pdf \
#       [top_taxa=10]


# ------------------------------------------------------------
# 1. Load helper functions
# ------------------------------------------------------------

helper_file <- "../../local/src/plot_helpers.R"

if (!file.exists(helper_file)) {
    stop(
        sprintf(
            "Helper file not found: %s",
            normalizePath(helper_file, mustWork = FALSE)
        )
    )
}

source(helper_file)

# ------------------------------------------------------------
# 2. Obtain inputs and parameters
# ------------------------------------------------------------

if (exists("snakemake")) {

    # Snakemake execution

    counts_file <- snakemake@input[["counts"]]
    metadata_file <- snakemake@input[["metadata"]]
    output_file <- snakemake@output[["pdf"]]

    top_taxa <- numeric_value(
        as.character(snakemake@params[["top_taxa"]]),
        "top_taxa",
        1L,
        20L,
        integer_only = TRUE
    )

} else {

    # Standalone execution

    args <- commandArgs(trailingOnly = TRUE)

    if (length(args) < 3L || length(args) > 4L) {
        fail(
            paste(
                "Usage: Rscript plot_taxonomic_composition.R",
                "COUNTS.tsv METADATA.tsv OUT.pdf [top_taxa]"
            )
        )
    }

    counts_file <- args[1L]
    metadata_file <- args[2L]
    output_file <- args[3L]

    top_taxa <- if (length(args) == 4L) {
        numeric_value(
            args[4L],
            "top_taxa",
            1L,
            20L,
            integer_only = TRUE
        )
    } else {
        10L
    }
}


# ------------------------------------------------------------
# 3. Validate input files
# ------------------------------------------------------------

if (!file.exists(counts_file)) {
    fail(sprintf("Count table not found: %s", counts_file))
}

if (!file.exists(metadata_file)) {
    fail(sprintf("Metadata file not found: %s", metadata_file))
}


# ------------------------------------------------------------
# 4. Read metadata and count table
# ------------------------------------------------------------

metadata <- sample_metadata(metadata_file)

tab <- read_tsv(counts_file)

annotation_columns <- c(
    "name",
    "taxonomy_id",
    "taxonomy_lvl"
)

require_columns(
    tab,
    annotation_columns,
    "Bracken count table"
)

if (nrow(tab) == 0L) {
    fail("The Bracken count table contains no taxa.")
}

check_ids(tab$taxonomy_id, "Taxon IDs")

if (
    anyNA(tab$name) ||
    any(!nzchar(trimws(tab$name)))
) {
    fail("Taxon names must be nonempty.")
}

# Arrange samples by batch, condition and sample
metadata <- metadata[
    order(
        metadata$batch,
        metadata$condition,
        metadata$sample
    ),
    ,
    drop = FALSE
]

# Extract taxon-by-sample count matrix
counts <- sample_count_matrix(
    tab,
    metadata,
    annotation_columns
)


# ------------------------------------------------------------
# 5. Calculate relative abundance
# ------------------------------------------------------------

library_totals <- colSums(counts)

if (
    any(!is.finite(library_totals)) ||
    any(library_totals <= 0)
) {
    fail(
        paste(
            "One or more libraries have zero or invalid",
            "total counts."
        )
    )
}

fractions <- sweep(
    counts,
    2L,
    library_totals,
    "/"
)

if (any(!is.finite(fractions))) {
    fail("Non-finite relative abundance values detected.")
}


# ------------------------------------------------------------
# 6. Rank taxa by mean relative abundance
# ------------------------------------------------------------

ranked <- order(
    -rowMeans(fractions),
    tab$taxonomy_id
)

top <- head(
    ranked,
    min(top_taxa, length(ranked))
)

labels <- tab$name[top]

# Resolve duplicate names and reserved Other label
duplicate_name <- (
    duplicated(labels) |
    duplicated(labels, fromLast = TRUE) |
    labels == "Other"
)

labels[duplicate_name] <- paste0(
    labels[duplicate_name],
    " (",
    tab$taxonomy_id[top][duplicate_name],
    ")"
)


# ------------------------------------------------------------
# 7. Group remaining taxa into Other
# ------------------------------------------------------------

remaining <- setdiff(
    seq_len(nrow(fractions)),
    top
)

other <- colSums(
    fractions[
        remaining,
        ,
        drop = FALSE
    ]
)

composition <- 100 * rbind(
    fractions[top, , drop = FALSE],
    Other = other
)

rownames(composition) <- c(
    labels,
    "Other"
)

# Verify that every library sums to 100%
stopifnot(
    all(abs(colSums(composition) - 100) < 1e-8)
)


# ------------------------------------------------------------
# 8. Define sample groups
# ------------------------------------------------------------

groups <- paste(
    metadata$batch,
    metadata$condition,
    sep = " / "
)

start_group <- c(
    TRUE,
    head(groups, -1L) != tail(groups, -1L)
)

x <- seq_len(nrow(metadata)) +
    0.8 * (cumsum(start_group) - 1)

group_labels <- tapply(
    x,
    factor(groups, levels = unique(groups)),
    mean
)


# ------------------------------------------------------------
# 9. Define colours
# ------------------------------------------------------------

colours <- c(
    grDevices::hcl.colors(
        length(top),
        "Dark 3"
    ),
    "#DCE4E9"
)


# ------------------------------------------------------------
# 10. Generate PDF
# ------------------------------------------------------------

write_pdf(
    output_file,

    max(
        10.5,
        0.28 * ncol(composition) + 4.1
    ),

    max(
        6.1,
        length(top) * 0.29 + 2
    ),

    function() {

        layout(
            matrix(1:2, nrow = 1),
            widths = c(7.0, 3.8)
        )

        # Main stacked bar plot
        par(
            mar = c(5.4, 4.9, 4.3, 0.2),
            las = 1,
            bty = "l"
        )

        plot(
            x,
            rep(0, length(x)),
            type = "n",
            xaxt = "n",
            yaxt = "n",
            xlim = range(x) + c(-0.5, 0.5),
            ylim = c(0, 100),
            xlab = "",
            ylab = "Relative abundance (%)"
        )

        axis(
            2,
            at = seq(0, 100, by = 25)
        )

        # Draw stacked bars
        for (i in seq_len(nrow(composition))) {

            bottom <- colSums(
                composition[
                    seq_len(i - 1L),
                    ,
                    drop = FALSE
                ]
            )

            rect(
                x - 0.41,
                bottom,
                x + 0.41,
                bottom + composition[i, ],
                col = colours[i],
                border = NA
            )
        }

        # Sample labels
        axis(
            1,
            at = x,
            labels = metadata$sample,
            las = 2,
            tick = FALSE,
            cex.axis = 0.75
        )

        # Batch / condition labels
        mtext(
            names(group_labels),
            side = 1,
            at = as.numeric(group_labels),
            line = 3.7,
            cex = 0.76
        )

        title(
            main = "Taxonomic composition by field library",
            line = 2.5
        )

        mtext(
            sprintf(
                "%d libraries | Top %d taxa by mean relative abundance plus Other",
                ncol(composition),
                length(top)
            ),
            side = 3,
            line = 1.0,
            cex = 0.82,
            col = "#475968"
        )

        # Taxonomic legend
        par(
            mar = c(0.5, 0.2, 0.5, 0.2)
        )

        plot.new()

        legend(
            "topleft",
            title = "Taxon",
            legend = c(labels, "Other"),
            fill = colours,
            border = NA,
            bty = "n",
            cex = 0.75
        )
    }
)
