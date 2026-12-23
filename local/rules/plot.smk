#: @module: Plots and summary tables: where the reads fall in the genome, reads sequenced, mapped and classified by
#: Kraken2, species found by Bracken, and transcripts that vary more than their gene.

PLOT_SPECIES = {
    "TOP_SPECIES": 10,
    "MIN_PREVALENCE": 0.9,
    "HEATMAP_SPECIES": 30,
    "SPECIES": "Staphylococcus aureus",
    **(config.get("METAGENOME_PLOTS") or {}),
}
PLOT_SPECIES_FILE = PLOT_SPECIES["SPECIES"].lower().replace(" ", "_")
HEATMAP_TOP = f"heatmap.top{config['HEATMAP']['N_TOP']}"


def contaminant_info(key):
    """Taxonomy IDs under CONTAMINANT_INFO, those that remove_taxid_reads takes out before the second Kraken2 run."""
    taxids = [int(taxid) for taxid in (config.get("CONTAMINANT_INFO") or {}).get(key) or []]
    return [str(taxid) for taxid in taxids if taxid != 0]   # 0 is no taxon, but the unclassified reads


# =============================================================================
# 1. TARGETS
# =============================================================================

#:
#: @summary: Draw all the plots of the metagenomic analysis
#: @tags: unmapped reads, visualization, target
#:
rule all_metagenome_plots:
    input:
        #: Interactive Krona chart of each sample; HTML.
        krona=expand("krona_html/{sample}.krona.html", sample=SAMPLES),
        #: Reads sequenced, unmapped and classified in each sample; images.
        reads=[
            "plots/sequencing_depth_overview.jpg",
            "plots/mapped_unmapped_percentage.jpg",
            "plots/stacked_kraken_unmapped_overview.jpg",
            "plots/stacked_unmapped_kraken_percent_with_9606.png",
            "plots/classified_vs_human_contaminant_barplot_normalized.png",
        ],
        #: Most abundant species and the species chosen in the configuration; images.
        species=[
            f"plots/top{PLOT_SPECIES['TOP_SPECIES']}_species_overall_stacked.png",
            f"plots/heatmap_top{PLOT_SPECIES['HEATMAP_SPECIES']}_species.png",
        ],
        #: Taxa found in every sample; CSV.
        common="results/common_taxa.csv"

#:
#: @summary: Compare the species found with GTDB and with the standard database
#: @tags: unmapped reads, visualization, target
#: Runs Kraken2 once more for each sample, with the database of the first run.
#:
rule all_database_comparison:
    input:
        #: Mean fraction of each species with one database against the other; PNG.
        scatter="plots/bracken_gtdb_vs_standard_scatter.png"

#:
#: @summary: Rank the genes by isoform switching between samples
#: @tags: isoforms, target
#:
rule all_isoform_switching:
    input:
        #: Highest score of each protein-coding gene, in decreasing order, for GSEA; tab-separated, no header.
        ranking="isoform_switching.rnk"


# =============================================================================
# 2. ALIGNED READS
# =============================================================================

#:
#: @summary: Draw the share of the reads in exons, introns and intergenic regions, for each sample
#: @tags: qc, visualization
#: Counts tags, as RSeQC does: a spliced read counts once for each aligned block. A high share of introns or
#: intergenic regions points to immature RNA or to DNA in the sample.
#:
rule plot_read_distribution:
    input:
        #: Tags in each region, one file per sample.
        distribution=expand("rseqc/{sample}.read_distribution.txt", sample=SAMPLES)
    output:
        #: One bar per sample, in the order of the sample sheet; PDF.
        pdf="rseqc/reads_distribution_summary.pdf"
    shell:
        """
        Rscript --vanilla ../../local/src/plotReadDistributionSummary.R {output.pdf} {input.distribution}
        """


# =============================================================================
# 3. ISOFORMS
# =============================================================================

#:
#: @summary: List the gene of each transcript of the combined transcriptome
#: @tags: isoforms
#: The gene of an annotated transcript is in its GENCODE name. A new transcript has the gene that gffcompare gave it.
#:
rule transcript_to_gene:
    input:
        #: Annotated and new transcripts; FASTA.
        fasta="kallisto_output/combined_transcriptome.fa",
        #: Gene of each new transcript; tab-separated, with header.
        #: Columns: transcript_id, gene_id, gene_name, class_code, sample_cnt
        new_transcripts="kallisto_output/new_transcripts.tsv"
    output:
        #: One row per transcript, named as in the kallisto output; tab-separated, with header.
        #: Columns: target_id, gene_id, gene_name
        table="transcript_to_gene.tsv"
    run:
        with open(input.new_transcripts) as f:
            next(f)
            new = dict((fields[0], fields[1:3]) for fields in (line.rstrip("\n").split("\t") for line in f))

        with open(input.fasta) as f, open(output.table, "w") as out:
            print("target_id", "gene_id", "gene_name", sep="\t", file=out)
            for line in f:
                if not line.startswith(">"):
                    continue
                target = line[1:].split()[0]
                fields = target.split("|")
                if len(fields) > 5:
                    gene, name = fields[1], fields[5]
                elif target in new:
                    gene, name = new[target]
                else:
                    raise ValueError(f"No gene for the transcript {target} of {input.fasta}")
                print(target, gene, gene if name in ("", "-") else name, sep="\t", file=out)

#:
#: @summary: Sum the kallisto estimates of the transcripts by gene
#: @tags: expression, isoforms, counting
#: Uses tximport. The new isoforms count for the gene they belong to. The counts are the raw estimates: they do not
#: correct for a gene that uses longer transcripts in some samples.
#:
rule generate_gene_counts:
    input:
        #: kallisto estimates of each sample; HDF5.
        h5=expand("kallisto_PsiCLASS_idx_combined/{sample}/abundance.h5", sample=SAMPLES),
        #: Gene of each transcript; tab-separated, with header.
        #: Columns: target_id, gene_id, gene_name
        genes="transcript_to_gene.tsv"
    output:
        #: Estimated counts, not normalised; tab-separated, with header.
        #: Columns: Geneid, and one per sample
        counts="tximport_genes_counts.tsv",
        #: Transcripts per million; tab-separated, with header.
        #: Columns: Geneid, and one per sample
        tpm="tximport_genes_tpm.tsv",
        #: One symbol per gene; tab-separated, with header.
        #: Columns: Geneid, Symbol
        gene_map="gene_id_to_symbol.tsv"
    params:
        names=",".join(SAMPLES),
        files=lambda wildcards, input: ",".join(input.h5)
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        Rscript --vanilla ../../local/src/run_tximport_gene.R {input.genes} {output.counts} {output.tpm} \
            {output.gene_map} "{params.names}" "{params.files}"
        """

#:
#: @summary: Rank the genes with a transcript that varies between samples more than the gene itself
#: @tags: isoforms, expression
#: A transcript that varies while its gene is stable suggests that the gene switches isoform. The score is the median
#: absolute deviation of the transcript minus that of its gene, both on log2(CPM + 1) after TMM. It does not use the
#: groups of samples and gives no p-value: DREAMSEQ tests the differences between groups.
#: Only transcripts with enough reads are used, as set by EXPRESSED_GENES_MIN_CPM and MIN_NUM_OF_EXPRESSED_SAMPLE.
#:
rule plot_top_mad_transcripts:
    input:
        #: CPM of the expressed genes after TMM; tab-separated, with header.
        genes_tmm="tximport_genes_counts.tmm.tsv",
        #: CPM of the expressed transcripts after TMM; tab-separated, with header.
        tx_tmm="transcripts_counts.tmm.tsv",
        #: Estimated counts of the transcripts, not normalised; tab-separated, with header.
        tx_counts="transcripts_counts.tsv",
        #: Gene of each transcript; tab-separated, with header.
        #: Columns: target_id, gene_id, gene_name
        genes="transcript_to_gene.tsv",
        #: Gene annotation, to know the protein-coding genes; GTF.
        gtf=GENCODE_ANNOTATION_GTF
    output:
        #: Highest score of each protein-coding gene, in decreasing order, for GSEA; tab-separated, no header.
        #: Columns: symbol, MAD_diff
        rnk="isoform_switching.rnk",
        #: The 10 transcripts that vary most; CSV.
        #: Columns: Gene_ID, Transcript_ID, Transcript_MAD, Gene_MAD
        top10_tx="plots/top10_highest_transcript_MAD.csv",
        #: The 1000 transcripts with the highest score; CSV.
        #: Columns: Gene_ID, Transcript_ID, Transcript_MAD, Gene_MAD, MAD_diff
        top1000_switch="plots/top1000_isoform_switching.csv",
        #: All the transcripts, with the same columns; CSV.
        all_mad="plots/all_MAD_diff.csv",
        #: Symbols of the first 500 genes of the ranking, to paste in EnrichR.
        enrichr_in="plots/EnrichR_input_list.txt",
        #: Symbols of all the genes of the ranking, as background for EnrichR.
        enrichr_bg="plots/EnrichR_background_list.txt"
    params:
        min_cpm=config["DGE"]["EXPRESSED_GENES_MIN_CPM"],
        min_samples=config["DGE"]["MIN_NUM_OF_EXPRESSED_SAMPLE"]
    shell:
        """
        Rscript --vanilla ../../local/src/top_mad_transcripts.R \
            --raw_transcripts {input.tx_counts} --tmm_transcripts {input.tx_tmm} --tmm_genes {input.genes_tmm} \
            --transcript_to_gene {input.genes} --gtf {input.gtf} \
            --min_cpm {params.min_cpm} --min_samples {params.min_samples} \
            --rnk {output.rnk} --plots_dir plots
        """

#:
#: @summary: List the genes of the heatmap, from top to bottom
#: @tags: expression
#:
rule extract_genes_heatmap:
    input:
        #: Heatmap of the most variable genes, as pheatmap object; RDS.
        rds=f"{HEATMAP_TOP}.Rds"
    output:
        #: One gene per line, named as in the count table.
        genes=f"{HEATMAP_TOP}.genes.txt"
    shell:
        """
        Rscript --vanilla ../../local/src/extract_genes_from_heatmap_rds.R {input.rds} {output.genes}
        """

#:
#: @summary: Extract the sequences of all the transcripts of the genes in the heatmap
#: @tags: isoforms, expression
#: Genes that are not in the transcriptome are left out, and named in the output of the command.
#:
rule extract_fasta:
    input:
        #: Genes, by symbol or by ID; one per line.
        genes=f"{HEATMAP_TOP}.genes.txt",
        #: Gene of each transcript; tab-separated, with header.
        #: Columns: target_id, gene_id, gene_name
        table="transcript_to_gene.tsv",
        #: Annotated and new transcripts; FASTA.
        fasta="kallisto_output/combined_transcriptome.fa"
    output:
        #: Transcripts in the order of the genes; FASTA.
        fasta=f"{HEATMAP_TOP}.transcripts.fa"
    shell:
        """
        Rscript --vanilla ../../local/src/extract_fasta.R {input.genes} {input.table} {input.fasta} {output.fasta}
        """


# =============================================================================
# 4. SEQUENCED, UNMAPPED AND CLASSIFIED READS
# =============================================================================

#:
#: @summary: Count the reads given to the aligner and those left unmapped, for each sample
#: @tags: unmapped reads, qc
#: The first are the reads left by the trimming. The second are the reads given to the first Kraken2 run. With
#: paired-end data both count pairs, and a pair is unmapped when neither mate maps.
#:
rule generate_depth_stats:
    input:
        #: Alignments of each sample by SAM flag, with the unmapped reads; samtools flagstat.
        flagstat=expand("qc/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        #: Report of the first Kraken2 run on the unmapped reads of each sample; tab-separated, no header.
        kreports=expand("kreports/{sample}.k2report", sample=SAMPLES)
    output:
        #: Reads given to the aligner; CSV.
        #: Columns: name, sequencing_depth
        seq="plots/sequencing_depth.csv",
        #: Reads left unmapped; CSV.
        #: Columns: name, unmapped_depth
        unmap="plots/unmapped_depth.csv"
    params:
        samples=SAMPLES,
        mates=2 if config["LAYOUT"] == "PAIRED" else 1
    shell:
        r"""
        echo "name,sequencing_depth" > {output.seq}
        echo "name,unmapped_depth" > {output.unmap}
        for sample in {params.samples}; do
            awk -v s="$sample" '$NF == "primary" {{printf "%s,%.0f\n", s, $1 / {params.mates}; found = 1}}
                END {{if (!found) {{print "No primary line in the flagstat of " s > "/dev/stderr"; exit 1}}}}' \
                "qc/alignment/$sample.flagstat.txt" >> {output.seq}
            awk -F '\t' -v s="$sample" \
                '$(NF-2) == "U" || $(NF-2) == "R" {{n += $2}} END {{printf "%s,%.0f\n", s, n}}' \
                "kreports/$sample.k2report" >> {output.unmap}
        done
        """

#:
#: @summary: Join in one table the sequenced, unmapped and classified reads of all samples
#: @tags: unmapped reads, qc
#: Human and contaminant reads are those of the taxa in CONTAMINANT_INFO and of the taxa below them. They come from
#: the first Kraken2 run, before these reads are taken out.
#:
rule merge_kraken_stats:
    input:
        #: Reads given to the aligner; CSV.
        #: Columns: name, sequencing_depth
        seq="plots/sequencing_depth.csv",
        #: Reads left unmapped; CSV.
        #: Columns: name, unmapped_depth
        unmap="plots/unmapped_depth.csv",
        #: Report of the first Kraken2 run on the unmapped reads of each sample; tab-separated, no header.
        kreports=expand("kreports/{sample}.k2report", sample=SAMPLES)
    output:
        #: One row per sample, with numbers of reads or of pairs; CSV.
        #: Columns: name, sequencing_depth, unmapped_depth, kraken_input_reads, kraken_unclassified_reads,
        #: kraken_classified_reads, kraken_human_reads, kraken_contaminant_reads
        table="plots/master_kraken_stats.csv"
    params:
        human=contaminant_info("humanID"),
        contaminant=contaminant_info("contaminant")
    shell:
        """
        python ../../local/src/merge_kraken_stats.py \
            --sequencing-csv {input.seq} \
            --unmapped-csv {input.unmap} \
            --kreport-dir kreports \
            --human-taxids {params.human} \
            --contaminant-taxids {params.contaminant} \
            --output-csv {output.table}
        """

#:
#: @summary: Draw the number of reads of the samples and those far from the median
#: @tags: qc, visualization
#: A sample is an outlier when it has 25% more or fewer reads than the median.
#:
rule plot_depth:
    input:
        #: Reads given to the aligner; CSV.
        #: Columns: name, sequencing_depth
        table="plots/sequencing_depth.csv"
    output:
        #: Samples in order of depth, without names; JPEG.
        overview="plots/sequencing_depth_overview.jpg",
        #: Outliers with their names, as horizontal bars; JPEG.
        outliers="plots/sequencing_depth_outliers_readable.jpg",
        #: The same outliers as vertical bars, for slides; JPEG.
        outliers_wide="plots/sequencing_depth_outliers_readable_16x9.jpg",
        #: Distribution of the depth as a density curve; JPEG.
        density="plots/sequencing_depth_density_16x9.jpg",
        #: The same distribution as violin and box plot; JPEG.
        violin="plots/sequencing_depth_violin_16x9.jpg"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_depth.R {input.table} plots/
        """

#:
#: @summary: Draw the number and the percentage of unmapped reads of the samples
#: @tags: unmapped reads, qc, visualization
#: A sample is an outlier when it has 25% more or fewer unmapped reads than the median.
#:
rule plot_stacked_depth:
    input:
        #: Reads left unmapped; CSV.
        #: Columns: name, unmapped_depth
        unmap="plots/unmapped_depth.csv",
        #: Reads given to the aligner; CSV.
        #: Columns: name, sequencing_depth
        seq="plots/sequencing_depth.csv"
    output:
        #: Unmapped reads of all samples in increasing order, without names; JPEG.
        overview="plots/unmapped_reads_overview.jpg",
        #: Outliers with their names; JPEG.
        outliers="plots/unmapped_reads_outliers_16x9.jpg",
        #: Mapped and unmapped reads as percentage of those given to the aligner; JPEG.
        percentage="plots/mapped_unmapped_percentage.jpg",
        #: The quarter of the samples with the highest percentage of unmapped reads, with names; JPEG.
        top25="plots/top25_unmapped_percentage.jpg"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_stacked_depth.R {input.unmap} {input.seq} plots/
        """

#:
#: @summary: Draw how many of the unmapped reads Kraken2 classifies
#: @tags: unmapped reads, visualization
#: Human reads are among the classified ones. A sample is an outlier when it has 25% more or fewer classified reads
#: than the median.
#:
rule plot_kraken_unmapped:
    input:
        #: Sequenced, unmapped and classified reads of each sample; CSV with header.
        table="plots/master_kraken_stats.csv"
    output:
        #: Classified over unmapped reads, all samples, logarithmic scale; JPEG.
        overview="plots/stacked_kraken_unmapped_overview.jpg",
        #: The same on a linear scale; JPEG.
        overview_linear="plots/stacked_kraken_unmapped_overview_linear.jpg",
        #: Outliers with their names, logarithmic scale; JPEG.
        outliers="plots/stacked_kraken_unmapped_outliers_16x9.jpg",
        #: The same on a linear scale; JPEG.
        outliers_linear="plots/stacked_kraken_unmapped_outliers_16x9_linear.jpg"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_kraken_unmapped.R {input.table} plots/
        """

#:
#: @summary: Draw the percentage of human, other classified and unclassified reads among the unmapped ones
#: @tags: unmapped reads, visualization
#:
rule plot_pct:
    input:
        #: Sequenced, unmapped and classified reads of each sample; CSV with header.
        table="plots/master_kraken_stats.csv"
    output:
        #: One bar per sample, without names, in order of the human percentage; PNG.
        png="plots/stacked_unmapped_kraken_percent_with_9606.png"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_pct.R {input.table} plots/
        """

#:
#: @summary: Draw the human, contaminant, other classified and unclassified reads among the unmapped ones
#: @tags: unmapped reads, visualization
#: Contaminants are the taxa listed in CONTAMINANT_INFO: with none in the list this group is empty.
#:
rule reads_human_contam_classified:
    input:
        #: Sequenced, unmapped and classified reads of each sample; CSV with header.
        table="plots/master_kraken_stats.csv"
    output:
        #: Reads per million reads given to the aligner, one bar per sample; PNG.
        normalized="plots/classified_vs_human_contaminant_barplot_normalized.png",
        #: Percentage of the unmapped reads, one bar per sample; PNG.
        percentage="plots/classified_vs_human_contaminant_barplot_percentage.png"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_reads.R {input.table} {output.normalized} {output.percentage}
        """


# =============================================================================
# 5. TAXA
# =============================================================================

#:
#: @summary: Convert the Bracken report of one sample to the text format of Krona
#: @tags: unmapped reads, conversion
#: Keeps only the main ranks, from domain to species.
#:
rule krona_txt:
    input:
        #: Kraken2 report with the reads that Bracken moved to species; tab-separated, no header.
        report="breports_filtered/{sample}.breport"
    output:
        #: Reads of each taxon and the names of the taxa above it; tab-separated, no header.
        text="b_krona_txt/{sample}.b.krona.txt"
    shell:
        """
        kreport2krona.py -r {input.report} -o {output.text} --no-intermediate-ranks
        """

#:
#: @summary: Draw the interactive Krona chart of the taxa found in one sample
#: @tags: unmapped reads, visualization
#:
rule krona_html:
    input:
        #: Reads of each taxon and the names of the taxa above it; tab-separated, no header.
        text="b_krona_txt/{sample}.b.krona.txt"
    output:
        #: Nested pie chart to open in a browser; HTML.
        html="krona_html/{sample}.krona.html"
    shell:
        """
        ktImportText {input.text},{wildcards.sample} -o {output.html}
        """

#:
#: @summary: List the taxa found by Bracken in every sample
#: @tags: unmapped reads
#: A taxon is in a sample when Bracken gives it at least one read, after the filter set by braken_min_reads.
#:
rule common_taxa_in_samples:
    input:
        #: Reads of each taxon, by sample; tab-separated, with header.
        num="bracken_merged_abbundances.num.txt",
        #: The same as fraction of the reads of the sample; tab-separated, with header.
        frac="bracken_merged_abbundances.frac.txt"
    output:
        #: Taxa in decreasing order of mean fraction; CSV.
        #: Columns: name, taxonomy_id, taxonomy_lvl, mean_fraction, min_fraction, min_reads, total_reads
        table="results/common_taxa.csv"
    shell:
        """
        Rscript --vanilla ../../local/src/common_taxa.R {input.num} {input.frac} {output.table}
        """

#:
#: @summary: Draw the most abundant species of the cohort
#: @tags: unmapped reads, visualization
#: Takes the TOP_SPECIES species with the highest mean fraction. In the same folder it writes the same plot and table
#: for the species in all samples and for those in at least MIN_PREVALENCE of the samples, if there are any.
#: The fractions are of the reads that Bracken gives to a species, not of all the unmapped reads.
#:
rule plot_bracken_overview:
    input:
        #: Fraction of the reads of the sample in each species; tab-separated, with header.
        frac="bracken_merged_abbundances.frac.txt",
        #: Reads of each species; tab-separated, with header.
        num="bracken_merged_abbundances.num.txt"
    output:
        #: Fractions and reads of these species in each sample, as stacked bars; PNG.
        png=f"plots/top{PLOT_SPECIES['TOP_SPECIES']}_species_overall_stacked.png",
        #: The same species over the whole cohort; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, n_present_frac, n_present_num, mean_fraction, total_fraction,
        #: total_counts
        table=f"plots/top{PLOT_SPECIES['TOP_SPECIES']}_species_overall.tsv"
    params:
        top=PLOT_SPECIES["TOP_SPECIES"],
        prevalence=PLOT_SPECIES["MIN_PREVALENCE"]
    shell:
        """
        Rscript --vanilla ../../local/src/plot.R {input.frac} {input.num} {params.top} {params.prevalence} plots/
        """

#:
#: @summary: Draw the heatmap of the most abundant species and the reads of one chosen species
#: @tags: unmapped reads, visualization
#: The heatmap has the HEATMAP_SPECIES species with the highest mean fraction, as log10 of the fraction: a species
#: that is not in the sample has the lowest value, -5. The chosen species is SPECIES in METAGENOME_PLOTS.
#:
rule plot_bracken_detailed:
    input:
        #: Reads of each species, by sample; tab-separated, with header.
        num="bracken_merged_abbundances.num.txt"
    output:
        #: Species by samples, both clustered; PNG.
        heatmap=f"plots/heatmap_top{PLOT_SPECIES['HEATMAP_SPECIES']}_species.png",
        #: Reads of the chosen species against their fraction in the sample, one point per sample; PNG.
        scatter=f"plots/{PLOT_SPECIES_FILE}_marginal_scatter.png"
    params:
        species=PLOT_SPECIES["SPECIES"],
        top=PLOT_SPECIES["HEATMAP_SPECIES"]
    shell:
        """
        Rscript --vanilla ../../local/src/bracken_plots.R {input.num} {params.species:q} {params.top} plots/
        """

#:
#: @summary: Compare the species found in the same reads with GTDB and with the standard database
#: @tags: unmapped reads, visualization
#: GTDB is the database of the second Kraken2 run (kraken_db), the standard one that of the first (kraken_db_pass1).
#: Species are matched by name, since the two taxonomies have different IDs: a species that GTDB renames counts as
#: found by one database only. GTDB has only bacteria and archaea, so fungi and viruses are always on one side.
#:
rule plot_bracken_gtdb_comparison:
    input:
        #: Reads and fractions of each species with the standard database; tab-separated, with header.
        standard="bracken_merged_abbundances_standard.txt",
        #: Reads and fractions of each species with GTDB; tab-separated, with header.
        gtdb="bracken_merged_abbundances.txt"
    output:
        #: Mean fraction of each species with one database against the other; PNG.
        scatter="plots/bracken_gtdb_vs_standard_scatter.png",
        #: The 25 species with the largest difference; PNG.
        delta="plots/bracken_gtdb_vs_standard_delta_top.png",
        #: All the species, from the largest difference; tab-separated, with header.
        #: Columns: name, mean_fraction_standard, mean_fraction_gtdb, samples_standard, samples_gtdb, delta, found_in
        table="plots/bracken_gtdb_vs_standard_species_stats.tsv"
    shell:
        """
        Rscript --vanilla ../../local/src/plot_bracken_gtdb_comparison.R {input.standard} {input.gtdb} plots/ 25
        """
