#: @module: Quality control of the raw reads (FastQC) and of the alignments (samtools flagstat), and
#: the three MultiQC reports that collect these results with those of trimming, STAR and RSeQC.

# =============================================================================
# 1. MULTIQC REPORTING
# =============================================================================

QC_READS = ("R1", "R2") if config["LAYOUT"] == "PAIRED" else ("R1",)
QC_STAR_LOG = {
    "single_pass": "Results/star/{sample}/Log.final.out",
    "two_pass_manual": "Results/pass2/{sample}/Log.final.out",
    "two_pass_basic": "star_2pass/{sample}/Log.final.out",
}[config["STAR_MODE"]] if config["aligner"] == "star" else None
QC_TRIMMING_REPORTS = (
    expand("fastq/fastq_trimmed/fastp/{sample}.json", sample=SAMPLES)
    if config["TRIMMER"] == "fastp"
    else expand(
        "fastq/fastq_trimmed/trimgalore/{sample}_{read}.fastq.gz_trimming_report.txt",
        sample=SAMPLES, read=QC_READS,
    )
)

#:
#: @summary: Check the quality of one raw FASTQ file with FastQC
#: @tags: qc
#: Runs on the reads before trimming.
#:
rule fastqc:
    input:
        #: Raw reads 1 or 2 of one sample; gzipped FASTQ.
        reads="fastq/{sample}_{read}.fastq.gz"
    output:
        #: FastQC report, to read in a browser.
        html="fastqc/{sample}_{read}_fastqc.html",
        #: The same results as text tables and images, read by MultiQC.
        zip="fastqc/{sample}_{read}_fastqc.zip"
    wildcard_constraints:
        read="R[12]"
    threads: 2
    log:
        "logs/fastqc/{sample}_{read}.log"
    wrapper:
        "v3.3.6/bio/fastqc"

#:
#: @summary: Collect the raw-read quality and the trimming results of all samples in one report
#: @tags: qc, report
#: MultiQC also writes the values behind the plots to a folder with the report's name and the
#: suffix _data, which Snakemake does not track.
#:
rule multiqc_fastq:
    input:
        #: FastQC reports of the raw reads; not shown in the report, requested so that they are made.
        fastqc_html=expand("fastqc/{s}_{p}_fastqc.html", s=SAMPLES, p=QC_READS),
        #: FastQC results of the raw reads.
        fastqc_zip=expand("fastqc/{s}_{p}_fastqc.zip", s=SAMPLES, p=QC_READS),
        #: fastp JSON reports or Trim Galore text reports, as set by TRIMMER.
        trimming_reports=QC_TRIMMING_REPORTS
    output:
        #: MultiQC report with a FastQC section and a fastp or Cutadapt section.
        report="multiqc_report.html"
    conda:
        "transcript_env.yaml"
    log:
        "logs/multiqc/fastq.log"
    shell:"""
        multiqc -f -n {output:q} {input.fastqc_zip:q} {input.trimming_reports:q} > {log:q} 2>&1
    """

#:
#: @summary: Collect the RSeQC results and the raw-read quality of all samples in one report
#: @tags: qc, report
#: As for multiqc_fastq, the values behind the plots go to an untracked _data folder.
#:
rule multiqc_report_rseqc:
    input:
        #: Read coverage along the housekeeping genes, from 5' to 3'.
        gene_body_coverage=expand("rseqc/{sample}.geneBodyCoverage.txt", sample=SAMPLES),
        #: Fraction of reads that fit each strand orientation.
        infer_experiment=expand("rseqc/{sample}.infer_experiment.txt", sample=SAMPLES),
        #: Splice junctions found in growing subsets of the reads; an R script MultiQC reads the values from.
        junction_saturation=expand("rseqc/{sample}.junctionSaturation_plot.r", sample=SAMPLES),
        #: Read duplication, counted by mapping position.
        duplication=expand("rseqc/{sample}.pos.DupRate.xls", sample=SAMPLES),
        #: Reads falling in coding exons, UTRs, introns and intergenic regions.
        read_distribution=expand("rseqc/{sample}.read_distribution.txt", sample=SAMPLES),
        #: Number of reads in each mapping category.
        bam_stat=expand("rseqc/{sample}.bam_stat.txt", sample=SAMPLES),
        #: FastQC results of the raw reads.
        fastqc_zip=expand("fastqc/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=QC_READS)
    output:
        #: MultiQC report with one RSeQC section per result above and a FastQC section.
        report="multiqc_report.rseqc.html"
    conda:
        "transcript_env.yaml"
    log:
        "logs/multiqc/rseqc.log"
    shell: """
        multiqc -f -n {output:q} {input:q} > {log:q} 2>&1
    """

#:
#: @summary: Count the alignments of one sample by SAM flag with samtools flagstat
#: @tags: qc
#: Counts BAM records, not reads: a read aligned to several places has one record for each
#: alignment that was written.
#:
rule samtools_flagstat:
    input:
        #: Alignments of one sample, sorted by coordinate; BAM.
        bam="aligned/{sample}.bam"
    output:
        #: One line per category (mapped, properly paired, ...), as "passed + failed" counts of the
        #: sequencer's quality flag; read by MultiQC.
        flagstat="qc/alignment/{sample}.flagstat.txt"
    conda:
        "transcript_env.yaml"
    log:
        "logs/samtools_flagstat/{sample}.log"
    shell:
        "samtools flagstat {input:q} > {output:q} 2> {log:q}"

#:
#: @summary: Collect the alignment statistics and the raw-read quality of all samples in one report
#: @tags: qc, report
#: As for multiqc_fastq, the values behind the plots go to an untracked _data folder.
#:
rule multiqc_alignment:
    input:
        #: FastQC reports of the raw reads; not shown in the report, requested so that they are made.
        fastqc_html=expand("fastqc/{sample}_{read}_fastqc.html", read=QC_READS, sample=SAMPLES),
        #: FastQC results of the raw reads.
        fastqc_zip=expand("fastqc/{sample}_{read}_fastqc.zip", read=QC_READS, sample=SAMPLES),
        #: Alignment counts by SAM flag.
        flagstat=expand("qc/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        #: STAR's final mapping statistics, from the run set by STAR_MODE; none when the aligner
        #: is not STAR.
        star_logs=expand(QC_STAR_LOG, sample=SAMPLES) if QC_STAR_LOG else []
    output:
        #: MultiQC report with samtools, STAR and FastQC sections.
        report="multiqc_report.alignment.html"
    conda:
        "transcript_env.yaml"
    log:
        "logs/multiqc/alignment.log"
    shell:
        "multiqc -f -n {output.report:q} {input.fastqc_zip:q} {input.flagstat:q} {input.star_logs:q} > {log:q} 2>&1"
