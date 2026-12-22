#: @module: Transcript isoforms. The main path assembles the transcripts of all samples with PsiCLASS, adds the new
#: ones to the annotation, counts them with kallisto and tests their usage with DRIMSeq (see README_Isoform.md).
#: Salmon, StringTie, SplAdder and MAJIQ are alternatives that work on their own.

import shlex


# ============================================================================
# Settings shared by the rules
# ============================================================================

def iso_opt(block, key, default):
    """Value of config[block][key], or the default when it is absent or empty."""
    value = (config.get(block) or {}).get(key)
    return default if value is None or value == "" else value


# STRANDED in the words of the tools: read 1 is on the strand of the transcript (fr) or on the other one (rf).
ISO_STRAND = {"0": "un", "1": "fr", "2": "rf"}[str(config["STRANDED"])]
STRINGTIE_PARAM = "" if ISO_STRAND == "un" else f"--{ISO_STRAND}"
KALLISTO_PARAM = "" if ISO_STRAND == "un" else f"--{ISO_STRAND}-stranded"
if config["LAYOUT"] != "PAIRED":
    # kallisto cannot measure the length of the fragments from single reads.
    KALLISTO_PARAM += (
        f" --single -l {iso_opt('KALLISTO', 'FRAGMENT_LENGTH', 200)} -s {iso_opt('KALLISTO', 'FRAGMENT_SD', 30)}"
    )


def trimmed_reads(wildcards):
    """Trimmed reads of one sample: one file or two, as set by LAYOUT."""
    mates = ["R1", "R2"] if config["LAYOUT"] == "PAIRED" else ["R1"]
    return [f"fastq/fastq_trimmed/{wildcards.sample}_{mate}.fastq.gz" for mate in mates]


def spliced_bam(suffix="", strand_tag=False):
    """Input function: BAM of STAR for one sample, or for all if the rule has no {sample}.
    strand_tag: the tool needs the strand of the introns (XS tag) in the BAM."""
    def path(wildcards):
        if config["aligner"] != "star":
            raise WorkflowError('The isoform rules need spliced alignments: set aligner: "star" in config.yaml')
        # These rules of STAR do not read OUT_SAM_STRAND_FIELD and always write the tag.
        always = _star_mode == "two_pass_basic" or (_star_mode == "single_pass" and config["LAYOUT"] == "SINGLE")
        if strand_tag and not always and star_opt("OUT_SAM_STRAND_FIELD", default="intronMotif") != "intronMotif":
            raise WorkflowError(
                "The alignments do not have the strand of the introns (XS tag), so the new transcripts would have no "
                'strand. Set STAR: OUT_SAM_STRAND_FIELD: "intronMotif" in config.yaml and align the samples again'
            )
        names = [wildcards.sample] if hasattr(wildcards, "sample") else SAMPLES
        return [f"aligned/{name}{suffix}" for name in names]
    return path


#############################
### Salmon quantification ###
#############################

#:
#: @summary: Count the transcripts of every sample with Salmon
#: @tags: isoforms, target
#:
rule all_salmon:
    input:
        #: Counts and TPM of each transcript.
        quant=expand("salmon/{sample}/quant.sf", sample=SAMPLES)


#:
#: @summary: Build the Salmon index of the annotated transcripts
#: @tags: isoforms
#: The genome is not added as decoy, so reads from introns or from unannotated genes can be given to a
#: similar transcript.
#:
rule salmon_index:
    input:
        #: Sequences of the annotated transcripts, with GENCODE names; FASTA.
        transcripts=transcriptome_fasta_path
    output:
        #: Folder of the index; the transcripts are named by their ID only.
        index=directory("salmon/index")
    threads: 16
    conda:
        "transcript_env.yaml"
    shell:
        """
        salmon index -t {input.transcripts} -i {output.index} --gencode -p {threads}
        """


#:
#: @summary: Count the transcripts of one sample with Salmon, from the reads
#: @tags: isoforms, counting
#: Salmon finds the type of library by itself.
#:
rule salmon_quant:
    input:
        #: Trimmed reads, one file or two as set by LAYOUT; gzipped FASTQ.
        fq=trimmed_reads,
        #: Folder of the Salmon index.
        index="salmon/index"
    output:
        #: Estimates for each annotated transcript; tab-separated, with header.
        #: Columns: Name, Length, EffectiveLength, TPM, NumReads
        quant="salmon/{sample}/quant.sf"
    threads: 16
    params:
        reads=lambda wildcards, input: "-1 {} -2 {}".format(*input.fq) if len(input.fq) == 2 else f"-r {input.fq}"
    conda:
        "transcript_env.yaml"
    shell:
        """
        salmon quant -i {input.index} -l A {params.reads} -p {threads} -o salmon/{wildcards.sample}
        """


def star_quant_bam(wildcards):
    """BAM of STAR for one sample, or an error if STAR does not write the one on the transcripts next to it."""
    if config["aligner"] != "star" or "TranscriptomeSAM" not in config["STAR"]["quantMode"]:
        raise WorkflowError(
            'salmon_quant_bam needs the alignments on the transcripts: set aligner: "star" and '
            'STAR: quantMode: "GeneCounts TranscriptomeSAM" in config.yaml'
        )
    return _bam_sources[_star_mode](wildcards)


#:
#: @summary: Extract the sequences of the transcripts used by STAR
#: @tags: isoforms, conversion
#: Uses the annotation of the STAR index, so names and transcripts are those of the BAM read by salmon_quant_bam.
#:
rule annotated_transcripts:
    input:
        #: Gene annotation; GTF.
        gtf=GENCODE_ANNOTATION_GTF,
        #: Genome sequence; FASTA.
        genome=GENCODE_GENOME_FASTA
    output:
        #: One sequence per transcript, named by its ID; FASTA.
        fasta="salmon_bam/transcripts.fa"
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        gffread -w {output.fasta} -g {input.genome} {input.gtf}
        """


#:
#: @summary: Count the transcripts of one sample with Salmon, from the alignments of STAR
#: @tags: isoforms, counting
#: STAR writes the alignments on the transcripts in Aligned.toTranscriptome.out.bam, next to those on the genome,
#: only with TranscriptomeSAM in STAR: quantMode. Snakemake does not track that file.
#:
rule salmon_quant_bam:
    input:
        #: Sequences of the annotated transcripts; FASTA.
        transcriptome="salmon_bam/transcripts.fa",
        #: Alignments of STAR on the genome; the file read by Salmon is in the same folder.
        bam=star_quant_bam
    output:
        #: Estimates for each annotated transcript; tab-separated, with header.
        #: Columns: Name, Length, EffectiveLength, TPM, NumReads
        quant="salmon_bam/{sample}/quant.sf"
    threads: 16
    params:
        bam=lambda wildcards, input: os.path.join(os.path.dirname(input.bam), "Aligned.toTranscriptome.out.bam")
    conda:
        "transcript_env.yaml"
    shell:
        """
        if [ ! -e {params.bam} ]; then
            echo "{params.bam} is missing: align the sample again with TranscriptomeSAM in STAR: quantMode" >&2
            exit 1
        fi
        salmon quant -t {input.transcriptome} -l A -a {params.bam} -p {threads} -o salmon_bam/{wildcards.sample}
        """


#:
#: @summary: Extract the reads of every sample from its BAM
#: @tags: conversion, target
#:
rule all_bam2fq:
    input:
        #: Reads 1; gzipped FASTQ.
        fq1=expand("fastq_from_bam/{sample}_R1.fastq.gz", sample=SAMPLES),
        #: Reads 2, only for paired-end data; gzipped FASTQ.
        fq2=expand("fastq_from_bam/{sample}_R2.fastq.gz", sample=SAMPLES) if config["LAYOUT"] == "PAIRED" else []


#:
#: @summary: Extract the reads of one sample from its BAM
#: @tags: conversion
#: Gives back the trimmed reads, with the unmapped ones, in a different order. In paired-end data a read whose
#: mate is not in the BAM is left out.
#:
rule bam_to_fastq:
    input:
        #: Alignments of one sample, with the unmapped reads; BAM.
        bam="aligned/{sample}.bam"
    output:
        #: Reads 1; gzipped FASTQ.
        fq1="fastq_from_bam/{sample}_R1.fastq.gz",
        #: Reads 2, only for paired-end data; gzipped FASTQ.
        fq2="fastq_from_bam/{sample}_R2.fastq.gz" if config["LAYOUT"] == "PAIRED" else []
    threads: 8
    params:
        reads=lambda wildcards, output: (
            f"-1 {output.fq1} -2 {output.fq2} -0 /dev/null -s /dev/null" if output.fq2 else f"-0 {output.fq1}"
        )
    conda:
        "transcript_env.yaml"
    shell:
        """
        samtools collate -u -O {input.bam} fastq_from_bam/{wildcards.sample}.collate \\
        | samtools fastq -@ {threads} {params.reads} -
        """


###############################
### Kallisto quantification ###
###############################

#:
#: @summary: Count the annotated transcripts of one sample with kallisto
#: @tags: isoforms, counting
#: Only the transcripts of the annotation; kallisto_quant_PsiCLASS counts the new ones too. STRANDED sets the
#: strand. For single-end data the length of the fragments comes from KALLISTO in the config.
#:
rule kallisto_quant:
    input:
        #: Trimmed reads, one file or two as set by LAYOUT; gzipped FASTQ.
        fq=trimmed_reads,
        #: kallisto index of the annotated transcripts. It is part of the reference data: no rule makes it.
        index=f"{GENCODE_DIR}/kallisto_index/index_with_mask.idx"
    output:
        #: Estimates for each transcript; tab-separated, with header.
        #: Columns: target_id, length, eff_length, est_counts, tpm
        tsv="kallisto/{sample}/abundance.tsv"
    threads: 8
    params:
        extra=KALLISTO_PARAM,
        bootstraps=iso_opt("KALLISTO", "BOOTSTRAPS", 100)
    conda:
        "transcript_env.yaml"
    shell:
        """
        kallisto quant \
            -i {input.index} \
            -o kallisto/{wildcards.sample} \
            -b {params.bootstraps} \
            -t {threads} \
            {params.extra} \
            {input.fq}
        """


################################
### StringTie quantification ###
################################

#:
#: @summary: Assemble the transcripts of one sample with StringTie, guided by the annotation
#: @tags: isoforms
#: STRANDED sets the strand.
#:
rule stringtie_assemble:
    input:
        #: Alignments of one sample, sorted by coordinate; BAM.
        bam=spliced_bam(".bam"),
        #: Gene annotation; GTF.
        gtf=GENCODE_ANNOTATION_GTF
    output:
        #: Transcripts found in the sample, annotated and new; GTF.
        transcripts="stringtie/{sample}/transcripts.gtf",
        #: Expression of each gene; tab-separated, with header.
        #: Columns: Gene ID, Gene Name, Reference, Strand, Start, End, Coverage, FPKM, TPM
        gene_abund="stringtie/{sample}/gene_abund.tab"
    threads: 4
    params:
        extra=STRINGTIE_PARAM
    conda:
        "transcript_env.yaml"
    shell:
        """
        stringtie {input.bam} {params.extra} -G {input.gtf} \
            -o {output.transcripts} -A {output.gene_abund} -p {threads}
        """


#:
#: @summary: Merge the StringTie transcripts of all samples with the annotation
#: @tags: isoforms
#:
rule stringtie_merge:
    input:
        #: Transcripts of each sample; GTF.
        gtfs=expand("stringtie/{sample}/transcripts.gtf", sample=SAMPLES),
        #: Gene annotation; GTF.
        gtf=GENCODE_ANNOTATION_GTF
    output:
        #: All the annotated transcripts and the new ones, named MSTRG; GTF.
        merged="stringtie/merged.gtf"
    params:
        mergelist="stringtie/mergelist.txt"
    conda:
        "transcript_env.yaml"
    shell:
        r"""
        printf "%s\n" {input.gtfs} > {params.mergelist}
        stringtie --merge -G {input.gtf} -o {output.merged} {params.mergelist}
        """


#:
#: @summary: Measure the merged transcripts in one sample with StringTie
#: @tags: isoforms, counting
#: Tables for the R package Ballgown (.ctab) go in the same folder; Snakemake does not track them.
#:
rule stringtie_quantify:
    input:
        #: Alignments of one sample, sorted by coordinate; BAM.
        bam=spliced_bam(".bam"),
        #: Transcripts to measure; GTF.
        merged="stringtie/merged.gtf"
    output:
        #: Expression of each gene; tab-separated, with header.
        #: Columns: Gene ID, Gene Name, Reference, Strand, Start, End, Coverage, FPKM, TPM
        quant="stringtie/{sample}/abund_merged.tab",
        #: The merged transcripts with their coverage, FPKM and TPM in the sample; GTF.
        gtf="stringtie/{sample}/quant_merged.gtf"
    threads: 4
    params:
        extra=STRINGTIE_PARAM
    conda:
        "transcript_env.yaml"
    shell:
        """
        stringtie {input.bam} {params.extra} -e -B -G {input.merged} \
            -o {output.gtf} -A {output.quant} -p {threads}
        """


#:
#: @summary: Make the count matrices of the StringTie transcripts and genes
#: @tags: isoforms, counting
#: StringTie gives the coverage; prepDE.py turns it into counts with the mean length of the reads, measured
#: here on the first 100,000 of each sample. The counts are therefore estimates, and a pair counts twice.
#:
rule stringtie_prepDE:
    input:
        #: Merged transcripts with their coverage in each sample; GTF.
        gtfs=expand("stringtie/{sample}/quant_merged.gtf", sample=SAMPLES),
        #: Trimmed reads 1 of each sample, to measure their length; gzipped FASTQ.
        fq=expand("fastq/fastq_trimmed/{sample}_R1.fastq.gz", sample=SAMPLES)
    output:
        #: Counts of each transcript; comma-separated, with header.
        #: Columns: transcript_id, and one per sample
        transcript_count_matrix="transcript_count_matrix.csv",
        #: Counts of each gene; comma-separated, with header.
        #: Columns: gene_id, and one per sample
        #: The gene name is added to the ID after |. The new transcripts of a gene are in a second row, with the ID only.
        gene_count_matrix="gene_count_matrix.csv"
    params:
        samples=SAMPLES,
        prepDEinput="stringtie/prepDE_input.txt"
    conda:
        "transcript_env.yaml"
    shell:
        r"""
        paste <(printf "%s\n" {params.samples:q}) <(printf "%s\n" {input.gtfs:q}) > {params.prepDEinput}

        read_length=$(
            for fq in {input.fq:q}; do
                (gzip -dc "$fq" || true) 2> /dev/null | awk 'NR % 4 == 2 {{print length($0); if (++n == 100000) exit}}'
            done | awk '{{s += $1}} END {{if (!NR) exit 1; printf "%.0f", s / NR}}'
        )
        echo "Mean read length: $read_length"

        python ../../local/src/prepDE.py -i {params.prepDEinput} -l "$read_length" \
            -t {output.transcript_count_matrix} -g {output.gene_count_matrix}
        """


######################
### Spladder Rules ###
######################

SPLADDER_EVENTS = ["exon_skip", "intron_retention", "alt_3prime", "alt_5prime", "mult_exon_skip", "mutex_exons"]
# All the steps must read the alignments in the same way.
SPLADDER_PARAM = "--confidence 3 --ignore-mismatches"


#:
#: @summary: Prepare the annotation for SplAdder
#: @tags: isoforms
#: SplAdder writes files next to the annotation it reads, so it gets a link in its own folder. This step comes
#: before the samples, which would otherwise write those files all together.
#:
rule spladder_annotation:
    input:
        #: Gene annotation; GTF.
        gtf=GENCODE_ANNOTATION_GTF
    output:
        #: Link to the annotation.
        gtf="out_spladder/annotation.gtf",
        #: The annotation in SplAdder's own format; Python pickle.
        pickle="out_spladder/annotation.gtf.pickle"
    conda:
        "transcript_env.yaml"
    shell:
        """
        ln -sfn $(realpath {input.gtf}) {output.gtf}
        spladder prep -a {output.gtf}
        """


#:
#: @summary: Build the splicing graph of each gene in one sample with SplAdder
#: @tags: isoforms
#: Adds to the annotation the introns and exons found in the reads, with the strictest level of confidence (3).
#: Needs the strand of the introns in the BAM: STAR: OUT_SAM_STRAND_FIELD "intronMotif".
#:
rule spladder_build:
    input:
        #: Alignments of one sample, sorted by coordinate; BAM.
        bam=spliced_bam(".bam", strand_tag=True),
        #: Index of the alignments.
        bai=spliced_bam(".bam.bai"),
        #: Annotation, already prepared for SplAdder.
        gtf="out_spladder/annotation.gtf",
        #: The same annotation in SplAdder's format.
        pickle="out_spladder/annotation.gtf.pickle"
    output:
        #: Splicing graphs of the sample; Python pickle.
        graph="out_spladder/spladder/genes_graph_conf3.{sample}.pickle"
    wildcard_constraints:
        # Only sample names: merge_graphs is the graph of all samples.
        sample="|".join(map(re.escape, SAMPLES)) or "(?!)"
    threads: 3
    params:
        extra=SPLADDER_PARAM
    conda:
        "transcript_env.yaml"
    shell:
        """
        spladder build -o out_spladder -a {input.gtf} -b {input.bam} {params.extra} \
            --merge-strat single --no-extract-ase --no-quantify-graph --parallel {threads}
        """


#:
#: @summary: Merge the splicing graphs of all samples and find the alternative splicing events
#: @tags: isoforms
#: Counts the reads on the merged graphs in every sample, then looks for skipped exons, retained introns,
#: alternative 3' and 5' sites and mutually exclusive exons. For each type with events, SplAdder also writes a
#: table with the PSI (inclusion) of each sample, out_spladder/merge_graphs_<type>_C3.confirmed.txt.gz, which
#: Snakemake does not track because it does not exist when there are none.
#:
rule spladder_events:
    input:
        #: Alignments of all samples; BAM.
        bam=spliced_bam(".bam", strand_tag=True),
        #: Index of each BAM.
        bai=spliced_bam(".bam.bai"),
        #: Annotation, already prepared for SplAdder.
        gtf="out_spladder/annotation.gtf",
        #: Splicing graphs of each sample.
        graphs=expand("out_spladder/spladder/genes_graph_conf3.{sample}.pickle", sample=SAMPLES)
    output:
        #: Splicing graphs of all samples together; Python pickle.
        graph="out_spladder/spladder/genes_graph_conf3.merge_graphs.pickle",
        #: Reads of each sample on the exons and introns of the merged graphs; HDF5.
        counts="out_spladder/spladder/genes_graph_conf3.merge_graphs.count.hdf5",
        #: Events of each type, with the reads and the PSI of each sample; HDF5.
        events=expand("out_spladder/merge_graphs_{event}_C3.counts.hdf5", event=SPLADDER_EVENTS)
    threads: 8
    params:
        bams=lambda wildcards, input: ",".join(input.bam),
        extra=SPLADDER_PARAM
    conda:
        "transcript_env.yaml"
    shell:
        """
        spladder build -o out_spladder -a {input.gtf} -b {params.bams} {params.extra} \
            --merge-strat merge_graphs --parallel {threads}
        """


####################################
### Sambamba sort and index BAM  ###
####################################

#:
#: @summary: Sort the alignments of one sample by coordinate with sambamba
#: @tags: alignment
#: The BAM files in aligned/ are already sorted: no other rule reads this copy.
#:
rule sambamba_sort:
    input:
        #: Alignments of one sample; BAM.
        bam="aligned/{sample}.bam"
    output:
        #: Alignments sorted by coordinate; BAM.
        bam="sambamba/{sample}.sorted.bam"
    threads: 8
    conda:
        "transcript_env.yaml"
    shell:
        """
        sambamba sort -o {output.bam} -t {threads} {input.bam}
        """


#:
#: @summary: Index a BAM file sorted with sambamba
#: @tags: alignment
#:
rule sambamba_index:
    input:
        #: Alignments sorted by coordinate; BAM.
        bam="sambamba/{sample}.sorted.bam"
    output:
        #: Index of the BAM file; BAI.
        bai="sambamba/{sample}.sorted.bam.bai"
    threads: 4
    conda:
        "transcript_env.yaml"
    shell:
        """
        sambamba index -t {threads} {input.bam} {output.bai}
        """


###############
# Majiq Rules #
###############

# MAJIQ is not in the conda environments: it needs a licence. The file comes from MAJIQ_LICENSE_FILE in the config,
# or from the variable with the same name.
MAJIQ_LICENSE = config.get("MAJIQ_LICENSE_FILE") or ""
MAJIQ_ENV = (
    f"export MAJIQ_LICENSE_FILE={shlex.quote(MAJIQ_LICENSE)}"
    if MAJIQ_LICENSE
    else ': "${MAJIQ_LICENSE_FILE:?set MAJIQ_LICENSE_FILE in config.yaml or in the environment}"'
)


#:
#: @summary: Convert the annotation to a MAJIQ splicegraph
#: @tags: isoforms, conversion
#:
rule majiq_zar_generate:
    input:
        #: Gene annotation; GFF3.
        gff3=gff3
    output:
        #: Splicegraph with the annotated exons, junctions and introns; Zarr folder.
        zarr=directory("Majiq/annotations/sg.zarr")
    threads: 4
    shell:
        """
        {MAJIQ_ENV}
        majiq-v3 gff3 {input.gff3} {output.zarr}
        """


#:
#: @summary: Count the reads on junctions and introns in one sample with MAJIQ
#: @tags: isoforms, counting
#: MAJIQ names the sample after the BAM file.
#:
rule majiq_SJ:
    input:
        #: Alignments of one sample, sorted by coordinate; BAM.
        bam=spliced_bam(".bam"),
        #: Index of the alignments.
        bai=spliced_bam(".bam.bai"),
        #: Splicegraph of the annotation.
        zarr="Majiq/annotations/sg.zarr"
    output:
        #: Reads on each junction and intron; Zarr folder.
        sj=directory("Majiq/SJ/{sample}.sj")
    threads: 4
    shell:
        """
        {MAJIQ_ENV}
        majiq-v3 sj {input.bam} {input.zarr} {output.sj} --nthreads {threads}
        """


#:
#: @summary: Add to the splicegraph the junctions and introns found in the samples
#: @tags: isoforms
#: A new junction is added if one sample is enough to support it, with at least 3 reads.
#:
rule majiq_cohort:
    input:
        #: Splicegraph of the annotation.
        zarr="Majiq/annotations/sg.zarr",
        #: Reads on junctions and introns in each sample.
        sj=expand("Majiq/SJ/{sample}.sj", sample=SAMPLES)
    output:
        #: Splicegraph of the annotation and of all samples; Zarr folder.
        zarr=directory("Majiq/cohort/sg.zarr")
    threads: 4
    shell:
        """
        {MAJIQ_ENV}
        majiq-v3 build {input.zarr} {output.zarr} --sjs {input.sj} --nthreads {threads} \
            --min-experiments 1 --mindenovo 3 --no-simplify
        """


#:
#: @summary: Measure the coverage of the local splicing variations in one sample
#: @tags: isoforms, counting
#:
rule majiq_build_cohort:
    input:
        #: Splicegraph of the annotation and of all samples.
        cohort="Majiq/cohort/sg.zarr",
        #: Reads on junctions and introns in the sample.
        sj="Majiq/SJ/{sample}.sj"
    output:
        #: Coverage of each splicing variation; Zarr folder.
        psicov=directory("Majiq/Results/{sample}_cohort.psicov")
    threads: 4
    shell:
        """
        {MAJIQ_ENV}
        majiq-v3 psi-coverage {input.cohort} {output.psicov} {input.sj}
        """


#:
#: @summary: Measure the inclusion (PSI) of the splicing variations of every sample with MAJIQ
#: @tags: isoforms, target
#:
rule all_majiq_quantify:
    input:
        #: Table of the PSI of each sample.
        tsv=expand("Majiq/Results/tsv/{sample}_cohort.tsv", sample=SAMPLES)


#:
#: @summary: Write the inclusion (PSI) of the splicing variations of one sample as a table
#: @tags: isoforms
#:
rule majiq_quantify:
    input:
        #: Coverage of each splicing variation in the sample.
        psicov="Majiq/Results/{sample}_cohort.psicov",
        #: Splicegraph of all samples, used to add genes and positions.
        zarr="Majiq/cohort/sg.zarr"
    output:
        #: One row per junction or intron of each variation, with its PSI; tab-separated, with header.
        tsv="Majiq/Results/tsv/{sample}_cohort.tsv"
    threads: 4
    shell:
        """
        {MAJIQ_ENV}
        majiq-v3 quantify {input.psicov} --splicegraph {input.zarr} --output-tsv {output.tsv}
        """


###########
# PsiCLASS
###########

#:
#: @summary: List the introns of the annotation in the format of PsiCLASS
#: @tags: isoforms, conversion
#: Read only when USE_TRUSTED_INTRONS is true.
#:
rule t_introns:
    input:
        #: Gene annotation; GTF.
        gtf=GENCODE_ANNOTATION_GTF
    output:
        #: One row per intron, no header; tab-separated. The positions are the last base of the exon before the
        #: intron and the first of the exon after it, 1-based; the fourth column is always a dot.
        #: Columns: chrom, start, end, dot, strand
        txt="t_introns.txt"
    run:
        from collections import defaultdict

        exons = defaultdict(list)
        with open(input.gtf) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9 or fields[2] != "exon":
                    continue
                transcript = re.search(r'transcript_id "([^"]+)"', fields[8])
                if transcript:
                    chrom, strand = fields[0], fields[6]
                    exons[(chrom, strand, transcript.group(1))].append((int(fields[3]), int(fields[4])))

        introns = set()
        for (chrom, strand, transcript), positions in exons.items():
            positions.sort()
            for (_, exon_end), (next_start, _) in zip(positions, positions[1:]):
                if exon_end < next_start:
                    introns.add((chrom, exon_end, next_start, strand))

        with open(output.txt, "w") as f:
            for chrom, start, end, strand in sorted(introns):
                f.write(f"{chrom}\t{start}\t{end}\t.\t{strand}\n")


#:
#: @summary: Add the strand of the introns to the alignments of every sample
#: @tags: alignment, target
#:
rule all_xs:
    input:
        #: Alignments with the XS tag; BAM.
        bam=expand("xs_bams/{sample}.xs.sorted.bam", sample=SAMPLES)


#:
#: @summary: Add the strand of the introns (XS tag) to the alignments of one sample with addXS
#: @tags: alignment
#: For alignments made without STAR: OUT_SAM_STRAND_FIELD "intronMotif". No other rule reads this copy.
#: addXS comes with the source code of PsiCLASS and not with its conda package: ADDXS_BIN is its path.
#:
rule addXS_prepare:
    input:
        #: Alignments of one sample; BAM.
        bam=spliced_bam(".bam"),
        #: Genome sequence, to read the motif of each intron; FASTA.
        ref_seq=GENCODE_GENOME_FASTA
    output:
        #: The same alignments with the XS tag, sorted by coordinate; BAM.
        xs_bam="xs_bams/{sample}.xs.sorted.bam",
        #: Index of the BAM file; BAI.
        bai="xs_bams/{sample}.xs.sorted.bam.bai"
    threads: 4
    params:
        addxs=config.get("ADDXS_BIN") or "addXS"
    conda:
        "transcript_env.yaml"
    shell:
        """
        samtools view -h {input.bam} \
        | {params.addxs} {input.ref_seq} \
        | samtools sort -@ {threads} -o {output.xs_bam} -

        samtools index -@ {threads} {output.xs_bam}
        """


# The strand of the new transcripts comes from the XS tag or, for stranded libraries, from the reads.
psiclass_bams = spliced_bam(".ribo.ex.unique.bam", strand_tag=ISO_STRAND == "un")


#:
#: @summary: List the BAM files to assemble
#: @tags: isoforms
#:
rule create_bamlist:
    input:
        #: Alignments of all samples, without rRNA genes and reads with several positions; BAM.
        bams=psiclass_bams
    output:
        #: One path per line.
        txt="PsiCLASS/bamlist.txt"
    run:
        with open(output.txt, "w") as f:
            for bam in input.bams:
                f.write(os.path.abspath(bam) + "\n")


#:
#: @summary: Assemble the transcripts of all samples together with PsiCLASS
#: @tags: isoforms
#: Finds the transcripts from the reads alone, sample by sample, then keeps those with enough votes. STRANDED
#: gives the strand when the alignments have no XS tag; PSICLASS sets the thresholds.
#: With USE_TRUSTED_INTRONS PsiCLASS uses only the introns of the annotation, so it finds new combinations of
#: known introns but no new intron.
#: The transcripts of each sample are saved in the same folder; Snakemake does not track them.
#:
rule psiclass_cohort:
    input:
        #: Paths of the BAM files.
        bamlist="PsiCLASS/bamlist.txt",
        #: Introns of the annotation. Only when USE_TRUSTED_INTRONS is true.
        trusted="t_introns.txt" if config.get("USE_TRUSTED_INTRONS", False) else [],
        #: Alignments of all samples, without rRNA genes and reads with several positions; BAM.
        bams=psiclass_bams
    output:
        #: Transcripts of the cohort, each with the number of samples that have it (sample_cnt); GTF.
        vote="PsiCLASS/combined_vote.gtf"
    threads: 4
    conda:
        "../env/PsiCLASS.yaml"
    params:
        outprefix="PsiCLASS/combined",
        vd=iso_opt("PSICLASS", "VD", 2.0),
        sa=iso_opt("PSICLASS", "SA", 1.0),
        c=iso_opt("PSICLASS", "C", 0.05),
        stranded=ISO_STRAND,
        trusted_flag=lambda wildcards, input: f"-s {input.trusted}" if input.trusted else ""
    shell:
        """
        psiclass \
            --lb {input.bamlist} \
            {params.trusted_flag} \
            -p {threads} \
            -o {params.outprefix} \
            --stranded {params.stranded} \
            --vd {params.vd} \
            --sa {params.sa} \
            -c {params.c}
        """


#:
#: @summary: Compare the assembled transcripts with the annotation
#: @tags: isoforms
#: gffcompare gives each transcript a class: = is annotated, j has at least one new junction, u is in no gene;
#: the others are in its manual. Two more tables go next to the assembly; Snakemake does not track them.
#:
rule annotate_assembly:
    input:
        #: Transcripts assembled by PsiCLASS; GTF.
        gtf="PsiCLASS/combined_vote.gtf",
        #: Gene annotation; GTF.
        ref=GENCODE_ANNOTATION_GTF
    output:
        #: The assembled transcripts with their class and the closest annotated gene and transcript; GTF.
        annotated="Results/gffcmp/gffcmp.annotated.gtf",
        #: Share of exons, introns and transcripts found and correct, taking the annotation as true; text.
        stats="Results/gffcmp/gffcmp.stats",
        #: One row per transcript, no header; tab-separated.
        #: Columns: transcript, locus, reference, class, query
        tracking="Results/gffcmp/gffcmp.tracking",
        #: One row per locus, with its transcripts, no header; tab-separated.
        #: Columns: locus, position, reference, transcripts
        loci="Results/gffcmp/gffcmp.loci"
    params:
        prefix="Results/gffcmp/gffcmp"
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        gffcompare -r {input.ref} -o {params.prefix} {input.gtf}
        """


def psiclass_min_samples(wildcards):
    """Samples that must have a new transcript to keep it; an error when it is more than there are."""
    min_samples = int(iso_opt("PSICLASS", "MIN_SAMPLES", 5))
    if min_samples > len(SAMPLES):
        raise WorkflowError(
            f"No new transcript can be kept: PSICLASS: MIN_SAMPLES asks for {min_samples} samples and there are "
            f"{len(SAMPLES)}. Lower it in config.yaml"
        )
    return min_samples


#:
#: @summary: Keep the new transcripts found in enough samples, and give them a gene
#: @tags: isoforms
#: New is every class except =, so pieces of annotated transcripts (class c) are kept too. MIN_SAMPLES in
#: PSICLASS sets the number of samples.
#: A transcript that overlaps an annotated gene on the same strand (classes c, k, m, n, j, e, o) goes with that
#: gene. The others get the locus of gffcompare (XLOC).
#:
rule filter_kallisto_gtf:
    input:
        #: Assembled transcripts with their class; GTF.
        annotated_gtf="Results/gffcmp/gffcmp.annotated.gtf",
        #: The same transcripts with the number of samples that have them; GTF.
        original_gtf="PsiCLASS/combined_vote.gtf"
    output:
        #: The new transcripts that are kept; GTF.
        final_gtf="kallisto_output/cohort_kallisto_reference.gtf",
        #: Gene, class and number of samples of each transcript kept; tab-separated, with header.
        #: Columns: transcript_id, gene_id, gene_name, class_code, sample_cnt
        genes="kallisto_output/new_transcripts.tsv"
    params:
        min_sample_cnt=psiclass_min_samples
    run:
        def get_attr(attrs, key):
            match = re.search(rf'\b{key} "([^"]*)"', attrs)
            return match.group(1) if match else None

        def transcripts(path):
            with open(path) as f:
                for line in f:
                    fields = line.split("\t")
                    if len(fields) == 9 and fields[2] == "transcript":
                        yield fields[8]

        sample_counts = {
            get_attr(attrs, "transcript_id"): int(get_attr(attrs, "sample_cnt"))
            for attrs in transcripts(input.original_gtf)
        }

        kept = set()
        with open(output.genes, "w") as f:
            print("transcript_id", "gene_id", "gene_name", "class_code", "sample_cnt", sep="\t", file=f)
            for attrs in transcripts(input.annotated_gtf):
                transcript = get_attr(attrs, "transcript_id")
                code = get_attr(attrs, "class_code")
                # If gffcompare renames a transcript, its first name is in oId.
                samples = sample_counts[get_attr(attrs, "oId") or transcript]
                if code == "=" or samples < params.min_sample_cnt:
                    continue
                locus = get_attr(attrs, "xloc")
                gene = (get_attr(attrs, "ref_gene_id") if code in "ckmnjeo" else None) or locus
                name = (get_attr(attrs, "gene_name") if gene != locus else None) or gene
                kept.add(transcript)
                print(transcript, gene, name, code, samples, sep="\t", file=f)

        with open(input.annotated_gtf) as f, open(output.final_gtf, "w") as out:
            for line in f:
                if line.startswith("#") or get_attr(line, "transcript_id") in kept:
                    out.write(line)

        print(f"Kept {len(kept)} new transcripts, each found in at least {params.min_sample_cnt} samples")


#:
#: @summary: Extract the sequences of the new transcripts
#: @tags: isoforms, conversion
#:
rule extract_novel_transcripts:
    input:
        #: New transcripts; GTF.
        gtf="kallisto_output/cohort_kallisto_reference.gtf",
        #: Genome sequence; FASTA.
        genome=GENCODE_GENOME_FASTA
    output:
        #: One sequence per new transcript; FASTA. Empty when there are none.
        novel_fa="kallisto_output/cohort_transcriptome.fasta"
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        gffread -w {output.novel_fa} -g {input.genome} {input.gtf}
        """


#:
#: @summary: Build the kallisto index of the annotated and the new transcripts
#: @tags: isoforms
#:
rule build_kallisto_index_combined:
    input:
        #: Sequences of the new transcripts; FASTA.
        novel_fa="kallisto_output/cohort_transcriptome.fasta",
        #: Sequences of the annotated transcripts, with GENCODE names; FASTA.
        ref_tx_fa=transcriptome_fasta_path
    output:
        #: The two sets of sequences together; FASTA.
        combined_fa="kallisto_output/combined_transcriptome.fa",
        #: kallisto index of all the transcripts.
        idx="kallisto_output_combined/kallisto.idx"
    threads: 4
    conda:
        "transcript_env.yaml"
    shell:
        """
        cat {input.ref_tx_fa} {input.novel_fa} > {output.combined_fa}
        kallisto index -t {threads} -i {output.idx} {output.combined_fa}
        """


#:
#: @summary: Count the annotated and the new transcripts in every sample
#: @tags: isoforms, target
#:
rule all_kaPSI:
    input:
        #: Counts of all samples.
        counts="transcripts_counts.tsv",
        #: TPM of all samples.
        tpm="transcripts_tpm.tsv"


#:
#: @summary: Count the annotated and the new transcripts of one sample with kallisto
#: @tags: isoforms, counting
#: STRANDED sets the strand. For single-end data the length of the fragments comes from KALLISTO in the config.
#:
rule kallisto_quant_PsiCLASS:
    input:
        #: Trimmed reads, one file or two as set by LAYOUT; gzipped FASTQ.
        fq=trimmed_reads,
        #: kallisto index of the annotated and the new transcripts.
        index="kallisto_output_combined/kallisto.idx"
    output:
        #: Estimates for each transcript; tab-separated, with header.
        #: Columns: target_id, length, eff_length, est_counts, tpm
        tsv="kallisto_PsiCLASS_idx_combined/{sample}/abundance.tsv",
        #: The same estimates with the bootstraps; HDF5.
        h5="kallisto_PsiCLASS_idx_combined/{sample}/abundance.h5"
    threads: 4
    params:
        extra=KALLISTO_PARAM,
        bootstraps=iso_opt("KALLISTO", "BOOTSTRAPS", 100)
    conda:
        "transcript_env.yaml"
    shell:
        """
        kallisto quant \
            -i {input.index} \
            -o kallisto_PsiCLASS_idx_combined/{wildcards.sample} \
            -b {params.bootstraps} \
            -t {threads} \
            {params.extra} \
            {input.fq}
        """


#:
#: @summary: Join the kallisto estimates of all samples
#: @tags: isoforms, counting
#: Annotated transcripts keep the long GENCODE name (transcript|gene|...); the new ones have only their ID.
#:
rule merge_kallisto_transcripts_psiclass:
    input:
        #: kallisto estimates of each sample; HDF5.
        h5=expand("kallisto_PsiCLASS_idx_combined/{sample}/abundance.h5", sample=SAMPLES)
    output:
        #: Estimated counts, not normalised; tab-separated, with header.
        #: Columns: target_id, and one per sample
        counts="transcripts_counts.tsv",
        #: Transcripts per million; tab-separated, with header.
        #: Columns: target_id, and one per sample
        tpm="transcripts_tpm.tsv"
    params:
        names=",".join(SAMPLES),
        files=lambda wildcards, input: ",".join(input.h5)
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        Rscript ../../local/src/merge_kallisto.R \
            --input "{params.files}" \
            --names "{params.names}" \
            --output . \
            --verbose
        """


#:
#: @summary: Test whether the use of the transcripts of a gene changes between conditions, with DRIMSeq
#: @tags: isoforms
#: Uses the contrasts and the design of the DGE block. The use of a transcript is its share of the counts of its
#: gene, so a gene that only goes up or down is not significant.
#: Counts are TPM scaled to the size of each library, so that long transcripts do not weigh more. A transcript is
#: tested if it has at least MIN_COUNT counts and MIN_PROPORTION of its gene (DRIMSEQ in the config) in as many
#: samples as the smallest group; a gene needs two such transcripts.
#: The p-values of the transcripts are corrected on their own, not only within the significant genes.
#:
rule DREAMSEQ:
    input:
        #: Estimated counts of the transcripts in all samples.
        counts="transcripts_counts.tsv",
        #: TPM of the transcripts in all samples.
        tpm="transcripts_tpm.tsv",
        #: Gene of each new transcript.
        new_transcripts="kallisto_output/new_transcripts.tsv",
        #: Sample sheet; the first column is named sample.
        metadata="metadata.txt"
    output:
        #: One row per contrast and tested transcript, by increasing p-value of the gene; tab-separated, with
        #: header. delta_usage is the change of the share, from -1 to 1; the last two columns test the whole gene.
        #: Columns: contrast, gene_id, gene_name, transcript_id, delta_usage, pvalue, adj_pvalue, gene_pvalue, gene_adj_pvalue
        table="DREAMSEQ/dreamseq_results.tsv"
    threads: 4
    params:
        contrasts=lambda wildcards: [f"{name}={contrast}" for name, contrast in dge_contrasts().items()],
        factors=config["DGE"]["LIMMA_FACTORS"] or "",
        formula=config["DGE"]["LIMMA_DESIGN_FORMULA"],
        min_count=iso_opt("DRIMSEQ", "MIN_COUNT", 10),
        min_proportion=iso_opt("DRIMSEQ", "MIN_PROPORTION", 0.1)
    conda:
        "../env/Isoforms.yaml"
    shell:
        """
        Rscript ../../local/src/run_dreamseq.R \
            --counts {input.counts} --tpm {input.tpm} --new_transcripts {input.new_transcripts} \
            --metadata {input.metadata} --design {params.formula:q} {params.factors} \
            --min_count {params.min_count} --min_proportion {params.min_proportion} \
            --threads {threads} --output {output.table} {params.contrasts:q}
        """


#:
#: @summary: Remove the low counts from a matrix and normalise it with TMM
#: @tags: normalization
#: Keeps the rows with a CPM of at least EXPRESSED_GENES_MIN_CPM in MIN_NUM_OF_EXPRESSED_SAMPLE samples (DGE in the
#: config). TMM assumes that most rows do not change between samples.
#:
rule filter_tmm:
    input:
        #: Raw counts, genes or transcripts by samples; tab-separated, with header.
        counts="{file}.tsv"
    output:
        #: Counts per million of the TMM-corrected library size, for the rows that are kept; tab-separated, with
        #: header.
        matrix="{file}.tmm.tsv",
        #: TMM factor of each sample; tab-separated, with header.
        #: Columns: sample, group, lib.size, norm.factors
        factors="{file}.tmm.factors.tsv"
    params:
        min_cpm=config["DGE"]["EXPRESSED_GENES_MIN_CPM"],
        min_samples=config["DGE"]["MIN_NUM_OF_EXPRESSED_SAMPLE"]
    conda:
        "transcript_env.yaml"
    shell:
        """
        Rscript ../../local/src/filter_tmm.R \
            {input.counts} {output.matrix} {output.factors} {params.min_cpm} {params.min_samples}
        """
