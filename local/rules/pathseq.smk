#: @module: PathSeq: looks for microorganisms among the reads that do not map on the host genome with GATK PathSeq,
#: that aligns them on microbial genomes. The reference is built once, with all_pathseq_reference, for all the
#: datasets.

import os
import re

PATHSEQ = config.get("PATHSEQ") or {}
PATHSEQ_BUILD = PATHSEQ.get("build") or {}
PATHSEQ_REF = PATHSEQ.get("ref_dir", "pathseq_ref").rstrip("/")
PATHSEQ_FASTA = re.escape(PATHSEQ_REF) + r"/pathseq_(?:host|microbe)"
PATHSEQ_GROUPS = PATHSEQ_BUILD.get("groups") or {}
PATHSEQ_NCBI = "https://ftp.ncbi.nlm.nih.gov"


def pathseq_reference(key, name):
    """Reference file: the one set under PATHSEQ in the config, or the one that all_pathseq_reference builds."""
    path = PATHSEQ.get(key) or f"{PATHSEQ_REF}/{name}"

    # Not an input of the rule: Snakemake would start to build the reference, that needs 200 GB of memory
    def existing(wildcards):
        if not os.path.exists(path):
            raise WorkflowError(f"{path} does not exist: build it once with snakemake all_pathseq_reference")
        return path

    return existing


def pathseq_genome_lists(wildcards):
    """List of the genomes of each group in the config."""
    if not PATHSEQ_GROUPS:
        raise WorkflowError("Set the groups of genomes, under PATHSEQ and build in the config")
    return expand(PATHSEQ_REF + "/build/urls.{group}.txt", group=PATHSEQ_GROUPS)


def pathseq_host_fasta(wildcards):
    """Genome of the host, from the config."""
    if not PATHSEQ_BUILD.get("host_fasta"):
        raise WorkflowError("Set host_fasta, under PATHSEQ and build in the config")
    return PATHSEQ_BUILD["host_fasta"]


##############################################################################
## 1. TARGETS
##############################################################################

#:
#: @summary: Find the microorganisms of each sample with PathSeq
#: @tags: unmapped reads, target
#: Needs the reference of all_pathseq_reference.
#:
rule all_pathseq:
    input:
        #: Taxa with their scores, one file per sample; tab-separated, with header.
        scores=expand("pathseq/{sample}/{sample}.pathseq.scores.txt", sample=SAMPLES),
        #: Normalised scores and reads of all samples, one table each; tab-separated, with header.
        tables=expand("pathseq/pathseq_{metric}.tsv", metric=["score_normalized", "reads"])

#:
#: @summary: Build the PathSeq reference from the current RefSeq genomes
#: @tags: target
#: To run once: the files go in ref_dir, under PATHSEQ in the config, and all the datasets use them. Downloads
#: thousands of genomes and needs about 200 GB of memory for the index of the microbes.
#:
rule all_pathseq_reference:
    input:
        #: BWA index of the host genome, as GATK image.
        host_image=f"{PATHSEQ_REF}/pathseq_host.fa.img",
        #: K-mers of the host genome, as Bloom filter.
        host_kmers=f"{PATHSEQ_REF}/pathseq_host.bfi",
        #: Names and lengths of the microbial sequences; sequence dictionary.
        microbe_dict=f"{PATHSEQ_REF}/pathseq_microbe.dict",
        #: BWA index of the microbial genomes, as GATK image.
        microbe_image=f"{PATHSEQ_REF}/pathseq_microbe.fa.img",
        #: Taxon of each microbial sequence, in the format of PathSeq.
        taxonomy=f"{PATHSEQ_REF}/pathseq_taxonomy.db"


##############################################################################
## 2. ANALYSIS OF THE SAMPLES
##############################################################################

#:
#: @summary: Convert the unmapped reads of one sample to BAM, the only format that PathSeq reads
#: @tags: unmapped reads, conversion
#:
rule pathseq_fastq_to_ubam:
    input:
        #: Reads that do not map on the host genome, one file or two; gzipped FASTQ.
        reads=expand("fastq/unmapped/{{sample}}_unmapped_{mate}.fastq.gz", mate=MATES)
    output:
        #: The same reads, without alignment; BAM.
        ubam=temp("pathseq/ubam/{sample}.unmapped.bam")
    log:
        "log/pathseq/{sample}_fastq2sam.log"
    params:
        reads=lambda wildcards, input: " ".join(
            f"{option} {f}" for option, f in zip(("--FASTQ", "--FASTQ2"), input.reads)
        ),
        tmpdir=config.get("TMPDIR", "/tmp")
    shell:
        """
        gatk FastqToSam \
            {params.reads} \
            --OUTPUT {output.ubam} \
            --SAMPLE_NAME {wildcards.sample} \
            --READ_GROUP_NAME {wildcards.sample} \
            --PLATFORM ILLUMINA \
            --ALLOW_EMPTY_FASTQ true \
            --TMP_DIR {params.tmpdir} \
            &> {log}
        """

#:
#: @summary: Give a score to each taxon found among the unmapped reads of one sample
#: @tags: unmapped reads, alignment
#: Removes the reads that are of low quality, duplicated or of the host, aligns the others on the microbial genomes
#: and adds up a score for each taxon and those above it. A read that matches several genomes is shared among them.
#: Reads shorter than min_clipped_read_length after the trimming are lost: with the default of 60, all the reads of a
#: run with 50 bases.
#:
rule pathseq_run:
    input:
        #: Reads that do not map on the host genome; BAM without alignment.
        ubam="pathseq/ubam/{sample}.unmapped.bam"
    output:
        #: Reads left after the filters, with their alignments on the microbial genomes; BAM.
        bam="pathseq/{sample}/{sample}.pathseq.bam",
        #: Taxa with their scores; tab-separated, with header.
        #: Columns: tax_id, taxonomy, type, name, kingdom, score, score_normalized, reads, unambiguous,
        #: reference_length
        scores="pathseq/{sample}/{sample}.pathseq.scores.txt"
    log:
        "log/pathseq/{sample}_pathseq.log"
    params:
        host_image=pathseq_reference("host_bwa_image", "pathseq_host.fa.img"),
        host_kmers=pathseq_reference("host_kmer_file", "pathseq_host.bfi"),
        microbe_image=pathseq_reference("microbe_bwa_image", "pathseq_microbe.fa.img"),
        microbe_dict=pathseq_reference("microbe_dict", "pathseq_microbe.dict"),
        taxonomy=pathseq_reference("taxonomy_file", "pathseq_taxonomy.db"),
        min_clipped=PATHSEQ.get("min_clipped_read_length", 60),
        min_identity=PATHSEQ.get("min_score_identity", 0.9),
        identity_margin=PATHSEQ.get("identity_margin", 0.02),
        java_mem=PATHSEQ.get("java_mem", "64g"),
        tmpdir=config.get("TMPDIR", "/tmp"),
        extra=PATHSEQ.get("extra", "")
    threads: PATHSEQ.get("threads", 16)
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem} -Djava.io.tmpdir={params.tmpdir}" PathSeqPipelineSpark \
            --input {input.ubam} \
            --filter-bwa-image {params.host_image} \
            --kmer-file {params.host_kmers} \
            --microbe-bwa-image {params.microbe_image} \
            --microbe-dict {params.microbe_dict} \
            --taxonomy-file {params.taxonomy} \
            --min-clipped-read-length {params.min_clipped} \
            --min-score-identity {params.min_identity} \
            --identity-margin {params.identity_margin} \
            --output {output.bam} \
            --scores-output {output.scores} \
            --spark-master local[{threads}] \
            --tmp-dir {params.tmpdir} \
            {params.extra} \
            &> {log}
        """

#:
#: @summary: Join one column of the PathSeq scores of all samples
#: @tags: unmapped reads
#: The name of the output chooses the column: score, score_normalized, reads or unambiguous.
#:
rule pathseq_merge:
    input:
        #: Taxa with their scores, one file per sample; tab-separated, with header.
        scores=expand("pathseq/{sample}/{sample}.pathseq.scores.txt", sample=SAMPLES)
    output:
        #: The chosen column, one row per taxon and one column per sample; tab-separated, with header.
        matrix="pathseq/pathseq_{metric}.tsv"
    wildcard_constraints:
        metric="score|score_normalized|reads|unambiguous"
    shell:
        """
        merge_pathseq.py --metric {wildcards.metric} --files {input.scores} -o {output.matrix}
        """


##############################################################################
## 3. REFERENCE: MICROBIAL GENOMES
##############################################################################

#:
#: @summary: Download the list of the RefSeq genomes of one group of organisms
#: @tags: conversion
#: The groups are those under PATHSEQ, build and groups in the config: bacteria, viral, fungi and so on.
#:
rule pathseq_ref_assembly_summary:
    output:
        #: RefSeq genomes of the group, with category, level and address; tab-separated, with header, from NCBI.
        summary=PATHSEQ_REF + "/build/assembly_summary.{group}.txt"
    shell:
        """
        curl -fsSL --retry 5 -o {output.summary} \
            {PATHSEQ_NCBI}/genomes/refseq/{wildcards.group}/assembly_summary.txt
        """

#:
#: @summary: Choose the genomes of one group to put in the reference
#: @tags: conversion
#: Keeps the categories and the assembly levels set for the group in the config.
#:
rule pathseq_ref_select:
    input:
        #: RefSeq genomes of the group; tab-separated, with header.
        summary=PATHSEQ_REF + "/build/assembly_summary.{group}.txt"
    output:
        #: Address of the gzipped FASTA of each genome chosen, one per line.
        urls=PATHSEQ_REF + "/build/urls.{group}.txt"
    params:
        categories=lambda wildcards: PATHSEQ_GROUPS[wildcards.group]["categories"],
        levels=lambda wildcards: PATHSEQ_GROUPS[wildcards.group]["levels"]
    shell:
        """
        pathseq_select_assemblies.py --summary {input.summary} \
            --categories "{params.categories}" --levels "{params.levels}" > {output.urls}
        """

#:
#: @summary: Download the genomes chosen for one group
#: @tags: conversion
#: If it stops, the next run goes on from the files already there.
#:
rule pathseq_ref_download:
    input:
        #: Address of the gzipped FASTA of each genome, one per line.
        urls=PATHSEQ_REF + "/build/urls.{group}.txt"
    output:
        #: Empty file that marks the end of the download.
        done=touch(PATHSEQ_REF + "/build/genomes/.{group}.done")
    params:
        folder=PATHSEQ_REF + "/build/genomes/{group}"
    threads: 4
    shell:
        """
        mkdir -p {params.folder}
        xargs -r -P {threads} -n 1 \
            wget -c -q --tries=10 --waitretry=10 --timeout=60 --retry-connrefused \
                --retry-on-http-error=429,500,502,503,504 \
                -P {params.folder} < {input.urls}
        """

#:
#: @summary: Join the genomes of all the groups in one FASTA
#: @tags: conversion
#: Uses only the genomes in the lists, not others left in the folder by an earlier build.
#:
rule pathseq_ref_microbe_fa:
    input:
        #: Empty files that mark the end of the downloads.
        done=expand(PATHSEQ_REF + "/build/genomes/.{group}.done", group=PATHSEQ_GROUPS),
        #: Addresses of the genomes, one file per group.
        urls=pathseq_genome_lists
    output:
        #: Microbial genomes; FASTA.
        fa=PATHSEQ_REF + "/pathseq_microbe.fa"
    params:
        folder=PATHSEQ_REF + "/build/genomes",
        groups=list(PATHSEQ_GROUPS)
    shell:
        """
        for group in {params.groups}; do
            sed -n "s|.*/|{params.folder}/$group/|p" {PATHSEQ_REF}/build/urls.$group.txt
        done | sort | xargs gzip -dc > {output.fa}
        """


##############################################################################
## 4. REFERENCE: HOST GENOME AND INDEXES
##############################################################################

#:
#: @summary: Copy the genome of the host in the folder of the reference
#: @tags: conversion
#:
rule pathseq_ref_host_fa:
    input:
        #: Genome of the host, set as host_fasta in the config; FASTA, also gzipped.
        fa=pathseq_host_fasta
    output:
        #: The same genome; FASTA.
        fa=PATHSEQ_REF + "/pathseq_host.fa"
    shell:
        """
        gzip -cdf {input.fa} > {output.fa}
        """

#:
#: @summary: Index the FASTA of the host or of the microbes
#: @tags: conversion
#:
rule pathseq_ref_fai:
    input:
        #: Genomes of the host or of the microbes; FASTA.
        fa="{prefix}.fa"
    output:
        #: Index of the FASTA; FAI.
        fai="{prefix}.fa.fai"
    wildcard_constraints:
        prefix=PATHSEQ_FASTA
    shell:
        """
        samtools faidx {input.fa}
        """

#:
#: @summary: List the sequences of the host or of the microbes, as GATK needs
#: @tags: conversion
#:
rule pathseq_ref_dict:
    input:
        #: Genomes of the host or of the microbes; FASTA.
        fa="{prefix}.fa"
    output:
        #: Name and length of each sequence; sequence dictionary.
        dictionary="{prefix}.dict"
    wildcard_constraints:
        prefix=PATHSEQ_FASTA
    shell:
        """
        gatk CreateSequenceDictionary -R {input.fa} -O {output.dictionary}
        """

#:
#: @summary: Build the BWA index of the host or of the microbes, in the format of GATK
#: @tags: conversion
#:
rule pathseq_ref_bwa_image:
    input:
        #: Genomes of the host or of the microbes; FASTA.
        fa="{prefix}.fa",
        #: Index of the FASTA; FAI.
        fai="{prefix}.fa.fai",
        #: Name and length of each sequence; sequence dictionary.
        dictionary="{prefix}.dict"
    output:
        #: BWA index, as GATK image.
        image="{prefix}.fa.img"
    wildcard_constraints:
        prefix=PATHSEQ_FASTA
    params:
        java_mem=PATHSEQ_BUILD.get("java_mem", "200g")
    resources:
        mem_mb=lambda wildcards: 200000 if "microbe" in os.path.basename(wildcards.prefix) else 32000
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" BwaMemIndexImageCreator \
            -I {input.fa} -O {output.image}
        """

#:
#: @summary: Collect the k-mers of the host genome, to recognise its reads quickly
#: @tags: conversion
#: A Bloom filter of the 31-mers, with the middle base left out: 0.1% of the other k-mers pass for k-mers of the host.
#:
rule pathseq_ref_kmers:
    input:
        #: Genome of the host; FASTA.
        fa=PATHSEQ_REF + "/pathseq_host.fa",
        #: Index of the FASTA; FAI.
        fai=PATHSEQ_REF + "/pathseq_host.fa.fai",
        #: Name and length of each sequence; sequence dictionary.
        dictionary=PATHSEQ_REF + "/pathseq_host.dict"
    output:
        #: K-mers of the host, as Bloom filter.
        kmers=PATHSEQ_REF + "/pathseq_host.bfi"
    params:
        java_mem=PATHSEQ_BUILD.get("java_mem", "200g")
    resources:
        mem_mb=64000
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" PathSeqBuildKmers \
            --reference {input.fa} \
            --bloom-false-positive-probability 0.001 \
            --kmer-size 31 --kmer-mask 15 \
            -O {output.kmers}
        """


##############################################################################
## 5. REFERENCE: TAXONOMY
##############################################################################

#:
#: @summary: Download the NCBI taxonomy
#: @tags: conversion
#:
rule pathseq_ref_taxdump:
    output:
        #: Names and tree of the taxa; NCBI taxdump archive.
        taxdump=PATHSEQ_REF + "/build/taxdump.tar.gz"
    shell:
        """
        curl -fsSL --retry 5 -o {output.taxdump} {PATHSEQ_NCBI}/pub/taxonomy/taxdump.tar.gz
        """

#:
#: @summary: Download the RefSeq catalog, that gives the taxon of each sequence
#: @tags: conversion
#: Uses the current release of RefSeq, as the genomes do, if refseq_catalog_release is empty. NCBI moves the older
#: ones to an archive folder.
#:
rule pathseq_ref_catalog:
    output:
        #: Taxon of each RefSeq sequence; gzipped, tab-separated, from NCBI.
        catalog=PATHSEQ_REF + "/build/RefSeq-release.catalog.gz"
    params:
        folder=f"{PATHSEQ_NCBI}/refseq/release",
        release=PATHSEQ_BUILD.get("refseq_catalog_release") or ""
    shell:
        """
        release="{params.release}"
        [ -n "$release" ] || release=$(curl -fsSL --retry 5 {params.folder}/RELEASE_NUMBER)
        name=RefSeq-release$release.catalog.gz
        curl -fsSL --retry 5 -o {output.catalog} {params.folder}/release-catalog/$name \
            || curl -fsSL --retry 5 -o {output.catalog} {params.folder}/release-catalog/archive/$name
        """

#:
#: @summary: Build the taxonomy of the microbial sequences for PathSeq
#: @tags: conversion
#: Leaves out the sequences shorter than 2000 bases, except those of viruses.
#:
rule pathseq_ref_taxonomy:
    input:
        #: Microbial genomes; FASTA.
        fa=PATHSEQ_REF + "/pathseq_microbe.fa",
        #: Index of the FASTA; FAI.
        fai=PATHSEQ_REF + "/pathseq_microbe.fa.fai",
        #: Name and length of each sequence; sequence dictionary.
        dictionary=PATHSEQ_REF + "/pathseq_microbe.dict",
        #: Taxon of each RefSeq sequence; gzipped, tab-separated.
        catalog=PATHSEQ_REF + "/build/RefSeq-release.catalog.gz",
        #: Names and tree of the taxa; NCBI taxdump archive.
        taxdump=PATHSEQ_REF + "/build/taxdump.tar.gz"
    output:
        #: Taxon of each microbial sequence, in the format of PathSeq.
        taxonomy=PATHSEQ_REF + "/pathseq_taxonomy.db"
    params:
        java_mem=PATHSEQ_BUILD.get("java_mem", "200g")
    resources:
        mem_mb=100000
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" PathSeqBuildReferenceTaxonomy \
            -R {input.fa} \
            --refseq-catalog {input.catalog} \
            --tax-dump {input.taxdump} \
            --min-non-virus-contig-length 2000 \
            -O {output.taxonomy}
        """
