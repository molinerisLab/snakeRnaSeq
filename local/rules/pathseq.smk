##############################################################################
## GATK PathSeq  (https://software.broadinstitute.org/pathseq/)
##
## Pipeline: host-unmapped FASTQ -> unaligned BAM -> PathSeqPipelineSpark
##           (quality/host filter -> microbe alignment -> taxonomic scoring)
##
## Required reference bundle (see config PATHSEQ.*), from the GATK resource bundle:
##   host:      pathseq_host.fa.img  (BWA image)  +  pathseq_host.bfi (k-mer bloom filter)
##   microbe:   pathseq_microbe.fa (+ .dict/.fai)  +  pathseq_microbe.fa.img
##   taxonomy:  pathseq_taxonomy.db
##
## Entry point:  snakemake all_pathseq
##############################################################################

if config["LAYOUT"] == "PAIRED":
    ruleorder: pathseq_fastq_to_ubam_pe > pathseq_fastq_to_ubam_se
    ruleorder: pathseq_run_pe > pathseq_run_se
else:
    ruleorder: pathseq_fastq_to_ubam_se > pathseq_fastq_to_ubam_pe
    ruleorder: pathseq_run_se > pathseq_run_pe

_pathseq = config.get("PATHSEQ", {})


##############################################################################
## 1. FASTQ -> unaligned BAM  (PathSeq only accepts BAM input)
##############################################################################

rule pathseq_fastq_to_ubam_se:
    input:
        R1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
    output:
        ubam=temp("pathseq/ubam/{sample}.unmapped.bam"),
    log:
        "log/pathseq/{sample}_fastq2sam.log",
    params:
        tmpdir=config.get("TMPDIR", "/tmp"),
    shell:
        """
        mkdir -p pathseq/ubam log/pathseq
        gatk FastqToSam \
            --FASTQ {input.R1} \
            --OUTPUT {output.ubam} \
            --SAMPLE_NAME {wildcards.sample} \
            --READ_GROUP_NAME {wildcards.sample} \
            --PLATFORM ILLUMINA \
            --TMP_DIR {params.tmpdir} \
            &> {log}
        """

rule pathseq_fastq_to_ubam_pe:
    input:
        R1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
        R2="fastq/unmapped/{sample}_unmapped_R2.fastq.gz",
    output:
        ubam=temp("pathseq/ubam/{sample}.unmapped.bam"),
    log:
        "log/pathseq/{sample}_fastq2sam.log",
    params:
        tmpdir=config.get("TMPDIR", "/tmp"),
    shell:
        """
        mkdir -p pathseq/ubam log/pathseq
        gatk FastqToSam \
            --FASTQ {input.R1} \
            --FASTQ2 {input.R2} \
            --OUTPUT {output.ubam} \
            --SAMPLE_NAME {wildcards.sample} \
            --READ_GROUP_NAME {wildcards.sample} \
            --PLATFORM ILLUMINA \
            --TMP_DIR {params.tmpdir} \
            &> {log}
        """


##############################################################################
## 2. PathSeqPipelineSpark  (filter + align + score)
##############################################################################

rule pathseq_run_se:
    input:
        ubam="pathseq/ubam/{sample}.unmapped.bam",
    output:
        bam="pathseq/{sample}/{sample}.pathseq.bam",
        scores="pathseq/{sample}/{sample}.pathseq.scores.txt",
    log:
        "log/pathseq/{sample}_pathseq.log",
    threads: _pathseq.get("threads", 16)
    params:
        input_flag="--unpaired-input",
        host_img=_pathseq.get("host_bwa_image", ""),
        host_bfi=_pathseq.get("host_kmer_file", ""),
        microbe_fasta=_pathseq.get("microbe_fasta", ""),
        microbe_img=_pathseq.get("microbe_bwa_image", ""),
        taxonomy=_pathseq.get("taxonomy_file", ""),
        min_clipped=_pathseq.get("min_clipped_read_length", 60),
        min_score_id=_pathseq.get("min_score_identity", 0.9),
        identity_margin=_pathseq.get("identity_margin", 0.02),
        java_mem=_pathseq.get("java_mem", "64g"),
        tmpdir=config.get("TMPDIR", "/tmp"),
        extra=_pathseq.get("extra", ""),
    shell:
        """
        mkdir -p pathseq/{wildcards.sample} log/pathseq
        gatk --java-options "-Xmx{params.java_mem} -Djava.io.tmpdir={params.tmpdir}" PathSeqPipelineSpark \
            {params.input_flag} {input.ubam} \
            --filter-bwa-image {params.host_img} \
            --kmer-file {params.host_bfi} \
            --microbe-bwa-image {params.microbe_img} \
            --microbe-fasta {params.microbe_fasta} \
            --taxonomy-file {params.taxonomy} \
            --min-clipped-read-length {params.min_clipped} \
            --min-score-identity {params.min_score_id} \
            --identity-margin {params.identity_margin} \
            --output {output.bam} \
            --scores-output {output.scores} \
            --spark-master local[{threads}] \
            --tmp-dir {params.tmpdir} \
            {params.extra} \
            &> {log}
        """

rule pathseq_run_pe:
    input:
        ubam="pathseq/ubam/{sample}.unmapped.bam",
    output:
        bam="pathseq/{sample}/{sample}.pathseq.bam",
        scores="pathseq/{sample}/{sample}.pathseq.scores.txt",
    log:
        "log/pathseq/{sample}_pathseq.log",
    threads: _pathseq.get("threads", 16)
    params:
        input_flag="--paired-input",
        host_img=_pathseq.get("host_bwa_image", ""),
        host_bfi=_pathseq.get("host_kmer_file", ""),
        microbe_fasta=_pathseq.get("microbe_fasta", ""),
        microbe_img=_pathseq.get("microbe_bwa_image", ""),
        taxonomy=_pathseq.get("taxonomy_file", ""),
        min_clipped=_pathseq.get("min_clipped_read_length", 60),
        min_score_id=_pathseq.get("min_score_identity", 0.9),
        identity_margin=_pathseq.get("identity_margin", 0.02),
        java_mem=_pathseq.get("java_mem", "64g"),
        tmpdir=config.get("TMPDIR", "/tmp"),
        extra=_pathseq.get("extra", ""),
    shell:
        """
        mkdir -p pathseq/{wildcards.sample} log/pathseq
        gatk --java-options "-Xmx{params.java_mem} -Djava.io.tmpdir={params.tmpdir}" PathSeqPipelineSpark \
            {params.input_flag} {input.ubam} \
            --filter-bwa-image {params.host_img} \
            --kmer-file {params.host_bfi} \
            --microbe-bwa-image {params.microbe_img} \
            --microbe-fasta {params.microbe_fasta} \
            --taxonomy-file {params.taxonomy} \
            --min-clipped-read-length {params.min_clipped} \
            --min-score-identity {params.min_score_id} \
            --identity-margin {params.identity_margin} \
            --output {output.bam} \
            --scores-output {output.scores} \
            --spark-master local[{threads}] \
            --tmp-dir {params.tmpdir} \
            {params.extra} \
            &> {log}
        """


##############################################################################
## 3. Merge per-sample scores into sample x taxon matrices
##############################################################################

rule pathseq_merge:
    """One matrix per PathSeq score column (score, score_normalized, reads, unambiguous)."""
    input:
        expand("pathseq/{sample}/{sample}.pathseq.scores.txt", sample=SAMPLES),
    output:
        matrix="pathseq/pathseq_{metric}.tsv",
    wildcard_constraints:
        metric="score|score_normalized|reads|unambiguous",
    shell:
        """
        merge_pathseq.py --metric {wildcards.metric} --files {input} -o {output.matrix}
        """


rule all_pathseq:
    input:
        expand("pathseq/{sample}/{sample}.pathseq.scores.txt", sample=SAMPLES),
        expand("pathseq/pathseq_{metric}.tsv", metric=["score_normalized", "reads"]),




##############################################################################
## GATK PathSeq - build a fresh reference bundle (host + microbes + taxonomy)
##
## Replaces the 2017 Broad bundle (RefSeq release 81) with current RefSeq.
## Run once, the result is shared by every dataset:
##
##   snakemake all_pathseq_reference --cores 16
##
## Produces, in config PATHSEQ.ref_dir:
##   pathseq_host.fa{,.fai} .dict .fa.img .bfi
##   pathseq_microbe.fa{,.fai} .dict .fa.img
##   pathseq_taxonomy.db
##
## Microbe content = RefSeq assemblies selected per group from
## assembly_summary.txt (config PATHSEQ.build.groups), one reference or
## representative genome per species for bacteria/archaea/fungi/protozoa,
## all complete viral genomes. Host = PATHSEQ.build.host_fasta (e.g. the
## GENCODE GRCh38 primary assembly your STAR index is built from).
##
## Needs: gatk, samtools, curl/wget, python3.  RAM: BwaMemIndexImageCreator on
## the microbe FASTA needs a lot (plan >= 256 GB for the full bacteria set).
##############################################################################

import re

_pcfg = config.get("PATHSEQ", {})
_build = _pcfg.get("build", {})
PS_REF = _pcfg.get("ref_dir", "pathseq_ref").rstrip("/")
PS_GROUPS = _build.get(
    "groups",
    {
        "bacteria": {"categories": "reference genome,representative genome", "levels": "all"},
        "archaea":  {"categories": "reference genome,representative genome", "levels": "all"},
        "viral":    {"categories": "all", "levels": "Complete Genome"},
        "fungi":    {"categories": "reference genome,representative genome", "levels": "all"},
        "protozoa": {"categories": "reference genome,representative genome", "levels": "all"},
    },
)
PS_CATALOG_RELEASE = str(_build.get("refseq_catalog_release", "237"))
PS_NCBI = "https://ftp.ncbi.nlm.nih.gov"
PS_PREFIX_RE = re.escape(PS_REF) + r"/pathseq_(?:host|microbe)"


##############################################################################
## 1. Microbe FASTA
##############################################################################

rule pathseq_ref_assembly_summary:
    output:
        PS_REF + "/build/assembly_summary.{group}.txt",
    shell:
        """
        mkdir -p $(dirname {output})
        curl -fsSL --retry 5 -o {output} {PS_NCBI}/genomes/refseq/{wildcards.group}/assembly_summary.txt
        """

rule pathseq_ref_select:
    input:
        PS_REF + "/build/assembly_summary.{group}.txt",
    output:
        PS_REF + "/build/urls.{group}.txt",
    params:
        categories=lambda wc: PS_GROUPS[wc.group]["categories"],
        levels=lambda wc: PS_GROUPS[wc.group]["levels"],
    shell:
        """
        pathseq_select_assemblies.py --summary {input} \
            --categories "{params.categories}" --levels "{params.levels}" > {output}
        """

rule pathseq_ref_download:
    """Download every selected genome (resumable: partial files are continued)."""
    input:
        PS_REF + "/build/urls.{group}.txt",
    output:
        done=touch(PS_REF + "/build/genomes/.{group}.done"),
    threads: 4
    shell:
        """
        mkdir -p {PS_REF}/build/genomes/{wildcards.group}
        xargs -a {input} -P {threads} -n 1 \
            wget -c -q --tries=10 --waitretry=10 --timeout=60 --retry-connrefused \
                 --retry-on-http-error=429,500,502,503,504 \
                 -P {PS_REF}/build/genomes/{wildcards.group}
        """

rule pathseq_ref_microbe_fa:
    """Concatenate only the genomes listed in urls.{group}.txt (not everything in genomes/)."""
    input:
        done=expand(PS_REF + "/build/genomes/.{group}.done", group=list(PS_GROUPS)),
        urls=expand(PS_REF + "/build/urls.{group}.txt", group=list(PS_GROUPS)),
    output:
        fa=PS_REF + "/pathseq_microbe.fa",
    run:
        import os, subprocess
        files = []
        for group in PS_GROUPS:
            with open(f"{PS_REF}/build/urls.{group}.txt") as fh:
                files += [f"{PS_REF}/build/genomes/{group}/{l.strip().rsplit('/', 1)[1]}"
                          for l in fh if l.strip()]
        missing = [f for f in files if not os.path.exists(f)]
        if missing:
            raise ValueError(f"{len(missing)} genomes missing, e.g. {missing[0]}")
        listing = output.fa + ".list"
        with open(listing, "w") as fh:
            fh.write("\n".join(sorted(files)) + "\n")
        shell("xargs -a {listing} zcat > {output.fa}")
        os.remove(listing)


##############################################################################
## 2. Host FASTA
##############################################################################

rule pathseq_ref_host_fa:
    output:
        fa=PS_REF + "/pathseq_host.fa",
    params:
        src=_build.get("host_fasta", ""),
    shell:
        """
        if [ -z "{params.src}" ]; then
            echo "Set PATHSEQ.build.host_fasta in the config" >&2; exit 1
        fi
        zcat -f {params.src} > {output.fa}
        """


##############################################################################
## 3. Indexes: .fai / .dict / BWA image / k-mers
##############################################################################

rule pathseq_ref_fai:
    input:
        "{prefix}.fa",
    output:
        "{prefix}.fa.fai",
    wildcard_constraints:
        prefix=PS_PREFIX_RE,
    shell:
        "samtools faidx {input}"

rule pathseq_ref_dict:
    input:
        "{prefix}.fa",
    output:
        "{prefix}.dict",
    wildcard_constraints:
        prefix=PS_PREFIX_RE,
    shell:
        "gatk CreateSequenceDictionary -R {input} -O {output}"

rule pathseq_ref_bwa_image:
    input:
        fa="{prefix}.fa",
        fai="{prefix}.fa.fai",
        dict="{prefix}.dict",
    output:
        "{prefix}.fa.img",
    wildcard_constraints:
        prefix=PS_PREFIX_RE,
    resources:
        mem_mb=lambda wc: 200000 if "microbe" in wc.prefix else 32000,
    params:
        java_mem=_build.get("java_mem", "200g"),
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" BwaMemIndexImageCreator \
            -I {input.fa} -O {output}
        """

rule pathseq_ref_kmers:
    input:
        fa=PS_REF + "/pathseq_host.fa",
        fai=PS_REF + "/pathseq_host.fa.fai",
        dict=PS_REF + "/pathseq_host.dict",
    output:
        PS_REF + "/pathseq_host.bfi",
    resources:
        mem_mb=64000,
    params:
        java_mem=_build.get("java_mem", "200g"),
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" PathSeqBuildKmers \
            --reference {input.fa} \
            --bloom-false-positive-probability 0.001 \
            --kmer-size 31 --kmer-mask 15 \
            -O {output}
        """


##############################################################################
## 4. Taxonomy
##############################################################################

rule pathseq_ref_taxdump:
    output:
        PS_REF + "/build/taxdump.tar.gz",
    shell:
        """
        mkdir -p $(dirname {output})
        curl -fsSL --retry 5 -o {output} {PS_NCBI}/pub/taxonomy/taxdump.tar.gz
        """

rule pathseq_ref_catalog:
    output:
        PS_REF + "/build/RefSeq-release.catalog.gz",
    params:
        release=PS_CATALOG_RELEASE,
    shell:
        """
        mkdir -p $(dirname {output})
        curl -fsSL --retry 5 -o {output} \
            {PS_NCBI}/refseq/release/release-catalog/RefSeq-release{params.release}.catalog.gz
        """

rule pathseq_ref_taxonomy:
    input:
        fa=PS_REF + "/pathseq_microbe.fa",
        fai=PS_REF + "/pathseq_microbe.fa.fai",
        dict=PS_REF + "/pathseq_microbe.dict",
        catalog=PS_REF + "/build/RefSeq-release.catalog.gz",
        taxdump=PS_REF + "/build/taxdump.tar.gz",
    output:
        PS_REF + "/pathseq_taxonomy.db",
    resources:
        mem_mb=100000,
    params:
        java_mem=_build.get("java_mem", "200g"),
    shell:
        """
        gatk --java-options "-Xmx{params.java_mem}" PathSeqBuildReferenceTaxonomy \
            -R {input.fa} \
            --refseq-catalog {input.catalog} \
            --tax-dump {input.taxdump} \
            --min-non-virus-contig-length 2000 \
            -O {output}
        """


rule all_pathseq_reference:
    input:
        PS_REF + "/pathseq_host.fa.img",
        PS_REF + "/pathseq_host.bfi",
        PS_REF + "/pathseq_microbe.fa",
        PS_REF + "/pathseq_microbe.fa.img",
        PS_REF + "/pathseq_taxonomy.db",
