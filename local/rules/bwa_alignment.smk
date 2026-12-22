#: @module: Align the trimmed reads to the genome with BWA-MEM2, and the reads that did not map to
#: T2T-CHM13. BWA does not split reads across introns, so it suits DNA better than spliced RNA.

BWA_INDEX_FILES = [".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"]


#:
#: @summary: Align every sample of the BWA subset to the genome
#: @tags: alignment, target
#:
rule all_bwa:
    input:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        bam=expand("aligned_bwa/{sample}/Aligned.sortedByCoord.out.bam", sample=BWA_SAMPLES)


# Both rules write the same file, so only the one for LAYOUT is defined.
if config["LAYOUT"] == "PAIRED":

    #:
    #: @summary: Align the trimmed read pairs of one sample to the genome
    #: @tags: alignment
    #: Reads whose best alignment scores below MIN_ALIGNMENT_SCORE are written as unmapped. The read group
    #: carries the sample name.
    #:
    rule align_pe_bwa:
        input:
            #: Trimmed reads 1; gzipped FASTQ.
            trimmed_fastq1="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
            #: Trimmed reads 2; gzipped FASTQ.
            trimmed_fastq2="fastq/fastq_trimmed/{sample}_R2.fastq.gz",
            #: BWA-MEM2 index of the genome, set by bwa_db.
            idx=multiext(config["bwa_db"], *BWA_INDEX_FILES),
        output:
            #: Alignments sorted by coordinate, with the unmapped reads; BAM.
            bam="aligned_bwa/{sample}/Aligned.sortedByCoord.out.bam"
        params:
            reference=config["bwa_db"],
            min_score=config["BWA"]["MIN_ALIGNMENT_SCORE"],
            scratch=config["TMPDIR"],
        threads:
            config["CORES"]["bwa"]
        conda:
            "transcript_env.yaml"
        log:
            "aligned_bwa/logs/{sample}_bwa.log"
        shell:
            r"""
            set -euo pipefail
            exec 2> {log}

            mkdir -p {params.scratch}
            bwa_tmpdir=$(mktemp -d {params.scratch}/bwa.XXXXXX)
            trap 'rm -rf -- "$bwa_tmpdir"' EXIT

            bwa-mem2 mem \
                -t {threads} \
                -T {params.min_score} \
                -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tPL:ILLUMINA' \
                {params.reference} \
                {input.trimmed_fastq1} \
                {input.trimmed_fastq2} \
              | samtools view -b - \
              | sambamba sort \
                    --tmpdir="$bwa_tmpdir" \
                    -t {threads} \
                    -o {output.bam} \
                    /dev/stdin
            """

else:

    #:
    #: @summary: Align the trimmed reads of one single-end sample to the genome
    #: @tags: alignment
    #: Reads whose best alignment scores below MIN_ALIGNMENT_SCORE are written as unmapped. The read group
    #: carries the sample name.
    #:
    rule align_se_bwa:
        input:
            #: Trimmed reads; gzipped FASTQ.
            trimmed_fastq="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
            #: BWA-MEM2 index of the genome, set by bwa_db.
            idx=multiext(config["bwa_db"], *BWA_INDEX_FILES),
        output:
            #: Alignments sorted by coordinate, with the unmapped reads; BAM.
            bam="aligned_bwa/{sample}/Aligned.sortedByCoord.out.bam"
        params:
            reference=config["bwa_db"],
            min_score=config["BWA"]["MIN_ALIGNMENT_SCORE"],
            scratch=config["TMPDIR"],
        threads:
            config["CORES"]["bwa"]
        conda:
            "transcript_env.yaml"
        log:
            "aligned_bwa/logs/{sample}_bwa.log"
        shell:
            r"""
            set -euo pipefail
            exec 2> {log}

            mkdir -p {params.scratch}
            bwa_tmpdir=$(mktemp -d {params.scratch}/bwa.XXXXXX)
            trap 'rm -rf -- "$bwa_tmpdir"' EXIT

            bwa-mem2 mem \
                -t {threads} \
                -T {params.min_score} \
                -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tPL:ILLUMINA' \
                {params.reference} \
                {input.trimmed_fastq} \
              | samtools view -b - \
              | sambamba sort \
                    --tmpdir="$bwa_tmpdir" \
                    -t {threads} \
                    -o {output.bam} \
                    /dev/stdin
            """


#:
#: @summary: Align the unmapped pairs of every sample of the BWA subset to T2T-CHM13
#: @tags: unmapped reads, target
#:
rule all_bwa_chm13:
    input:
        #: Alignments to T2T-CHM13, sorted by coordinate; BAM.
        bam=expand("aligned_bwa_CHM13/{sample}/Aligned.sortedByCoord.out.bam", sample=BWA_SAMPLES)


#:
#: @summary: Align to T2T-CHM13 the pairs of one sample that did not map to the main genome
#: @tags: unmapped reads
#: Reads the pairs left by the configured aligner: set aligner to bwa to use those left by BWA.
#: Reads whose best alignment scores below MIN_ALIGNMENT_SCORE are written as unmapped.
#: Paired-end data only.
#:
rule align_pe_bwa_chm13:
    input:
        #: Reads 1 of the pairs where neither mate mapped to the main genome; gzipped FASTQ.
        fq1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
        #: Reads 2, in the same order; gzipped FASTQ.
        fq2="fastq/unmapped/{sample}_unmapped_R2.fastq.gz",
        #: BWA-MEM2 index of T2T-CHM13, set by CHM13_DB.
        idx=multiext(config["CHM13_DB"], *BWA_INDEX_FILES),
    output:
        #: Alignments sorted by coordinate, with the pairs still unmapped; BAM.
        bam="aligned_bwa_CHM13/{sample}/Aligned.sortedByCoord.out.bam"
    params:
        reference=config["CHM13_DB"],
        min_score=config["BWA"]["MIN_ALIGNMENT_SCORE"],
        scratch=config["TMPDIR"],
    threads:
        config["CORES"]["bwa"]
    conda:
        "transcript_env.yaml"
    log:
        "aligned_bwa_CHM13/logs/{sample}_bwa.log"
    shell:
        r"""
        set -euo pipefail
        exec 2> {log}

        mkdir -p {params.scratch}
        bwa_tmpdir=$(mktemp -d {params.scratch}/bwa.XXXXXX)
        trap 'rm -rf -- "$bwa_tmpdir"' EXIT

        bwa-mem2 mem \
            -t {threads} \
            -T {params.min_score} \
            -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tPL:ILLUMINA' \
            {params.reference} \
            {input.fq1} \
            {input.fq2} \
          | samtools view -b - \
          | sambamba sort \
                --tmpdir="$bwa_tmpdir" \
                -t {threads} \
                -o {output.bam} \
                /dev/stdin

        samtools quickcheck -v {output.bam}
        """
