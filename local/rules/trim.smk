#: @module: Trim the raw reads with the tool set by TRIMMER (fastp or Trim Galore), then link the
#: trimmed reads to the one path the alignment and quantification rules read.

# ========================
# CONFIGURATION VARIABLES
# ========================
wildcard_constraints:
    sample="[^/]+",


TRIMMER = config["TRIMMER"]
LAYOUT = config["LAYOUT"]

# A key left blank in the YAML is None, which would reach the command line as the word "None".
FASTP_EXTRA = config["FASTP"]["extra"] or ""
TRIM_GALORE_PARAM = config["TRIM_GALORE"]["PARAM"] or ""


def _trimmer_out(sample, read, trimmer=TRIMMER):
    """Return the trimmer-specific output path for a given sample and read (R1/R2)."""
    return f"fastq/fastq_trimmed/{trimmer}/{sample}_{read}.fastq.gz"


# =============================================================================
# FASTP (QC AND TRIMMING)
# =============================================================================

#:
#: @summary: Trim and filter the reads of one single-end sample with fastp
#: @tags: trimming
#: The adapter is detected from the reads. By default fastp also drops reads shorter than 15 nt
#: after trimming, with more than 40% of bases below Phred 15, or with more than 5 N; it does not
#: trim read ends by quality. FASTP.extra changes these settings.
#: A few bases of adapter can remain when the insert is only slightly shorter than the read.
#:
rule fastp_se:
    input:
        #: Raw reads of one sample; gzipped FASTQ.
        sample=["fastq/{sample}_R1.fastq.gz"],
    output:
        #: Trimmed reads that passed the filters; gzipped FASTQ.
        trimmed="fastq/fastq_trimmed/fastp/{sample}_R1.fastq.gz",
        #: Quality report before and after trimming, to read in a browser.
        html="fastq/fastq_trimmed/fastp/{sample}.html",
        #: The same report in JSON, read by MultiQC.
        json="fastq/fastq_trimmed/fastp/{sample}.json",
    threads: config["CORES"]["fastp"]
    params:
        extra=FASTP_EXTRA,
    log:
        "fastq/fastq_trimmed/fastp/{sample}.log",
    conda:
        "transcript_env.yaml"
    wrapper:
        "v3.3.6/bio/fastp"


#:
#: @summary: Trim and filter the read pairs of one paired-end sample with fastp
#: @tags: trimming
#: Adapters are found from the overlap between mates and by detecting their sequence in the reads.
#: The default filters are those of fastp_se; a pair is dropped if either mate fails them.
#:
rule fastp_pe:
    input:
        #: Raw reads 1 and 2 of one sample; gzipped FASTQ.
        sample=["fastq/{sample}_R1.fastq.gz", "fastq/{sample}_R2.fastq.gz"],
    output:
        #: Trimmed reads 1 and 2 of the pairs that passed the filters, in the same order in both
        #: files; gzipped FASTQ.
        trimmed=[
            "fastq/fastq_trimmed/fastp/{sample}_R1.fastq.gz",
            "fastq/fastq_trimmed/fastp/{sample}_R2.fastq.gz",
        ],
        #: Quality report of the pairs before and after trimming, to read in a browser.
        html="fastq/fastq_trimmed/fastp/{sample}.html",
        #: The same report in JSON, read by MultiQC.
        json="fastq/fastq_trimmed/fastp/{sample}.json",
    log:
        "fastq/fastq_trimmed/fastp/{sample}.log",
    params:
        # Without this flag fastp finds adapters only from the overlap between mates,
        # and keeps the whole adapter on pairs with inserts of 30 nt or less.
        extra=f"--detect_adapter_for_pe {FASTP_EXTRA}".strip(),
    threads: config["CORES"]["fastp"]
    conda:
        "transcript_env.yaml"
    wrapper:
        "v3.3.6/bio/fastp"


# =============================================================================
# TRIM GALORE (ALTERNATIVE TRIMMING)
# =============================================================================


#:
#: @summary: Trim the reads of one single-end sample with Trim Galore (Cutadapt)
#: @tags: trimming
#: By default, 3' ends below Phred 20 are trimmed, then the adapter, detected from the first
#: million reads; reads left shorter than 20 nt are dropped. TRIM_GALORE.PARAM changes these settings.
#: One base matching the adapter is enough to trim, so some reads without adapter lose their
#: last bases.
#:
rule trim_galore_se:
    input:
        #: Raw reads of one sample; gzipped FASTQ.
        fastq_read1="fastq/{sample}_R1.fastq.gz",
    output:
        #: Trimmed reads that are still long enough; gzipped FASTQ.
        trimmed="fastq/fastq_trimmed/trimgalore/{sample}_R1.fastq.gz",
        #: Trim Galore and Cutadapt report: settings, adapter found, reads and bases removed; read by MultiQC.
        report="fastq/fastq_trimmed/trimgalore/{sample}_R1.fastq.gz_trimming_report.txt",
    threads: config["CORES"]["trimgalore"]
    params:
        trim_galore_params=TRIM_GALORE_PARAM,
        # Trim Galore 0.6.x uses up to 3 * -j + 3 CPUs; -j must remain at least 1.
        cores=lambda wildcards, threads: max(1, (threads - 3) // 3),
        outdir="fastq/fastq_trimmed/trimgalore",
    conda:
        "transcript_env.yaml"
    log:
        "fastq/fastq_trimmed/trimgalore/{sample}_trim_galore.log",
    shell:
        """
        mkdir -p {params.outdir:q}
        
        trim_galore -j {params.cores} \
            --basename {wildcards.sample:q}_R1 \
            -o {params.outdir:q} \
            {params.trim_galore_params} \
            {input:q} > {log:q} 2>&1
            
        mv {params.outdir:q}/{wildcards.sample:q}_R1_trimmed.fq.gz {output.trimmed:q}
        """


#:
#: @summary: Trim the read pairs of one paired-end sample with Trim Galore (Cutadapt)
#: @tags: trimming
#: Each mate is trimmed as in trim_galore_se; a pair is dropped if either mate is left shorter
#: than 20 nt.
#:
rule trim_galore_pe:
    input:
        #: Raw reads 1 of one sample; gzipped FASTQ.
        fastq_read1="fastq/{sample}_R1.fastq.gz",
        #: Raw reads 2, in the same order as reads 1; gzipped FASTQ.
        fastq_read2="fastq/{sample}_R2.fastq.gz",
    output:
        #: Trimmed reads 1 of the pairs that were kept; gzipped FASTQ.
        fastq_read1="fastq/fastq_trimmed/trimgalore/{sample}_R1.fastq.gz",
        #: Trimmed reads 2 of the same pairs, in the same order as reads 1; gzipped FASTQ.
        fastq_read2="fastq/fastq_trimmed/trimgalore/{sample}_R2.fastq.gz",
        #: Trim Galore and Cutadapt report for reads 1; read by MultiQC.
        report1="fastq/fastq_trimmed/trimgalore/{sample}_R1.fastq.gz_trimming_report.txt",
        #: Trim Galore and Cutadapt report for reads 2, with the number of pairs removed; read by MultiQC.
        report2="fastq/fastq_trimmed/trimgalore/{sample}_R2.fastq.gz_trimming_report.txt",
    threads: config["CORES"]["trimgalore"]
    params:
        trim_galore_params=TRIM_GALORE_PARAM,
        # Trim Galore 0.6.x uses up to 3 * -j + 3 CPUs; -j must remain at least 1.
        cores=lambda wildcards, threads: max(1, (threads - 3) // 3),
        outdir="fastq/fastq_trimmed/trimgalore",
    log:
        "fastq/fastq_trimmed/trimgalore/{sample}_trim_galore.log",
    conda:
        "transcript_env.yaml"
    shell:
        """
        mkdir -p {params.outdir:q}
        
        trim_galore -j {params.cores} \
            -o {params.outdir:q} \
            --basename {wildcards.sample:q} \
            {params.trim_galore_params} \
            --paired {input.fastq_read1:q} {input.fastq_read2:q} > {log:q} 2>&1
            
            mv {params.outdir:q}/{wildcards.sample:q}_val_1.fq.gz {output.fastq_read1:q}
            mv {params.outdir:q}/{wildcards.sample:q}_val_2.fq.gz {output.fastq_read2:q}

        """


##################################
# Rule for linking fastq_trimmed #
##################################

if LAYOUT == "SINGLE":

    #:
    #: @summary: Link the single-end reads trimmed with TRIMMER to the path the later steps read
    #: @tags: trimming
    #: Defined only when LAYOUT is SINGLE.
    #:
    rule link_trimmed_se:
        input:
            #: Trimmed reads of one sample from the selected trimmer; gzipped FASTQ.
            r1=_trimmer_out("{sample}", "R1"),
        output:
            #: Relative symlink to the trimmed reads.
            r1="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
        log:
            "fastq/fastq_trimmed/{sample}_linking.log",
        shell:
            "ln -srf {input.r1:q} {output.r1:q} > {log:q} 2>&1"

elif LAYOUT == "PAIRED":

    #:
    #: @summary: Link the read pairs trimmed with TRIMMER to the paths the later steps read
    #: @tags: trimming
    #: Defined only when LAYOUT is PAIRED.
    #:
    rule link_trimmed_pe:
        input:
            #: Trimmed reads 1 of one sample from the selected trimmer; gzipped FASTQ.
            r1=_trimmer_out("{sample}", "R1"),
            #: Trimmed reads 2 of the same pairs; gzipped FASTQ.
            r2=_trimmer_out("{sample}", "R2"),
        output:
            #: Relative symlink to the trimmed reads 1.
            r1="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
            #: Relative symlink to the trimmed reads 2.
            r2="fastq/fastq_trimmed/{sample}_R2.fastq.gz",
        log:
            "fastq/fastq_trimmed/{sample}_linking.log",
        shell:
            """
            ln -srf {input.r1:q} {output.r1:q} > {log:q} 2>&1
            ln -srf {input.r2:q} {output.r2:q} >> {log:q} 2>&1
            """
