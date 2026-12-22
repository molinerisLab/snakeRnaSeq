#: @module: Align the trimmed reads to the genome with STAR, in the way set by STAR_MODE, and extract
#: the reads that did not map. Also aligns the unmapped pairs to T2T-CHM13.

import os

def build_star_flags(d):
    """Turn a dict of {star_flag_name: value} into a CLI string.
    - value None or "" (or key absent)  -> flag omitted -> STAR uses its default
    - value is a list/tuple             -> space-joined (multi-value flags)
    - value is True                     -> bare flag (rare; only for true no-arg flags)
    Flag names are given WITHOUT the leading '--'.
    """
    if not d:
        return ""
    parts = []
    for flag, val in d.items():
        if val is None or val == "":
            continue                                  # unset -> STAR default
        if val is True:
            parts.append(f"--{flag}")                 # genuine no-arg flag
        elif isinstance(val, (list, tuple)):
            parts.append(f"--{flag} " + " ".join(str(x) for x in val))
        else:
            parts.append(f"--{flag} {val}")
    return " ".join(parts)


def star_opt(*keys, default=""):
    """Return the first non-empty config["STAR"] value among `keys`.
    Use "EXTRA_PASS2.flag" to look inside a nested block. Lets each rule accept the
    STAR flag name, the per-pass block, or the older UPPER_CASE name.
    Nothing set -> `default`; "" makes build_star_flags() omit the flag.
    """
    for key in keys:
        val = config["STAR"]
        for part in key.split("."):
            val = val.get(part) if isinstance(val, dict) else None
        if val is not None and val != "":
            return val
    return default


#############
# Ruleorder #
#############


_star_mode = config.get("STAR_MODE", "two_pass_manual")

if config["LAYOUT"] == "SINGLE":

    ruleorder: star_twopass_basic_se > star_twopass_basic_pe

elif config["LAYOUT"] == "PAIRED":

    ruleorder: star_twopass_basic_pe > star_twopass_basic_se


##################
# Unmapped reads #
##################

# Unmapped reads always stay in the BAM: generate_unmapped_* reads them from there, whichever
# the aligner and STAR_MODE. SAVE_UNMAPPED "FASTQ" makes STAR write them to separate files too.
STAR_UNMAPPED_FLAGS = "--outSAMunmapped Within"
if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ":
    STAR_UNMAPPED_FLAGS = "--outReadsUnmapped Fastx " + STAR_UNMAPPED_FLAGS

UNMAPPED_READS = ["R1", "R2"] if config["LAYOUT"] == "PAIRED" else ["R1"]


######
# LINK
######

# STAR's BAM in each STAR_MODE; link_aligned_bam (alignment_post.smk) links the active one.
_bam_sources = {
    "single_pass":      lambda wc: f"Results/star/{wc.sample}/Aligned.sortedByCoord.out.bam",
    "two_pass_manual":  lambda wc: f"Results/pass2/{wc.sample}/Aligned.sortedByCoord.out.bam",
    "two_pass_basic":   lambda wc: f"star_2pass/{wc.sample}/Aligned.sortedByCoord.out.bam",
}

##############
# STAR RULES #
##############


#:
#: @summary: Align the reads of one single-end sample with STAR in a single pass
#: @tags: alignment
#: Used when STAR_MODE is single_pass. Filters come from OUT_FILTER_MULTIMAP_NMAX and the EXTRA_PASS2
#: block; anything not set there keeps STAR's default.
#: Reads with inconsistent or non-canonical introns are left out (outSAMstrandField intronMotif).
#: The genome stays in shared memory when the workflow ends; "STAR --genomeLoad Remove" frees it.
#:
rule star_align_se:
    input:
        #: Trimmed reads; gzipped FASTQ.
        fq="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        aln="Results/star/{sample}/Aligned.sortedByCoord.out.bam",
        #: STAR's main log: settings and messages of the run.
        log="Results/star/{sample}/Log.out",
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="Results/star/{sample}/SJ.out.tab",
        #: Unmapped reads written by STAR; gzipped FASTQ. Only when SAVE_UNMAPPED is FASTQ.
        unmapped=(
            "Results/star/unmapped/{sample}_unmapped_R1.fastq.gz"
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
        #: Final mapping statistics (input, uniquely mapped, multi-mapped and unmapped reads); read by
        #: MultiQC.
        log_final="Results/star/{sample}/Log.final.out",
    log:
        "Results/star/{sample}/star.log",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    params:
        outfiltermultimapnmax=config["STAR"]["OUT_FILTER_MULTIMAP_NMAX"],
        out_samtype=config["STAR"]["OUT_SAM_TYPE"],
        quant_mode=config["STAR"]["quantMode"],
        sjdbOver=config["STAR"]["sjdbOverhang"],
        read_cmd=config["STAR"]["readFilesCommand"],
        tmpdir=lambda wc, output: os.path.dirname(output.aln),
        save_unmapped=config["STAR"]["SAVE_UNMAPPED"],
        unmapped_flags=STAR_UNMAPPED_FLAGS,
        extra=lambda wc: build_star_flags(config["STAR"].get("EXTRA_PASS2", {})),
    shell:
        """
        mkdir -p {params.tmpdir}

        STAR \
            --runThreadN {threads} \
            --limitBAMsortRAM 10000000000 \
            --genomeLoad LoadAndKeep \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --sjdbOverhang {params.sjdbOver} \
            --outFileNamePrefix {params.tmpdir}/ \
            --quantMode {params.quant_mode} \
            --outSAMtype {params.out_samtype} \
            --outSAMstrandField intronMotif \
            --outFilterMultimapNmax {params.outfiltermultimapnmax} \
            --outSAMattributes All \
            {params.extra} \
            {params.unmapped_flags} \
            > {log} 2>&1

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            mkdir -p Results/star/unmapped
            gzip -c {params.tmpdir}/Unmapped.out.mate1 > Results/star/unmapped/{wildcards.sample}_unmapped_R1.fastq.gz
        fi
        """


#:
#: @summary: Align the read pairs of one paired-end sample with STAR in a single pass
#: @tags: alignment
#: Used when STAR_MODE is single_pass. Filters come from OUT_FILTER_MULTIMAP_NMAX and the EXTRA_PASS2
#: block; anything not set there keeps STAR's default.
#: The rule stops if the two unmapped FASTQ files do not hold the same pairs.
#:
rule star_align_pe:
    input:
        #: Trimmed reads 1; gzipped FASTQ.
        fq1="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
        #: Trimmed reads 2; gzipped FASTQ.
        fq2="fastq/fastq_trimmed/{sample}_R2.fastq.gz",
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        aln="Results/star/{sample}/Aligned.sortedByCoord.out.bam",
        #: STAR's main log: settings and messages of the run.
        log="Results/star/{sample}/Log.out",
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="Results/star/{sample}/SJ.out.tab",
        #: Pairs where neither mate mapped; gzipped FASTQ. Only when SAVE_UNMAPPED is FASTQ.
        unmapped=(
            [
                "Results/star/unmapped/{sample}_unmapped_R1.fastq.gz",
                "Results/star/unmapped/{sample}_unmapped_R2.fastq.gz",
            ]
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
        #: Number of unmapped pairs kept and left out; tab-separated, with header. Only when SAVE_UNMAPPED is
        #: FASTQ.
        #: Columns: sample, input_pairs, unmapped_records, pairs_to_classifier, half_mapped_discarded, pct_retained
        qc=(
            "Results/star/unmapped/{sample}_depletion_qc.tsv"
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
        #: Final mapping statistics (input, uniquely mapped, multi-mapped and unmapped reads); read by
        #: MultiQC.
        log_final="Results/star/{sample}/Log.final.out",
    log:
        "Results/star/{sample}/star.log",
    threads:
        config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    params:
        outfiltermultimapnmax=config["STAR"]["OUT_FILTER_MULTIMAP_NMAX"],
        out_samtype=config["STAR"]["OUT_SAM_TYPE"],
        sam_attributes=config["STAR"].get("OUT_SAM_ATTRIBUTES", "All"),
        strand_field=config["STAR"].get(
            "OUT_SAM_STRAND_FIELD",
            "intronMotif",
        ),
        quant_mode=config["STAR"]["quantMode"],
        read_cmd=config["STAR"]["readFilesCommand"],
        tmpdir=lambda wc, output: os.path.dirname(output.aln),
        save_unmapped=config["STAR"]["SAVE_UNMAPPED"],
        extra=lambda wc: build_star_flags(
            config["STAR"].get("EXTRA_PASS2", {})
        ),
        unmapped_flags=STAR_UNMAPPED_FLAGS,
    shell:
        r"""
        set -euo pipefail
        exec > {log} 2>&1
        mkdir -p {params.tmpdir}
        mkdir -p Results/star/unmapped
        rm -rf {params.tmpdir}/_STARtmp
        STAR \
            --runThreadN {threads} \
            --genomeLoad NoSharedMemory \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq1} {input.fq2} \
            --readFilesCommand {params.read_cmd} \
            --outFileNamePrefix {params.tmpdir}/ \
            --quantMode {params.quant_mode} \
            --outSAMtype {params.out_samtype} \
            --outFilterMultimapNmax {params.outfiltermultimapnmax} \
            --outSAMattributes {params.sam_attributes} \
            --outSAMstrandField {params.strand_field} \
            {params.extra} \
            {params.unmapped_flags}

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            r1="Results/star/unmapped/{wildcards.sample}_unmapped_R1.fastq.gz"
            r2="Results/star/unmapped/{wildcards.sample}_unmapped_R2.fastq.gz"

            filter_unmapped() {{
                # STAR appends 00, 10 or 01 to describe mate mapping status.
                # Keep only pairs for which neither mate mapped.
                paste - - - - < "$1" \
                  | awk -F'\t' \
                    '{{n=split($1,a," "); if (a[n]=="00") print $1"\n"$2"\n"$3"\n"$4}}' \
                  | gzip -c > "$2"
            }}

            filter_unmapped \
                {params.tmpdir}/Unmapped.out.mate1 \
                "$r1"

            filter_unmapped \
                {params.tmpdir}/Unmapped.out.mate2 \
                "$r2"

            # Validate compressed output.
            gzip -t "$r1" "$r2"

            unmapped_records=$(( $(wc -l < {params.tmpdir}/Unmapped.out.mate1) / 4 ))
            unmapped_records2=$(( $(wc -l < {params.tmpdir}/Unmapped.out.mate2) / 4 ))
            

            kept=$(( \
                $(gzip -dc "$r1" | wc -l) / 4 \
            ))

            kept2=$(( \
                $(gzip -dc "$r2" | wc -l) / 4 \
            ))

            input_pairs=$(
                awk -F'\t' \
                    '/Number of input reads/ {{
                        gsub(/ /, "", $2);
                        print $2
                    }}' \
                    {params.tmpdir}/Log.final.out
            )

            # Raw STAR mate outputs must contain equal numbers of records.
            test "$unmapped_records" -eq "$unmapped_records2" \
                || {{
                    echo \
                      "ERROR: raw STAR mate mismatch R1=$unmapped_records R2=$unmapped_records2" \
                      >&2
                    exit 1
                }}

            # Filtered FASTQs must contain equal numbers of reads.
            test "$kept" -eq "$kept2" \
                || {{
                    echo \
                      "ERROR: filtered mate mismatch R1=$kept R2=$kept2" \
                      >&2
                    exit 1
                }}

            # Avoid accepting two valid but empty gzip files.
            test "$unmapped_records" -eq 0 -o "$kept" -gt 0 \
                || {{
                    echo \
                      "ERROR: filter retained 0 of $unmapped_records records" \
                      >&2
                    exit 1
                }}

            # Equal counts alone do not prove that corresponding mates match.
            qname_mismatches=$(
                paste \
                  <(
                    gzip -dc "$r1" \
                    | awk 'NR%4==1 {{
                        id=$1;
                        sub(/^@/, "", id);
                        sub(/\/[12]$/, "", id);
                        print id
                    }}'
                  ) \
                  <(
                    gzip -dc "$r2" \
                    | awk 'NR%4==1 {{
                        id=$1;
                        sub(/^@/, "", id);
                        sub(/\/[12]$/, "", id);
                        print id
                    }}'
                  ) \
                | awk '$1 != $2 {{n++}} END {{print n+0}}'
            )

            test "$qname_mismatches" -eq 0 \
                || {{
                    echo \
                      "ERROR: $qname_mismatches mismatched mate QNAMEs" \
                      >&2
                    exit 1
                }}

            half_mapped_discarded=$(( unmapped_records - kept ))

            pct_retained=$(
                awk \
                  -v retained="$kept" \
                  -v total="$input_pairs" \
                  'BEGIN {{
                      print (total > 0) ? 100 * retained / total : 0
                  }}'
            )

            {{
                printf \
                  'sample\tinput_pairs\tunmapped_records\tpairs_to_classifier\thalf_mapped_discarded\tpct_retained\n'

                printf \
                  '%s\t%s\t%s\t%s\t%s\t%.3f\n' \
                  "{wildcards.sample}" \
                  "$input_pairs" \
                  "$unmapped_records" \
                  "$kept" \
                  "$half_mapped_discarded" \
                  "$pct_retained"
            }} > "Results/star/unmapped/{wildcards.sample}_depletion_qc.tsv"
        fi

        rm -rf {params.tmpdir}/_STARtmp
        """


if config["LAYOUT"] == "PAIRED":

    #:
    #: @summary: Extract the pairs where neither mate mapped from the BAM of one paired-end sample
    #: @tags: unmapped reads
    #: Works in the same way for BWA and for every STAR_MODE. Pairs with one mapped mate are left out.
    #:
    rule generate_unmapped_pairs:
        input:
            #: Alignments of the configured aligner, with the unmapped reads; BAM.
            bam="aligned/{sample}.bam"
        output:
            #: Reads 1 of the pairs; gzipped FASTQ.
            r1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
            #: Reads 2, in the same order; gzipped FASTQ.
            r2="fastq/unmapped/{sample}_unmapped_R2.fastq.gz"
        threads: 4
        conda:
            "transcript_env.yaml"
        log:
            "fastq/unmapped/{sample}_unmapped.log"
        shell:
            r"""
            set -euo pipefail

            samtools view \
                -u \
                -f 12 \
                -F 2304 \
                {input.bam} 2>> {log} \
            | samtools collate \
                -u -O - 2>> {log} \
            | samtools fastq \
                -@ {threads} \
                -n \
                -1 {output.r1} \
                -2 {output.r2} \
                -0 /dev/null \
                -s /dev/null \
                - 2>> {log}
            """

else:

    #:
    #: @summary: Extract the unmapped reads from the BAM of one single-end sample
    #: @tags: unmapped reads
    #: Works in the same way for BWA and for every STAR_MODE.
    #:
    rule generate_unmapped_single:
        input:
            #: Alignments of the configured aligner, with the unmapped reads; BAM.
            bam="aligned/{sample}.bam"
        output:
            #: Unmapped reads; gzipped FASTQ.
            r1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz"
        conda:
            "transcript_env.yaml"
        log:
            "fastq/unmapped/{sample}_unmapped_single.log"
        shell:
            """
            (samtools view -f 4 {input.bam} | awk '{{print "@"$1; print $10; print "+"; print $11}}' | gzip > {output.r1}) 2> {log}
            """


#:
#: @summary: Extract the unmapped reads of every sample
#: @tags: unmapped reads, target
#:
rule all_unmapped_pe:
    input:
        #: Unmapped reads, one file per sample or two as set by LAYOUT; gzipped FASTQ.
        reads=expand("fastq/unmapped/{sample}_unmapped_{read}.fastq.gz", sample=SAMPLES, read=UNMAPPED_READS),


#:
#: @summary: Extract the unmapped reads of every sample (same as all_unmapped_pe)
#: @tags: unmapped reads, target
#:
rule all_unmap_paired:
    input:
        #: Unmapped reads, one file per sample or two as set by LAYOUT; gzipped FASTQ.
        reads=rules.all_unmapped_pe.input.reads,


# ==============================================
# STAR DOUBLE PASS ALIGNMENT (if needed)
# ==============================================


#:
#: @summary: Find the splice junctions of one sample with a first STAR pass
#: @tags: alignment
#: First step of STAR_MODE two_pass_manual; writes no alignments. The multimapping, mismatch and score-range
#: filters come from the EXTRA_PASS1 block or from the upper-case settings; the rest keeps STAR's default.
#: The genome stays in shared memory when the workflow ends; "STAR --genomeLoad Remove" frees it.
#:
rule star_align_first_pass:
    input:
        #: Trimmed reads, one file or two as set by LAYOUT; gzipped FASTQ.
        fq=lambda wc: (
            [
                f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
                f"fastq/fastq_trimmed/{wc.sample}_R2.fastq.gz",
            ]
            if config["LAYOUT"] == "PAIRED"
            else [f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz"]
        ),
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
    output:
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="Results/pass1/{sample}/{sample}_SJ.out.tab",
        #: STAR's main log: settings and messages of the run.
        log="Results/pass1/{sample}/{sample}_Log.out",
        #: Final mapping statistics of this pass; not shown in the reports.
        log_final="Results/pass1/{sample}/{sample}_Log.final.out",
        #: Mapping statistics written every minute while STAR runs.
        log_progress="Results/pass1/{sample}/{sample}_Log.progress.out",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "Results/pass1/{sample}/{sample}_star_pass1.log",
    params:
        tmpdir=lambda wc, output: os.path.dirname(output.sj),
        read_cmd=config["STAR"]["readFilesCommand"],
        filters=build_star_flags({
            "outFilterMultimapNmax": star_opt("outFilterMultimapNmax", "EXTRA_PASS1.outFilterMultimapNmax", "OUT_FILTER_MULTIMAP_NMAX"),
            "outFilterMismatchNoverLmax": star_opt("outFilterMismatchNoverLmax", "EXTRA_PASS1.outFilterMismatchNoverLmax", "OUT_FILTER_MISMATCH_NOVER_LMAX"),
            "outFilterMismatchNmax": star_opt("outFilterMismatchNmax", "EXTRA_PASS1.outFilterMismatchNmax", "OUT_FILTER_MISMATCH_NMAX"),
            "outFilterMultimapScoreRange": star_opt("outFilterMultimapScoreRange", "EXTRA_PASS1.outFilterMultimapScoreRange", "MULTIMAP_SCORE_RANGE"),
        }),
    shell:
        """
        mkdir -p {params.tmpdir}
        STAR \
            --runThreadN {threads} \
            --genomeLoad LoadAndKeep \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --outFileNamePrefix {params.tmpdir}/{wildcards.sample}_ \
            --outSAMtype None \
            {params.filters} \
            > {log} 2>&1
        """



#:
#: @summary: Collect the new splice junctions of all samples for the second STAR pass
#: @tags: alignment
#: Keeps the junctions that are not in the annotation, have a canonical motif (GT/AG, GC/AG or AT/AC) and
#: are crossed by more than 2 uniquely mapped reads in at least one sample.
#:
rule merge_and_filter_sj:
    input:
        #: Splice junctions of each sample from the first pass; tab-separated, no header.
        junctions=expand("Results/pass1/{sample}/{sample}_SJ.out.tab", sample=SAMPLES),
    output:
        #: Junctions kept, in the format of STAR's SJ.out.tab, no header. A junction found in several samples
        #: can have one row for each.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        junctions="Results/pass1/merged_filtered_SJ.out.tab",
    conda:
        "transcript_env.yaml"
    log:
        "Results/pass1/merged_filtered_SJ.log",
    shell:
        """
        mkdir -p $(dirname {output})
        cat {input} \
          | awk '$5>=1 && $5<=6 && $6==0 && $7>2' \
          | sort -u \
          > {output}
        """


#:
#: @summary: Align one sample with STAR, using the new junctions found in all samples
#: @tags: alignment
#: Second step of STAR_MODE two_pass_manual. The multimapping, mismatch, score-range, junction-filter and
#: limitSjdbInsertNsj settings come from the EXTRA_PASS2 block or from the upper-case settings; the config's
#: intron, overhang and outSAMmultNmax settings are not passed to STAR.
#: Temporary files go to a new folder in TMPDIR, deleted when the rule ends.
#:
rule star_second_pass:
    input:
        #: Trimmed reads, one file or two as set by LAYOUT; gzipped FASTQ.
        fq=lambda wc: (
            [
                f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
                f"fastq/fastq_trimmed/{wc.sample}_R2.fastq.gz",
            ]
            if config["LAYOUT"] == "PAIRED"
            else [f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz"]
        ),
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
        #: New junctions of all samples, added to the index for this run; tab-separated, no header.
        sj="Results/pass1/merged_filtered_SJ.out.tab",
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.bam",
        #: Reads per gene counted by STAR; tab-separated, no header. The first four rows are totals: N_unmapped,
        #: N_multimapping, N_noFeature, N_ambiguous.
        #: Columns: gene_id, unstranded, stranded_forward, stranded_reverse
        gene_counts="Results/pass2/{sample}/ReadsPerGene.out.tab",
        #: Final mapping statistics (input, uniquely mapped, multi-mapped and unmapped reads); read by
        #: MultiQC.
        log_final="Results/pass2/{sample}/Log.final.out",
        #: Unmapped reads written by STAR; gzipped FASTQ. Only when SAVE_UNMAPPED is FASTQ. In paired-end data it
        #: also holds the pairs with one mapped mate, which generate_unmapped_pairs leaves out.
        unmapped=(
            [
                "Results/pass2/unmapped/{sample}_unmapped_R1.fastq.gz",
                "Results/pass2/unmapped/{sample}_unmapped_R2.fastq.gz",
            ]
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ" and config["LAYOUT"] == "PAIRED"
            else (
                ["Results/pass2/unmapped/{sample}_unmapped_R1.fastq.gz"]
                if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
                else []
            )
        ),
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "Results/pass2/{sample}/{sample}_star_pass2.log",
    params:
        out_samtype=config["STAR"]["OUT_SAM_TYPE"],
        quant_mode=config["STAR"]["quantMode"],
        sjdbOver=config["STAR"]["sjdbOverhang"],
        read_cmd=config["STAR"]["readFilesCommand"],
        tmpdir=lambda wc, output: os.path.dirname(output.bam),
        scratch=config["TMPDIR"],
        save_unmapped=config["STAR"]["SAVE_UNMAPPED"],
        unmapped_flags=STAR_UNMAPPED_FLAGS,
        outstrandfield=star_opt("OUT_SAM_STRAND_FIELD", default="intronMotif"),
        out_sam_attributes=star_opt("OUT_SAM_ATTRIBUTES", default="All"),
        filters=build_star_flags({
            "outFilterMultimapNmax": star_opt("outFilterMultimapNmax", "EXTRA_PASS2.outFilterMultimapNmax", "OUT_FILTER_MULTIMAP_NMAX"),
            "outFilterMismatchNoverLmax": star_opt("outFilterMismatchNoverLmax", "EXTRA_PASS2.outFilterMismatchNoverLmax", "OUT_FILTER_MISMATCH_NOVER_LMAX"),
            "outFilterMismatchNmax": star_opt("outFilterMismatchNmax", "EXTRA_PASS2.outFilterMismatchNmax", "OUT_FILTER_MISMATCH_NMAX"),
            "outFilterMultimapScoreRange": star_opt("outFilterMultimapScoreRange", "EXTRA_PASS2.outFilterMultimapScoreRange", "MULTIMAP_SCORE_RANGE"),
            "outFilterType": star_opt("EXTRA_PASS2.outFilterType", "OUT_FILTER_TYPE"),
            "limitSjdbInsertNsj": star_opt("EXTRA_PASS2.limitSjdbInsertNsj", "limitSjdbInsertNsj"),
        }),
    shell:
        """
        mkdir -p {params.tmpdir}
        mkdir -p Results/pass2/unmapped
        # STAR creates its temporary folder itself, inside a new one: runs that share TMPDIR and
        # have samples with the same name do not touch each other's files.
        mkdir -p {params.scratch}
        star_tmp=$(mktemp -d {params.scratch}/star_pass2.XXXXXX)
        trap 'rm -rf -- "$star_tmp"' EXIT
        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx} \
            --genomeLoad NoSharedMemory \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --outSAMstrandField {params.outstrandfield} \
            --sjdbFileChrStartEnd {input.sj} \
            --sjdbOverhang {params.sjdbOver} \
            --outFileNamePrefix {params.tmpdir}/ \
            --outSAMtype {params.out_samtype} \
            --quantMode {params.quant_mode} \
            --outSAMattributes {params.out_sam_attributes} \
            {params.filters} \
            --outTmpDir "$star_tmp/STARtmp" \
            {params.unmapped_flags} \
            > {log} 2>&1

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            if [ -f "{params.tmpdir}/Unmapped.out.mate1" ]; then
                gzip -c {params.tmpdir}/Unmapped.out.mate1 > Results/pass2/unmapped/{wildcards.sample}_unmapped_R1.fastq.gz
            fi
            if [ -f "{params.tmpdir}/Unmapped.out.mate2" ]; then
                gzip -c {params.tmpdir}/Unmapped.out.mate2 > Results/pass2/unmapped/{wildcards.sample}_unmapped_R2.fastq.gz
            fi
        fi
        rm -f {params.tmpdir}/Unmapped.out.mate1 {params.tmpdir}/Unmapped.out.mate2
        """




#:
#: @summary: Align one single-end sample with STAR in two passes within a single run
#: @tags: alignment
#: Used when STAR_MODE is two_pass_basic: STAR maps the reads, adds the junctions it finds to the index and
#: maps the reads again. Samples do not share their junctions.
#: The filter settings of the config are not passed: STAR's defaults apply (for example, reads with more
#: than 10 locations count as unmapped).
#: Reads with inconsistent or non-canonical introns are left out (outSAMstrandField intronMotif).
#:
rule star_twopass_basic_se:
    input:
        #: Trimmed reads; gzipped FASTQ.
        fq=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        bam="star_2pass/{sample}/Aligned.sortedByCoord.out.bam",
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="star_2pass/{sample}/SJ.out.tab",
        #: Reads per gene counted by STAR; tab-separated, no header. The first four rows are totals: N_unmapped,
        #: N_multimapping, N_noFeature, N_ambiguous.
        #: Columns: gene_id, unstranded, stranded_forward, stranded_reverse
        gene_counts="star_2pass/{sample}/ReadsPerGene.out.tab",
        #: STAR's main log: settings and messages of the run.
        log="star_2pass/{sample}/Log.out",
        #: Final mapping statistics (input, uniquely mapped, multi-mapped and unmapped reads); read by
        #: MultiQC.
        log_final="star_2pass/{sample}/Log.final.out",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "star_2pass/{sample}/star_2pass_basic_se.log",
    params:
        read_cmd=config["STAR"]["readFilesCommand"],
        out_dir=lambda wc, output: os.path.dirname(output.bam),
        gtf=GENCODE_ANNOTATION_GTF,
        sjdbOverhang=config["STAR"]["sjdbOverhang"],
        outsamtype = config["STAR"]["OUT_SAM_TYPE"], 
        quantmode= config["STAR"]["quantMode"]
    shell:
        """
        mkdir -p {params.out_dir}

        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --outSAMstrandField intronMotif \
            --twopassMode Basic \
            --sjdbGTFfile {params.gtf} \
            --sjdbOverhang {params.sjdbOverhang} \
            --outFileNamePrefix {params.out_dir}/ \
            --outSAMtype {params.outsamtype} \
            --outSAMunmapped Within \
            --quantMode {params.quantmode} \
            > {log} 2>&1
        """



#:
#: @summary: Align every sample with STAR in two_pass_basic mode, whatever STAR_MODE is
#: @tags: alignment, target
#:
rule all_s2p_basic:
    input:
        #: Alignments sorted by coordinate; BAM.
        bam=expand("star_2pass/{sample}/Aligned.sortedByCoord.out.bam", sample=SAMPLES),


#:
#: @summary: Align one paired-end sample with STAR in two passes within a single run
#: @tags: alignment
#: Used when STAR_MODE is two_pass_basic: STAR maps the reads, adds the junctions it finds to the index and
#: maps the reads again. Samples do not share their junctions.
#: The filter settings of the config are not passed: STAR's defaults apply (for example, reads with more
#: than 10 locations count as unmapped).
#: Reads with inconsistent or non-canonical introns are left out (outSAMstrandField intronMotif).
#: twopass1readsN limits the reads used in the first pass; by default all are used.
#:
rule star_twopass_basic_pe:
    input:
        #: Trimmed reads 1; gzipped FASTQ.
        fq1=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
        #: Trimmed reads 2; gzipped FASTQ.
        fq2=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R2.fastq.gz",
        #: Folder of the STAR index: genome and gene annotation, built for sjdbOverhang.
        idx=STAR_GENOME_DIR,
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        bam="star_2pass/{sample}/Aligned.sortedByCoord.out.bam",
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="star_2pass/{sample}/SJ.out.tab",
        #: Reads per gene counted by STAR; tab-separated, no header. The first four rows are totals: N_unmapped,
        #: N_multimapping, N_noFeature, N_ambiguous.
        #: Columns: gene_id, unstranded, stranded_forward, stranded_reverse
        gene_counts="star_2pass/{sample}/ReadsPerGene.out.tab",
        #: STAR's main log: settings and messages of the run.
        log="star_2pass/{sample}/Log.out",
        #: Final mapping statistics (input, uniquely mapped, multi-mapped and unmapped reads); read by
        #: MultiQC.
        log_final="star_2pass/{sample}/Log.final.out",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "star_2pass/{sample}/star_2pass_basic_pe.log",
    params:
        read_cmd=config["STAR"]["readFilesCommand"],
        out_dir=lambda wc, output: os.path.dirname(output.bam),
        twopass1readsN=config["STAR"].get("twopass1readsN", -1),
        gtf=GENCODE_ANNOTATION_GTF,
        sjdbOverhang=config["STAR"]["sjdbOverhang"],
        outsamtype = config["STAR"]["OUT_SAM_TYPE"], 
        quantmode= config["STAR"]["quantMode"], 
    shell:
        """
        mkdir -p {params.out_dir}

        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq1} {input.fq2} \
            --readFilesCommand {params.read_cmd} \
            --outSAMstrandField intronMotif \
            --twopassMode Basic \
            --twopass1readsN {params.twopass1readsN} \
            --sjdbGTFfile {params.gtf} \
            --sjdbOverhang {params.sjdbOverhang} \
            --outFileNamePrefix {params.out_dir}/ \
            --outSAMtype {params.outsamtype} \
            --outSAMunmapped Within \
            --quantMode {params.quantmode} \
            > {log} 2>&1
        """

def chm13_star_index(wildcards):
    index = config["STAR"].get("GENOME_DIR_CHM")
    if not index:
        raise WorkflowError("Set STAR: GENOME_DIR_CHM (STAR index of T2T-CHM13) in the config to align to CHM13.")
    return index


#:
#: @summary: Align the unmapped pairs of every sample of the CHM13 subset to T2T-CHM13
#: @tags: unmapped reads, target
#:
rule all_star_chm:
    input:
        #: Alignments to T2T-CHM13, sorted by coordinate; BAM.
        bam=expand("Results/star_CHM/{sample}/Aligned.sortedByCoord.out.bam", sample=CHM13_SAMPLES)


#:
#: @summary: Align to T2T-CHM13 the pairs of one sample that did not map to the main genome
#: @tags: unmapped reads
#: Reads the pairs left by the configured aligner and STAR_MODE. Filters come from OUT_FILTER_MULTIMAP_NMAX
#: and the EXTRA_PASS2 block. The rule stops if the pairs written do not match those in the BAM.
#: Paired-end data only.
#:
rule star_align_pe_CHM:
    input:
        #: Reads 1 of the pairs where neither mate mapped to the main genome; gzipped FASTQ.
        fq1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
        #: Reads 2, in the same order; gzipped FASTQ.
        fq2="fastq/unmapped/{sample}_unmapped_R2.fastq.gz",
        #: Folder of the STAR index of T2T-CHM13, set by GENOME_DIR_CHM.
        idx=chm13_star_index,
    output:
        #: Alignments sorted by coordinate, with the unmapped reads; BAM.
        aln="Results/star_CHM/{sample}/Aligned.sortedByCoord.out.bam",
        #: STAR's main log: settings and messages of the run.
        star_log="Results/star_CHM/{sample}/Log.out",
        #: Splice junctions found in the sample; tab-separated, no header. Positions are 1-based; strand is 0
        #: (undefined), 1 (+) or 2 (-); motif is 0 for a non-canonical intron.
        #: Columns: chrom, intron_start, intron_end, strand, motif, annotated, unique_reads, multimapped_reads, max_overhang
        sj="Results/star_CHM/{sample}/SJ.out.tab",
        #: Final mapping statistics; not shown in the reports.
        log_final="Results/star_CHM/{sample}/Log.final.out",
        #: Pairs where neither mate mapped to T2T-CHM13 either; gzipped FASTQ. Only when SAVE_UNMAPPED is FASTQ.
        unmapped=(
            [
                "Results/star_CHM/unmapped/{sample}_unmapped_R1.fastq.gz",
                "Results/star_CHM/unmapped/{sample}_unmapped_R2.fastq.gz",
            ]
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
        #: Number of pairs still unmapped; tab-separated, with header. Only when SAVE_UNMAPPED is FASTQ.
        #: Columns: sample, input_pairs, pairs_to_classifier, pct_retained_after_chm13
        depletion_qc=(
            ["Results/star_CHM/unmapped/{sample}_depletion_qc.tsv"]
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
    log:
        "Results/star_CHM/{sample}/star.log",
    threads:
        config["CORES"]["star"]
    params:
        outdir=lambda wc: f"Results/star_CHM/{wc.sample}",
        outfiltermultimapnmax=config["STAR"]["OUT_FILTER_MULTIMAP_NMAX"],
        read_cmd=config["STAR"]["readFilesCommand"],
        save_unmapped=config["STAR"]["SAVE_UNMAPPED"],
        extra=lambda wc: build_star_flags(
            config["STAR"].get("EXTRA_PASS2", {})
        ),
        unmapped_flags="--outSAMunmapped Within",
    conda:
        "transcript_env.yaml"
    shell:
        r"""
        set -euo pipefail

        outdir="{params.outdir}"
        unmapped_dir="Results/star_CHM/unmapped"
        star_tmp="${{outdir}}/_STARtmp"

        mkdir -p "$outdir" "$unmapped_dir"
        exec > {log} 2>&1

        rm -rf -- "$star_tmp"
        trap 'rm -rf -- "$star_tmp"' EXIT

        STAR \
            --runThreadN {threads} \
            --genomeLoad NoSharedMemory \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq1} {input.fq2} \
            --readFilesCommand {params.read_cmd} \
            --outFileNamePrefix "$outdir/" \
            --outSAMtype BAM SortedByCoordinate \
            --outFilterMultimapNmax {params.outfiltermultimapnmax} \
            {params.extra} \
            {params.unmapped_flags}

        samtools quickcheck -v {output.aln}

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            r1="$unmapped_dir/{wildcards.sample}_unmapped_R1.fastq.gz"
            r2="$unmapped_dir/{wildcards.sample}_unmapped_R2.fastq.gz"
            qc="$unmapped_dir/{wildcards.sample}_depletion_qc.tsv"

            samtools view -u -f 12 -F 2304 {output.aln} \
            | samtools collate -u -O - \
            | samtools fastq \
                -@ {threads} \
                -n \
                -1 "$r1" \
                -2 "$r2" \
                -0 /dev/null \
                -s /dev/null \
                -

            gzip -t "$r1"
            gzip -t "$r2"

            input_pairs=$(
                awk -F'\t' \
                    '/Number of input reads/ {{
                        gsub(/ /, "", $2)
                        print $2
                    }}' \
                    {output.log_final}
            )

            both_unmapped_records=$(
                samtools view -c -f 12 -F 2304 {output.aln}
            )

            test $(( both_unmapped_records % 2 )) -eq 0

            expected_pairs=$(( both_unmapped_records / 2 ))
            kept_r1=$(( $(gzip -dc "$r1" | wc -l) / 4 ))
            kept_r2=$(( $(gzip -dc "$r2" | wc -l) / 4 ))

            test -n "$input_pairs"
            test "$kept_r1" -eq "$kept_r2"
            test "$kept_r1" -eq "$expected_pairs"
            test "$kept_r1" -le "$input_pairs"

            pct_retained=$(
                awk \
                    -v retained="$kept_r1" \
                    -v input="$input_pairs" \
                    'BEGIN {{
                        printf "%.3f", (input > 0 ? 100 * retained / input : 0)
                    }}'
            )

            printf \
                'sample\tinput_pairs\tpairs_to_classifier\tpct_retained_after_chm13\n%s\t%s\t%s\t%s\n' \
                "{wildcards.sample}" \
                "$input_pairs" \
                "$kept_r1" \
                "$pct_retained" \
                > "$qc"
        fi
        """