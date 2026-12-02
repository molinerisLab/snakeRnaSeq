# =============================================================================
# star.smk -- simplified STAR alignment rules (candidate replacement for
# star_alignment.smk). Same output paths as the old file.
#
# Layout (SE/PE) is chosen with `ruleorder`; both variants of each rule stay
# defined. Sections:
#   helpers -> ruleorder -> link_bam -> single-pass -> manual two-pass ->
#   STAR twopassMode Basic -> unmapped FASTQ from BAM -> CHM13 re-alignment
# =============================================================================
import os

_S       = config["STAR"]
_MODE    = config.get("STAR_MODE", "two_pass_manual")
_PAIRED  = config["LAYOUT"] == "PAIRED"
_SAVE_FQ = _S["SAVE_UNMAPPED"] == "FASTQ"

# --outReadsUnmapped Fastx makes STAR write Unmapped.out.mate{1,2}
_UNMAPPED_FLAGS = (
    "--outReadsUnmapped Fastx --outSAMunmapped Within" if _SAVE_FQ else ""
)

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


def _fastq_in(wc):
    """Trimmed FASTQ(s) for a sample, depending on LAYOUT."""
    r1 = f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz"
    r2 = f"fastq/fastq_trimmed/{wc.sample}_R2.fastq.gz"
    return [r1, r2] if _PAIRED else [r1]


# BAM read by the BAM-extraction rules. The SE and PE bwa paths differ in the
# old file; kept as-is. Check which one bwa_alignment.smk actually writes.
def _bam_se(wc):
    return (
        f"Results/bam/{wc.sample}/Aligned.sortedByCoord.out.bam"
        if config["aligner"] == "star"
        else f"aligned_bwa/{wc.sample}.aligned.bam"
    )


def _bam_pe(wc):
    return (
        f"Results/bam/{wc.sample}/Aligned.sortedByCoord.out.bam"
        if config["aligner"] == "star"
        else f"aligned_bwa/{wc.sample}/Aligned.sortedByCoord.out.bam"
    )


#############
# Ruleorder #
#############
# Only SE vs PE needs deciding; everything else has a single producer.
# (star_align_* ordering used to live in Snakefile too: remove it there.)

if _PAIRED:
    ruleorder: star_align_pe > star_align_se
    ruleorder: star_twopass_basic_pe > star_twopass_basic_se
    ruleorder: generate_unmapped_pairs > generate_unmapped_single
else:
    ruleorder: star_align_se > star_align_pe
    ruleorder: star_twopass_basic_se > star_twopass_basic_pe
    ruleorder: generate_unmapped_single > generate_unmapped_pairs


########
# LINK #
########

_BAM_SOURCES = {
    "single_pass":     "Results/star/{sample}/Aligned.sortedByCoord.out.bam",
    "two_pass_manual": "Results/pass2/{sample}/Aligned.sortedByCoord.out.bam",
    "two_pass_basic":  "star_2pass/{sample}/Aligned.sortedByCoord.out.bam",
}

rule link_bam:
    input:
        _BAM_SOURCES[_MODE],
    output:
        "Results/bam/{sample}/Aligned.sortedByCoord.out.bam",
    log:
        "Results/bam/{sample}/link_bam.log",
    conda:
        "transcript_env.yaml"
    shell:
        "ln -srf {input} {output} > {log} 2>&1"


#####################
# SINGLE-PASS STAR  #
#####################
# EXTRA_PASS2 is reused here: there is no separate single-pass key in the configs.


rule star_align_se:
    input:
        fq="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
        idx=STAR_GENOME_DIR,
    output:
        aln="Results/star/{sample}/Aligned.sortedByCoord.out.bam",
        log="Results/star/{sample}/Log.out",
        sj="Results/star/{sample}/SJ.out.tab",
        log_final="Results/star/{sample}/Log.final.out",
        unmapped=(
            ["Results/star/unmapped/{sample}_unmapped_R1.fastq.gz"]
            if _SAVE_FQ
            else []
        ),
    log:
        "Results/star/{sample}/star.log",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    params:
        outdir=lambda wc, output: os.path.dirname(output.aln),
        multimap=_S["OUT_FILTER_MULTIMAP_NMAX"],
        samtype=_S["OUT_SAM_TYPE"],
        attrs=_S.get("OUT_SAM_ATTRIBUTES", "All"),
        strand=_S.get("OUT_SAM_STRAND_FIELD", "intronMotif"),
        quant=_S["quantMode"],
        read_cmd=_S["readFilesCommand"],
        extra=lambda wc: build_star_flags(_S.get("EXTRA_PASS2", {})),
        unmapped_flags=_UNMAPPED_FLAGS,
        save_unmapped=_S["SAVE_UNMAPPED"],
    shell:
        r"""
        set -euo pipefail
        exec > {log} 2>&1
        mkdir -p {params.outdir} Results/star/unmapped
        rm -rf {params.outdir}/_STARtmp

        STAR \
            --runThreadN {threads} \
            --limitBAMsortRAM 10000000000 \
            --genomeLoad NoSharedMemory \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --outFileNamePrefix {params.outdir}/ \
            --quantMode {params.quant} \
            --outSAMtype {params.samtype} \
            --outFilterMultimapNmax {params.multimap} \
            --outSAMattributes {params.attrs} \
            --outSAMstrandField {params.strand} \
            {params.extra} \
            {params.unmapped_flags}

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            gzip -c {params.outdir}/Unmapped.out.mate1 \
                > Results/star/unmapped/{wildcards.sample}_unmapped_R1.fastq.gz
        fi

        rm -rf {params.outdir}/_STARtmp
        """


rule star_align_pe:
    input:
        fq1="fastq/fastq_trimmed/{sample}_R1.fastq.gz",
        fq2="fastq/fastq_trimmed/{sample}_R2.fastq.gz",
        idx=STAR_GENOME_DIR,
    output:
        aln="Results/star/{sample}/Aligned.sortedByCoord.out.bam",
        log="Results/star/{sample}/Log.out",
        sj="Results/star/{sample}/SJ.out.tab",
        unmapped=(
            [
                "Results/star/unmapped/{sample}_unmapped_R1.fastq.gz",
                "Results/star/unmapped/{sample}_unmapped_R2.fastq.gz",
            ]
            if _SAVE_FQ
            else []
        ),
        qc=(
            "Results/star/unmapped/{sample}_depletion_qc.tsv"
            if _SAVE_FQ
            else []
        ),
        log_final="Results/star/{sample}/Log.final.out",
    log:
        "Results/star/{sample}/star.log",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    params:
        outfiltermultimapnmax=_S["OUT_FILTER_MULTIMAP_NMAX"],
        out_samtype=_S["OUT_SAM_TYPE"],
        sam_attributes=_S.get("OUT_SAM_ATTRIBUTES", "All"),
        strand_field=_S.get("OUT_SAM_STRAND_FIELD", "intronMotif"),
        quant_mode=_S["quantMode"],
        read_cmd=_S["readFilesCommand"],
        tmpdir=lambda wc, output: os.path.dirname(output.aln),
        save_unmapped=_S["SAVE_UNMAPPED"],
        extra=lambda wc: build_star_flags(_S.get("EXTRA_PASS2", {})),
        unmapped_flags=_UNMAPPED_FLAGS,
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
            }} > {output.qc}
        fi

        rm -rf {params.tmpdir}/_STARtmp
        """


##########################
# MANUAL TWO-PASS STAR   #
##########################
# pass 1 (all samples, SJ only) -> merge/filter SJ -> pass 2 (BAM + counts)


rule star_align_first_pass:
    input:
        fq=_fastq_in,
        idx=STAR_GENOME_DIR,
    output:
        sj="Results/pass1/{sample}/{sample}_SJ.out.tab",
        log="Results/pass1/{sample}/{sample}_Log.out",
        log_final="Results/pass1/{sample}/{sample}_Log.final.out",
        log_progress="Results/pass1/{sample}/{sample}_Log.progress.out",
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "Results/pass1/{sample}/{sample}_star_pass1.log",
    params:
        tmpdir=lambda wc, output: os.path.dirname(output.sj),
        read_cmd=config["STAR"]["readFilesCommand"],
        limitSjdb=config["STAR"]["limitSjdbInsertNsj"],
        extra=lambda wc: build_star_flags(config["STAR"].get("EXTRA_PASS1", {})),
        sjdb_overhang=config["STAR"]["sjdbOverhang"],
    shell:
        r"""
        mkdir -p {params.tmpdir:q}
        exec > {log:q} 2>&1

        STAR \
            --runThreadN {threads} \
            --sjdbOverhang {params.sjdb_overhang} \
            --genomeDir {input.idx:q} \
            --genomeLoad NoSharedMemory \
            --readFilesIn {input.fq:q} \
            --readFilesCommand {params.read_cmd} \
            --limitSjdbInsertNsj {params.limitSjdb} \
            --outFileNamePrefix {params.tmpdir:q}/{wildcards.sample:q}_ \
            --outSAMtype None \
            {params.extra}
        """


rule merge_and_filter_sj:
    input:
        expand("Results/pass1/{sample}/{sample}_SJ.out.tab", sample=SAMPLES),
    output:
        "Results/pass1/merged_filtered_SJ.out.tab",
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


rule star_second_pass:
    input:
        fq=_fastq_in,
        idx=STAR_GENOME_DIR,
        sj="Results/pass1/merged_filtered_SJ.out.tab",
    output:
        bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.bam",
        gene_counts="Results/pass2/{sample}/ReadsPerGene.out.tab",
        log_final="Results/pass2/{sample}/Log.final.out",
        unmapped=(
            ["Results/pass2/unmapped/{sample}_unmapped_R1.fastq.gz"]
            + (
                ["Results/pass2/unmapped/{sample}_unmapped_R2.fastq.gz"]
                if _PAIRED
                else []
            )
            if _SAVE_FQ
            else []
        ),
    threads: config["CORES"]["star"]
    conda:
        "transcript_env.yaml"
    log:
        "Results/pass2/{sample}/{sample}_star_pass2.log",
    params:
        out_samtype=_S["OUT_SAM_TYPE"],
        outfiltermultimapnmax=_S["OUT_FILTER_MULTIMAP_NMAX"],
        quant_mode=_S["quantMode"],
        sjdbOver=_S["sjdbOverhang"],
        read_cmd=_S["readFilesCommand"],
        limitSjdb=_S["limitSjdbInsertNsj"],
        tmpdir=lambda wc, output: os.path.dirname(output.bam),
        save_unmapped=_S["SAVE_UNMAPPED"],
        extra=lambda wc: build_star_flags(_S.get("EXTRA_PASS2", {})),
        unmapped_flags=_UNMAPPED_FLAGS,
    shell:
        r"""
        mkdir -p {params.tmpdir}
        mkdir -p Results/pass2/unmapped

        STAR \
            --runThreadN {threads} \
            --genomeDir {input.idx} \
            --readFilesIn {input.fq} \
            --readFilesCommand {params.read_cmd} \
            --outSAMstrandField intronMotif \
            --outFilterMultimapNmax {params.outfiltermultimapnmax} \
            --sjdbFileChrStartEnd {input.sj} \
            --sjdbOverhang {params.sjdbOver} \
            --limitSjdbInsertNsj {params.limitSjdb} \
            --genomeLoad NoSharedMemory \
            --outFileNamePrefix {params.tmpdir}/ \
            --outSAMtype {params.out_samtype} \
            --quantMode {params.quant_mode} \
            {params.unmapped_flags} \
            {params.extra} \
            > {log} 2>&1

        if [ "{params.save_unmapped}" = "FASTQ" ]; then
            if [ -f "{params.tmpdir}/Unmapped.out.mate1" ]; then
                gzip -c {params.tmpdir}/Unmapped.out.mate1 > Results/pass2/unmapped/{wildcards.sample}_unmapped_R1.fastq.gz
            fi
            if [ -f "{params.tmpdir}/Unmapped.out.mate2" ]; then
                gzip -c {params.tmpdir}/Unmapped.out.mate2 > Results/pass2/unmapped/{wildcards.sample}_unmapped_R2.fastq.gz
            fi
        fi
        """


#################################
# STAR --twopassMode Basic       #
#################################
# Unused by current configs; still referenced by Snakefile (all_star_twopass_basic)
# and qc.smk (QC_STAR_LOG).


rule star_twopass_basic_se:
    """
    STAR 2-pass Basic mode (single-end).
    STAR automatically:
    1. Maps reads (1st pass)
    2. Extracts junctions
    3. Updates splice junction DB
    4. Re-maps reads using updated junctions (2nd pass)
    """
    input:
        fq=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
        idx=STAR_GENOME_DIR,
    output:
        bam="star_2pass/{sample}/Aligned.sortedByCoord.out.bam",
        sj="star_2pass/{sample}/SJ.out.tab",
        gene_counts="star_2pass/{sample}/ReadsPerGene.out.tab",
        log="star_2pass/{sample}/Log.out",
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
            --quantMode {params.quantmode}
        """



rule all_s2p_basic:
    input:
        expand("star_2pass/{sample}/Aligned.sortedByCoord.out.bam", sample=SAMPLES),


rule star_twopass_basic_pe:
    """
    STAR 2-pass Basic mode (paired-end).
    """
    input:
        fq1=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R1.fastq.gz",
        fq2=lambda wc: f"fastq/fastq_trimmed/{wc.sample}_R2.fastq.gz",
        idx=STAR_GENOME_DIR,
    output:
        bam="star_2pass/{sample}/Aligned.sortedByCoord.out.bam",
        sj="star_2pass/{sample}/SJ.out.tab",
        gene_counts="star_2pass/{sample}/ReadsPerGene.out.tab",
        log="star_2pass/{sample}/Log.out",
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
            --quantMode {params.quantmode}
        """


#######################################
# UNMAPPED FASTQ (extracted from BAM) #
#######################################
# Keep only reads whose mate is also unmapped (pairs) so that half-mapped pairs
# never reach the metagenome classifiers. Consumers: pathseq.smk, metagenome.smk.
# STAR's own Unmapped.out.mate* are NOT linked here (old link_unmapped never
# won its ruleorder); they stay as declared outputs of the STAR rules.
# Removed: generate_unmapped_R1/_R2 (bawk, never selected) and all_unmap_paired
# (duplicate of all_unmapped_pe).

rule all_unmapped_pe:
    input:
        expand(
            "fastq/unmapped/{sample}_unmapped_R{mate}.fastq.gz",
            sample=SAMPLES,
            mate=[1, 2],
        ),


rule generate_unmapped_single:
    input:
        _bam_se,
    output:
        "fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
    conda:
        "transcript_env.yaml"
    log:
        "fastq/unmapped/{sample}_unmapped_single.log",
    shell:
        """
        samtools view -f 4 {input} | awk '{{print "@"$1; print $10; print "+"; print $11}}' | gzip > {output}
        """


# flags: -f 12 = read unmapped AND mate unmapped; -F 2304 = drop secondary/supplementary
rule generate_unmapped_pairs:
    input:
        bam=_bam_pe,
    output:
        r1="fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
        r2="fastq/unmapped/{sample}_unmapped_R2.fastq.gz",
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


########################################
# CHM13 RE-ALIGNMENT OF DEPLETED READS #
########################################

rule all_star_chm:
    input:
        expand("Results/star_CHM/{sample}/Aligned.sortedByCoord.out.bam", sample=CHM13_SAMPLES)


rule star_align_pe_CHM:
    input:
        fq1="Results/star/unmapped/{sample}_unmapped_R1.fastq.gz",
        fq2="Results/star/unmapped/{sample}_unmapped_R2.fastq.gz",
        idx=config["STAR"]["GENOME_DIR_CHM"],
    output:
        aln="Results/star_CHM/{sample}/Aligned.sortedByCoord.out.bam",
        star_log="Results/star_CHM/{sample}/Log.out",
        sj="Results/star_CHM/{sample}/SJ.out.tab",
        log_final="Results/star_CHM/{sample}/Log.final.out",
        unmapped=(
            [
                "Results/star_CHM/unmapped/{sample}_unmapped_R1.fastq.gz",
                "Results/star_CHM/unmapped/{sample}_unmapped_R2.fastq.gz",
            ]
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else []
        ),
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
        unmapped_flags=lambda wc: (
            "--outSAMunmapped Within"
            if config["STAR"]["SAVE_UNMAPPED"] == "FASTQ"
            else ""
        ),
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
