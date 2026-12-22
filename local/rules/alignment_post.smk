
# =============================================================================
# 1. BAM/CRAM/SAM MANIPULATION
# =============================================================================

rule bam2cram:
    """Convert BAM to CRAM using a reference genome for better compression."""
    input: 
        "{file}.bam"
    output: 
        "{file}.cram"
    params:
        threads = config["CORES"],
        genome = GENCODE_GENOME_FASTA
    shell: 
        "samtools view -@ {params.threads} -T {params.genome} -C -o {output} {input}"

rule all_bai:
    input: 
        expand("Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.H.unique.bam.bai", sample=SAMPLES)

rule get_bai:
    """Index a BAM file to create a .bai file (STAR output folders and the aligned/ links)."""
    input: 
        "{file}.bam"
    output: 
        "{file}.bam.bai"
    wildcard_constraints:
        file=r".*Results/pass2.*|.*star_2pass.*|Results/star/.+|aligned/[^/]+"
    shell: 
        "samtools index {input}"

rule get_bam_id:
    """Extract unique read IDs from a BAM file."""
    input: 
        "{file}.bam"
    output: 
        "{file}.bam.id"
    shell: 
        "samtools view {input} | cut -f 1 | bsort -S8% | uniq > {output}"

rule bam2bed:
    """Convert BAM alignments to BED format using bedtools."""
    input: 
        "{file}.bam"
    output: 
        "{file}.bed"
    shell: 
        "bedtools bamtobed -splitD < {input} | bsort -k1,1V -k2,2n > {output}"

rule bam_unique:
    input:
        bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.bam",
    output:
        unique_bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.unique.bam",
    shell:
        """
        samtools view -h {input.bam} \
        | awk '$1 ~ /^@/ || $0 ~ /NH:i:1/' \
        | samtools view -b -o {output.unique_bam}
        samtools index {output.unique_bam}
        """

# =============================================================================
# 2. BIGWIG AND BEDGRAPH (VISUALIZATION)
# =============================================================================

if not 'BIGWIG_BIN_SIZE' in globals():
    BIGWIG_BIN_SIZE = 5

rule get_bw:
    """Generate a BigWig track from a BAM file."""
    input: 
        bam = "{file}.bam",
        bai = "{file}.bam.bai"
    output: 
        "{file}.bw"
    params:
        threads = config["CORES"],
        bin_size = "BIGWIG_BIN_SIZE"
    shell: 
        "bamCoverage --binSize={params.bin_size} -b {input.bam} -o {output} --numberOfProcessors={params.threads}"

rule get_norm_bw:
    """Generate a CPM-normalized BigWig track."""
    input: 
        bam = "{file}.bam",
        bai = "{file}.bam.bai"
    output: 
        "{file}.norm.bw"
    params:
        threads = config["CORES"],
        bin_size = BIGWIG_BIN_SIZE
    shell: 
        "bamCoverage --binSize={params.bin_size}  --normalizeUsing=CPM -b {input.bam} -o {output} --numberOfProcessors={params.threads}"

rule get_bw_binsize:
    """Generate a BigWig track with variable bin size."""
    input: 
        bam = "{file}.bam",
        bai = "{file}.bam.bai"
    output: 
        "{file}.{bin_size}.bw"
    params:
        threads = config["CORES"],
        bin_size = BIGWIG_BIN_SIZE
    shell: 
        "bamCoverage --binSize={params.bin_size} -b {input.bam} -o {output} --numberOfProcessors={params.threads}"

rule get_norm_bw_binsize:
    """Generate a CPM-normalized BigWig track with variable bin size."""
    input: 
        bam = "{file}.bam",
        bai = "{file}.bam.bai"
    output: 
        "{file}.{bin_size}.norm.bw"
    params:
        threads = config["CORES"],
        bin_size = "BIGWIG_BIN_SIZE"
    shell: 
        "bamCoverage --binSize={params.bin_size}  --normalizeUsing=CPM -b {input.bam} -o {output} --numberOfProcessors={params.threads}"

rule get_bedgraph_ranges:
    """Extract start-end ranges from a bedGraph file."""
    input: 
        "{file}.bedGraph"
    output: 
        "{file}.bedGraph.ranges"
    shell: 
        "bawk '{{print $1,$2; print $1,$3}}' {input} | stat_base -o -g -b | bawk {{print $1,0,$2}}' > {output}"

if not "GFF3_MIN_WINDOW_READS" in globals():
    GFF3_MIN_WINDOW_READS = 0

rule get_gff3:
    """Convert bedGraph to GFF3 format, filtering by min window reads."""
    input: 
        bedGraph = "{file}.bedGraph",
        ranges = "{file}.bedGraph.ranges"
    output: 
        "{file}.bedGraph.gff3"
    params:
        min_window_reads = GFF3_MIN_WINDOW_READS
    shell: 
        """
        bawk '$4 > {params.min_window_reads}' {input.bedGraph} \
        | repeat_group_pipe '\
            grep -w $1 {input.ranges} | append_each_row -B "##sequence-region";\
               grep -w $1 {input.ranges} | bawk '\''{{print $1,".","chromosome",$2,$3,$4,".","+-",".","."}}'\'';\
               bawk '\''{{print $1,".","reads",$2,$3,$4,".","+-",".","."}}'\''\
        ' 1 > {output}
        """

if not "BEDGRAPH_FILTER" in globals():
    BEDGRAPH_FILTER = 100

rule get_filtered_bed:
    """Filter bedGraph entries and merge adjacent regions."""
    input: 
        "{file}.bedGraph"
    output: 
        "{file}.bedGraph.{BEDGRAPH_FILTER}.merged.bed"
    params:
        bedgraph_filter = BEDGRAPH_FILTER
    shell:
        """
        "bawk '$4 > {params.bedgraph_filter} {input} | union -s --allow-duplicates | bawk '{{print $1";"$2";"$3, $4}}' \
        | expandsets 2 | stat_base -o -g -b | tr ";" "\t" > {output}
        """

# =============================================================================
# 3. NORMALIZATION AND R-BASED SCRIPTS (EDGER)
# =============================================================================

rule tmm:
    """Calculate TMM normalization factors and CPM counts using edgeR."""
    input:
        "{file}.gz"
    output: 
        matrix="{file}.tmm.gz",
        factors="{file}.tmm.gz.factors"
    shell: """
        Rscript -e 'library(edgeR);\
            x <- read.table("{input}", header=T,check.names=FALSE,row.names=1);\
            y <- DGEList(counts=x);\
            y <- calcNormFactors(y,method="TMM");\
            write.table(y$samples,"{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T);\
            write.table(cpm(y, normalized.lib.sizes=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names = T)';
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """

rule ltmm:
    """Calculate TMM normalization factors and Log2-CPM counts using edgeR."""
    input: 
        "{file}.gz"
    output: 
        "{file}.ltmm.gz"
    shell: """
        Rscript -e 'library(edgeR);\
            x <- read.table("{input}", header=T,check.names=FALSE,row.names=1);\
            y <- DGEList(counts=x);\
            y <- calcNormFactors(y,method="TMM");\
            write.table(y$samples,"{output}.factors", sep="\t", quote=F, col.names=NA, row.names=T);\
            write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output}.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
        (echo -n "Geneid"; cat {output}.tmp) | gzip > {output}
        rm {output}.tmp
    """

# =============================================================================
# 4. DOWNSTREAM CLEANUP
# =============================================================================



rule clean_bam_downstream:
    shell:
        """
        if [[ $(ls star/*.srt.mapq.*bam) ]]; then
            echo ""
            echo "clean downstream processed bam"
            echo ""
            for i in $(ls bam/*.srt.mapq.*bam); do
                echo rm $i
                rm $i
            done
        else
            echo "no downstream processed bam files found"
        fi

        if [[ $(ls bam/*.srt.mapq.*bam.bai) ]]; then
            echo ""
            echo "clean downstream processed bai"
            echo ""
            for i in $(ls bam/*.srt.mapq.*bam.bai); do
                echo rm $i
                rm $i
            done
        else
            echo "no downstream processed bai files found"
        fi
    """

# =============================================================================
# 5. ACTIVE ALIGNMENT
# =============================================================================

def _aligned_bam_source(wildcards):
    if config["aligner"] == "bwa":
        # align_pe_bwa and align_se_bwa write to different folders.
        folder = "aligned_bwa_T30" if config["LAYOUT"] == "PAIRED" else "aligned_bwa"
        return f"{folder}/{wildcards.sample}/Aligned.sortedByCoord.out.bam"
    return _bam_sources[_star_mode](wildcards)

#:
#: @summary: Link the BAM of the configured aligner to the path that all later steps read
#: @tags: alignment
#: Counting, RSeQC, flagstat and the unmapped-read extraction read this link, so changing the
#: aligner or STAR_MODE changes the alignment they all use.
#:
rule link_aligned_bam:
    input:
        #: Alignments of one sample, sorted by coordinate; from BWA, or from the STAR run set by
        #: STAR_MODE.
        bam=_aligned_bam_source
    output:
        #: Relative symbolic link to the input BAM.
        bam="aligned/{sample}.bam"
    wildcard_constraints:
        # Only sample names: otherwise derived files such as aligned/A.ribo.ex.bam would match too.
        sample="|".join(map(re.escape, SAMPLES)) or "(?!)"
    params:
        target=lambda wildcards, input: os.path.relpath(input.bam, "aligned")
    shell:
        "ln -sfn {params.target:q} {output.bam:q}"

rule bam_to_cram: 
    input:
        "Results/pass2/{sample}/Aligned.sortedByCoord.out.bam", 
    output:
        "Results/cram/{sample}/Aligned.sortedByCoord.out.cram"
    params:
        threads = config["CORES"].get("samtools", 4),
        genome = GENCODE_GENOME_FASTA
    shell:
        """
        mkdir -p Results/cram/{wildcards.sample} &&
        samtools view -@ {params.threads} -T {params.genome} -C -o {output} {input}
        """

rule all_cram:
    input:
        expand("Results/cram/{sample}/Aligned.sortedByCoord.out.cram", sample=SAMPLES)