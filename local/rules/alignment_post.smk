#: @module: Steps after the alignment: links the BAM of the configured aligner to aligned/, converts
#: and indexes BAM files, makes coverage tracks, and normalises count matrices with TMM.

# =============================================================================
# 1. ACTIVE ALIGNMENT
# =============================================================================

def _aligned_bam_source(wildcards):
    if config["aligner"] == "bwa":
        return f"aligned_bwa/{wildcards.sample}/Aligned.sortedByCoord.out.bam"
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

#:
#: @summary: Index the BAM of the configured aligner for every sample
#: @tags: alignment, target
#:
rule all_bai:
    input:
        #: Index of each BAM; BAI.
        bai=expand("aligned/{sample}.bam.bai", sample=SAMPLES)

# =============================================================================
# 2. BAM/CRAM/BED MANIPULATION
# =============================================================================

ruleorder: bam_unique > get_bai

#:
#: @summary: Index a BAM file sorted by coordinate
#: @tags: alignment
#: Works for the links in aligned/ and in the output folders of STAR and BWA.
#:
rule get_bai:
    input:
        #: Alignments sorted by coordinate.
        bam="{file}.bam"
    output:
        #: Index of the BAM file; BAI.
        bai="{file}.bam.bai"
    wildcard_constraints:
        file=r".*Results/pass2.*|.*star_2pass.*|Results/star/.+|aligned_bwa(_CHM13)?/.+|aligned/[^/]+"
    shell:
        "samtools index {input.bam} {output.bai}"

#:
#: @summary: Convert a BAM file to CRAM, which takes less space
#: @tags: alignment, conversion
#: Assumes that the reads were aligned to the GENCODE genome set in the config. Reading the CRAM file
#: needs the same genome.
#:
rule bam2cram:
    input:
        #: Alignments of one sample.
        bam="{file}.bam"
    output:
        #: The same alignments; CRAM.
        cram="{file}.cram"
    params:
        genome=GENCODE_GENOME_FASTA
    threads:
        config["CORES"].get("samtools", 4)
    shell:
        "samtools view -@ {threads} -T {params.genome} -C -o {output.cram} {input.bam}"

#:
#: @summary: Convert to CRAM the BAM of the configured aligner of one sample
#: @tags: alignment, conversion
#: Assumes that the reads were aligned to the GENCODE genome set in the config. Reading the CRAM file
#: needs the same genome.
#:
rule bam_to_cram:
    input:
        #: Alignments of the configured aligner and STAR_MODE.
        bam="aligned/{sample}.bam"
    output:
        #: The same alignments; CRAM.
        cram="Results/cram/{sample}/Aligned.sortedByCoord.out.cram"
    params:
        genome=GENCODE_GENOME_FASTA
    threads:
        config["CORES"].get("samtools", 4)
    shell:
        "samtools view -@ {threads} -T {params.genome} -C -o {output.cram} {input.bam}"

#:
#: @summary: Convert to CRAM the BAM of the configured aligner for every sample
#: @tags: alignment, conversion, target
#:
rule all_cram:
    input:
        #: Alignments of each sample; CRAM.
        cram=expand("Results/cram/{sample}/Aligned.sortedByCoord.out.cram", sample=SAMPLES)

#:
#: @summary: List the names of the reads in a BAM file
#: @tags: alignment
#: Unmapped reads are listed too.
#:
rule get_bam_id:
    input:
        #: Alignments, in any order.
        bam="{file}.bam"
    output:
        #: Read names, sorted, each listed once; one per line, no header.
        ids="{file}.bam.id"
    shell:
        "samtools view {input.bam} | cut -f 1 | bsort -S8% | uniq > {output.ids}"

#:
#: @summary: Convert the alignments of a BAM file to genomic intervals
#: @tags: alignment, conversion
#: An alignment with introns or deletions gives one interval for each aligned block.
#:
rule bam2bed:
    input:
        #: Alignments, in any order.
        bam="{file}.bam"
    output:
        #: Aligned blocks sorted by position; BED, no header. Unmapped reads are left out.
        #: Columns: chrom, start, end, read, mapping_quality, strand
        bed="{file}.bed"
    shell:
        "bedtools bamtobed -splitD < {input.bam} | bsort -k1,1V -k2,2n > {output.bed}"

#:
#: @summary: Keep only the reads of one sample that align to a single position
#: @tags: alignment, isoforms
#: Uses the NH tag that STAR writes. Reads the alignments of the two-pass mode outside the rRNA genes.
#:
rule bam_unique:
    input:
        #: Alignments outside the rRNA genes, sorted by coordinate.
        bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.bam",
    output:
        #: Alignments of the reads with one position (NH = 1), used by PsiCLASS; BAM.
        unique_bam="Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.unique.bam",
        #: Index of the BAM file; BAI.
        bai="Results/pass2/{sample}/Aligned.sortedByCoord.out.ribo.ex.unique.bam.bai",
    shell:
        """
        samtools view -b -e '[NH]==1' -o {output.unique_bam} {input.bam}
        samtools index {output.unique_bam} {output.bai}
        """

# =============================================================================
# 3. BIGWIG TRACKS (VISUALIZATION)
# =============================================================================

BIGWIG_BIN_SIZE = config.get("BIGWIG_BIN_SIZE", 50)

#:
#: @summary: Make the coverage track of a BAM file
#: @tags: visualization
#: Each bin holds the number of alignments that overlap it, not normalised. BIGWIG_BIN_SIZE sets the
#: size of the bins, in bases.
#:
rule get_bw:
    input:
        #: Alignments sorted by coordinate.
        bam="{file}.bam",
        #: Index of the alignments.
        bai="{file}.bam.bai"
    output:
        #: Coverage along the genome; bigWig.
        bw="{file}.bw"
    params:
        bin_size=BIGWIG_BIN_SIZE
    threads:
        config["CORES"].get("deeptools", 4)
    shell:
        "bamCoverage --binSize={params.bin_size} -b {input.bam} -o {output.bw} --numberOfProcessors={threads}"

#:
#: @summary: Make the coverage track of a BAM file, normalised to compare samples
#: @tags: visualization, normalization
#: Each bin holds the alignments that overlap it per million mapped alignments (CPM). BIGWIG_BIN_SIZE
#: sets the size of the bins, in bases.
#:
rule get_norm_bw:
    input:
        #: Alignments sorted by coordinate.
        bam="{file}.bam",
        #: Index of the alignments.
        bai="{file}.bam.bai"
    output:
        #: Normalised coverage along the genome; bigWig.
        bw="{file}.norm.bw"
    params:
        bin_size=BIGWIG_BIN_SIZE
    threads:
        config["CORES"].get("deeptools", 4)
    shell:
        "bamCoverage --binSize={params.bin_size} --normalizeUsing=CPM -b {input.bam} -o {output.bw} --numberOfProcessors={threads}"

#:
#: @summary: Make the coverage track of a BAM file with the bin size given in the file name
#: @tags: visualization
#: Each bin holds the number of alignments that overlap it, not normalised.
#:
rule get_bw_binsize:
    input:
        #: Alignments sorted by coordinate.
        bam="{file}.bam",
        #: Index of the alignments.
        bai="{file}.bam.bai"
    output:
        #: Coverage along the genome; bigWig.
        bw="{file}.{bin_size}.bw"
    wildcard_constraints:
        bin_size=r"\d+"
    threads:
        config["CORES"].get("deeptools", 4)
    shell:
        "bamCoverage --binSize={wildcards.bin_size} -b {input.bam} -o {output.bw} --numberOfProcessors={threads}"

#:
#: @summary: Make the normalised coverage track of a BAM file with the bin size given in the file name
#: @tags: visualization, normalization
#: Each bin holds the alignments that overlap it per million mapped alignments (CPM).
#:
rule get_norm_bw_binsize:
    input:
        #: Alignments sorted by coordinate.
        bam="{file}.bam",
        #: Index of the alignments.
        bai="{file}.bam.bai"
    output:
        #: Normalised coverage along the genome; bigWig.
        bw="{file}.{bin_size}.norm.bw"
    wildcard_constraints:
        bin_size=r"\d+"
    threads:
        config["CORES"].get("deeptools", 4)
    shell:
        "bamCoverage --binSize={wildcards.bin_size} --normalizeUsing=CPM -b {input.bam} -o {output.bw} --numberOfProcessors={threads}"

# =============================================================================
# 4. NORMALIZATION (EDGER)
# =============================================================================

#:
#: @summary: Normalise a count matrix with TMM
#: @tags: normalization
#: Assumes that most genes do not change between samples.
#:
rule tmm:
    input:
        #: Raw counts, genes by samples; tab-separated, with header.
        counts="{file}.gz"
    output:
        #: Counts per million of the TMM-corrected library size, genes by samples; tab-separated, with header.
        matrix="{file}.tmm.gz",
        #: TMM factor of each sample; tab-separated, with header.
        #: Columns: sample, group, lib.size, norm.factors
        factors="{file}.tmm.gz.factors"
    shell: """
        Rscript -e 'library(edgeR);\
            x <- read.table("{input.counts}", header=T,check.names=FALSE,row.names=1);\
            y <- DGEList(counts=x);\
            y <- calcNormFactors(y,method="TMM");\
            write.table(y$samples,"{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T);\
            write.table(cpm(y, normalized.lib.sizes=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names = T)';
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """

#:
#: @summary: Normalise a count matrix with TMM, on a log2 scale
#: @tags: normalization
#: Assumes that most genes do not change between samples. The matrix read by the heatmaps is made here.
#:
rule ltmm:
    input:
        #: Raw counts, genes by samples; tab-separated, with header.
        counts="{file}.gz"
    output:
        #: Log2 of the counts per million of the TMM-corrected library size, genes by samples; tab-separated,
        #: with header.
        matrix="{file}.ltmm.gz",
        #: TMM factor of each sample; tab-separated, with header.
        #: Columns: sample, group, lib.size, norm.factors
        factors="{file}.ltmm.gz.factors"
    shell: """
        Rscript -e 'library(edgeR);\
            x <- read.table("{input.counts}", header=T,check.names=FALSE,row.names=1);\
            y <- DGEList(counts=x);\
            y <- calcNormFactors(y,method="TMM");\
            write.table(y$samples,"{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T);\
            write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """
