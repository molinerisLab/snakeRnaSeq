#: @module: Gene expression from the alignments: sets the rRNA reads aside, counts the others on each
#: gene with featureCounts, shows where reads are lost, and normalises the count matrix (GEP).

# ------------------------------- #
# Ribosomal read counting #
# ------------------------------- #
ruleorder: featurecounts > split_bam_ribo

#:
#: @summary: Split the alignments of one sample into reads on rRNA genes and all the others
#: @tags: counting, rrna
#: Uses split_bam.py of RSeQC. A read goes to the rRNA file when its first base, or that of its
#: mate, falls in an exon of an rRNA gene.
#: A read with several alignments, some on rRNA genes and some elsewhere, is in both files.
#: Unmapped and QC-failed reads go to a third file, <name>.ribo.junk.bam, which Snakemake does not track.
#:
rule split_bam_ribo:
    input:
        #: Alignments of one sample, sorted by position.
        bam="{path}.bam",
        #: Index of the alignments.
        bam_idx="{path}.bam.bai",
        #: Exons of the rRNA genes; BED with 12 columns.
        ribosome_bed=GENCODE_DIR+"/primary_assembly.annotation.rRNA_complete_combined.bed" #todo: flag se uso combined
    output:
        #: Alignments outside the rRNA genes, used for counting.
        ribo_ex="{path}.ribo.ex.bam",
        #: Alignments on the rRNA genes.
        ribo_in="{path}.ribo.in.bam",
        #: Number of alignments written to each file; text.
        ribo_log="{path}.summary"
    shell:
        "mkdir -p `dirname {output}`; "
        "split_bam.py -i {input.bam} -r {input.ribosome_bed} -o {wildcards.path}.ribo > {wildcards.path}.summary"


#:
#: @summary: Count the reads of one BAM file on each gene with featureCounts
#: @tags: counting
#: Paired-end data are counted as fragments: a pair counts once. FEATURECOUNTS_PARAM sets the feature
#: and the gene identifier (by default exons, summed by gene name), STRANDED the strand.
#: Reads with several alignments (NH tag above 1) and reads on more than one gene are not counted.
#: BWA writes no NH tag, so with BWA a read with several equally good positions is counted
#: at the one BWA chose.
#:
rule featurecounts:
    input:
        #: Alignments to count.
        bam="{path}.bam",
        #: Gene annotation; GTF.
        annotation_gtf=GENCODE_ANNOTATION_GTF
    output:
        #: Counts per gene, after one comment line with the command. Exons of a gene are listed with ;.
        #: Columns: Geneid, Chr, Start, End, Strand, Length, and the count, named after the BAM file.
        counts="{path}.bam.featurecounts.count",
        #: Number of reads counted, and not counted by reason.
        #: Columns: Status, and the number of reads, named after the BAM file.
        summary="{path}.bam.featurecounts.count.summary"
    # conda:
    # 	"../../local/env/subread_v2.0.3.yaml"
    threads: config["CORES"].get("featurecounts", 6)
    params:
        tmpdir=config["TMPDIR"],
        params=FEATURECOUNTS_PARAM
    shell:
        "featureCounts "
        "{input.bam} "
        "-o {output.counts} "
        "-a {input.annotation_gtf} "
        # strandedness and, for paired-end data, -p --countReadPairs are added in config_v1.sk
        "{params.params} "
        "--tmpDir {params.tmpdir} "
        "-T {threads} "

#:
#: @summary: Join the counts of all samples in one table, without the rRNA reads
#: @tags: counting
#:
rule featurecounts_ribo_ex:
    input:
        #: featureCounts tables of all samples.
        file_all=expand("aligned/{sample}.ribo.ex.bam.featurecounts.count", sample=SAMPLES),
        #: Table of the first sample, which gives the gene coordinates and lengths.
        file_translate=expand("aligned/{sample}.ribo.ex.bam.featurecounts.count", sample=SAMPLES[:1])
    output:
        #: Counts of all samples; gzipped, tab-separated.
        #: Columns: Geneid, Chr, Start, End, Strand, Length, and one per sample, named aligned/<sample>.
        counts="featurecounts.ribo.ex.count.gz"
    shell: """
        matrix_reduce '*.ribo.ex.bam.featurecounts.count' -l '{input.file_all}' \
        | grep -v '^#' \
        | fasta2tab \
        | bawk '$2!="Geneid" {{print $2,$1,$8}}' \
        | tab2matrix -r Geneid \
        | translate -a <(cut -f -6 {input.file_translate} | unhead) 1 \
        | gzip > {output.counts}
        """

#:
#: @summary: Join the featureCounts summaries of all samples in one table
#: @tags: counting, qc
#:
rule featurecounts_ribo_ex_summary:
    input:
        #: featureCounts summaries of all samples.
        summaries=expand("aligned/{sample}.ribo.ex.bam.featurecounts.count.summary", sample=SAMPLES)
    output:
        #: Reads counted, and not counted by reason; one row per sample.
        #: Columns: Sample, and one per featureCounts status.
        matrix="fastq.featurecounts.ribo.ex.count.gz.summary_matrix"
    #container:
    #	"../../local/share/images/bit.wip-rnaseq.0.8.sif"
    #conda:
    #	"../../local/bioinfotree.yaml"
    shell:
        "matrix_reduce -t 'aligned/*.ribo.ex.bam.featurecounts.count.summary' -l '{input.summaries}' "
        "| grep -v Status "
        "| tab2matrix -r Sample > {output.matrix}"

#:
#: @summary: Keep only the statuses shown in the table of usable reads
#: @tags: counting, qc
#:
rule featurecounts_ribo_ex_summary_matrix:
    input:
        #: Reads by featureCounts status; one row per sample.
        matrix="fastq.featurecounts.ribo.ex.count.gz.summary_matrix"
    output:
        #: Reads by status; one row per sample.
        #: Columns: Sample, Assigned, Unassigned_Ambiguity, Unassigned_NoFeatures.
        reduced="fastq.featurecounts.ribo.ex.count.gz.summary_matrix.reduced"
#	conda:
#		"../../local/env/bioinfotree.yaml"
    shell:
        "matrix2tab {input.matrix} "
        "| bawk '$2==\"Unassigned_Ambiguity\" || $2==\"Assigned\" || $2==\"Unassigned_NoFeatures\"' "
        "| tab2matrix -r Sample > {output.reduced}"

# samtools filter for a uniquely mapped read: its NH tag is 1 or, when the aligner writes no NH tag
# (BWA), its mapping quality is above 0.
UNIQUE_READ = "[NH]==1 || (!exists([NH]) && mapq>0)"

#:
#: @summary: Count all the reads of a BAM file
#: @tags: counting, qc
#: Counts read names, so a pair, or a read with several alignments, counts once.
#:
rule read_count:
    input:
        #: Alignments, with the unmapped reads.
        bam="{path}.bam"
    output:
        #: One number.
        n_reads="{path}.bam.read_count"
    shell:
        "samtools view {input.bam} "
        "| cut -f -1 "
        "| count > {output.n_reads}"

#:
#: @summary: Count the unmapped reads of a BAM file
#: @tags: counting, qc
#: Counts read names; a pair is unmapped only if neither mate is mapped.
#: Assumes that the aligner keeps the unmapped reads in the BAM file, as STAR does here.
#:
rule read_count_unmap:
    input:
        #: Alignments, with the unmapped reads.
        bam="{path}.bam"
    output:
        #: One number.
        n_reads="{path}.unmap.bam.read_count"
    shell:
        "samtools view -f 4 -e '!flag.paired || flag.munmap' {input.bam} "
        "| cut -f -1 "
        "| count > {output.n_reads}"

#:
#: @summary: Count the reads of a BAM file that map to several positions
#: @tags: counting, qc
#: Mapped reads minus the uniquely mapped ones; counts read names.
#:
rule read_count_multimap:
    input:
        #: Alignments.
        bam="{path}.bam",
        #: Number of uniquely mapped reads.
        unique="{path}.uniq_map.bam.read_count"
    output:
        #: One number.
        n_reads="{path}.multi_map.bam.read_count"
    shell:
        """
        mapped=$(samtools view -F 4 {input.bam} | cut -f 1 | count)
        echo $((mapped - $(cat {input.unique}))) > {output.n_reads}
        """

#:
#: @summary: Count the uniquely mapped reads of a BAM file
#: @tags: counting, qc
#: A read is uniquely mapped when its NH tag is 1 (STAR) or, without an NH tag (BWA), when its
#: mapping quality is above 0. Counts read names; one unique mate is enough for a pair.
#:
rule read_count_uniq:
    input:
        #: Alignments.
        bam="{path}.bam"
    output:
        #: One number.
        n_reads="{path}.uniq_map.bam.read_count"
    params:
        unique=UNIQUE_READ
    shell:
        "samtools view -F 260 -e '{params.unique}' {input.bam} "
        "| cut -f -1 "
        "| count > {output.n_reads}"

#:
#: @summary: Put the read numbers of one sample on one row
#: @tags: counting, qc
#:
rule usable_reads:
    input:
        #: All the reads.
        read_count="{path}.bam.read_count",
        #: Unmapped reads.
        read_count_unmap="{path}.unmap.bam.read_count",
        #: Reads on rRNA genes.
        read_count_ribo_in="{path}.ribo.in.bam.read_count",
        #: Reads outside rRNA genes that map to several positions.
        read_count_ribo_ex_multimap="{path}.ribo.ex.multi_map.bam.read_count",
        #: Reads outside rRNA genes that map to one position.
        read_count_ribo_ex_uniq="{path}.ribo.ex.uniq_map.bam.read_count"
    output:
        #: One row, no header.
        #: Columns: tot, unmap, ribo, non_ribo_multi_map, non_ribo_uniq_map.
        row="{path}.usable_reads"
    shell:
        "cat {input} | transpose > {output.row}"

#:
#: @summary: Show, for each sample, how many reads are lost at each step and how many are counted
#: @tags: counting, qc, report
#: In paired-end data every column counts pairs.
#: A read aligned both to an rRNA gene and elsewhere is counted in ribo and again in
#: non_ribo_multi_map, so the parts can add up to more than tot.
#:
rule usable_reads_all:
    input:
        #: Reads by featureCounts status; one row per sample.
        ribo_ex_matrix="fastq.featurecounts.ribo.ex.count.gz.summary_matrix.reduced",
        #: Read numbers of each sample.
        usable_reads=expand("aligned/{sample}.usable_reads", sample=SAMPLES)
    output:
        #: Number of reads at each step; one row per sample, tab-separated.
        #: Columns: sample, tot, unmap, ribo, non_ribo_multi_map, non_ribo_uniq_map, Assigned, Unassigned_Ambiguity, Unassigned_NoFeatures.
        table="usable_reads.txt"
    shell:
        "matrix_reduce -t 'aligned/*.usable_reads' -l '{input.usable_reads}' "
        "| translate -a -r {input.ribo_ex_matrix} 1"
        "| bawk 'BEGIN{{print \"sample\",\"tot\",\"unmap\",\"ribo\",\"non_ribo_multi_map\",\"non_ribo_uniq_map\",\"Assigned\",\"Unassigned_Ambiguity\",\"Unassigned_NoFeatures\"}} {{print}}' > {output.table}"


#:
#: @summary: Make the matrix of raw counts, genes by samples
#: @tags: counting
#:
rule get_Gep:
    input:
        #: Counts of all samples, with gene coordinates and lengths.
        featurecounts="featurecounts.ribo.ex.count.gz"
    output:
        #: Raw counts, one row per gene; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.gz"
    shell: """
        zgrep -v '^#' {input.featurecounts} | cut -f 1,7- \
        | perl -pe 'if($.==1){{s|aligned/||g;}}' \
        | gzip > {output.matrix}
    """


# GEP.count%exp_filter.gz: GEP.count%gz GEP.count.cpm.expressed_genes
# 	zcat $< | filter_1col --header 1 1 <(cut -f 1 $^2) | gzip > $@
# {gepdir}: "" -> featureCounts matrix (used by rule all, DGE, heatmaps)
#           "filtering/genes/" | "filtering/transcripts/" -> isoform branch (mad_ltmm.smk)
#:
#: @summary: Keep the raw counts of the expressed genes only
#: @tags: counting, expression
#: Works on the count matrix of the dataset and on those of the isoform analysis, in filtering/genes
#: and filtering/transcripts.
#:
rule Gep_filter_2:
    input:
        #: Raw counts of all the genes.
        GEP_count="{gepdir}GEP.count.gz",
        #: Expressed genes.
        GEP_cpm="{gepdir}GEP.count.cpm.expressed_genes"
    output:
        #: Raw counts of the expressed genes; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="{gepdir}GEP.count.exp_filter.gz"
    wildcard_constraints:
        gepdir="(filtering/(genes|transcripts)/)?"
    shell:
        r"""
        zcat {input.GEP_count} \
        | awk 'BEGIN{{FS=OFS="\t"}} {{gsub(/^"|"$/, "", $1); print}}' \
        | filter_1col --header 1 1 <(cut -f 1 {input.GEP_cpm}) \
        | gzip > {output.matrix}
        """

# rule Gep_filter:
#     input:
#         GEP_count="filtering/{level}/GEP.count.gz",
#         GEP_cpm="filtering/{level}/GEP.count.cpm.expressed_genes"
#     output:
#         "filtering/{level}/GEP.count.exp_filter.gz"
#     wildcard_constraints:
#         level="genes|transcripts"
#     output: 
#         "filtering/{level}/GEP.count{filter}exp_filter.gz"
#     shell: 
#         "zcat {input.GEP_count} | filter_1col --header 1 1 <(cut -f 1 {input.GEP_cpm}) | gzip > {output}"

# GEP.count%.metadata.max_exp_in_condition.gz: GEP.count%.metadata.gz
# 	bawk 'NR>1 {print $$GeneID";"$$$(DGE_CONDITON),$$exp}' $< | bsort -k1,1 | stat_base -g -a | tr ";" "\t" | find_best 1 3 | gzip > $@

#:
#: @summary: Find, for each gene, the condition where its mean expression is highest
#: @tags: expression
#: DGE_CONDITION names the metadata column that holds the condition.
#:
rule GEP_metadata:
    input:
        #: Expression of each gene in each sample, with the metadata of the sample.
        table="GEP.count{filter}.metadata.gz"
    output:
        #: One row per gene, no header; gzipped, tab-separated.
        #: Columns: GeneID, best_condition, exp.
        best="GEP.count{filter}.metadata.max_exp_in_condition.gz"
    params:
        DGE=config["DGE"]["DGE_CONDITION"]
    shell:"""
        bawk 'NR>1 {{print $GeneID";"${params.DGE},$exp}}' {input.table} | bsort -k1,1 | stat_base -g -a | tr ";" "\t" | find_best 1 3 | gzip > {output.best}
    """

# GEP.count.cpm.expressed_genes: GEP.count.cpm.gz

# 	zcat $< | matrix2tab | bawk '$$3>$(EXPRESSED_GENES_MIN_CPM)  {print $$1}' | symbol_count |bawk '$$2>=$(MIN_NUM_OF_EXPRESSED_SAMPLE)'> $@

#:
#: @summary: List the genes expressed in enough samples
#: @tags: expression
#: A gene is expressed when its CPM is above EXPRESSED_GENES_MIN_CPM in at least
#: MIN_NUM_OF_EXPRESSED_SAMPLE samples. The rule stops if no gene passes, for example when the
#: minimum is higher than the number of samples.
#:
rule expressed_genes:
    input:
        #: Counts per million of all the genes.
        cpm="{gepdir}GEP.count.cpm.gz"
    output:
        #: Expressed genes, no header; tab-separated.
        #: Columns: GeneID, number of samples where the gene is above the minimum.
        genes="{gepdir}GEP.count.cpm.expressed_genes"
    wildcard_constraints:
        gepdir="(filtering/(genes|transcripts)/)?"
    params:
        expressed=config["DGE"]["EXPRESSED_GENES_MIN_CPM"],
        min_sample=config["DGE"]["MIN_NUM_OF_EXPRESSED_SAMPLE"],
        n_samples=len(SAMPLES)
    shell:
        """
        zcat {input.cpm} | matrix2tab |
        bawk '$3>{params.expressed} {{print $1}}' |
        symbol_count |
        bawk '$2>={params.min_sample}' > {output.genes}
        if [ ! -s {output.genes} ]; then
            echo "No gene has more than {params.expressed} CPM in at least {params.min_sample} samples; the dataset has {params.n_samples}." >&2
            echo "Change DGE: MIN_NUM_OF_EXPRESSED_SAMPLE or EXPRESSED_GENES_MIN_CPM in config.yaml." >&2
            exit 1
        fi
        """


#:
#: @summary: Write the length of each gene, as counted by featureCounts
#: @tags: counting
#: The length is the number of bases covered by at least one exon of the gene.
#:
rule gene_length:
    input:
        #: Counts of all samples, with gene coordinates and lengths.
        featurecounts="featurecounts.ribo.ex.count.gz"
    output:
        #: Length of each gene in bases; tab-separated.
        #: Columns: Geneid, length.
        lengths="gene_len"
    shell: """
        echo -e "Geneid\tlength" > {output.lengths}
        zgrep -v '^#' {input.featurecounts} | cut -f 1,6 | unhead -n 1 >> {output.lengths}
    """


# GEP.count.rpk.gz: GEP.count.gz gene_len
# 	zcat $< | translate -a $^2 1 \
# 	| perl -wlane 'BEGIN{$$,="\t"} {$$g=shift(@F); $$l=shift(@F); if($$.==1){print $$g,@F}else{@F=map {$$_=$$_/$$l} @F; print $$g,@F}}' \
# 	| gzip > $@

#:
#: @summary: Divide the raw counts by the length of the gene
#: @tags: normalization
#: The length is in bases, not in kilobases: the values are reads per base, 1000 times smaller than
#: the usual RPK. The TPM made from them are not affected.
#:
rule rpk:
    input:
        #: Raw counts.
        GEP="GEP.count.gz",
        #: Length of each gene in bases.
        GenLen="gene_len"
    output:
        #: Reads per base of gene; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.rpk.gz"
    shell: r"""
        zcat {input.GEP} | translate -a {input.GenLen} 1 \
        | perl -wlane 'BEGIN{{$,="\t"}} {{$g=shift(@F); $l=shift(@F); if($.==1){{print $g,@F}}else{{@F=map {{$_=$_/$l}} @F; print $g,@F}}}}' \
        | gzip > {output.matrix}
    """


# GEP.count%cpm.gz: GEP.count%gz
# 	r -e 'library(edgeR); x<-read.table("$<", header=T,check.names=FALSE,row.names=1); write.table(cpm(x, normalized.lib.sizes=FALSE), "$@.tmp", append=T, sep="\t", quote=F, col.names=NA, row.names = T)';
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Convert the raw counts to counts per million (CPM)
#: @tags: normalization
#: Uses edgeR, with the total count of each sample as library size and no TMM factors.
#:
rule cpm_header:
    input:
        #: Raw counts.
        counts="{gepdir}GEP.count.gz"
    output:
        #: CPM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        cpm="{gepdir}GEP.count.cpm.gz"
    wildcard_constraints:
        gepdir="(filtering/(genes|transcripts)/)?"
    shell:
        r"""
        Rscript -e '
        library(edgeR)

        x <- read.table(
            gzfile("{input.counts}"),
            header = TRUE,
            sep = "\t",
            check.names = FALSE,
            row.names = 1
        )

        cpm_mat <- cpm(x, normalized.lib.sizes = FALSE)

        out <- data.frame(
            Geneid = rownames(cpm_mat),
            cpm_mat,
            check.names = FALSE
        )

        write.table(
            out,
            gzfile("{output.cpm}"),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = TRUE
        )
        '
        """

# rule cpm:
#     input: 
#         "GEP.count{filter}gz"
#     output: 
#         "GEP.count{filter}cpm.gz"
#     shell: """
#         zcat {input} | grep -v "Geneid"  > {input}.fixed;
#         r -e 'library(edgeR); x<-read.table("{input}.fixed", header=T,check.names=FALSE,row.names=1); write.table(cpm(x, normalized.lib.sizes=FALSE), "{output}.tmp", append=T, sep="\t", quote=F, col.names=NA, row.names = T)';
#         (echo -n "Geneid"; cat {output}.tmp) | gzip > {output}
#         rm {input}.fixed {output}.tmp
#     """

# GEP.count.rpk.cpm.gz: GEP.count.rpk.gz
# 	echo -n "Geneid" | gzip >$@
# 	r -e 'library(edgeR); x<-read.table("$<", header=T,check.names=FALSE,row.names=1); write.table(cpm(x, normalized.lib.sizes=FALSE), "$@.tmp", append=T, sep="\t", quote=F, col.names=NA, row.names = T)';
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Compute the transcripts per million (TPM) of each gene
#: @tags: normalization
#: The counts divided by gene length are scaled to one million in each sample.
#:
rule rpk_cpm:
    input:
        #: Reads per base of gene.
        rpk="GEP.count.rpk.gz"
    output:
        #: TPM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        tpm="GEP.count.rpk.cpm.gz"
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.rpk}", header=T, check.names=FALSE, row.names=1)
        write.table(cpm(x, normalized.lib.sizes=FALSE), "{output.tpm}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.tpm}.tmp) | gzip > {output.tpm}
        rm {output.tpm}.tmp
    """
# GEP.count%lcpm.gz: GEP.count%gz
# 	r -e 'library(edgeR); x<-read.table("$<", header=T,check.names=FALSE,row.names=1); write.table(cpm(x, log=T, prior.count=$(LCPM_PRIOR_COUNT)), "$@.tmp", append=T, sep="\t", quote=F, col.names=NA, row.names = T)';
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Convert raw counts to log2 counts per million
#: @tags: normalization
#: Uses edgeR with a prior count of 0.25 (LCPM_PRIOR_COUNT), which avoids the logarithm of zero.
#: No TMM factors.
#:
rule lcpm:
    input:
        #: Raw counts, of all the genes or of the expressed ones.
        counts="GEP.count{filter}gz"
    output:
        #: Log2 CPM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        lcpm="GEP.count{filter}lcpm.gz"
    params:
        LCPM=LCPM_PRIOR_COUNT
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.counts}", header=T, check.names=FALSE, row.names=1)
        write.table(cpm(x, log=T, prior.count={params.LCPM}), "{output.lcpm}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.lcpm}.tmp) | gzip > {output.lcpm}
        rm {output.lcpm}.tmp
    """


# GEP.count.rpk.ltpm.gz: GEP.count.rpk.gz
# 	echo -n "Geneid" | gzip >$@
# 	r -e 'library(edgeR); x<-read.table("$<", header=T,check.names=FALSE,row.names=1); write.table(cpm(x, log=T, prior.count=$(LTPM_PRIOR_COUNT)), "$@.tmp", append=T, sep="\t", quote=F, col.names=NA, row.names = T)';
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Compute the log2 of the transcripts per million (TPM) of each gene
#: @tags: normalization
#: Uses edgeR with a prior count of 0.0001 (LTPM_PRIOR_COUNT), which avoids the logarithm of zero.
#:
rule rpk_ltpm:
    input:
        #: Reads per base of gene.
        rpk="GEP.count.rpk.gz"
    output:
        #: Log2 TPM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        ltpm="GEP.count.rpk.ltpm.gz"
    params:
        LTPM=LTPM_PRIOR_COUNT
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.rpk}", header=T, check.names=FALSE, row.names=1)
        write.table(cpm(x, log=T, prior.count={params.LTPM}), "{output.ltpm}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.ltpm}.tmp) | gzip > {output.ltpm}
        rm {output.ltpm}.tmp
    """

# GEP.count.ltmm.gz: GEP.count.gz
# 	r -e 'library(edgeR);\\
# x <- read.table("$<", header=T,check.names=FALSE,row.names=1);\\
# y <- DGEList(counts=x);\\
# y <- calcNormFactors(y,method="TMM");\\
# write.table(y$$samples,"$@.factors", sep="\t", quote=F, col.names=NA, row.names=T);\\
# write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp


#:
#: @summary: Normalise the counts of all the genes with TMM, as log2 CPM
#: @tags: normalization
#: Uses edgeR: TMM factors correct the library sizes for differences in RNA composition.
#: Assumes that most genes do not change between samples.
#:
rule GEP_count_ltmm:
    input:
        #: Raw counts.
        counts="GEP.count.gz"
    output:
        #: Log2 CPM after TMM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.ltmm.gz",
        #: Library size and TMM factor of each sample.
        #: Columns: sample, without a name, group, lib.size, norm.factors.
        factors="GEP.count.ltmm.gz.factors"
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.counts}", header=T, check.names=FALSE, row.names=1)
        y <- DGEList(counts=x)
        y <- calcNormFactors(y, method="TMM")
        write.table(y$samples, "{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T)
        write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """

# GEP.count.exp_filter.ltmm.gz: GEP.count.exp_filter.gz
# 	r -e 'library(edgeR);\\
# x <- read.table("$<", header=T,check.names=FALSE,row.names=1);\\
# y <- DGEList(counts=x);\\
# y <- calcNormFactors(y,method="TMM");\\
# write.table(y$$samples,"$@.factors", sep="\t", quote=F, col.names=NA, row.names=T);\\
# write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Normalise the counts of the expressed transcripts with TMM, as log2 CPM
#: @tags: normalization, isoforms
#: Uses edgeR: TMM factors correct the library sizes for differences in RNA composition.
#: Assumes that most transcripts do not change between samples.
#:
rule GEP_exp_filter_ltmm:
    input:
        #: Raw counts of the expressed transcripts.
        counts="filtering/transcripts/GEP.count.exp_filter.gz"
    output:
        #: Log2 CPM after TMM; gzipped, tab-separated.
        #: Columns: Geneid, which holds the transcript, and one per sample.
        matrix="filtering/transcripts/GEP.count.exp_filter.ltmm.gz",
        #: Library size and TMM factor of each sample.
        #: Columns: sample, without a name, group, lib.size, norm.factors.
        factors="filtering/transcripts/GEP.count.exp_filter.ltmm.gz.factors"
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.counts}", header=T, check.names=FALSE, row.names=1)
        y <- DGEList(counts=x)
        y <- calcNormFactors(y, method="TMM")
        write.table(y$samples, "{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T)
        write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """


# GEP.count.exp_filter.luq.gz: GEP.count.exp_filter.gz
# 	r -e 'library(edgeR);\\
# x <- read.table("$<", header=T,check.names=FALSE,row.names=1);\\
# y <- DGEList(counts=x);\\
# y <- calcNormFactors(y,method="upperquartile");\\
# write.table(y$$samples,"$@.factors", sep="\t", quote=F, col.names=NA, row.names=T);\\
# write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Normalise the counts of the expressed genes with the upper quartile, as log2 CPM
#: @tags: normalization
#: Uses edgeR: the factors come from the 75th percentile of the counts of each sample.
#:
rule GEP_exp_filter_luq:
    input:
        #: Raw counts of the expressed genes.
        counts="GEP.count.exp_filter.gz"
    output:
        #: Log2 CPM after upper-quartile normalisation; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.exp_filter.luq.gz",
        #: Library size and normalisation factor of each sample.
        #: Columns: sample, without a name, group, lib.size, norm.factors.
        factors="GEP.count.exp_filter.luq.gz.factors"
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.counts}", header=T, check.names=FALSE, row.names=1)
        y <- DGEList(counts=x)
        y <- calcNormFactors(y, method="upperquartile")
        write.table(y$samples, "{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T)
        write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """


# GEP.count.exp_filter.lrle.gz: GEP.count.exp_filter.gz
# 	r -e 'library(edgeR);\\
# x <- read.table("$<", header=T,check.names=FALSE,row.names=1);\\
# y <- DGEList(counts=x);\\
# y <- calcNormFactors(y,method="RLE");\\
# write.table(y$$samples,"$@.factors", sep="\t", quote=F, col.names=NA, row.names=T);\\
# write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Normalise the counts of the expressed genes with RLE, as log2 CPM
#: @tags: normalization
#: Uses edgeR with the relative log expression method, the one of DESeq2: each sample is compared
#: with the geometric mean of all the samples.
#:
rule GEP_exp_filter_lrle:
    input:
        #: Raw counts of the expressed genes.
        counts="GEP.count.exp_filter.gz"
    output:
        #: Log2 CPM after RLE normalisation; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.exp_filter.lrle.gz",
        #: Library size and normalisation factor of each sample.
        #: Columns: sample, without a name, group, lib.size, norm.factors.
        factors="GEP.count.exp_filter.lrle.gz.factors"
    shell: r"""
        Rscript -e '
        library(edgeR)
        x <- read.table("{input.counts}", header=T, check.names=FALSE, row.names=1)
        y <- DGEList(counts=x)
        y <- calcNormFactors(y, method="RLE")
        write.table(y$samples, "{output.factors}", sep="\t", quote=F, col.names=NA, row.names=T)
        write.table(cpm(y, normalized.lib.sizes=TRUE, log=TRUE), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """

# GEP.count.exp_filter%vst.gz: GEP.count.exp_filter.gz metadata.txt
# 	r -e 'suppressMessages(library(DESeq2));\\
# x <- read.table("$<",  header=T,check.names=FALSE,row.names=1);\\
# z <- read.table("$^2", header=T,check.names=FALSE,row.names=1);\\
# dds<-DESeqDataSetFromMatrix(as.matrix(x),z,~1);\\
# vsd <- vst(dds, blind=TRUE);\\
# write.table(assay(vsd), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp

#:
#: @summary: Apply the variance-stabilising transformation of DESeq2 to the expressed genes
#: @tags: normalization
#: Blind to the experimental design. For heatmaps, PCA and clustering, not for testing differences.
#: DESeq2 stops with fewer than 1000 genes that have a mean normalised count above 5.
#:
rule GEP_exp_filter_vst:
    input:
        #: Raw counts of the expressed genes.
        GEP="GEP.count.exp_filter.gz",
        #: Sample sheet; the first column holds the sample names, in any order.
        metadata="metadata.txt"
    output:
        #: Transformed counts, on a log2-like scale; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.exp_filter.vst.gz"
    shell: r"""
        Rscript -e '
        suppressMessages(library(DESeq2))
        x <- read.table("{input.GEP}", header=T, check.names=FALSE, row.names=1)
        z <- read.table("{input.metadata}", header=T, sep="\t", check.names=FALSE, row.names=1)
        if (!all(colnames(x) %in% rownames(z))) stop("samples missing from {input.metadata}: ", toString(setdiff(colnames(x), rownames(z))))
        dds <- DESeqDataSetFromMatrix(as.matrix(x), z[colnames(x), , drop=FALSE], ~1)
        vsd <- vst(dds, blind=TRUE)
        write.table(assay(vsd), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """

# GEP.count.exp_filter%rlog.gz: GEP.count.exp_filter.gz metadata.txt
# 	r -e 'suppressMessages(library(DESeq2));\\
# x <- read.table("$<",  header=T,check.names=FALSE,row.names=1);\\
# z <- read.table("$^2", header=T,check.names=FALSE,row.names=1);\\
# dds<-DESeqDataSetFromMatrix(as.matrix(x),z,~1);\\
# rld <- rlog(dds, blind=TRUE);\\
# write.table(assay(rld), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp


#:
#: @summary: Apply the regularised log transformation of DESeq2 to the expressed genes
#: @tags: normalization
#: Blind to the experimental design. Similar in use to the variance-stabilising transformation, and
#: slower with many samples.
#:
rule GEP_exp_filter_rlog:
    input:
        #: Raw counts of the expressed genes.
        GEP="GEP.count.exp_filter.gz",
        #: Sample sheet; the first column holds the sample names, in any order.
        metadata="metadata.txt"
    output:
        #: Transformed counts, on a log2 scale; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.exp_filter.rlog.gz"
    shell: r"""
        Rscript -e '
        suppressMessages(library(DESeq2))
        x <- read.table("{input.GEP}", header=T, check.names=FALSE, row.names=1)
        z <- read.table("{input.metadata}", header=T, sep="\t", check.names=FALSE, row.names=1)
        if (!all(colnames(x) %in% rownames(z))) stop("samples missing from {input.metadata}: ", toString(setdiff(colnames(x), rownames(z))))
        dds <- DESeqDataSetFromMatrix(as.matrix(x), z[colnames(x), , drop=FALSE], ~1)
        rld <- rlog(dds, blind=TRUE)
        write.table(assay(rld), "{output.matrix}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.matrix}.tmp) | gzip > {output.matrix}
        rm {output.matrix}.tmp
    """


###ACHTUNG anche qui c'è un doppio :. interpreto gli ultimi due come input dato che c'è un $^2 nella shell 
# GEP.count.cpm.fpkm.gz GEP.count.tmm.fpkm.gz: GEP.count.%.fpkm.gz: GEP.count.%.gz gene_len
# 	zcat $< | translate -a $^2 1 \
# 	| perl -wlane 'BEGIN{$$,="\t"} {$$g=shift(@F); $$l=shift(@F); if($$.==1){print $$g,@F}else{@F=map {$$_=($$_/$$l)*1000} @F; print $$g,@F}}' \
# 	| gzip > $@

#:
#: @summary: Divide a CPM table by gene length, to obtain FPKM
#: @tags: normalization
#: Use it on tables that are not in logarithm: GEP.count.cpm and GEP.count.tmm.
#:
rule GEP_count_fpkm:
    input:
        #: CPM, with or without TMM factors.
        GEP="GEP.count.{filter}.gz",
        #: Length of each gene in bases.
        GenLen="gene_len"
    output:
        # "GEP.count.cpm.fpkm.gz",
        # "GEP.count.tmm.fpkm.gz"
        #: FPKM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.{filter}.fpkm.gz"
    shell: r"""
        zcat {input.GEP} | translate -a {input.GenLen} 1 \
        | perl -wlane 'BEGIN{{$,="\t"}} {{$g=shift(@F); $l=shift(@F); if($.==1){{print $g,@F}}else{{@F=map {{$_=($_/$l)*1000}} @F; print $g,@F}}}}' \
        | gzip > {output.matrix}
    """

###ACHTUNG: questa era già commentata di suo. quindi non tradotta. 
#GEP.count.tmm.lfpkm.gz: GEP.count.tmm.fpkm.gz
#	perl -wlane 'BEGIN{$$,="\t"} {$$g=shift(@F); if($$.==1){print $$g,@F}else{@F=map {$$_=log($$_)/log(2)} @F; print $$g,@F}}' \
#	| gzip > $@

###ACHTUNG un solo input
# GEP.count.ltmm.log2r.gz GEP.count.lcpm.log2r.gz GEP.count.rpk.ltpm.log2r.gz: GEP.count.%.log2r.gz: GEP.count.%.gz
# 	r -e 'x <- read.table("$<", header=T,check.names=FALSE,row.names=1); write.table(x - rowMeans(x), "$@.tmp", sep="\t", quote=F, col.names=NA, row.names = T)'
# 	(echo -n "Geneid"; cat $@.tmp) | gzip > $@
# 	rm $@.tmp


#:
#: @summary: Express each gene as the difference from its mean over all the samples
#: @tags: normalization
#: Use it on log2 tables, where the difference is the log2 ratio to the mean: GEP.count.ltmm,
#: GEP.count.lcpm and GEP.count.rpk.ltpm.
#:
rule GEP_count_log2r:
    input:
        #: Log2 expression.
        matrix="GEP.count.{filter}.gz"
    output:
        # "GEP.count.ltmm.log2r.gz",
        # "GEP.count.lcpm.log2r.gz",
        # "GEP.count.rpk.ltpm.log2r.gz",
        #: Log2 ratio to the mean of the gene; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        ratio="GEP.count.{filter}.log2r.gz"
    shell: r"""
        Rscript -e '
        x <- read.table("{input.matrix}", header=T, check.names=FALSE, row.names=1)
        write.table(x - rowMeans(x), "{output.ratio}.tmp", sep="\t", quote=F, col.names=NA, row.names=T)'
        (echo -n "Geneid"; cat {output.ratio}.tmp) | gzip > {output.ratio}
        rm {output.ratio}.tmp
    """

# GEP.count%metadata.gz: GEP.count%gz metadata.txt
# 	(echo -e "GeneID\tsample\texp";zcat $< | matrix2tab ) | translate -a $^2 2 | gzip > $@

#:
#: @summary: Turn an expression matrix into a long table and add the metadata of each sample
#: @tags: expression
#: Stops if a sample is missing from the sample sheet.
#:
rule GEP_count_metadata:
    input:
        #: Expression matrix, genes by samples.
        GEP="GEP.count.{filter}.gz",
        #: Sample sheet; the first column is named sample.
        metadata="metadata.txt"
    output:
        #: One row per gene and sample; gzipped, tab-separated.
        #: Columns: GeneID, sample, those of the sample sheet, exp.
        table="GEP.count.{filter}.metadata.gz"
    shell:"""
        (echo -e "GeneID\\tsample\\texp"; zcat {input.GEP} | matrix2tab ) | translate -a {input.metadata} 2 | gzip > {output.table}
    """

###ACHTUNG un solo input
# GEP.count.whaterfall.gz GEP.count.frac.whaterfall.gz GEP.count.cpm.whaterfall.gz GEP.count.tmm.whaterfall.gz GEP.count.cpm.fpkm.whaterfall.gz: %.whaterfall.gz: %.gz
# 	zcat $< | matrix2tab | bsort -k2,2 -k3,3gr -S5% | repeat_group_pipe '\
# 		enumerate_rows -r \
# 		| enumerate_rows -n -r\
# 		| bawk '\''BEGIN{T=0} {T+=$$$$3; print $$$$0,T}'\'' \
# 	' 2 | gzip > $@

#:
#: @summary: Rank the genes of each sample by expression and accumulate their values
#: @tags: expression, qc
#: Shows how much of a library the most expressed genes take up. On GEP.count.frac the running total
#: is a fraction of the library.
#:
rule GEP_whaterfall:
    input:
        #: Expression matrix, genes by samples.
        matrix="{filter}.gz"
    output:
        # "GEP.count.whaterfall.gz",
        # "GEP.count.frac.whaterfall.gz",
        # "GEP.count.cpm.whaterfall.gz",
        # "GEP.count.tmm.whaterfall.gz",
        # "GEP.count.cpm.fpkm.whaterfall.gz",
        #: One row per gene and sample, from the most expressed gene down; gzipped, tab-separated.
        #: Columns: GeneID, sample, count, order, cumulat_count.
        table="{filter}.whaterfall.gz"
    shell: r"""
        zcat {input.matrix} | matrix2tab | bsort -k2,2 -k3,3gr -S5% \
        | bawk 'BEGIN{{print "GeneID","sample","count","order","cumulat_count"}} $2!=s{{s=$2; n=0; T=0}} {{T+=$3; print $1,$2,$3,++n,T}}' \
        | gzip > {output.table}
    """

# %.whaterfall.matrix.gz: %.whaterfall.gz
# 	bawk '{print $$order,$$sample,$$cumulat_count}' $< | tab2matrix -r count_captured_by_top_genes | gzip > $@

#:
#: @summary: Show the running total of the most expressed genes, side by side for all the samples
#: @tags: expression, qc
#:
rule whaterfall_matrix:
    input:
        #: Ranked genes of each sample, with the running total.
        table="{filter}.whaterfall.gz"
    output:
        #: One row per number of genes: 1 is the most expressed gene, 2 the first two together, and so on.
        #: Columns: count_captured_by_top_genes, and one per sample.
        matrix="{filter}.whaterfall.matrix.gz"
    shell:
        "bawk 'NR>1 {{print $order,$sample,$cumulat_count}}' {input.table} | tab2matrix -r count_captured_by_top_genes | gzip > {output.matrix}"

# GEP.count.frac.gz: GEP.count.gz
# 	zcat $< | normalize_columns -H -C | gzip > $@

#:
#: @summary: Divide the raw counts by the total count of the sample
#: @tags: normalization
#:
rule GEP_count_frac:
    input:
        #: Raw counts.
        counts="GEP.count.gz"
    output:
        #: Fraction of the reads of the sample on each gene, from 0 to 1; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.frac.gz"
    shell: r"""
        gawk -F'\t' -v OFS='\t' -v CONVFMT='%.17g' '
            NR==FNR {{if (FNR>1) for (i=2; i<=NF; i++) tot[i]+=$i; next}}
            FNR>1 {{for (i=2; i<=NF; i++) $i = tot[i] ? $i/tot[i] : 0}}
            {{print}}' <(zcat {input.counts}) <(zcat {input.counts}) \
        | gzip > {output.matrix}
    """


# GEP.count.%.genome_plot.gz: GEP.count.%.gz /data/bioinfotree/task/annotations/dataset/gencode/hsapiens/29/basic.annotation.gene_positions
# 	zcat $< | matrix2tab | translate -a -d -j <(bawk '{print $$4,$$1,$$3-(($$3-$$2)/2)}' $^2 | uniq) 1 | bawk '{print $$4,$$2,$$3,$$5}' | uniq | bsort -k2,2V -k3,3n -S5% | gzip > $@

#:
#: @summary: List the position of each gene, as named by featureCounts
#: @tags: expression
#: The gene is named by the attribute that FEATURECOUNTS_PARAM sets with -g.
#:
rule gene_positions:
    input:
        #: Gene annotation; GTF.
        annotation_gtf=GENCODE_ANNOTATION_GTF
    output:
        #: Genes of the annotation, no header; a name used by several genes has one row for each.
        #: Columns: chromosome, start, end, gene.
        positions="gene_positions"
    params:
        gene_attribute=(re.findall(r"-g\s*(\S+)", FEATURECOUNTS_PARAM) or ["gene_id"])[-1]
    shell: r"""
        gawk -F'\t' -v OFS='\t' -v re='(^|; ?){params.gene_attribute} "([^"]+)"' \
            '$3=="gene" && match($9, re, m) {{print $1,$4,$5,m[2]}}' {input.annotation_gtf} > {output.positions}
    """

#:
#: @summary: Place the expression of each gene at its position in the genome, for plotting
#: @tags: expression
#: The position is the middle of the gene. A gene name used at several positions is reported at each.
#:
rule GEP_genome_plot:
    input:
        #: Expression matrix, genes by samples.
        GEP="GEP.count.{filter}.gz",
        #: Position of each gene.
        GenePositions="gene_positions"
    output:
        #: One row per sample and gene, sorted by chromosome and position, no header.
        #: Columns: sample, chromosome, position, expression.
        table="GEP.count.{filter}.genome_plot.gz"
    shell:
        "zcat {input.GEP} | matrix2tab | translate -a -d -j <(bawk '{{print $4,$1,$3-(($3-$2)/2)}}' {input.GenePositions} | uniq) 1 | bawk '{{print $4,$2,$3,$5}}' | uniq | bsort -k2,2V -k3,3n -S5% | gzip > {output.table}"

#:
#: @summary: Correct a log2 CPM table for gene length, to obtain log2 FPKM
#: @tags: normalization
#: Use it on log2 tables: GEP.count.exp_filter.ltmm and GEP.count.exp_filter.lcpm.
#:
rule get_lfpkm:
    input:
        #: Log2 CPM of the expressed genes.
        gep="GEP.count.exp_filter.{normalization}.gz",
        #: Length of each gene in bases.
        gene_len="gene_len"
    output:
        #: Log2 FPKM; gzipped, tab-separated.
        #: Columns: Geneid, and one per sample.
        matrix="GEP.count.exp_filter.{normalization}.lfpkm.gz"
    shell:r"""
        zcat {input.gep} | translate -a {input.gene_len} 1 \
        | perl -wlane 'BEGIN{{$,="\t"}} {{$g=shift(@F); $l=shift(@F); if($.==1){{print $g,@F}}else{{@F=map {{$_=$_ - log($l/1000)/log(2)}} @F; print $g,@F}}}}' \
        | gzip > {output.matrix}
    """

# The columns are named for bawk by the .META block in the Snakefile.
#:
#: @summary: Summarise the expression of each gene in each condition
#: @tags: expression
#: DGE_CONDITION names the metadata column that holds the condition.
#:
rule expression_add:
    input:
        #: Expression of each gene in each sample, with the metadata of the sample.
        table="GEP.count.{normalization}.metadata.gz"
    output:
        #: One row per condition and gene, no header; gzipped, tab-separated.
        #: Columns: condition, gene, avg_exp, median_exp, min_exp.
        summary="GEP.count.{normalization}.metadata.exp_genes_condition.gz"
    params:
        condition=config["DGE"]["DGE_CONDITION"]
    shell:"""
        bawk '{{print ${params.condition} ";" $GeneID, $exp}}' {input.table} | unhead | bsort -k1,1 | stat_base -g -a -m -l | tr ";" "\t" | gzip > {output.summary}
    """

#:
#: @summary: Make a matrix with the mean expression of each gene in each condition
#: @tags: expression
#:
rule matrix_exp_condition:
    input:
        #: Mean, median and minimum expression of each gene in each condition.
        summary="GEP.{normalization}.metadata.exp_genes_condition.gz"
    output:
        #: Mean expression; gzipped, tab-separated.
        #: Columns: GeneID, and one per condition.
        matrix="GEP.{normalization}.metadata.exp_genes_condition.matrix.gz"
    shell:"""
        bawk '{{print $gene,$condition,$avg_exp}}' {input.summary} | tab2matrix -r GeneID | gzip > {output.matrix}
    """
