#: @module: Quality control of the alignments with RSeQC: strand, mapping categories, coverage along the
#: genes, duplication, saturation and genomic regions. Reads the BAM of the configured aligner.

# Strand rule of RSeQC for LAYOUT and STRANDED (0 = unstranded: no rule).
RSEQC_STRAND_RULE = {
    ("PAIRED", "1"): "1++,1--,2+-,2-+",
    ("PAIRED", "2"): "1+-,1-+,2++,2--",
    ("SINGLE", "1"): "++,--",
    ("SINGLE", "2"): "+-,-+",
}.get((config["LAYOUT"], str(config["STRANDED"])))

# rseqc/%.infer_experiment.txt: STAR/%.STAR/Aligned.sortedByCoord.out.bam $(GENCODE_ANNOTATION_BED)
# 	mkdir -p $$(dirname $@)
# 	infer_experiment.py -r $^2 -i $< > $@

#:
#: @summary: Find from which strand of the genes the reads of one sample come
#: @tags: qc
#: Compares a sample of the reads with the strand of the annotated genes. Two similar fractions mean
#: unstranded data (STRANDED: 0). Most reads in "1++,1--,2+-,2-+" ("++,--" if single-end) mean forward
#: (STRANDED: 1); most in "1+-,1-+,2++,2--" ("+-,-+" if single-end) mean reverse (STRANDED: 2).
#:
rule infer_experiment:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam = "aligned/{file}.bam",
        #: Annotated transcripts; BED with 12 columns.
        ref_bed = GENCODE_ANNOTATION_BED
    output:
        #: Fraction of reads that fit each strand orientation, or none; text, one per line.
        strand="rseqc/{file}.infer_experiment.txt"
    shell:
        "mkdir -p `dirname {output}`; "
        "infer_experiment.py -r {input.ref_bed} -i {input.bam} > {output}"

# rseqc/%.bam_stat.txt: STAR/%.STAR/Aligned.sortedByCoord.out.bam
# 	mkdir -p $$(dirname $@)
# 	bam_stat.py -i $< > $@

#:
#: @summary: Count the alignments of one sample in each mapping category
#: @tags: qc
#: Reads with mapping quality 30 or more count as uniquely mapped.
#:
rule get_bam_stat:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam="aligned/{file}.bam"
    output:
        #: Number of alignments by category (unmapped, unique, spliced, proper pairs and others); text.
        stat="rseqc/{file}.bam_stat.txt"
    shell:
        """
        mkdir -p `dirname {output}`;
        bam_stat.py -i {input} > {output}
        """

# rseqc/%.junctionSaturation_plot.r: STAR/%.STAR/Aligned.sortedByCoord.out.bam $(RSEQC_REF_BED)
# 	mkdir -p $$(dirname $@)
# 	touch $@
# 	junction_saturation.py -i $< -r $^2 -o rseqc/$*

#:
#: @summary: Check if one sample was sequenced deeply enough to find its splice junctions
#: @tags: qc
#: Counts the junctions found in growing subsets of the reads, from 5% to 100%. A curve that is flat at the
#: end means that more reads would add few junctions. The plot is also saved as PDF, not tracked by Snakemake.
#:
rule get_junction_saturation:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam = "aligned/{file}.bam",
        #: Annotated transcripts, which tell known junctions from new ones; BED with 12 columns.
        ref_bed = GENCODE_ANNOTATION_BED
    output:
        #: Number of junctions in each subset (all, known and new); R script that draws the plot.
        rscript="rseqc/{file}.junctionSaturation_plot.r"
    shell:
        """
        mkdir -p `dirname {output}`;
        touch {output};
        junction_saturation.py -i {input.bam} -r {input.ref_bed} -o rseqc/{wildcards.file}
        """

# rseqc/%.saturation.r: STAR/%.STAR/Aligned.sortedByCoord.out.bam $(RSEQC_REF_BED) rseqc/%.infer_experiment.txt
# 	mkdir -p $$(dirname $@)
# 	touch $@
# 	RPKM_saturation.py -r $^2 -i $< -o rseqc/$*\
# 		 $$(tr ":" "\t" < $^3 | bawk '$$2'  | bsort -k2,2n | tail -n 1 | perl -lne 'm/([^\\s]+)\t/; print "--strand $1" if $$1!="determine"')

#:
#: @summary: Check if one sample was sequenced deeply enough to measure gene expression
#: @tags: qc, expression
#: Calculates the RPKM of each transcript in growing subsets of the reads, from 5% to 100%, and its
#: distance from the final value. Counts only the reads on the strand set by STRANDED.
#:
rule get_saturation:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam = "aligned/{file}.bam",
        #: Annotated transcripts; BED with 12 columns.
        ref_bed = GENCODE_ANNOTATION_BED
    output:
        #: Error of the RPKM in each subset, for four groups of transcripts by expression; R script that draws
        #: the plot.
        rscript="rseqc/{file}.saturation.r",
        #: RPKM of each transcript in each subset; tab-separated, with header.
        rpkm="rseqc/{file}.eRPKM.xls",
        #: Number of reads of each transcript in each subset; tab-separated, with header.
        counts="rseqc/{file}.rawCount.xls"
    params:
        strand=f"--strand '{RSEQC_STRAND_RULE}'" if RSEQC_STRAND_RULE else ""
    shell:
        "RPKM_saturation.py -r {input.ref_bed} -i {input.bam} -o rseqc/{wildcards.file} {params.strand}"

# rseqc/%.pos.DupRate.xls: STAR/%.STAR/Aligned.sortedByCoord.out.bam
# 	mkdir -p $$(dirname $@)
# 	read_duplication.py -i $< -o rseqc/$*

#:
#: @summary: Measure how many reads of one sample are duplicated
#: @tags: qc
#: Two reads are duplicates when they align to the same position. The same table made by comparing the
#: sequences (.seq.DupRate.xls) and the plot are also saved, not tracked by Snakemake.
#:
rule get_dup_rate:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam="aligned/{file}.bam"
    output:
        #: Number of positions by how many reads they have; tab-separated, with header.
        #: Columns: Occurrence, UniqReadNumber
        duplication="rseqc/{file}.pos.DupRate.xls"
    shell:
        """
        mkdir -p `dirname {output}`;
        read_duplication.py -i {input} -o rseqc/{wildcards.file}
        """

# rseqc/%.inner_distance.txt: STAR/%.STAR/Aligned.sortedByCoord.out.bam
# 	mkdir -p $$(dirname $@)
# 	inner_distance.py -i $< -o rseqc/$* -r $(RSEQC_REF_BED)

#:
#: @summary: Measure the distance between the two reads of each pair of one sample
#: @tags: qc
#: The distance is measured on the transcript, without introns, when both reads are on the same one. It is
#: negative when the reads overlap. Uses at most one million pairs. The histogram is also saved, not tracked by
#: Snakemake.
#: Paired-end data only.
#:
rule get_inner_distance:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam="aligned/{file}.bam",
        #: Annotated transcripts; BED with 12 columns.
        ref_bed=RSEQC_REF_BED
    output:
        #: Distance of each pair; tab-separated, no header.
        #: Columns: read, inner_distance, position
        distance="rseqc/{file}.inner_distance.txt"
    shell:
        "inner_distance.py -i {input.bam} -o rseqc/{wildcards.file} -r {input.ref_bed}"

#:
#: @summary: Summarise in one number how evenly the reads of each sample cover the genes
#: @tags: qc, report
#: RSeQC's skewness compares the coverage at each percentile of the housekeeping genes with that in the
#: middle: negative when most positions have less coverage than the middle, positive when some have much
#: more. It does not tell the 5' end from the 3' end: see the plot of gene_body_coverage.
#:
rule ALL_skewness:
    input:
        #: Coverage along the genes, one file per sample.
        coverage=expand("rseqc/{sample}.geneBodyCoverage.txt", sample=SAMPLES)
    output:
        #: Skewness of each sample; tab-separated, no header.
        #: Columns: sample, skewness
        skewness="ALL.skewness"
    shell:
        """
        matrix_reduce 'rseqc/*.geneBodyCoverage.txt' -l '{input.coverage}' \
        | fasta2tab | grep -v Percentile | cut -f 1,3- \
        | awk -v OFS='\\t' '{{for(i=2; i<=NF; i++) print $1,$i}}' | stat_base -o -g -k > {output.skewness}
        """

# rseqc/%.read_distribution.txt: STAR/%.STAR/Aligned.sortedByCoord.out.bam $(RSEQC_REF_BED)
# 	mkdir -p `dirname $@`
# 	read_distribution.py  -i $< -r $^2 > $@

#:
#: @summary: Measure the read coverage of one sample along the housekeeping genes, from 5' to 3'
#: @tags: qc
#: Coverage that falls towards the 5' end is a sign of degraded RNA. The plot is also saved as PDF, not
#: tracked by Snakemake.
#:
rule gene_body_coverage:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam = "aligned/{path}.bam",
        #: Index of the alignments.
        bai = "aligned/{path}.bam.bai",
        #: Transcripts of the housekeeping genes, from RSeQC; gzipped BED with 12 columns.
        house_keepers = GENCODE_DIR + "/rseqc.HouseKeepingGenes.bed.gz"
    output:
        #: Coverage at each percentile of the gene length; tab-separated, a header and one row for the sample.
        text = "rseqc/{path}.geneBodyCoverage.txt",
        #: R script that draws the coverage plot.
        rscript = "rseqc/{path}.geneBodyCoverage.r"
    shell:
        # RSeQC writes the sample name with "_" in place of "-" and other signs: put the real one back.
        r"""
        mkdir -p `dirname {output.text}`;
        geneBody_coverage.py -i {input.bam} -r <(zcat {input.house_keepers}) -o rseqc/{wildcards.path};
        sed -i '2s|^[^[:space:]]*|{wildcards.path}|' {output.text};
        """

#:
#: @summary: Count the reads of one sample in exons, introns and the regions around the genes
#: @tags: qc
#: A spliced read counts once for each aligned block (tag). Where regions overlap, coding exons come first,
#: then UTRs, introns and intergenic regions.
#:
rule get_read_distribution:
    input:
        #: Alignments of one sample, sorted by coordinate.
        bam = "aligned/{file}.bam",
        #: Annotated transcripts; BED with 12 columns.
        bed_ref = RSEQC_REF_BED
    output:
        #: Size of each region, its number of tags and tags per kilobase; text table after three lines of totals.
        distribution="rseqc/{file}.read_distribution.txt"
    shell:
        """
        mkdir -p `dirname {output}`;
        read_distribution.py  -i {input.bam} -r {input.bed_ref} > {output}
        """

#:
#: @summary: Make a table of the tags per kilobase in each genomic region, for all samples
#: @tags: qc, report
#:
rule read_distribution_matrix:
    input:
        #: Tags in each region, one file per sample.
        distribution=expand("rseqc/{samples}.read_distribution.txt",  samples = SAMPLES)
    output:
        #: Tags per kilobase, samples by regions; tab-separated, with header.
        matrix="rseqc/ALL.read_distribution.tagskb_matrix"
    shell:
        r"""
        matrix_reduce 'rseqc/*.read_distribution.txt' -l '{input.distribution}' | fasta2tab \
        | perl -lne 's/\s+/\t/g; print if !m/===/ and !m/\tGroup\t/ and !m/\tTotal\t/' \
        | cut -f 1,2,5 | tab2matrix -r sample > {output.matrix}
        """

#:
#: @summary: List the tags per kilobase in each genomic region, also divided by the tags of the sample
#: @tags: qc, report, normalization
#: The normalised value can be compared between samples with different numbers of reads.
#:
rule norm_read_distribution_matrix:
    input:
        #: Tags in each region, one file per sample.
        distribution=expand("rseqc/{samples}.read_distribution.txt",  samples = SAMPLES)
    output:
        #: One row per sample and region; tab-separated, no header.
        #: Columns: sample, region, tags_per_kb, tags_per_kb_norm
        table="rseqc/ALL.read_distribution.tagskb_tab_norm"
    shell:
        r"""
        matrix_reduce 'rseqc/*.read_distribution.txt' -l '{input.distribution}' | fasta2tab \
        | perl -lne 'BEGIN{{$,="\t"}} s/\s+/\t/g; @F=split("\t",$_); $T=$F[3] if m/\tTotal\tTags\t/; print $F[0],$F[1],$F[4],$F[4]/$T if !m/===/ and !m/\tGroup\t/ and !m/\tTotal\t/' > {output.table}
        """
