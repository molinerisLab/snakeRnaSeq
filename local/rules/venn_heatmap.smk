#: @module: Comparison of the genes that change in several contrasts, as table and Venn diagram, and heatmap of the
#: most variable genes. The contrasts come from the results of DGE.smk.


def venn_contrasts(wildcards=None):
    """Contrasts to compare: VENN_CONTRASTS, or all those of DGE: LIMMA_CONTRASTS."""
    names = config["VENN_CONTRASTS"] or list(dge_contrasts())
    unknown = [name for name in names if name not in dge_contrasts()]
    if unknown:
        raise WorkflowError(
            f"VENN_CONTRASTS in config.yaml has names that are not in DGE: LIMMA_CONTRASTS: {', '.join(unknown)}"
        )
    return names


def venn_diagram_contrasts(wildcards=None):
    """The same contrasts, for the diagram: limma draws from 2 to 5 sets."""
    names = venn_contrasts()
    if not 2 <= len(names) <= 5:
        raise WorkflowError(
            f"A Venn diagram needs from 2 to 5 contrasts, not {len(names)}: choose them in config.yaml, VENN_CONTRASTS"
        )
    return names


# -------------------------
#  Venn comparison - genes

# tool_comparison.%.venn_in.gz: limma.toptable_clean_cut.%.gz edger.toptable_clean_cut.%.gz deseq2.toptable_clean_cut.%.gz
# 	(for i in limma edger deseq2; do bawk -v t=$$i '{print $$GeneID, t, "1"}' $$i.toptable_clean_cut.$*.gz; done) | tab2matrix -e 0 | gzip > $@

#:
#: @summary: List the genes that go up in one contrast
#: @tags: expression, conversion
#:
rule venn_prep_up:
    input:
        #: Results of all the contrasts, with the significant genes marked and header.
        table=f"DGE/{config['DGE']['DGE_TOOL']}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz"
    output:
        #: One row per tested gene, no header; up is 1 if the gene goes up, 0 if not. Gzipped, tab-separated.
        #: Columns: GeneID, contrast and _up, up
        genes=temp("DGE/gene_comparison.{contrast}_up.venn_in.gz")
    shell:"""
        bawk -v contrast={wildcards.contrast} '$contrast == contrast {{print $GeneID, contrast "_up", ($significance == 1)}}' {input.table} \
        | gzip > {output.genes}
        """

#:
#: @summary: List the genes that go down in one contrast
#: @tags: expression, conversion
#:
rule venn_prep_down:
    input:
        #: Results of all the contrasts, with the significant genes marked and header.
        table=f"DGE/{config['DGE']['DGE_TOOL']}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz"
    output:
        #: One row per tested gene, no header; down is 1 if the gene goes down, 0 if not. Gzipped, tab-separated.
        #: Columns: GeneID, contrast and _down, down
        genes=temp("DGE/gene_comparison.{contrast}_down.venn_in.gz")
    shell:"""
        bawk -v contrast={wildcards.contrast} '$contrast == contrast {{print $GeneID, contrast "_down", ($significance == -1)}}' {input.table} \
        | gzip > {output.genes}
        """


#:
#: @summary: Make a table of the genes that go up and down in the contrasts to compare
#: @tags: expression
#: Compares the contrasts in VENN_CONTRASTS, or all of them if it is empty.
#:
rule venn_input:
    input:
        #: Genes that go up or down in each contrast.
        genes=lambda wildcards: expand("DGE/gene_comparison.{contrast}_{dge}.venn_in.gz", contrast=venn_contrasts(), dge=["up", "down"])
    output:
        #: One row per gene: 1 if it is in the set, 0 if not; gzipped, tab-separated, with header.
        #: Columns: GeneID, and two per contrast, _down and _up
        matrix="DGE/gene_comparison.venn_in.gz"
    shell:"""
        zcat {input.genes} | tab2matrix -r GeneID -e 0 | gzip > {output.matrix}
        """

#:
#: @summary: Make a matrix with the direction of each gene in each contrast
#: @tags: expression
#:
rule venn_genes_prep:
    input:
        #: Results of all the contrasts, with the significant genes marked.
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.gz"
    output:
        #: 1 (up), -1 (down) or 0 (not significant); gzipped, tab-separated, with header.
        #: Columns: GeneID, and one per contrast
        matrix="{path}.toptable_clean.ALL_contrast.mark_seqc.matrix.gz"
    shell:"""
        bawk '{{print $GeneID, $contrast, $significance}}' {input.table} | tab2matrix -r GeneID -e 0 | gzip > {output.matrix}
    """

#:
#: @summary: Draw the Venn diagram of the genes that change in the contrasts to compare
#: @tags: expression, visualization
#: Compares the contrasts in VENN_CONTRASTS, or all of them if it is empty; they must be from 2 to 5. Each area
#: has two numbers: the genes that go up and those that go down in exactly those contrasts.
#:
rule venn_pdf:
    input:
        #: Direction of each gene in each contrast.
        matrix=f"DGE/{config['DGE']['DGE_TOOL']}.toptable_clean.ALL_contrast.mark_seqc.matrix.gz"
    output:
        #: Venn diagram; PDF.
        pdf="DGE/gene_comparison.venn.pdf"
    params:
        contrasts=lambda wildcards: ", ".join(f'"{name}"' for name in venn_diagram_contrasts())
    conda:
        "transcript_env.yaml"
    shell: r"""
        Rscript -e '
        library(limma)
        x <- read.delim("{input.matrix}", row.names=1, check.names=FALSE)
        pdf("{output.pdf}", width=9, height=9)
        vennDiagram(as.matrix(x[, c({params.contrasts})]), include=c("up", "down"), counts.col=c("red3", "blue3"), cex=c(1.2, 1, 0.8))
        dev.off()'
    """


# ####################### HEATMAP CONTRASTI ######################
# ##################### heatmap_DGE_deseq2/ #####################

#:
#: @summary: Draw the heatmap of the most variable genes, with samples and genes clustered
#: @tags: expression, visualization
#: Takes the HEATMAP N_TOP genes with the highest median absolute deviation of log2(CPM + 1). This measure leaves
#: out genes that change in less than half of the samples. Colours show the values scaled by gene, and the
#: clustering uses the correlation. With more than 100 genes their names are not written.
#:
rule heatmap:
    input:
        #: CPM of the expressed genes after TMM, not in log.
        gep="GEP.count.exp_filter.tmm.gz",
        #: Sample sheet; the first column is named sample.
        metadata="metadata.txt"
    output:
        #: Heatmap; the bars above it show the columns of the sample sheet in HEATMAP COLUMNS. PDF.
        pdf=f"heatmap.top{config['HEATMAP']['N_TOP']}.pdf",
        #: The same heatmap as pheatmap object, with the clusters of the genes; RDS.
        rds=f"heatmap.top{config['HEATMAP']['N_TOP']}.Rds"
    params:
        sets=config["HEATMAP"]["COLUMNS"],
        n_top=config["HEATMAP"]["N_TOP"],
        color_set=config["HEATMAP"]["COLORS"] or "",
        clusters=config["HEATMAP"]["CLUSTERS"] or "",
        names="-n" if int(config["HEATMAP"]["N_TOP"]) <= 100 else ""
    shell:"""
        heatmap {input.gep} -a {input.metadata} -C {params.sets} -c 12 -s -d correlation {params.color_set} --pdf -e 16 -w 12 {params.clusters} -N {params.n_top} {params.names} -R {output.rds} {output.pdf}
    """


#/home/reference_data/bioinfotree/local/bin//heatmap

# heatmap_DGE_deseq2/deseq2_dds_rlog.txt: deseq2.RData
# 	r -e 'suppressMessages(library("DESeq2")); load("$<"); rld = rlog(dds, blind=FALSE); y = rld@assays$$data@listData; y = matrix(unlist(y),ncol=length(dimnames(dds@assays$$data@listData$$counts)[[2]])); colnames(y)=dimnames(dds@assays$$data@listData$$counts)[[2]]; rownames(y)=dimnames(dds@assays$$data@listData$$counts)[[1]]; write.table(y, "$@", sep="\t")'

# heatmap_DGE_deseq2/ctrl_rlog.txt: deseq2.toptable_clean_cut.contrast.CTRL_vs_onlyF.cut_seqc_both.header_added.xls heatmap_DGE_deseq2/deseq2_dds_rlog.txt
# 	r -e 'y = read.delim("$^2", header=TRUE); require(gdata); list = read.xls("$<"); list = as.character(list[,1]); index = sort(match(list, rownames(y))); ctrl = y[index,]; write.table(ctrl, "$@", sep="\t")'

# heatmap_DGE_deseq2/adenoca_rlog.txt: deseq2.toptable_clean_cut.contrast.adenoCA_vs_onlyF.cut_seqc_both.header_added.xls heatmap_DGE_deseq2/deseq2_dds_rlog.txt
# 	r -e 'y = read.delim("$^2", header=TRUE); require(gdata); list = read.xls("$<"); list = as.character(list[,1]); index = sort(match(list, rownames(y))); adenoca = y[index,]; write.table(adenoca, "$@", sep="\t")'

# heatmap_DGE_deseq2/igg4_rlog.txt: deseq2.toptable_clean_cut.contrast.IgG4_vs_onlyF.cut_seqc_both.header_added.xls heatmap_DGE_deseq2/deseq2_dds_rlog.txt
# 	r -e 'y = read.delim("$^2", header=TRUE); require(gdata); list = read.xls("$<"); list = as.character(list[,1]); index = sort(match(list, rownames(y))); igg4 = y[index,]; write.table(igg4, "$@", sep="\t")'

# heatmap_DGE_deseq2/metadata_to_heatmap.txt: metadata_clean.txt 
# 	cat $< | cut -f2- > $@

# heatmap_DGE_deseq2/%_rlog.png: heatmap_DGE_deseq2/%_rlog.txt heatmap_DGE_deseq2/metadata_to_heatmap.txt ../../local/src/heatmap.R
# 	$^3 -C coculture_method,condition_vs_onlyF,FBL_group,library $< $^2 $@

# heatmap_DGE_deseq2/%_rlog_dend.png: heatmap_DGE_deseq2/%_rlog.txt heatmap_DGE_deseq2/metadata_to_heatmap.txt ../../local/src/heatmap.R
# 	$^3 -C coculture_method,condition_vs_onlyF,FBL_group,library --cluster 12 $< $^2 $@

# heatmap_DGE_deseq2/%_rlog_dend_row.png: heatmap_DGE_deseq2/%_rlog.txt heatmap_DGE_deseq2/metadata_to_heatmap.txt ../../local/src/heatmap.R
# 	$^3 -C coculture_method,condition_vs_onlyF,FBL_group,library --cluster 1 $< $^2 $@
