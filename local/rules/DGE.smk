#: @module: Differential gene expression between conditions with limma, edgeR or DESeq2, for the contrasts
#: set in DGE: LIMMA_CONTRASTS. DGE_TOOL chooses the tool. Results go in the folder DGE.

import re

# Contrasts of the config: name -> formula. None when the dataset has no contrasts.
DGE_CONTRASTS = config["DGE"]["LIMMA_CONTRASTS"] or {}


def dge_contrasts(wildcards=None):
    """Contrasts of the config, or an error that says how to write them."""
    if not isinstance(DGE_CONTRASTS, dict) or not DGE_CONTRASTS:
        raise WorkflowError(
            "No contrasts to test. Write them in config.yaml under DGE: LIMMA_CONTRASTS, "
            'one per line, as   name: "contrast"   for example   KO_vs_WT: "KO-WT"'
        )
    return DGE_CONTRASTS


# Folder of the results, for example DGE/; empty when Snakemake runs inside it (Snakefile_DGE.smk).
DGE_FOLDER = "(.+/)?"


#:
#: @summary: Request the table of the differential expression in all the contrasts, as Excel
#: @tags: target, expression
#:
rule ALL_DGE:
    input:
        #: Results of all the contrasts, with header; Excel.
        table=f"DGE/{config['DGE']['DGE_TOOL']}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz.xlsx"


#:
#: @summary: Join the counts and the metadata of the samples in one R object
#: @tags: expression, conversion
#: Uses the samples of the sample sheet and stops if one has no counts. Needs at least 3 samples. In sample
#: names R replaces "-" with "." and adds "X" before a number.
#:
rule get_eset:
    input:
        #: Raw counts of all the genes.
        gep="GEP.count.gz",
        #: Sample sheet; the first column is named sample.
        metadata="metadata.txt"
    output:
        #: Counts and metadata; ExpressionSet in RData format.
        eset="{folder}eset.rda"
    wildcard_constraints:
        folder=DGE_FOLDER
    conda:
        "transcript_env.yaml"
    shell:"""
        counts_table2eset {input.gep} {input.metadata} > {output.eset}
    """

#:
#: @summary: Test all the contrasts for differential expression
#: @tags: expression, normalization
#: limma (voom with quality weights) and edgeR (quasi-likelihood F test) test the genes above
#: EXPRESSED_GENES_MIN_CPM in at least MIN_NUM_OF_EXPRESSED_SAMPLE samples, after TMM normalisation. DESeq2
#: (Wald test, shrunken log fold changes) ignores these two settings and uses its own filter.
#: LIMMA_DESIGN_FORMULA sets the design. LIMMA_FACTORS combines two columns of the sample sheet instead, as
#: -f "genotype treatment"; it needs limma and replaces the formula.
#: Assumes that most genes do not change between conditions.
#: Two extra files, not tracked by Snakemake, go in the dataset folder: edgeR saves the plot of the dispersion
#: (eset.plotBVC.pdf), limma the log2 CPM of voom (voom.log.expression.values.txt).
#:
rule get_rdata:
    input:
        #: Counts and metadata of the samples.
        eset="{folder}eset.rda"
    output:
        #: Fitted model and one table of results per contrast (top.list); RData.
        rdata="{folder}" + config["DGE"]["DGE_TOOL"] + ".RData"
    wildcard_constraints:
        folder=DGE_FOLDER
    params:
        dge_tool=config["DGE"]["DGE_TOOL"],
        min_cpm=config["DGE"]["EXPRESSED_GENES_MIN_CPM"],
        min_samples=config["DGE"]["MIN_NUM_OF_EXPRESSED_SAMPLE"],
        factors=config["DGE"]["LIMMA_FACTORS"] or "",
        # With -f the script takes no formula.
        formula=[] if (config["DGE"]["LIMMA_FACTORS"] or "").strip() else [config["DGE"]["LIMMA_DESIGN_FORMULA"]],
        contrasts=lambda wildcards: list(dge_contrasts().values())
    conda:
        "transcript_env.yaml"
    shell:"""
        eset2toptable -t {params.dge_tool} -l {params.min_cpm} -n {params.min_samples} {params.factors} {input.eset} {params.formula:q} {params.contrasts:q} > {output.rdata}
    """

#:
#: @summary: Write the results of one contrast as a table
#: @tags: expression, conversion
#:
rule run_DGE:
    input:
        #: Results of all the contrasts.
        rdata="{folder}" + config["DGE"]["DGE_TOOL"] + ".RData"
    output:
        #: One row per tested gene, by increasing p-value, no header; gzipped, tab-separated.
        #: Columns: GeneID, logFC, Pvalue, Pvalue_adj
        table="{folder}" + config["DGE"]["DGE_TOOL"] + ".toptable_clean.contrast_{contrast}.gz"
    wildcard_constraints:
        folder=DGE_FOLDER,
        # Only the names in the config.
        contrast="|".join(re.escape(name) for name in DGE_CONTRASTS) or "no_contrasts"
    params:
        contrast=lambda wildcards: dge_contrasts()[wildcards.contrast],
        dge_tool=config["DGE"]["DGE_TOOL"]
    conda:
        "transcript_env.yaml"
    shell: r"""
        Rscript -e '
        load("{input.rdata}")
        columns <- list(limma=c("logFC", "P.Value", "adj.P.Val"), edger=c("logFC", "PValue", "FDR"), deseq2=c("log2FoldChange", "pvalue", "padj"))
        x <- top.list[["{params.contrast}"]]
        if (is.null(x)) stop("{input.rdata} has no contrast {params.contrast}: delete it to test the contrasts again")
        write.table(x[, columns[["{params.dge_tool}"]]], gzfile("{output.table}"), sep="\t", row.names=T, col.names=F, quote=F)'
    """

#:
#: @summary: Join the results of all the contrasts in one table
#: @tags: expression
#:
rule all_contrasts:
    input:
        #: Results of each contrast.
        tables=lambda wildcards: expand("{path}.toptable_clean.contrast_{contrast}.gz",
            path=wildcards.path,
            contrast=dge_contrasts())
    output:
        #: One row per contrast and gene, no header; gzipped, tab-separated.
        #: Columns: contrast, GeneID, logFC, Pvalue, Pvalue_adj
        table="{path}.toptable_clean.ALL_contrast.gz"
    params:
        contrast=lambda wildcards: list(dge_contrasts())
    conda:
        "transcript_env.yaml"
    shell:"""
        for i in {params.contrast:q}; do
            zcat {wildcards.path}.toptable_clean.contrast_$i.gz | append_each_row -B $i;
        done | gzip > {output.table}
        """

# The columns of these tables are named for bawk by the .META blocks in the Snakefile.
#:
#: @summary: Mark the genes that change significantly in each contrast
#: @tags: expression
#: A gene is significant when it passes the three limits of MARK_SEQC: absolute log2 fold change above LOGFC,
#: p-value below PVALUE and adjusted p-value below PVALUE_ADJ.
#:
rule mark_seqc:
    input:
        #: Results of all the contrasts.
        table="{path}.toptable_clean.ALL_contrast.gz"
    output:
        #: One row per contrast and gene, no header; significance is 1 (up), -1 (down) or 0. Gzipped,
        #: tab-separated.
        #: Columns: contrast, GeneID, logFC, Pvalue, Pvalue_adj, significance
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.gz"
    params:
        logfc=config["MARK_SEQC"]["LOGFC"],
        pvalue=config["MARK_SEQC"]["PVALUE"],
        p_adj=config["MARK_SEQC"]["PVALUE_ADJ"]
    shell:"""
        bawk '{{M=0; \
            if($Pvalue_adj!="NA" && sqrt($logFC*$logFC)>{params.logfc} && $Pvalue+0<{params.pvalue} && $Pvalue_adj+0<{params.p_adj}) \
            {{ \
                if($logFC>0) {{M=1}}else{{M=-1}}\
            }} \
            print $0,M \
        }}' {input.table} | gzip > {output.table}
    """

#:
#: @summary: Add to the results the condition where each gene is most expressed
#: @tags: expression
#: Leaves out the genes without an adjusted p-value.
#:
rule max_exp_in_cond:
    input:
        #: Results of all the contrasts, with header.
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz",
        #: Condition with the highest mean expression of each gene, and its log2 FPKM.
        gep="GEP.count.exp_filter.ltmm.lfpkm.metadata.max_exp_in_condition.gz"
    output:
        #: One row per contrast and gene; the two new columns are NA for genes not in the expression table.
        #: Gzipped, tab-separated.
        #: Columns: contrast, GeneID, best_condition, exp, logFC, Pvalue, Pvalue_adj, significance
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.max_exp_in_condition.header_added.gz"
    shell:"""
        bawk '$Pvalue_adj!="NA"' {input.deg_out} \
        | translate -a -v -e NA <(printf 'GeneID\\tbest_condition\\texp\\n'; zcat {input.gep}) 2 | gzip > {output.table}
    """

#:
#: @summary: Add to the results the mean expression of each gene in each condition
#: @tags: expression
#: Leaves out the genes without an adjusted p-value.
#:
rule exp_in_cond:
    input:
        #: Results of all the contrasts, with header.
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz",
        #: Mean log2 CPM of each gene in each condition.
        gep="GEP.count.exp_filter.ltmm.metadata.exp_genes_condition.matrix.gz"
    output:
        #: One row per contrast and gene; the new columns are NA for genes not in the expression table. Gzipped,
        #: tab-separated.
        #: Columns: contrast, GeneID, one per condition, logFC, Pvalue, Pvalue_adj, significance
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.exp_in_condition.header_added.gz"
    shell:"""
        bawk '$Pvalue_adj!="NA"' {input.deg_out} | translate -a -v -e NA <(zcat {input.gep}) 2 | gzip > {output.table}
    """

#:
#: @summary: Add to the results the expression of each gene in each sample
#: @tags: expression
#: The name of the output chooses the expression matrix, for example count.exp_filter.ltmm. Keeps all the
#: genes.
#:
rule filter_genes:
    input:
        #: Results of all the contrasts, with the expression by condition.
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.{expression}.header_added.gz",
        #: Expression matrix, genes by samples.
        gep="GEP.{analysis}.gz"
    output:
        #: The input table and one more column per sample, NA for genes not in the matrix; gzipped,
        #: tab-separated, with header.
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.{expression}.header_added.{analysis}.gz"
    shell:"""
        zcat {input.deg_out} | translate -a -r -v -e NA <(zcat {input.gep} | sed s/Geneid/GeneID/) 2 | gzip > {output.table}
    """

#:
#: @summary: Keep the genes that change significantly in at least one contrast
#: @tags: expression
#: Keeps the rows of these genes in all the contrasts, also where they are not significant.
#:
rule filter_significant_genes:
    input:
        #: Results of all the contrasts, with the expression by condition.
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.exp_in_condition.header_added.gz",
        #: Results of all the contrasts, with the significant genes marked.
        significance="{path}.toptable_clean.ALL_contrast.mark_seqc.gz"
    output:
        #: Same columns as the table with the expression by condition; gzipped, tab-separated, with header.
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.exp_in_condition.header_added.signif.gz"
    shell:"""
        zcat {input.deg_out} | filter_1col --header 1 2 <(bawk '$significance!=0 {{print $GeneID}}' {input.significance}) | gzip > {output.table}
    """

#:
#: @summary: Count the genes that go down, do not change and go up in each contrast
#: @tags: expression, counting
#:
rule DEG_count_matrix:
    input:
        #: Results of all the contrasts, with the significant genes marked.
        table="{path}.toptable_clean.ALL_contrast.mark_seqc.gz"
    output:
        #: Number of genes; tab-separated, with header.
        #: Columns: contrast, -1 (down), 0 (not significant), 1 (up)
        matrix="{path}.toptable_clean.ALL_contrast.mark_seqc.DEG_count_matrix"
    shell:"""
        bawk '{{print $contrast,$significance}}' {input.table} | symbol_count | tab2matrix -r contrast -e 0 > {output.matrix}
    """
