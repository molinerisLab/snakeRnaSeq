# Assay-scoped expression summaries for the shared DGE pipeline.

rule dge_cpm:
    input:
        counts="DGE/{assay}/GEP.count.gz"
    output:
        cpm="DGE/{assay}/GEP.count.cpm.gz"
    wildcard_constraints:
        assay="transcriptome|metagenome"
    shell:
        r"""
        Rscript --vanilla -e '
            x <- read.delim(gzfile("{input.counts}", "rt"),
                            row.names=1, check.names=FALSE)
            x <- as.matrix(x)
            storage.mode(x) <- "numeric"
            stopifnot(all(is.finite(x)), all(x >= 0),
                      all(colSums(x) > 0))
            v <- edgeR::cpm(x)
            con <- gzfile("{output.cpm}", "wt")
            write.table(data.frame(Geneid=rownames(v), v, check.names=FALSE),
                        file=con, sep="\t", quote=FALSE, row.names=FALSE)
            close(con)
        '
        """

rule dge_expressed_genes:
    input:
        cpm="DGE/{assay}/GEP.count.cpm.gz"
    output:
        keep="DGE/{assay}/GEP.count.cpm.expressed_genes"
    params:
        min_cpm=config["DGE"]["EXPRESSED_GENES_MIN_CPM"],
        min_samples=config["DGE"]["MIN_NUM_OF_EXPRESSED_SAMPLE"]
    shell:
        r"""
        zcat {input.cpm:q} | matrix2tab \
          | bawk '$3>{params.min_cpm} {{print $1}}' \
          | symbol_count \
          | bawk '$2>={params.min_samples}' > {output.keep:q}
        """

rule dge_filter_counts:
    input:
        counts="DGE/{assay}/GEP.count.gz",
        keep="DGE/{assay}/GEP.count.cpm.expressed_genes"
    output:
        filtered="DGE/{assay}/GEP.count.exp_filter.gz"
    shell:
        r"""
        zcat {input.counts:q} \
          | filter_1col --header 1 1 <(cut -f 1 {input.keep:q}) \
          | gzip > {output.filtered:q}
        """

rule dge_ltmm:
    input:
        counts="DGE/{assay}/GEP.count.exp_filter.gz"
    output:
        matrix="DGE/{assay}/GEP.count.exp_filter.ltmm.gz",
        factors="DGE/{assay}/GEP.count.exp_filter.ltmm.factors.tsv"
    shell:
        r"""
        Rscript --vanilla -e '
            x <- read.delim(gzfile("{input.counts}", "rt"),
                            row.names=1, check.names=FALSE)
            x <- as.matrix(x)
            storage.mode(x) <- "numeric"
            stopifnot(nrow(x) > 0, all(is.finite(x)), all(x >= 0),
                      all(colSums(x) > 0))
            d <- edgeR::DGEList(counts=x)
            d <- edgeR::calcNormFactors(d, method="TMM")
            v <- edgeR::cpm(d, normalized.lib.sizes=TRUE, log=TRUE)
            con <- gzfile("{output.matrix}", "wt")
            write.table(data.frame(Geneid=rownames(v), v, check.names=FALSE),
                        file=con, sep="\t", quote=FALSE, row.names=FALSE)
            close(con)
            write.table(d$samples, file="{output.factors}",
                        sep="\t", quote=FALSE, col.names=NA)
        '
        """

rule dge_count_metadata:
    input:
        matrix="DGE/{assay}/GEP.count.exp_filter.ltmm.gz",
        metadata="DGE/{assay}/metadata.tsv"
    output:
        long="DGE/{assay}/GEP.count.exp_filter.ltmm.metadata.gz"
    shell:
        r"""
        (echo -e 'GeneID\tsample\texp'; zcat {input.matrix:q} | matrix2tab) \
          | translate -a {input.metadata:q} 2 \
          | gzip > {output.long:q}
        """

rule dge_expression_add:
    input:
        long="DGE/{assay}/GEP.count.exp_filter.ltmm.metadata.gz"
    output:
        summary="DGE/{assay}/GEP.count.exp_filter.ltmm.metadata.exp_genes_condition.gz"
    shell:
        r"""
        bawk '{{print $condition ";" $GeneID, $exp}}' {input.long:q} \
          | unhead | bsort -k1,1 \
          | stat_base -g -a -m -l \
          | tr ';' '\t' | gzip > {output.summary:q}
        """



rule dge_matrix_exp_condition:
    input:
        summary="DGE/{assay}/GEP.count.exp_filter.ltmm.metadata.exp_genes_condition.gz"
    output:
        matrix="DGE/{assay}/GEP.count.exp_filter.ltmm.metadata.exp_genes_condition.matrix.gz"
    shell:
        r"""
        zcat {input.summary:q} \
          | awk -F '\t' -v OFS='\t' '
              NF < 3 {{
                  print "Malformed summary at line " NR > "/dev/stderr"
                  exit 1
              }}
              {{
                  print $2, $1, $3
              }}
            ' \
          | tab2matrix -r GeneID \
          | gzip > {output.matrix:q}
        """


