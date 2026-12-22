#: @module: Differential gene expression run from inside a folder of the dataset, for example dataset/v1/DGE, with
#: contrasts and limits of its own. Uses the rules of DGE.smk and utils.smk on the counts of the dataset.
#: Each folder needs a link to this file, named Snakefile, and its own config.yaml with the blocks DGE and
#: MARK_SEQC; without it, the config of the dataset is used.
#: The tables of the dataset must exist: ask for them from the dataset folder first.

import os

if os.path.exists("config.yaml"):
    configfile: "config.yaml"
else:
    configfile: "../config.yaml"

if os.path.exists("Snakefile_versioned.sk"):
    include: "Snakefile_versioned.sk"

# Path of the results without the final part of the name.
DGE_TABLE = config["DGE"]["DGE_TOOL"] + ".toptable_clean.ALL_contrast.mark_seqc"


#:
#: @summary: Request the table of the differential expression in all the contrasts
#: @tags: target, expression
#:
rule all_DGE:
    input:
        #: Results of all the contrasts, with the expression by condition; gzipped, tab-separated, with header.
        table=DGE_TABLE + ".exp_in_condition.header_added.gz"


include: "../../../local/rules/utils.smk"

module dge:
    snakefile: "../../../local/rules/DGE.smk"
    config: config

use rule * from dge exclude ALL_DGE


# The rules below only change where the tables of the dataset are: one folder up.

use rule get_eset from dge with:
    input:
        gep="../GEP.count.gz",
        metadata="../metadata.txt"

use rule max_exp_in_cond from dge with:
    input:
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz",
        gep="../GEP.count.exp_filter.ltmm.lfpkm.metadata.max_exp_in_condition.gz"

use rule exp_in_cond from dge with:
    input:
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.header_added.gz",
        gep="../GEP.count.exp_filter.ltmm.metadata.exp_genes_condition.matrix.gz"

use rule filter_genes from dge with:
    input:
        deg_out="{path}.toptable_clean.ALL_contrast.mark_seqc.{expression}.header_added.gz",
        gep="../GEP.{analysis}.gz"


# Names of the columns for bawk, which looks for them in the Snakefile of the folder.
"""
.META: *.toptable_clean.ALL_contrast.*mark_seqc.*gz
	1	contrast
	2	GeneID
	3	logFC
	4	Pvalue
	5	Pvalue_adj
	6	significance

.META: *.toptable_clean.ALL_contrast.*gz
	1	contrast
	2	GeneID
	3	logFC
	4	Pvalue
	5	Pvalue_adj

.META: *.toptable_clean*.gz
	1	GeneID
	2	logFC
	3	Pvalue
	4	Pvalue_adj

"""
