#: @module: Metagenomics: looks for microorganisms among the reads that do not map on the host genome, with Kraken2
#: and Bracken, or with Kaiju and MetaPhlAn, and checks the reads of a chosen taxon on its genome.

import os

MATES = ["R1", "R2"] if config["LAYOUT"] == "PAIRED" else ["R1"]
USE_K2_DAEMON = config.get("USE_K2_DAEMON", False)


def taxids_to_remove():
    """Taxonomy IDs under CONTAMINANT_INFO, in the taxonomy of kraken_db_pass1."""
    info = config.get("CONTAMINANT_INFO") or {}
    taxids = [str(int(taxid)) for key in ("humanID", "contaminant") for taxid in info.get(key) or []]
    if "0" in taxids:
        logger.warning(
            "[metagenome] CONTAMINANT_INFO has the taxid 0: the reads that the first Kraken2 run does not classify "
            "are removed too, with the species that only kraken_db has."
        )
    return taxids


def standard_database_reads(wildcards):
    """Reads of the second Kraken2 run, if its database is not the one of the first run."""
    if config["kraken_db"] == config["kraken_db_pass1"]:
        raise WorkflowError("kraken_db and kraken_db_pass1 are the same database: there is nothing to compare.")
    return [f"fastq/fastq_taxid_depleted/{wildcards.sample}_{mate}.fastq.gz" for mate in MATES]


##############################################################################
## 1. TARGETS
##############################################################################

#:
#: @summary: Classify the unmapped reads with the first Kraken2 run
#: @tags: unmapped reads, target
#:
rule all_kraken:
    input:
        #: Reads of each taxon, one report per sample; tab-separated, no header.
        reports=expand("kreports/{sample}.k2report", sample=SAMPLES),
        #: Taxon of each read, one file per sample; tab-separated, no header.
        reads=expand("koutputs/{sample}.kraken2", sample=SAMPLES)

#:
#: @summary: Estimate the species of the first Kraken2 run, with the human reads
#: @tags: unmapped reads, target
#:
rule all_bracken:
    input:
        #: Reports with the reads moved to species; tab-separated, no header.
        reports=expand("breports/{sample}.breport", sample=SAMPLES),
        #: Species with their reads and fractions; tab-separated, with header.
        species=expand("boutputs/{sample}.braken", sample=SAMPLES)

#:
#: @summary: Remove the human and contaminant reads from the unmapped ones
#: @tags: unmapped reads, target
#:
rule all_extract_h_reads:
    input:
        #: Unmapped reads without the human and contaminant ones; gzipped FASTQ.
        reads=expand("fastq/fastq_taxid_depleted/{sample}_{mate}.fastq.gz", sample=SAMPLES, mate=MATES)

#:
#: @summary: Classify the unmapped reads that are not human with the second Kraken2 run
#: @tags: unmapped reads, target
#:
rule all_filter_kraken:
    input:
        #: Reads of each taxon, one report per sample; tab-separated, no header.
        reports=expand("kreports_filtered/{sample}.k2report", sample=SAMPLES),
        #: Taxon of each read, one file per sample; tab-separated, no header.
        reads=expand("koutput_filtered/{sample}.kraken2", sample=SAMPLES)

#:
#: @summary: Collect the reads that neither Kraken2 run classifies
#: @tags: unmapped reads, target
#: They are deleted at the end of the run if SAVE_UNCLASSIFIED is false.
#:
rule all_fastq_unclassified:
    input:
        #: Reads without a taxon in the second Kraken2 run; gzipped FASTQ.
        reads=expand("fastq/unclassified/{sample}_unclassified_{mate}.fastq.gz", sample=SAMPLES, mate=MATES)

#:
#: @summary: Estimate the species of each sample from the second Kraken2 run
#: @tags: unmapped reads, target
#:
rule all_filbracken:
    input:
        #: Reports with the reads moved to species; tab-separated, no header.
        reports=expand("breports_filtered/{sample}.breport", sample=SAMPLES),
        #: Species with their reads and fractions; tab-separated, with header.
        species=expand("boutputs_filtered/{sample}.braken", sample=SAMPLES)

#:
#: @summary: Find the species that differ between the two groups set in feature_filter
#: @tags: unmapped reads, target
#:
rule all_differential_abundance:
    input:
        #: Species from the lowest p-value; tab-separated, with header.
        test="bracken_merged_abbundances.num.filtered.degw.txt",
        #: Fractions of the same species in each sample; tab-separated, with header.
        fractions="bracken_merged_abbundances.frac.filtered.txt"


##############################################################################
## 2. KRAKEN2 DAEMON
##############################################################################

# The daemon keeps the databases in memory between samples. It talks through fixed files in /tmp, so there can be only
# one per computer, and it hangs if two jobs use it together: each Kraken2 job then takes all the cores.

def kraken_threads(wildcards):
    if USE_K2_DAEMON and workflow.resource_settings.cores:
        return workflow.resource_settings.cores
    return config["CORES"]["kraken2"]


K2_MODE = ("--paired " if len(MATES) == 2 else "") + ("--use-daemon" if USE_K2_DAEMON else "")

# Before each job: stop if the daemon belongs to another run, else mark it as ours
K2_DAEMON_CHECK = r"""
        pid=$(cat /tmp/classify.pid 2>/dev/null || true)
        if [ ! -e .k2_daemon.running ] && [ -n "$pid" ] && ps -p "$pid" -o command= | grep -q classify; then
            echo "A Kraken2 daemon that this run did not start is already running (process $pid). If no other run" \
                "needs it, stop it with: k2 clean --stop-daemon" >&2
            exit 1
        fi
        touch .k2_daemon.running
        """ if USE_K2_DAEMON else ""

K2_DAEMON_STOP = """
        if [ -e .k2_daemon.running ]; then
            k2 clean --stop-daemon || true
            rm -f .k2_daemon.running
        fi
        """


def stop_k2_daemon():
    """Stop the daemon also when the run fails, or ends before the second Kraken2 run."""
    if workflow.is_main_process and os.path.exists(".k2_daemon.running"):
        shell(K2_DAEMON_STOP)


onsuccess:
    stop_k2_daemon()


onerror:
    stop_k2_daemon()


#:
#: @summary: Stop the Kraken2 daemon when all samples are classified, to free the memory
#: @tags: unmapped reads
#: Does nothing if USE_K2_DAEMON is false.
#:
rule k2_daemon_stop:
    input:
        #: Reports of the second Kraken2 run, of all samples; tab-separated, no header.
        kreports=expand("kreports_filtered/{sample}.k2report", sample=SAMPLES)
    output:
        #: Empty file that marks the end of the classification.
        done=temp(".k2_daemon_stopped.sentinel")
    shell:
        K2_DAEMON_STOP + """
        touch {output.done}
        """


##############################################################################
## 3. KRAKEN2 CLASSIFICATION
##############################################################################

#:
#: @summary: Classify the unmapped reads of one sample, to find the human and contaminant ones
#: @tags: unmapped reads
#: Uses the database kraken_db_pass1, that must have the human genome. With the default confidence of 0.85 a read is
#: human only if nearly all of it matches: the other human reads stay among the unclassified ones.
#: Without the daemon each job loads its own copy of the database in memory.
#:
rule kraken_pass1:
    input:
        #: Reads that do not map on the host genome, one file or two; gzipped FASTQ.
        reads=expand("fastq/unmapped/{{sample}}_unmapped_{mate}.fastq.gz", mate=MATES)
    output:
        #: Reads of each taxon, with the minimizers; tab-separated, no header.
        #: Columns: percentage, reads of the taxon and of those below, reads of the taxon, minimizers, distinct
        #: minimizers, rank, taxid, name
        report="kreports/{sample}.k2report",
        #: Taxon of each read or pair; tab-separated, no header.
        #: Columns: C or U, read, taxid, length, taxid of each k-mer
        out="koutputs/{sample}.kraken2"
    params:
        options=config.get("kraken_options_pass1", "--confidence 0.85 --minimum-base-quality 20"),
        mode=K2_MODE
    threads: kraken_threads
    shell:
        K2_DAEMON_CHECK + """
        : > {output.out}
        k2 classify --db {config[kraken_db_pass1]} {config[kraken_options]} {params.options} {params.mode} \
            --threads {threads} \
            --report-minimizer-data \
            --report {output.report} \
            --output {output.out} \
            {input.reads}
        """

#:
#: @summary: Remove the human and contaminant reads of one sample
#: @tags: unmapped reads
#: Removes the taxa in CONTAMINANT_INFO and all those below them. The reads that the first run does not classify are
#: kept: they can be of species that only the second database has.
#:
rule remove_taxid_reads:
    input:
        #: Taxon of each read in the first Kraken2 run; tab-separated, no header.
        kraken2_output="koutputs/{sample}.kraken2",
        #: Reads of each taxon in the first Kraken2 run; tab-separated, no header.
        kraken2_report="kreports/{sample}.k2report",
        #: Reads that do not map on the host genome, one file or two; gzipped FASTQ.
        reads=expand("fastq/unmapped/{{sample}}_unmapped_{mate}.fastq.gz", mate=MATES)
    output:
        #: The reads left, one file or two; gzipped FASTQ.
        reads=expand("fastq/fastq_taxid_depleted/{{sample}}_{mate}.fastq.gz", mate=MATES)
    params:
        taxids=taxids_to_remove(),
        reads_in=lambda wildcards, input: " ".join(f"-s{i} {f}" for i, f in enumerate(input.reads, 1)),
        reads_out=lambda wildcards, output: " ".join(
            f"{option} {f[:-3]}" for option, f in zip(("-o", "-o2"), output.reads)
        ),
        fastq=lambda wildcards, output: [f[:-3] for f in output.reads]
    shell:
        """
        # KrakenTools stops if there is no read
        if [ -z "{params.taxids}" ] || [ ! -s {input.kraken2_output} ]; then
            for mate in {input.reads}; do
                name=$(basename "$mate" | sed 's/_unmapped_\\(R[12].fastq.gz\\)$/_\\1/')
                cp "$mate" "fastq/fastq_taxid_depleted/$name"
            done
            exit 0
        fi

        extract_kraken_reads.py \
            -k {input.kraken2_output} \
            -r {input.kraken2_report} \
            -t {params.taxids} --include-children --exclude \
            {params.reads_in} {params.reads_out} --fastq-output
        gzip -f {params.fastq}
        """

#:
#: @summary: Classify the reads left of one sample with the main database
#: @tags: unmapped reads
#: Uses the database kraken_db, GTDB by default, that has only bacteria and archaea. Its taxids are not those of NCBI.
#: Without the daemon each job loads its own copy of the database in memory.
#:
rule kraken_pass2:
    input:
        #: Unmapped reads without the human and contaminant ones, one file or two; gzipped FASTQ.
        reads=expand("fastq/fastq_taxid_depleted/{{sample}}_{mate}.fastq.gz", mate=MATES)
    output:
        #: Reads of each taxon, with the minimizers; tab-separated, no header.
        #: Columns: percentage, reads of the taxon and of those below, reads of the taxon, minimizers, distinct
        #: minimizers, rank, taxid, name
        report="kreports_filtered/{sample}.k2report",
        #: Taxon of each read or pair; tab-separated, no header.
        #: Columns: C or U, read, taxid, length, taxid of each k-mer
        out="koutput_filtered/{sample}.kraken2",
        #: Reads without a taxon, one file or two, deleted at the end if SAVE_UNCLASSIFIED is false; gzipped FASTQ.
        unclassified=[
            path if config.get("SAVE_UNCLASSIFIED", False) else temp(path)
            for path in expand("fastq/unclassified/{{sample}}_unclassified_{mate}.fastq.gz", mate=MATES)
        ]
    params:
        mode=K2_MODE,
        # with paired reads Kraken2 writes _1 and _2 in place of #
        unclassified="fastq/unclassified/{sample}_unclassified" + ("#" if len(MATES) == 2 else "_1") + ".fastq"
    threads: kraken_threads
    shell:
        K2_DAEMON_CHECK + """
        raw=fastq/unclassified/{wildcards.sample}_unclassified
        for path in {output.out} ${{raw}}_1.fastq ${{raw}}_2.fastq; do : > $path; done

        k2 classify --db {config[kraken_db]} {config[kraken_options]} {params.mode} \
            --threads {threads} \
            --report-minimizer-data \
            --unclassified-out {params.unclassified} \
            --report {output.report} \
            --output {output.out} \
            {input.reads}

        mate=1
        for path in {output.unclassified}; do
            gzip -c ${{raw}}_$mate.fastq > $path
            mate=$((mate + 1))
        done
        rm ${{raw}}_1.fastq ${{raw}}_2.fastq
        """

#:
#: @summary: Classify the reads of the second Kraken2 run also with the database of the first run
#: @tags: unmapped reads
#: Only for the comparison of the two databases: same reads and same options, so the differences come from the
#: database. Does not use the Kraken2 daemon, and loads the database for each sample.
#:
rule kraken_standard:
    input:
        #: Unmapped reads without the human and contaminant ones, one file or two; gzipped FASTQ.
        reads=standard_database_reads
    output:
        #: Reads of each taxon, with the minimizers; tab-separated, no header.
        report="kreports_standard/{sample}.k2report"
    params:
        paired="--paired" if len(MATES) == 2 else ""
    threads: config["CORES"]["kraken2"]
    shell:
        """
        k2 classify --db {config[kraken_db_pass1]} {config[kraken_options]} {params.paired} \
            --threads {threads} \
            --report-minimizer-data \
            --report {output.report} \
            --output /dev/null \
            {input.reads}
        """


##############################################################################
## 4. BRACKEN, ABUNDANCE FILTERING AND STATISTICS
##############################################################################

# Bracken stops if no species has enough reads, as in a blank sample: its tables are then written without species, so
# that the other samples go on.
BRACKEN_COMMAND = """
        if [ -s {input.report} ] && bracken -d {params.db} -i {input.report} \
            -r {config[BRACKEN][braken_read_len]} -l {config[BRACKEN][braken_level]} \
            -t {config[BRACKEN][braken_min_reads]} \
            -o {output.out} -w {output.report} > {log} 2>&1; then
            cat {log}
        elif [ ! -s {input.report} ] || grep -q 'no reads found' {log}; then
            echo "{wildcards.sample}: no species has {config[BRACKEN][braken_min_reads]} reads" | tee -a {log} >&2
            echo name taxonomy_id taxonomy_lvl kraken_assigned_reads added_reads new_est_reads fraction_total_reads \
                | tr ' ' '\\t' > {output.out}
            awk -F '\\t' -v OFS='\\t' '{{print $1, $2, $3, $(NF-2), $(NF-1), $NF}}' {input.report} > {output.report}
        else
            cat {log} >&2
            exit 1
        fi
        """

#:
#: @summary: Estimate the reads of each species of one sample from the first Kraken2 run
#: @tags: unmapped reads
#: Has also the human reads. Bracken moves to species the reads that Kraken2 could only give to a higher rank.
#:
rule braken:
    input:
        #: Reads of each taxon in the first Kraken2 run; tab-separated, no header.
        report="kreports/{sample}.k2report"
    output:
        #: The report with the reads moved to species; tab-separated, no header.
        report="breports/{sample}.breport",
        #: Species with their reads and fractions; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads, new_est_reads,
        #: fraction_total_reads
        out="boutputs/{sample}.braken"
    params:
        db=config["kraken_db_pass1"]
    log:
        "log/bracken/{sample}.log"
    shell:
        BRACKEN_COMMAND

#:
#: @summary: Join the species of the first Kraken2 run, for all samples
#: @tags: unmapped reads
#:
rule bracken_merged:
    input:
        #: Species with their reads and fractions, one file per sample; tab-separated, with header.
        outputs=expand("boutputs/{sample}.braken", sample=SAMPLES)
    output:
        #: One row per species, with the reads and the fraction in each sample; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and for each sample <sample>.braken_num and <sample>.braken_frac
        table="bracken_not_filtered_merged_abbundances.txt"
    log:
        "log/Bracken_merged.log"
    shell:
        """
        combine_bracken_outputs.py --files {input.outputs} -o {output.table} 2> {log}
        """

#:
#: @summary: Estimate the reads of each species of one sample from the second Kraken2 run
#: @tags: unmapped reads
#: Bracken moves to species the reads that Kraken2 could only give to a higher rank, and leaves out the species with
#: fewer reads than braken_min_reads. The database needs the file for the read length set in braken_read_len.
#: A sample without species gets empty tables.
#:
rule filbraken:
    input:
        #: Reads of each taxon in the second Kraken2 run; tab-separated, no header.
        report="kreports_filtered/{sample}.k2report",
        #: Empty file that marks the end of the classification.
        daemon_stopped=ancient(".k2_daemon_stopped.sentinel")
    output:
        #: The report with the reads moved to species; tab-separated, no header.
        report="breports_filtered/{sample}.breport",
        #: Species with their reads and fractions; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads, new_est_reads,
        #: fraction_total_reads
        out="boutputs_filtered/{sample}.braken"
    params:
        db=config["kraken_db"]
    log:
        "log/bracken_filtered/{sample}.log"
    shell:
        BRACKEN_COMMAND

#:
#: @summary: Join the species of the second Kraken2 run, for all samples
#: @tags: unmapped reads
#:
rule filbracken_merged:
    input:
        #: Species with their reads and fractions, one file per sample; tab-separated, with header.
        outputs=expand("boutputs_filtered/{sample}.braken", sample=SAMPLES)
    output:
        #: One row per species, with the reads and the fraction in each sample; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and for each sample <sample>.braken_num and <sample>.braken_frac
        table="bracken_merged_abbundances.txt"
    log:
        "log/bracken_merged.log"
    shell:
        """
        combine_bracken_outputs.py --files {input.outputs} -o {output.table} 2> {log}
        """

#:
#: @summary: Estimate the reads of each species with the database of the first Kraken2 run
#: @tags: unmapped reads
#: Bracken moves to species the reads that Kraken2 could only give to a higher rank.
#:
rule bracken_standard:
    input:
        #: Reads of each taxon, from the same reads as the second Kraken2 run; tab-separated, no header.
        report="kreports_standard/{sample}.k2report"
    output:
        #: The report with the reads moved to species; tab-separated, no header.
        report="breports_standard/{sample}.breport",
        #: Species with their reads and fractions; tab-separated, with header.
        out="boutputs_standard/{sample}.braken"
    params:
        db=config["kraken_db_pass1"]
    log:
        "log/bracken_standard/{sample}.log"
    shell:
        BRACKEN_COMMAND

#:
#: @summary: Join the species found with the database of the first Kraken2 run, for all samples
#: @tags: unmapped reads
#:
rule bracken_standard_merged:
    input:
        #: Species with their reads and fractions, one file per sample; tab-separated, with header.
        outputs=expand("boutputs_standard/{sample}.braken", sample=SAMPLES)
    output:
        #: One row per species, with the reads and the fraction in each sample; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and for each sample <sample>.braken_num and <sample>.braken_frac
        table="bracken_merged_abbundances_standard.txt"
    log:
        "log/bracken_standard_merged.log"
    shell:
        """
        combine_bracken_outputs.py --files {input.outputs} -o {output.table} 2> {log}
        """

#:
#: @summary: Split the table of the species in reads and fractions
#: @tags: unmapped reads
#:
rule split_merged:
    input:
        #: One row per species, with the reads and the fraction in each sample; tab-separated, with header.
        table="bracken_merged_abbundances.txt"
    output:
        #: Reads of each species; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and one per sample
        num="bracken_merged_abbundances.num.txt",
        #: Fraction of the reads that Bracken gives to species in the sample; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and one per sample
        frac="bracken_merged_abbundances.frac.txt"
    shell:
        """
        grep_columns -k 1,2,3 '[.]braken_num$' < {input.table} | sed '1s/[.]braken_num//g' > {output.num}
        grep_columns -k 1,2,3 '[.]braken_frac$' < {input.table} | sed '1s/[.]braken_frac//g' > {output.frac}
        """

#:
#: @summary: Keep the species with enough reads in one of the two groups of samples
#: @tags: unmapped reads
#: A species is kept if it has at least min_exp reads, or CPM if use_raw_counts is false, in the share of samples set
#: in min_samples_ratio, in at least one group.
#:
rule feature_filter:
    input:
        #: Reads of each species; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and one per sample
        abundances="bracken_merged_abbundances.num.txt",
        #: Samples in the first column and their groups; tab-separated, with header.
        metadata="metadata.txt"
    output:
        #: The same table with the species kept; tab-separated, with header.
        filtered="bracken_merged_abbundances.num.filtered.txt"
    params:
        condition=config["feature_filter"]["condition"],
        g1=config["feature_filter"]["g1"],
        g2=config["feature_filter"]["g2"],
        raw="--use_raw_counts" if config["feature_filter"]["use_raw_counts"] else "",
        min_exp=config["feature_filter"]["min_exp"],
        min_samples_ratio=config["feature_filter"]["min_samples_ratio"]
    shell:
        """
        Rscript --vanilla ../../local/src/feature_filter {input.abundances} {input.metadata} --id_columns 3 \
            --condition {params.condition:q} --g1 {params.g1:q} --g2 {params.g2:q} {params.raw} \
            --min_exp {params.min_exp} --min_samples_ratio {params.min_samples_ratio} > {output.filtered}
        """

#:
#: @summary: Keep the same species also in the table of the fractions
#: @tags: unmapped reads
#: The fractions are those of the whole sample: they are not computed again on the species kept.
#:
rule filter_frac:
    input:
        #: Reads of the species kept; tab-separated, with header.
        num_filter="bracken_merged_abbundances.num.filtered.txt",
        #: Fractions of all the species; tab-separated, with header.
        frac="bracken_merged_abbundances.frac.txt"
    output:
        #: Fractions of the species kept; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and one per sample
        frac="bracken_merged_abbundances.frac.filtered.txt"
    shell:
        """
        filter_1col 2 <(cut -f 2 {input.num_filter}) < {input.frac} > {output.frac}
        """

#:
#: @summary: Compare the species of the two groups with the Wilcoxon rank-sum test
#: @tags: unmapped reads
#: Works on log2(CPM) after TMM and corrects the p-values with Benjamini-Hochberg. The groups are g1 and g2 of the
#: column set in feature_filter. With few samples the test cannot give a low p-value: with 4 against 4 the lowest is
#: 0.03.
#:
rule degw:
    input:
        #: Reads of the species kept; tab-separated, with header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, and one per sample
        abundances="bracken_merged_abbundances.num.filtered.txt",
        #: Samples in the first column and their groups; tab-separated, with header.
        metadata="metadata.txt"
    output:
        #: Species from the lowest p-value, with the difference of the medians (g1 minus g2); tab-separated, with
        #: header.
        #: Columns: name, taxonomy_id, taxonomy_lvl, log_median_change, p_value, p_value_adjusted
        test="bracken_merged_abbundances.num.filtered.degw.txt"
    params:
        condition=config["feature_filter"]["condition"],
        g1=config["feature_filter"]["g1"],
        g2=config["feature_filter"]["g2"]
    shell:
        """
        Rscript --vanilla ../../local/src/DEGWilcox.R {input.abundances} {input.metadata} --id_columns 3 \
            --condition {params.condition:q} --g1 {params.g1:q} --g2 {params.g2:q} > {output.test}
        """


##########################################################################
# Helper function to fetch assembly accessions for download based on TaxID
##########################################################################

import pandas as pd

import os

if os.path.exists("../../local/bin/GTDB_NCBI_bact_table.tsv"):
    TAX_MAP = pd.read_csv("../../local/bin/GTDB_NCBI_bact_table.tsv", sep="\t", dtype=str).set_index("kraken_taxid")
else:
    TAX_MAP = pd.DataFrame()

def get_accession_for_download(wildcards):
    taxid_str = str(wildcards.taxid)
    if taxid_str in TAX_MAP.index:
        return TAX_MAP.loc[taxid_str, "assembly_accession"]
    else:
        raise ValueError(f"CRITICAL FAULT: TaxID {taxid_str} is missing from GTDB_NCBI_bact_table.tsv")

ruleorder: minimap2_merge > minimap2_index


##############################################################################
## 4. TAXID EXTRACTION -> REFERENCE FETCH -> MINIMAP2 MAPPING
##############################################################################

rule extract_kraken_reads:
    input:
        kraken2_output="koutput_filtered/{sample}.kraken2",
        kraken2_report="kreports_filtered/{sample}.k2report",
        fastq_r1="fastq/fastq_taxid_depleted/{sample}_R1.fastq.gz",
        fastq_r2="fastq/fastq_taxid_depleted/{sample}_R2.fastq.gz" if config["LAYOUT"] == "PAIRED" else []
    output:
        fastq_r1_extracted="fastq_idmapped/{taxid}/{sample}_R1.fastq.gz",
        fastq_r2_extracted="fastq_idmapped/{taxid}/{sample}_R2.fastq.gz" if config["LAYOUT"] == "PAIRED" else []
    params:
        layout=config["LAYOUT"]
    shell:
        r"""
        mkdir -p fastq_idmapped/{wildcards.taxid}
        
        out1="{output.fastq_r1_extracted}"
        tmp1=$(printf '%s\n' "$out1" | sed 's/\.gz$//')

        
        if [ "{params.layout}" = "PAIRED" ]; then
            out2="{output.fastq_r2_extracted}"
            tmp2=$(printf '%s\n' "$out2" | sed 's/\.gz$//')
            
            extract_kraken_reads.py \
                -k {input.kraken2_output} \
                --taxid {wildcards.taxid} \
                --include-children \
                -s1 {input.fastq_r1} \
                -s2 {input.fastq_r2} \
                --report {input.kraken2_report} \
                --fastq-output \
                -o "$tmp1" \
                -o2 "$tmp2"
                
            gzip -f "$tmp1" "$tmp2"
        else
            extract_kraken_reads.py \
                -k {input.kraken2_output} \
                --taxid {wildcards.taxid} \
                --include-children \
                -s1 {input.fastq_r1} \
                --report {input.kraken2_report} \
                --fastq-output \
                -o "$tmp1"
                
            gzip -f "$tmp1"
        fi
        """

rule fetch_gtdb_representative:
    output:
        fasta="Resources/genomes/{taxid}/genome.fna",
        fai="Resources/genomes/{taxid}/genome.fna.fai",
        gff="Resources/genomes/{taxid}/annotation.gff" 
    params:
        accession=get_accession_for_download
    shell:
        """
        datasets download genome accession {params.accession} --include genome,gff3 --filename {params.accession}.zip
        unzip -p {params.accession}.zip "ncbi_dataset/data/{params.accession}/*.fna" > {output.fasta}
        unzip -p {params.accession}.zip "ncbi_dataset/data/{params.accession}/genomic.gff" > {output.gff}
        rm {params.accession}.zip
        samtools faidx {output.fasta}
        """

rule minimap2_align:
    """Align extracted reads with minimap2 short-read preset to the dynamic reference."""
    input:
        fq1="fastq_idmapped/{taxid}/{sample}_R1.fastq.gz",
        fq2="fastq_idmapped/{taxid}/{sample}_R2.fastq.gz" if config["LAYOUT"] == "PAIRED" else [],
        ref="Resources/genomes/{taxid}/genome.fna"
    output:
        bam="alignments/{taxid}/{sample}.bam",
    params:
        layout=config["LAYOUT"]
    threads: 8
    shell:
        """
        if [ "{params.layout}" = "PAIRED" ]; then
            # Feed both fq1 and fq2 to minimap2
            minimap2 -ax sr -t {threads} --secondary=no \
                {input.ref} {input.fq1} {input.fq2} \
                | samtools view -bS -F 4 \
                | samtools sort -o {output.bam}
        else
            # Feed only fq1
            minimap2 -ax sr -t {threads} --secondary=no \
                {input.ref} {input.fq1} \
                | samtools view -bS -F 4 \
                | samtools sort -o {output.bam}
        fi
        """

rule minimap2_index:
    """Universal indexer for single-sample BAMs."""
    input:
        "alignments/{taxid}/{sample}.bam"
    output:
        "alignments/{taxid}/{sample}.bam.bai"
    shell:
        "samtools index {input}"

rule minimap2_merge:
    """Merge all per-sample minimap2 BAMs into a single file for IGV/coverage."""
    input:
        bams=expand("alignments/{{taxid}}/{sample}.bam", sample=SAMPLES),
        bais=expand("alignments/{{taxid}}/{sample}.bam.bai", sample=SAMPLES)
    output:
        bam="alignments_merged/{taxid}/merged_all_samples.bam",
        bai="alignments_merged/{taxid}/merged_all_samples.bam.bai"
    shell:
        """
        mkdir -p alignments_merged/{wildcards.taxid}
        samtools merge -f {output.bam} {input.bams}
        samtools index {output.bam}
        """


##############################################################################
## 4b. IGV SESSION
##############################################################################

rule igv_session:
    """Generate a pre-configured IGV XML session file for a given taxid.

    The session loads:
      - the reference genome (FASTA; the .fai is picked up automatically by IGV)
      - the GFF3 annotation
      - the merged BAM (all samples)
      - one track per individual sample BAM

    Output: igv_sessions/taxid_{taxid}.xml
    Open in IGV with:  File → Open Session → igv_sessions/taxid_{taxid}.xml
    """
    input:
        ref        = "Resources/genomes/{taxid}/genome.fna",
        fai        = "Resources/genomes/{taxid}/genome.fna.fai",
        gff        = "Resources/genomes/{taxid}/annotation.gff",
        merged_bam = "alignments_merged/{taxid}/merged_all_samples.bam",
        merged_bai = "alignments_merged/{taxid}/merged_all_samples.bam.bai",
        bams       = expand("Results/pass2/{sample}/Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        bais       = expand("Results/pass2/{sample}/Aligned.sortedByCoord.out.bam.bai", sample=SAMPLES),
    output:
        session = "igv_sessions/taxid_{taxid}.xml",
    params:
        samples = SAMPLES,
    run:
        import os

        def abspath(p):
            """Return absolute path, resolving symlinks if the file exists."""
            return os.path.realpath(os.path.abspath(p))

        ref_abs    = abspath(input.ref)
        gff_abs    = abspath(input.gff)
        merged_abs = abspath(input.merged_bam)

        # Per-sample BAM paths: STAR pass2 aligned BAMs.
        sample_bam_paths = [abspath(b) for b in input.bams]

        # Resource entries: FASTA, GFF, merged BAM, and each sample BAM.
        # NB: the .fai is NOT listed; IGV resolves it next to the FASTA.
        sample_resources = "\n".join(
            f'        <Resource path="{p}"/>' for p in sample_bam_paths
        )

        # Per-sample AlignmentTracks. Rendering options (e.g. strand coloring)
        # go inside <RenderOptions>, not as direct Track attributes.
        sample_tracks = ""
        for sample, bam_abs in zip(params.samples, sample_bam_paths):
            sample_tracks += (
                f'        <Track id="{bam_abs}" name="{sample}" '
                f'height="60" displayMode="COLLAPSED">\n'
                f'            <RenderOptions colorOption="READ_STRAND"/>\n'
                f'        </Track>\n'
            )

        session_xml = f"""\
<?xml version="1.0" encoding="UTF-8"?>
<Session genome="{ref_abs}" locus="All" version="8">
    <Resources>
        <Resource path="{ref_abs}"/>
        <Resource path="{gff_abs}"/>
        <Resource path="{merged_abs}"/>
{sample_resources}
    </Resources>
    <Tracks>
        <!-- Annotation track -->
        <Track id="{gff_abs}" name="Annotation (GFF)" height="80"
               displayMode="COLLAPSED" featureVisibilityWindow="-1"/>

        <!-- Merged BAM (all samples) -->
        <Track id="{merged_abs}" name="merged_all_samples"
               height="80" displayMode="COLLAPSED">
            <RenderOptions colorOption="READ_STRAND"/>
        </Track>

        <!-- Per-sample BAM tracks -->
{sample_tracks}
    </Tracks>
</Session>
"""
        os.makedirs(os.path.dirname(output.session), exist_ok=True)
        with open(output.session, "w") as fh:
            fh.write(session_xml)

##############################################################################
## 5. MEGAHIT CO-ASSEMBLY + DOWNSTREAM ANNOTATION
##############################################################################

rule megahit_coassembly:
    input:
        r1=lambda wc: expand(
            "fastq_idmapped/{taxid}/{sample}_R1.fastq.gz",
            taxid=wc.taxid,
            sample=SAMPLES
        ),
        r2=lambda wc: (
            expand(
                "fastq_idmapped/{taxid}/{sample}_R2.fastq.gz",
                taxid=wc.taxid,
                sample=SAMPLES
            )
            if LAYOUT == "PAIRED"
            else []
        )
    output:
        assembly=(
            "Megahit/{taxid}/combined_assembly/final.contigs.fa"
        ),
        split_dir=directory(
            "Megahit/{taxid}/combined_assembly/split_fasta"
        )
    params:
        layout=LAYOUT,
        outdir="Megahit/{taxid}/combined_assembly",
        r1_csv=lambda wc, input: ",".join(map(str, input.r1)),
        r2_csv=lambda wc, input: (
            ",".join(map(str, input.r2))
            if input.r2
            else ""
        )
    threads: 8
    resources:
        mem_mb=64000
    log:
        "logs/megahit/{taxid}/combined_assembly.log"
    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"

        # MEGAHIT requires a non-existing output directory.
        rm -rf {params.outdir:q}

        if [[ "{params.layout}" == "PAIRED" ]]; then
            megahit \
                -1 {params.r1_csv:q} \
                -2 {params.r2_csv:q} \
                -o {params.outdir:q} \
                -t {threads} \
                --presets meta-sensitive \
                > {log:q} 2>&1
        else
            megahit \
                -r {params.r1_csv:q} \
                -o {params.outdir:q} \
                -t {threads} \
                --presets meta-sensitive \
                > {log:q} 2>&1
        fi

        mkdir -p {output.split_dir:q}

        seqkit split \
            {output.assembly:q} \
            --by-part 20 \
            --out-dir {output.split_dir:q} \
            >> {log:q} 2>&1
        """

rule blastn:
    input:
        fasta="Megahit/{sample}_assembly/split_fasta/{contig}.fa",
    output:
        out="blastn/{sample}/{contig}.out",
    params:
        outfmt="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids sscinames",
    shell:
        """
        mkdir -p blastn/{wildcards.sample}
        blastn -query {input.fasta} -db refseq_rna -out {output.out} -outfmt "{params.outfmt}"
        """

rule diamond_blastx:
    input:
        fasta="results/trinity_coassembly/150191/trinity_out/Trinity.fasta"
    output:
        tsv="results/diamond_megahit_nr/{taxid}_assembly_diamond.tsv"
    threads: 12
    log:
        "logs/diamond/{taxid}_diamond.log"
    params:
        db="/home/reference_data/bioinfotree/task/blast/nr/nr.gz", 
        outfmt="100"
    shell:
        """
        diamond blastx \
            --db {params.db} \
            --query {input.fasta} \
            --out {output.tsv} \
            --outfmt {params.outfmt} \
            --threads {threads} \
            --max-target-seqs 5 \
            --evalue 1e-5 > {log} 2>&1
        """

rule run_transdecoder:
    input:
        fasta="results/trinity_coassembly/{taxid}/trinity_out/Trinity.fasta"
    output:
        pep="results/transdecoder/{taxid}/Trinity.fasta.transdecoder.pep",
        bed="results/transdecoder/{taxid}/Trinity.fasta.transdecoder.bed"
    params:
        outdir=lambda wildcards, output: os.path.dirname(output.pep)
    threads: 8
    shell:
        """
        mkdir -p {params.outdir}
        cd {params.outdir}
        
        # 1. Estrazione delle ORF lunghe (almeno 100 amminoacidi di default)
        TransDecoder.LongOrfs -t ../../../{input.fasta}
        
        # 2. Predizione delle ORF più probabili
        TransDecoder.Predict -t ../../../{input.fasta}
        """


##############################################################################
## 6. ALTERNATIVE PROFILERS  (MetaPhlAn4 / Kaiju + Kaiju-Kraken merge)
##############################################################################

rule metaphlan4:
    input:
        "fastq/fastq_taxid_depleted/{sample}_R1.fastq.gz",
    output:
        profile="metaphlan4/{sample}.profile.txt",
        bowtie2out="metaphlan4/{sample}.bowtie2.bz2",
    params:
        db= config["metaphlan_db"],
        idx = config["metaphlan_index"]
    threads: 4
    shell:
        """
        mkdir -p metaphlan4
        metaphlan {input} --input_type fastq --bowtie2db {params.db} --index {params.idx} --bowtie2out {output.bowtie2out} --nproc {threads}  -o {output.profile} --offline
        """

rule kaiju:
    input:
        "fastq/unmapped/{sample}_unmapped_R1.fastq.gz",
    output:
        report="kaiju/{sample}.kaiju.out",
    log:
        "log/{sample}_kaiju.log",
    params:
        threads=25,
        db_Nodes=config.get("kaiju", {}).get("db_Nodes", ""),
        db_FMI=config.get("kaiju", {}).get("db_FMI", ""),
    shell:
        """
        kaiju -z {params.threads} -t {params.db_Nodes} -f {params.db_FMI} -i {input} -o {output.report}  2> {log}
        """

rule kaiju_multi:
    input:
        expand("fastq/unmapped/{sample}_unmapped_R1.fastq.gz", sample=SAMPLES),
    output:
        reports=expand("kaiju/{sample}.kaiju.out", sample=SAMPLES),
    log:
        "log/kaiju_multi.log",
    params:
        threads=config.get("kaiju", {}).get("threads", 12),
        db_Nodes=config.get("kaiju", {}).get("db_Nodes", ""),
        db_FMI=config.get("kaiju", {}).get("db_FMI", ""),
        inputs=lambda wc, input: ",".join(input),
        outputs=lambda wc, output: ",".join(output.reports),
    shell:
        """
        kaiju-multi -z {params.threads} \
            -t {params.db_Nodes} \
            -f {params.db_FMI} \
            -i {params.inputs} \
            -o {params.outputs} \
            2> {log}
        """

rule kaiju_report:
    input:
        "kaiju/{sample}.kaiju.out",
    output:
        "kaiju/report/{sample}.kaiju.tsv",
    params:
        threads=12,
        db_Nodes=config.get("kaiju", {}).get("db_Nodes", ""),
        db_FMI=config.get("kaiju", {}).get("db_FMI", ""),
        db_Names=config.get("kaiju", {}).get("db_Names", ""),
        taxa_level="species",
    shell:
        """
        mkdir -p kaiju/report
        kaiju2table -t {params.db_Nodes} -n {params.db_Names} -r {params.taxa_level} -o {output} {input} -u -p
        """

rule all_krakaiju_filtered:
    input:
        expand("kaiju/filtered/{sample}.kaiju.out", sample=SAMPLES),

rule filter_krakaiju_output:
    input:
        "kaiju/merged/{sample}.merged.out",
    output:
        "kaiju/filtered/{sample}.kaiju.out",
    params:
        contaminants=config.get("CONTAMINANT_INFO", {}).get("contaminant"),
        human=config.get("CONTAMINANT_INFO", {}).get("humanID"),
    run:
        contaminant_conditions = " && ".join(
            [f"$3 != {c}" for c in params.contaminants]
        )
        human_conditions = " && ".join([f"$3 != {c}" for c in params.human])
        shell(
            f"mkdir -p kaiju/filtered && awk '{contaminant_conditions} && {human_conditions}' {{input}} > {{output}}"
        )

rule all_kaiju_kraken_merge:
    input:
        expand("kaiju/merged/{sample}.merged.out", sample=SAMPLES),

rule kaiju_kraken_merge:
    input:
        kaiju="kaiju/{sample}.kaiju.out",
        kraken="koutput_filtered/{sample}.kraken2",
    output:
        "kaiju/merged/{sample}.merged.out",
    params:
        conflict=config.get("kaiju_merge", "lca"),
        nodes=config.get("kaiju", {}).get("db_Nodes", ""),
    shell:
        r"""
        mkdir -p kaiju/merged

        if [ "{params.conflict}" = "lca" ] || [ "{params.conflict}" = "lowest" ]; then
            TAXOPT="-t {params.nodes}"
        else
            TAXOPT=""
        fi

        kaiju-mergeOutputs \
            -i <(sort -k2,2 {input.kaiju}) \
            -j <(sort -k2,2 {input.kraken}) \
            -o {output} \
            -c {params.conflict} \
            $TAXOPT \
            -v
        """

rule kaiju_kraken_merge_report:
    input:
        merged="kaiju/filtered/{sample}.kaiju.out",
        db=config["kraken_k2d"],
    output:
        report="kaiju_kraken_merged/{sample}.k2report",
    shell:
        """
        k2report {input.db} {input.merged} {output.report}
        """


##############################################################################
## 7. QC & DIAGNOSTICS  (FastQC on depleted reads -> overrepresented BLAST)
##############################################################################

rule all_unmapped_fastqc:
    input:
        expand("fastqc/fastq_taxid_depleted/{sample}_R1_fastqc.zip", sample=SAMPLES),
        expand("fastqc/fastq_taxid_depleted/{sample}_R1_fastqc.html", sample=SAMPLES),

rule unmapped_fastqc:
    input:
        fastq="fastq/fastq_taxid_depleted/{sample}_R1.fastq.gz",
    output:
        zip_out="fastqc/fastq_taxid_depleted/{sample}_R1_fastqc.zip",
        html_out="fastqc/fastq_taxid_depleted/{sample}_R1_fastqc.html",
    threads: 8
    shell:
        """
        mkdir -p fastqc/fastq_taxid_depleted/
        fastqc --threads {threads} --quiet --outdir fastqc/fastq_taxid_depleted/ {input.fastq}
        """

rule extract_overrepresented:
    input:
        zips=expand("fastqc/fastq_taxid_depleted/{sample}_R1_fastqc.zip", sample=SAMPLES),
    output:
        fasta="diagnostics/overrepresented_sequences.fasta",
    shell:
        """
        tmp_fastqc=$(mktemp)
        tmp_block=$(mktemp)
        trap 'rm -f "$tmp_fastqc" "$tmp_block"' EXIT

        # Initialize an empty FASTA file
        > {output.fasta}
        
        echo "Extracting overrepresented sequences across the cohort..."
        
        for zip_file in {input.zips}; do
            # Extract sample name safely
            sample=$(basename "$zip_file" _R1_fastqc.zip)
            
            # Stream the internal fastqc_data.txt without extracting the whole folder to disk
            if unzip -p "$zip_file" "*/fastqc_data.txt" > "$tmp_fastqc" 2>/dev/null; then
                
                # Isolate the exact block containing the overrepresented sequences
                sed -n '/>>Overrepresented sequences/,/>>END_MODULE/p' "$tmp_fastqc" | \
                grep -v ">>" | grep -v "^#Sequence" > "$tmp_block" || true
                
                if [ -s "$tmp_block" ]; then
                    count=1
                    while read -r line; do
                        seq=$(echo "$line" | cut -f1)
                        pct=$(echo "$line" | cut -f3)
                        source=$(echo "$line" | cut -f4)
                        
                        # Write the FASTA header and sequence
                        echo ">${{sample}}_ovr_${{count}} | pct:${{pct}}% | source:${{source}}" >> {output.fasta}
                        echo "$seq" >> {output.fasta}
                        
                        count=$((count + 1))
                    done < "$tmp_block"
                fi
            fi
        done
        
        : # temp files auto-cleaned via trap
        echo "Extraction complete."
        """

rule blast_overrepresented_t2t:
    input:
        fasta="diagnostics/overrepresented_sequences.fasta",
    output:
        out="diagnostics/blastn_T2T_overrepresented.tsv",
    threads: 8
    params: 
        db = config["blast_db"]
    shell:
        """

        # Safety check: ensure the FASTA is not empty before launching BLAST
        if [ -s {input.fasta} ]; then
            blastn -task blastn \
                -query {input.fasta} \
                -db {params.db} \
                -outfmt "6 qseqid sseqid staxids sscinames pident length evalue bitscore stitle" \
                -max_target_seqs 1 \
                -evalue 10 \
                -word_size 11 \
                -dust no \
                -perc_identity 70 \
                -num_threads {threads} \
                -out {output.out}
        else
            touch {output.out}
        fi
        """

rule blast_overrepresented_nt:
    input:
        fasta="diagnostics/overrepresented_sequences.fasta",
    output:
        out="diagnostics/blastn_nt_overrepresented.tsv",
    shell:
        """
        # Safety check: ensure the FASTA is not empty
        if [ -s {input.fasta} ]; then
            # Using -remote to hit the complete NCBI database
            blastn -task megablast \
                -query {input.fasta} \
                -db nt \
                -remote \
                -outfmt "6 qseqid sseqid staxids sscinames pident length evalue bitscore stitle" \
                -max_target_seqs 1 \
                -out {output.out}
        else
            touch {output.out}
        fi
        """


##############################################################################
## 8. PROJECT-SPECIFIC  (Bowtie2 / S. aureus region hunt; paracoccus targets)
##    TODO: hardcoded refs & filenames -- slated to move to a dataset include
##############################################################################

rule bowtie2:
    input:
        fastq="fastq_unclassified/{sample}_R1.fa",
        index="Resources/S_aureus/S_aureus_index.1.bt2",
    output:
        sam="bowtie2/{sample}.sam",
    params:
        prefix="Resources/S_aureus/S_aureus_index",
    threads: 8
    shell:
        """
        bowtie2 -x {params.prefix} -U {input.fastq} -S {output.sam} -p {threads} -f --no-unal
        """

rule all_samtools_bam:
    input:
        expand("bowtie2/{sample}.bam", sample=SAMPLES),

rule samtools_bam:
    input:
        "bowtie2/{sample}.sam",
    output:
        "bowtie2/{sample}.bam",
    shell:
        """
        samtools view -bS {input} | samtools sort -o {output}
        """

rule all_samtools_index:
    input:
        expand("bowtie2/{sample}.bam.bai", sample=SAMPLES),

rule samtools_index:
    input:
        "bowtie2/{sample}.bam",
    output:
        "bowtie2/{sample}.bam.bai",
    shell:
        """
        samtools index {input}
        """

rule all_merged_beds:
    input:
        expand("bed_regions/{sample}_merged.bed", sample=SAMPLES),

rule bam_to_merged_bed:
    input:
        bam="bowtie2/{sample}.bam",
    output:
        bed="bed_regions/{sample}_merged.bed",
    shell:
        """
        bedtools bamtobed -i {input.bam} | bedtools merge -d 1000 > {output.bed}
        """

rule combine_all_beds:
    input:
        expand("bed_regions/{sample}_merged.bed", sample=SAMPLES),
    output:
        "bed_regions/tutte_le_regioni_sospette.bed",
    shell:
        """
        cat {input} | sort -k1,1 -k2,2n | bedtools merge > {output}
        """

rule bam_2_fasta:
    input:
        "bowtie2/{sample}.bam",
    output:
        "bowtie2/fasta/{sample}.fa",
    shell:
        """
        mkdir -p bowtie2/fasta
        samtools fasta -F 4 {input} > {output}
        """

rule blast:
    input:
        fasta="fastq_idmapped/{sample}_R1.fa",
    output:
        out="blastn_T2T/{sample}.blastn.out",
    threads: 8
    params: 
        db = config["blast_db"]
    shell:
        """
        mkdir -p blastn_T2T

        if [ -s {input.fasta} ]; then
            blastn -task blastn \
                -query {input.fasta} \
                -db {params.db} \
                -outfmt "6 qseqid sseqid staxids sscinames pident length evalue bitscore" \
                -evalue 10 \
                -word_size 11 \
                -dust no \
                -perc_identity 70 \
                -num_threads {threads} \
                -out {output.out}
        else
            touch {output.out}
        fi
        """

rule samtools_contigs_2_fasta: 
    input:
        contigs = "contigs_to_blast_paracoccus.txt", 
        ref = "Resources/genomes/150191/GCA_030161055.1/GCA_030161055.1_ASM3016105v1_genomic.fna"
    output: 
        fasta = "targets_to_blast_paracoccus_ref.fasta"
    shell:
        """
        samtools faidx {input.ref} $(cat {input.contigs} | tr '\n' ' ') > {output.fasta}
        """



rule bwa_index: 
    input: 
        fasta = GENCODE_GENOME_FASTA
    output:
        multiext("index/index", ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")
    shell: 
        """
        mkdir -p index
        bwa-mem2 index -p index/index {input.fasta} 
        """
        
rule all_samtool_filter: 
    input: 
        expand("bwa_alignments/confidence/{sample}_confidence.bam", sample=SAMPLES),
        expand("bwa_alignments/confidence/{sample}_confidence.bam.bai", sample=SAMPLES),

rule samtool_filter: 
    input: 
        bam = "bwa_alignments/{sample}.bam",
    output: 
        bam = "bwa_alignments/confidence/{sample}_confidence.bam",
        bai = "bwa_alignments/confidence/{sample}_confidence.bam.bai",
    threads: config["CORES"]["bwa"]
    shell: 
        """
        mkdir -p bwa_alignments/confidence
        samtools view -b -q 30 -F 2308 --threads {threads} {input.bam} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """


# Regole gatk
rule all_gatk_classify:
    input:
        expand("Results/gatk/{sample}_score_output.txt", sample=SAMPLES),
        expand("Results/gatk/{sample}_filter_metrics.txt", sample=SAMPLES),
        expand("Results/gatk/{sample}_score_metrics.txt", sample=SAMPLES),


# rule gatk_classify:
#     input:
#         bam = "Results/star/bam/{sample}.unmapped.bam",
#         microbe_image = config["microbe_image"],
#         microbe_dict = config["microbe_dict"], 
#         taxonomy = config["taxonomy_gatk"],
#         kmer_file = config["kmer_file"],
#         host_image = config["host_image"],
#     output:
#         score_output = "Results/gatk/{sample}_score_output.txt",
#         filter_metrics = "Results/gatk/{sample}_filter_metrics.txt",
#         score_metrics = "Results/gatk/{sample}_score_metrics.txt",
#     shell:
#         """
#         mkdir -p Results/gatk
#         gatk --java-options "-Xmx200g" PathSeqPipelineSpark \
#         --input {input.bam} \
#         --kmer-file {input.kmer_file} \
#         --filter-bwa-image {input.host_image} \
#         --microbe-bwa-image {input.microbe_image} \
#         --microbe-dict {input.microbe_dict} \
#         --taxonomy-file {input.taxonomy} \
#         --scores-output {output.score_output} \
#         --filter-metrics {output.filter_metrics} \
#         --score-metrics {output.score_metrics} \
#         """
# # --program-name TODO: add for above rule
# # --host-min-identity
# rule merge_gatk_metrics:
#     input:
#         expand("Results/gatk/{sample}_metrics.txt", sample=SAMPLES)
#     output:
#         "gatk_merged_metrics_table.txt"
#     log:
#         "log/merge_gatk_metrics.log"
#     shell:
#         """
#         python3 -c '
#         import os
#         import pandas as pd

#         input_files = "{input}".split()
#         output_file = "{output}"

#         # Ordine desiderato basato sulle tue metriche (Score e Filter metrics)
#         desired_order = [
#             "MAPPED_READS",
#             "UNMAPPED_READS",
#             "PRIMARY_READS",
#             "READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER",
#             "READS_AFTER_HOST_FILTER",
#             "READS_AFTER_DEDUPLICATION",
#             "FINAL_PAIRED_READS",
#             "FINAL_UNPAIRED_READS",
#             "FINAL_TOTAL_READS",
#             "LOW_QUALITY_OR_LOW_COMPLEXITY_READS_FILTERED",
#             "HOST_READS_FILTERED",
#             "DUPLICATE_READS_FILTERED"
#         ]

#         all_data = {{}}
        
#         for file_path in input_files:
#             # Estrae il nome del campione (es. metrics/SampleA.txt -> SampleA)
#             base_name = os.path.basename(file_path)
#             sample_name = os.path.splitext(base_name)[0]
            
#             metrics = {{}}
#             with open(file_path, "r") as f:
#                 for line in f:
#                     parts = line.strip().split()
#                     if len(parts) >= 2:
#                         metrics[parts[0]] = parts[1]
#             all_data[sample_name] = metrics

#         # Crea il DataFrame (metriche sulle righe, campioni sulle colonne)
#         df = pd.DataFrame(all_data)
#         df.index.name = "Metric"
        
#         # Riordina le righe secondo la sequenza stabilita (mantiene eventuali extra in fondo)
#         existing_metrics = [m for m in desired_order if m in df.index]
#         other_metrics = [m for m in df.index if m not in desired_order]
#         df = df.reindex(existing_metrics + other_metrics)
        
#         # Salva come tabella tabulata pulita
#         df.to_csv(output_file, sep="\\t", na_rep="NA")
#         ' 2> {log}
#         """


# rule gatk_metrics:
#     input:
#         filt  = expand("Results/gatk/{sample}_filter_metrics.txt", sample=SAMPLES),
#         score = expand("Results/gatk/{sample}_score_metrics.txt", sample=SAMPLES),
#     output:
#         "Results/gatk/gatk_metrics_merged.tsv"
#     run:
#         def read_metrics(path):
#             rows = [l.rstrip("\n").split("\t") for l in open(path)
#                     if l.strip() and not l.startswith("#")]
#             return dict(zip(rows[0], rows[1]))

#         table = [{"sample": s, **read_metrics(f), **read_metrics(sc)}
#                  for s, f, sc in zip(SAMPLES, input.filt, input.score)]

#         # Estrae l'elenco delle metriche (tutte le chiavi tranne "sample")
#         metrics = [k for k in table[0].keys() if k != "sample"]
#         # Estrae l'elenco dei campioni
#         samples = [r["sample"] for r in table]

#         with open(output[0], "w") as out:
#             # Intestazione: "Metric" seguito dai nomi dei campioni sulle colonne
#             header = ["Metric"] + samples
#             out.write("\t".join(header) + "\n")
            
#             # Scrive ogni metrica sulle righe con i rispettivi valori per campione
#             for m in metrics:
#                 row_values = [m] + [str(r.get(m, "NA")) for r in table]
#                 out.write("\t".join(row_values) + "\n")



# rule gatk_to_k2_format_all:
#     input:
#         gatk = expand("Results/gatk/{sample}_score_output.txt", sample=SAMPLES)
#     output:
#         k2 = "Results/gatk/compare_as_k2report.txt"
#     log:
#         "log/gatk_to_k2_all.log"
#     shell:
#         """
#         mkdir -p log $(dirname "{output.k2}")
#         python3 -c '
# import os
# import pandas as pd

# gatk_files = "{input.gatk}".split()
# output_file = "{output.k2}"

# rank_map = {{
#     "root": "R",
#     "superkingdom": "D",
#     "kingdom": "K",
#     "phylum": "P",
#     "class": "C",
#     "order": "O",
#     "family": "F",
#     "genus": "G",
#     "species": "S"
# }}

# all_rows = []

# for g_path in gatk_files:
#     df = pd.read_csv(g_path, sep="\\t", comment="#")
#     total_reads = df["reads"].sum()
#     if total_reads == 0:
#         total_reads = 1

#     out_df = pd.DataFrame({{
#         "pct": (df["reads"] / total_reads * 100).round(2),
#         "reads_clade": df["reads"].fillna(0).astype(int),
#         "reads_direct": df["unambiguous"].fillna(0).astype(int),
#         "minimizers_total": 0,
#         "minimizers_distinct": 0,
#         "rank_code": df["type"].astype(str).str.lower().map(rank_map).fillna("U"),
#         "tax_id": df["tax_id"].astype(str).str.strip(),
#         "name": df["name"].astype(str).str.replace("_", " ", regex=False).str.strip()
#     }})
#     all_rows.append(out_df)

# final_df = pd.concat(all_rows, ignore_index=True)
# final_df.to_csv(output_file, sep="\\t", header=False, index=False)
# ' 2> {log}
#         """