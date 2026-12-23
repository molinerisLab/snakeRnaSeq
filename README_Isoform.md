# 🧬 Isoform Discovery & Analysis Pipeline

This pipeline is designed to perform comprehensive **Differential Transcript Usage (DTU)** and novel isoform discovery. Unlike standard gene-level workflows, this pipeline reconstructs a custom, cohort-specific transcriptome from your data before quantifying it. This allows the discovery of unannotated splice variants and condition-specific transcript structures.

### 🐍 How It Works
The pipeline leverages *Snakemake* to orchestrate a precise chain of tools. It starts by generating stranded alignments, performs a multi-sample transcript assembly to build a consensus transcriptome, quantifies reads against this custom reference, and ultimately tests for differential usage of isoforms between biological conditions.

---

## 🚀 Pipeline at a Glance

```mermaid
flowchart TD
    %% Core Pipeline
    A[📦 Raw FASTQ Reads] --> B(🧬 <b>STAR</b>: Stranded Alignment)
    B --> C(🏗️ <b>PsiCLASS</b>: Transcript Assembly)
    
    %% Assembly Subgraph
    subgraph Assembly ["Cohort Transcriptome Construction"]
        direction TB
        C -->|Per-sample GTFs| D(🗳️ Consensus Voting)
        D --> E[Consensus <i>_vote.gtf</i>]
        E -.->|Rare feature removal| F[Refined Custom Transcriptome]
    end
    
    %% Quantification
    F --> G(🗂️ <b>kallisto</b>: Index Generation)
    A --> H(🔢 <b>kallisto</b>: Quantification against custom index)
    G --> H
    
    %% DTU Analysis
    H --> I(📥 <b>tximport</b>: Transcript/Gene Counts)
    I --> J(📉 <b>DRIMSeq</b>: Differential Transcript Usage)
    
    subgraph DTU ["Statistical DTU Analysis"]
        direction TB
        J -->|dmFilter| K(Stringent Filtering)
        K -->|dmPrecision / dmTest| L((🎯 Significant DTU Genes/Transcripts))
    end
    
    %% Downstream
    L --> M(🎨 <b>IsoformSwitchAnalyzeR</b>: Functional Impact Annotation)
    
    %% Styling
    classDef default fill:#f9f9f9,stroke:#333,stroke-width:1px,color:#000;
    classDef endpoint fill:#e8f5e9,stroke:#388e3c,stroke-width:2px,color:#000;
    classDef toolNode fill:#fff8e1,stroke:#ffb300,stroke-width:2px,color:#000;
    classDef matrix fill:#e1f5fe,stroke:#0288d1,stroke-width:2px,color:#000;
    
    class A,E,F matrix;
    class L,M endpoint;
    class B,C,D,G,H,I,J,K toolNode;
```

---

<details open>
<summary><b>📖 Detailed Pipeline Methodology</b></summary>
<br>

### 1. Host Alignment (`STAR`)
`PsiCLASS` requires high-quality, stranded alignments to discover novel splice junctions. Set `STAR: OUT_SAM_STRAND_FIELD: "intronMotif"` to include the strand tags (`XS` tags) in the BAM files. With a stranded library `PsiCLASS` can also take the strand from the reads (`STRANDED`); without either, the rule stops.

### 2. Cohort Transcriptome Assembly (`PsiCLASS`)
Unlike reference-based quantification, this pipeline uses `PsiCLASS` to build a cohort-specific transcriptome.
* **Trusted Introns (`USE_TRUSTED_INTRONS`, off by default):** `PsiCLASS` uses only the introns of GENCODE. This removes noise, but also every new junction: only new combinations of known introns can be found.
* **Strandedness (`--stranded`):** Taken from `STRANDED` (`"2"` gives `rf`, for TruSeq Stranded mRNA/Total RNA).
* **Consensus Voting (`--vd`):** The pipeline runs in multi-sample mode. Across 100+ samples, the voting depth threshold is tightened (e.g., `--vd 2.0` or `3.0`) to aggressively suppress low-support fragments while retaining true recurring biology.
* **Subexon Classifier (`-c`):** Tuned for precision (e.g., `0.05`), controlling which subexons are included in the splice graph.
* **Intron Retention (`--sa`):** Adjusted to penalize spurious intron retention, which is a major source of noisy "novel isoforms."

### 3. Transcriptome Filtering
A custom cohort transcriptome often contains lowly expressed, sample-specific transcript models that will statistically penalize downstream testing. Before quantification, the consensus GTF (`_vote.gtf`) is filtered to retain "novel" transcripts only if they are present in a minimum number of samples (`PSICLASS: MIN_SAMPLES`, e.g., ≥5-10).

### 4. Quantification (`kallisto`)
The refined cohort GTF is merged with the reference genome to produce a custom transcript FASTA. A new `kallisto` index is generated, and all samples are ultra-rapidly quantified against this enhanced transcriptome.

### 5. Count Import (`tximport`)
To prepare the data for differential testing, `tximport` is used to convert Kallisto's transcript-level estimates into scaled counts, fulfilling the mathematical requirements of DTU frameworks.

### 6. Differential Transcript Usage (`DRIMSeq`)
`DRIMSeq` is employed to mathematically test whether the *relative proportion* (usage) of a transcript changes significantly between conditions.
* **Stringent Filtering (`dmFilter`):** The single most critical step for model stability. Isoforms must pass minimum count thresholds (`min_feature_expr = 10`) and proportional usage thresholds (`min_feature_prop = 0.10`) across a minimum number of replicates.
* **Testing (`dmTest`):** Executes both gene-level DTU tests (compositional shifts) and transcript-level tests (identifying the specific shifting transcripts).

### 7. Functional Impact (`IsoformSwitchAnalyzeR`)
*Not a rule of this pipeline yet.* Significant DTU genes and transcripts can be passed to `IsoformSwitchAnalyzeR` to predict the biological consequence of the isoform switch (e.g., loss of a protein domain, induction of Nonsense-Mediated Decay, or signal peptide alterations).

</details>

---

## ⚠️ Single-End vs. Paired-End Considerations

While this workflow natively handles both Single-End (SE) and Paired-End (PE) data, Single-End libraries lack the fragment-level pairing information needed to easily disambiguate complex transcript structures.

With SE data, set the `PSICLASS` parameters in `config.yaml` to be significantly more conservative:
* **Voting Depth (`VD`):** Increase to `3.0 - 4.0` to require stronger coverage evidence.
* **Retained Intron Support (`SA`):** Tighten to `1.5 - 2.0` to combat increased intron retention artifacts.
* **Subexon Classifier (`C`):** Lower to `0.03` for stricter precision.
* **Downstream QC:** Rare "novel" mono-exonic transcripts are treated with extreme skepticism unless validated by orthogonal data.

---

## 🛠️ Configuration and Commands

Settings in `config.yaml` (defaults in `local/config/SnakeRNAseq_default.yaml`):

```yaml
STRANDED: "2"                          # 0 unstranded | 1 forward | 2 reverse (TruSeq Stranded); used by every tool
STAR:
  OUT_SAM_STRAND_FIELD: "intronMotif"  # needed by PsiCLASS if STRANDED is 0, and always by SplAdder
USE_TRUSTED_INTRONS: false
PSICLASS:
  MIN_SAMPLES: 5                       # keep the new transcripts found in at least this many samples
  VD: 2.0
  SA: 1.0
  C: 0.05
DRIMSEQ:
  MIN_COUNT: 10
  MIN_PROPORTION: 0.1
DGE:
  LIMMA_DESIGN_FORMULA: "~0+condition"
  LIMMA_CONTRASTS:                     # also used by DRIMSeq
    KO_vs_WT: "KO-WT"
```

| Command | Main results |
| :--- | :--- |
| `snakemake all_kaPSI` | `transcripts_counts.tsv`, `transcripts_tpm.tsv`; the new transcripts are in `kallisto_output/new_transcripts.tsv` |
| `snakemake DREAMSEQ` | `DREAMSEQ/dreamseq_results.tsv` |
| `snakemake all_isoform_switching` | `isoform_switching.rnk`, `plots/all_MAD_diff.csv` (no p-values, does not use the groups) |
| `snakemake all_salmon` | `salmon/<sample>/quant.sf` (annotated transcripts only) |
| `snakemake all_stringtie` | `transcript_count_matrix.csv`, `gene_count_matrix.csv` |
| `snakemake all_spladder` | `out_spladder/merge_graphs_<event>_C3.*` |
| `snakemake all_majiq` | `Majiq/Results/tsv/<sample>_cohort.tsv` (needs MAJIQ v3 and its licence, `MAJIQ_LICENSE_FILE`) |

The programs are in the main environment, `local/env/SnakeRNAseq.yaml` (update it for DRIMSeq), except MAJIQ. With `--use-conda` each rule gets its own.

---

## ⚙️ Technical Requirements & Database Sizes

This module relies on computationally heavy alignment and multi-sample assembly steps. Below are the estimated sizes for the required databases and the recommended hardware configurations.

### Core Database Sizes & RAM Requirements

| Tool | Component / Database | Disk Space (Index/DB) | Expected RAM Usage |
| :--- | :--- | :--- | :--- |
| **`STAR`** | Host Genome (e.g., GRCh38/mm10) | ~27 GB | ~30 GB |
| **`PsiCLASS`** | Cohort Assembly (multi-sample) | Variable (BAMs) | ~16–32 GB |
| **`kallisto`** | Custom Transcriptome Index | < 2 GB | < 4 GB |

### General Tool Requirements
* **CPU / Compute**: The initial host alignment (`STAR`) and consensus assembly (`PsiCLASS`) are highly parallelizable. A compute node with **16–32+ CPU cores** is strongly recommended to keep execution times reasonable for large cohorts.
* **Lightweight Tools**: Utilities like `kallisto` and downstream R packages (`tximport`, `IsoformSwitchAnalyzeR`) are generally memory-efficient. However, running `DRIMSeq` on very large cohorts (100+ samples) with complex designs can be memory-intensive, requiring **8–16 GB RAM** for stability.
* **Storage**: In addition to reference indexes, ensure you have sufficient temporary disk space to store all sample `.bam` alignments simultaneously, as `PsiCLASS` requires concurrent access to all BAMs during the consensus voting stage.
