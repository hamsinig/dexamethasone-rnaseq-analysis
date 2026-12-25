
# Dexamethasone-Responsive Gene Expression in Human Airway Smooth Muscle Cells

## Overview

This project investigates transcriptional changes associated with dexamethasone treatment in primary human airway smooth muscle cells using bulk RNA sequencing.

The analysis uses the publicly available GSE52778 dataset from Himes et al. (2014). A reproducible workflow was implemented for read quality control, preprocessing, alignment, gene-level quantification, differential expression, functional enrichment and comparison with the original published results.

## Biological Question

**Which genes respond to dexamethasone treatment in human airway smooth muscle cells, and how consistently do the observed expression changes agree with the original study?**

## Dataset

- **Study:** Himes et al. (2014)
- **GEO accession:** GSE52778
- **Organism:** Homo sapiens
- **Cell type:** Primary human airway smooth muscle cells
- **Treatment:** Dexamethasone versus untreated control
- **Samples:** 8
- **Biological cell lines:** 4 paired cell lines
- **Reference genome:** GRCh37
- **Gene annotation:** Ensembl release 75

Publication:

Himes, B. E., et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* PLOS ONE.

https://doi.org/10.1371/journal.pone.0099625

Dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778

## Experimental Design

Four airway smooth muscle cell lines were analyzed, each with an untreated and dexamethasone-treated sample.

| Cell line | Untreated | Dexamethasone |
|---|---|---|
| N61311 | SRR1039508 | SRR1039509 |
| N052611 | SRR1039512 | SRR1039513 |
| N080611 | SRR1039516 | SRR1039517 |
| N061011 | SRR1039520 | SRR1039521 |

The paired design accounts for baseline expression differences between cell lines.

## Analysis Workflow

1. **Data acquisition:** Retrieve sequencing data from the NCBI Sequence Read Archive using SRA Toolkit.
2. **Quality control:** Assess raw reads using FastQC.
3. **Preprocessing:** Perform adapter trimming and quality filtering using fastp.
4. **Alignment:** Align paired-end reads to GRCh37 using HISAT2.
5. **Alignment processing:** Sort, index and validate BAM files using SAMtools.
6. **Gene quantification:** Count reads using featureCounts with Ensembl release 75 annotation.
7. **Differential expression:** Fit a paired DESeq2 model using `~ cell_line + treatment`.
8. **Functional enrichment:** Perform Gene Ontology Biological Process over-representation analysis using clusterProfiler.
9. **Donor-level comparison:** Examine expression changes for selected genes across the four cell lines.
10. **Published-study comparison:** Compare DESeq2 findings with the original Cuffdiff results, including gene-symbol alias reconciliation.

## Key Results

### Differential expression

| Metric | Result |
|---|---:|
| Genes tested | 31,860 |
| Significant DEGs | 3,853 |
| Upregulated | 2,135 |
| Downregulated | 1,718 |

Significance was defined using a Benjamini-Hochberg adjusted p-value below 0.05.

### Selected glucocorticoid-responsive genes

| Gene | log2 fold change | Adjusted p-value |
|---|---:|---:|
| CRISPLD2 | +2.6309 | 6.248 × 10⁻⁴⁷ |
| DUSP1 | +2.9681 | 1.284 × 10⁻¹²⁴ |
| KLF15 | +4.5445 | 9.171 × 10⁻¹⁰³ |

All three genes were significantly upregulated following dexamethasone treatment.

### Functional enrichment

GO Biological Process analysis identified:

- 387 significant terms for upregulated genes.
- 410 significant terms for downregulated genes.

Prominent biological themes included cell adhesion, actin organization, extracellular matrix biology, hormone responses and mesenchymal-associated processes.

### Donor-level consistency

Eight selected genes were examined across four cell lines.

- Five genes increased in all four donors.
- Three genes decreased in all four donors.
- All 32 gene-by-donor comparisons agreed in direction with the corresponding DESeq2 treatment effect.

These comparisons are descriptive and do not represent independent statistical tests.

### Comparison with the original study

The original Cuffdiff results contained 316 significant genes.

After direct gene-symbol comparison and subsequent alias reconciliation:

- 286 genes overlapped directly.
- 21 additional original genes were recovered through alias mapping.
- 307 of 316 original significant genes were recovered (97.15%).
- All 307 recovered genes showed concordant directions of change.

This is a comparison of methods applied to the same underlying study dataset, not independent external validation.

## Repository Structure

```text
dexamethasone-rnaseq-analysis/
├── config/
│   └── paths.sh
├── reports/
│   ├── final_analysis_report.md
│   └── qc/
├── results/
│   ├── figures/
│   └── tables/
│       ├── differential_expression/
│       ├── enrichment/
│       └── original_study/
├── scripts/
│   ├── preprocess_sample.sh
│   ├── preprocess_remaining.sh
│   ├── align_samples.sh
│   ├── count_reads.sh
│   ├── differential_expression.R
│   ├── prepare_enrichment_lists.R
│   ├── map_enrichment_ids.R
│   ├── run_go_enrichment.R
│   ├── build_gene_interpretation_table.R
│   ├── compare_donor_expression.R
│   └── compare_original_deseq2.R
├── samples.csv
├── environment.yml
├── renv.lock
├── .Rprofile
└── .gitignore
```

## Reproducibility

The project uses two environment specifications:

- `environment.yml` for command-line bioinformatics tools.
- `renv.lock` for R package versions.

Machine-specific paths are maintained separately in a local configuration file and are not intended to be committed.

The repository retains analysis scripts, sample metadata, portable result tables, figures and selected quality-control reports.

Large sequencing files, reference genome files, alignment files and intermediate objects are not intended to be committed.

Refer to `reports/final_analysis_report.md` for the complete methods, results, interpretation and limitations.

## Limitations

- The analysis includes only four paired biological cell lines.
- The reference assembly and annotation are GRCh37 and Ensembl release 75.
- DESeq2 and Cuffdiff use different statistical frameworks.
- Gene-symbol aliases and annotation changes affect direct overlap comparisons.
- GO enrichment does not establish causality or pathway activation.
- Agreement with the original study is not independent validation.
- Donor-level comparisons cover eight selected genes rather than the complete transcriptome.

## References

Himes, B. E., et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* PLOS ONE.

https://doi.org/10.1371/journal.pone.0099625

GEO: GSE52778

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778
