# Dexamethasone-Responsive Gene Expression in Human Airway Smooth Muscle Cells

## Final Analysis and Methodology Report

- **Dataset:** GEO GSE52778
- **Original study:** Himes et al. (2014)
- **Organism:** *Homo sapiens*
- **Cell type:** Primary human airway smooth muscle cells
- **Analysis type:** Bulk RNA sequencing
- **Comparison:** Dexamethasone-treated versus untreated
- **Experimental design:** Four paired cell lines, eight samples
- **Reference genome:** GRCh37
- **Gene annotation:** Ensembl release 75

---

## Abstract

Glucocorticoids are widely used to manage inflammatory conditions such as asthma. In addition to their anti-inflammatory effects, they influence transcriptional programs in airway structural cells, including airway smooth muscle cells. This project investigates gene expression changes associated with dexamethasone treatment in primary human airway smooth muscle cells using the public bulk RNA-seq dataset GSE52778.

A reproducible RNA-seq workflow was implemented, covering sequencing data retrieval, quality control, read trimming, alignment, gene-level quantification, differential expression analysis and functional enrichment. Reads were aligned to the GRCh37 reference genome using HISAT2, and gene-level counts were generated using featureCounts. Differential expression was assessed with DESeq2 using a paired cell-line design.

The analysis identified 3,853 significantly differentially expressed genes at a Benjamini-Hochberg adjusted p-value below 0.05: 2,135 upregulated and 1,718 downregulated. Established glucocorticoid-responsive genes, including CRISPLD2, DUSP1 and KLF15, showed strong upregulation. Gene Ontology enrichment highlighted processes involving cell adhesion, cytoskeletal organization, extracellular matrix biology and mesenchymal development.

A descriptive donor-level analysis showed consistent expression-change directions for eight selected genes across all four cell lines. Comparison with the original study's Cuffdiff results recovered 307 of 316 original significant genes after gene-symbol alias reconciliation, with concordant directions among the recovered genes.

The results demonstrate substantial agreement with the original study and provide additional functional characterization of the dexamethasone-associated transcriptional response.

---

## 1. Introduction and Research Question

Glucocorticoids are widely used in the treatment of inflammatory diseases, including asthma. Their effects extend beyond immune cells: they can also alter gene expression in airway structural cells and influence processes such as extracellular matrix organization, cellular differentiation and tissue remodeling.

Airway smooth muscle cells contribute to airway structure and function. Understanding how these cells respond transcriptionally to glucocorticoids can provide insight into the molecular processes associated with treatment.

This project investigates transcriptional responses to dexamethasone in primary human airway smooth muscle cells using RNA-sequencing data from Himes et al. (2014).

The central research question is:

**Which genes respond to dexamethasone treatment in human airway smooth muscle cells, and how consistently do the observed expression changes agree with the original published study?**

The project reproduces the untreated-versus-dexamethasone comparison using a modern bulk RNA-seq workflow and extends the analysis through functional enrichment, donor-level expression comparisons and comparison with the original published differential expression results.

---

## 2. Dataset and Experimental Design

### 2.1 Dataset information

The data were obtained from the Gene Expression Omnibus (GEO) under accession GSE52778.

| Attribute | Description |
|---|---|
| GEO accession | GSE52778 |
| Original study | Himes et al. (2014) |
| Organism | *Homo sapiens* |
| Cell type | Primary human airway smooth muscle cells |
| Treatment | Dexamethasone |
| Analysis type | Bulk RNA-seq |
| Reference genome | GRCh37 |
| Gene annotation | Ensembl release 75 |
| Samples analyzed | 8 |
| Biological cell lines | 4 |

The original study examined multiple treatment conditions. This project focuses specifically on the untreated and dexamethasone-treated samples.

### 2.2 Sample design

The dataset contains four cell lines, each represented by an untreated sample and a corresponding dexamethasone-treated sample.

| Cell line | Untreated sample | Dexamethasone sample |
|---|---|---|
| N61311 | SRR1039508 | SRR1039509 |
| N052611 | SRR1039512 | SRR1039513 |
| N080611 | SRR1039516 | SRR1039517 |
| N061011 | SRR1039520 | SRR1039521 |

This paired structure is important because baseline gene expression can differ between individual cell lines. The statistical model therefore accounts for cell-line effects when estimating the treatment-associated expression changes.

---

## 3. Materials and Computational Environment

### 3.1 Computing environment

The analysis was performed on a MacBook Air with Apple M4 hardware and 16 GB of memory.

The workflow used separate environments for command-line bioinformatics tools and R-based statistical analysis.

| Component | Environment or version |
|---|---|
| Operating system | macOS |
| Hardware | Apple M4, 16 GB RAM |
| Command-line environment | Conda |
| Conda environment | `rnaseq` |
| Python in `rnaseq` | 3.11.18 |
| R | 4.6.2 |
| DESeq2 | 1.52.0 |
| clusterProfiler | 4.20.3 |
| AnnotationDbi | 1.74.0 |
| org.Hs.eg.db | 3.23.1 |
| ggplot2 | 4.0.4 |
| pheatmap | 1.0.13 |
| enrichplot | 1.32.1 |
| renv | 1.3.1 |

Exact command-line tool versions are not listed here where they were not captured in the environment checks.

### 3.2 Software

| Analysis stage | Software |
|---|---|
| Data retrieval | SRA Toolkit |
| FASTQ quality assessment | FastQC |
| Read trimming and filtering | fastp |
| Read alignment | HISAT2 |
| BAM processing | SAMtools |
| Gene-level quantification | featureCounts / Subread |
| Differential expression | DESeq2 |
| Visualization | ggplot2, pheatmap |
| Gene identifier mapping | AnnotationDbi, org.Hs.eg.db |
| Functional enrichment | clusterProfiler |
| R dependency management | renv |
| Command-line dependency management | Conda |

### 3.3 Project organization and data management

The project separates analysis scripts, configuration, metadata, reports and generated results.

Large sequencing files, alignment files and reference assets are stored outside the Git repository. Local paths are configured separately so that machine-specific storage locations do not need to be embedded in shared scripts.

The project includes:

- `samples.csv` for sample metadata.
- `environment.yml` for command-line dependencies.
- `renv.lock` for the R package environment.
- `config/` for shared and local path configuration.
- Shell scripts for sequencing data processing.
- R scripts for statistical analysis and downstream interpretation.
- `reports/` for analysis documentation.
- Result tables, QC reports and visualizations.

---

## 4. Methods

### 4.1 Sequencing data retrieval

Sequencing data were retrieved from the Sequence Read Archive (SRA) using the SRA Toolkit.

The workflow used:

1. `prefetch` to retrieve SRA run data.
2. `fasterq-dump` to convert downloaded runs into FASTQ files.

The eight samples correspond to the SRA accessions listed in the experimental design.

Approximately **179.8 million read pairs** were processed across the eight samples.

### 4.2 Read quality control and preprocessing

Initial sequencing quality was assessed using FastQC.

Read preprocessing was performed using fastp, which was used for adapter trimming and quality filtering.

The preprocessing workflow consisted of:

1. Initial FastQC analysis of raw FASTQ files.
2. Adapter trimming and quality filtering with fastp.
3. Post-trimming FastQC analysis.
4. Generation of per-sample quality-control summaries.
5. Comparison of raw and trimmed read quality.

The workflow completed for all eight samples.

The purpose of this stage was to assess read quality and prepare the sequencing data for alignment.

#### Detailed quality-control findings

The raw sequencing reads were assessed using FastQC before preprocessing. Both read directions were examined independently. Initial mean per-base quality scores were approximately Q39–40, with a decline towards the read ends. Localized per-tile quality variation, adapter-associated sequences, elevated duplication estimates and increased ambiguous-base content in R2 were also observed.

Read preprocessing was performed using fastp v1.4.0 with the following settings:

| Parameter | Setting |
|---|---|
| Adapter detection | Automatic paired-end detection |
| Qualified base threshold | Q20 |
| Maximum unqualified-base percentage | 20% |
| Maximum ambiguous bases per read | 5 |
| Minimum retained read length | 30 bp |
| Threads | 4 |

No arbitrary first-base removal, sliding-window trimming or automatic duplicate removal was performed.

For the representative sample documented in the preprocessing report, 22,935,521 read pairs were processed, of which 21,977,189 were retained (95.82%). Q20 bases increased from 98.08% to 99.23%, and Q30 bases increased from 96.05% to 97.59%. GC content remained stable (49.98% before and 49.86% after preprocessing).

A raw-versus-trimmed FastQC comparison showed:

| Metric | R1 raw | R1 trimmed | R2 raw | R2 trimmed |
|---|---:|---:|---:|---:|
| Mean per-base quality (Phred) | 38.24 | 38.68 | 38.04 | 38.61 |
| Final-base mean quality (Phred) | 33.87 | 34.63 | 33.87 | 34.77 |
| Weighted mean GC (%) | 50.02 | 49.91 | 49.92 | 49.82 |
| Maximum per-base N content (%) | 0.327 | 0.025 | 10.684 | 10.611 |

Adapter content decreased after preprocessing. However, elevated R2 ambiguous-base content around position 9 and per-tile quality abnormalities persisted. Sequence duplication estimates also remained elevated. These estimates were not treated as direct evidence of PCR duplication because repeated sequences can naturally arise from highly expressed transcripts in RNA-seq.

The overall QC results support the use of conservative preprocessing while documenting residual read-quality limitations. These observations should be considered when interpreting downstream alignment and expression results.

### 4.3 Reference genome preparation

The analysis used the human GRCh37 reference genome with Ensembl release 75 gene annotation.

The reference assets included:

- GRCh37 reference FASTA.
- Ensembl release 75 GTF annotation.
- HISAT2 genome index.
- Splice-site and exon information used during index preparation.

The reference genome and annotation were maintained separately from the Git repository because of their size.

### 4.4 Read alignment

Trimmed paired-end reads were aligned to the GRCh37 reference genome using HISAT2.

SAMtools was used for:

- Coordinate sorting of alignment files.
- BAM indexing.
- BAM integrity checks.
- Alignment summary generation.

All eight samples aligned successfully, and the resulting BAM files passed the integrity checks.

#### Alignment results

| SRA accession | Overall alignment rate |
|---|---:|
| SRR1039508 | 98.53% |
| SRR1039509 | 98.32% |
| SRR1039512 | 99.04% |
| SRR1039513 | 98.92% |
| SRR1039516 | 99.00% |
| SRR1039517 | 99.02% |
| SRR1039520 | 98.91% |
| SRR1039521 | 98.86% |

Alignment rates ranged from 98.32% to 99.04%.

These results indicate that the sequencing reads aligned successfully to the selected reference genome.

### 4.5 Gene-level quantification

Gene-level read quantification was performed using featureCounts from the Subread package.

The counting configuration used:

- Paired-end read counting.
- Exon-level features.
- Ensembl gene identifiers.
- Unstranded counting (`-s 0`).
- Ensembl release 75 GTF annotation.

The annotation contained:

- 63,677 genes.
- 1,306,656 exon features.

The resulting count matrix contained eight sample columns.

#### Feature assignment results

| Sample | Assigned read pairs | Assignment rate |
|---|---:|---:|
| SRR1039508 | 18,827,098 | 80.0% |
| SRR1039509 | 17,055,878 | 80.4% |
| SRR1039512 | 22,580,486 | 81.2% |
| SRR1039513 | 13,269,244 | 82.2% |
| SRR1039516 | 21,289,519 | 80.7% |
| SRR1039517 | 26,966,677 | 81.8% |
| SRR1039520 | 16,658,326 | 81.1% |
| SRR1039521 | 18,436,512 | 82.0% |

The count matrix contained 31,860 genes with nonzero total counts across the eight samples. All-zero rows were removed before differential expression analysis.

### 4.6 Differential expression analysis

Differential expression analysis was performed using DESeq2.

The experimental design was:

`~ cell_line + treatment`

This model accounts for baseline expression differences between cell lines while estimating the treatment effect.

The contrast was:

`dexamethasone vs untreated`

The significance threshold was a Benjamini-Hochberg adjusted p-value below 0.05.

Positive log2 fold changes represent increased expression following dexamethasone treatment. Negative log2 fold changes represent decreased expression.

The analysis generated:

- Complete differential expression results.
- Significant differential expression results.
- Size-factor-normalized counts.
- Dispersion estimates.
- MA plot.
- Principal component analysis (PCA).
- Sample-to-sample distance heatmap.
- Fitted DESeq2 object.
- R session information.

### 4.7 Functional enrichment analysis

Gene Ontology Biological Process over-representation analysis was performed separately for upregulated and downregulated gene sets using clusterProfiler.

Gene identifiers were mapped from Ensembl IDs to Entrez IDs using AnnotationDbi and org.Hs.eg.db.

The enrichment analysis used detected and eligible genes as the background universe.

The analysis applied:

- GO ontology: Biological Process (`BP`).
- Multiple-testing correction: Benjamini-Hochberg.
- Adjusted p-value threshold: 0.05.
- q-value cutoff: 0.20.

Enrichment results were generated separately for upregulated and downregulated genes, with corresponding tables and visualizations.

### 4.8 Donor-level expression comparison

A separate descriptive comparison was performed for eight selected genes across the four cell lines.

For each selected gene and cell line, the comparison used normalized expression values to calculate:

`log2((dex_normalized_count + 1) / (untreated_normalized_count + 1))`

This analysis examined whether the direction of expression change was consistent across individual cell lines.

It was not treated as a set of independent statistical tests. The primary differential expression inference remains the paired DESeq2 model.

### 4.9 Comparison with the original study

The DESeq2 results were compared with the original study's published Cuffdiff results.

The original differential expression file contained 23,273 rows, including 316 significant genes.

The original Cuffdiff fold-change convention was opposite to the direction used in this project. Its fold changes were therefore sign-reversed to align with the dexamethasone-versus-untreated DESeq2 contrast.

Gene-symbol reconciliation was performed to account for changes in gene nomenclature and aliases.

This comparison evaluates agreement between two analysis approaches applied to the same underlying study dataset. It is not independent external validation.

---

## 5. Results

### 5.1 Differential expression

The DESeq2 analysis identified **3,853 significant genes** at an adjusted p-value below 0.05.

| Metric | Result |
|---|---:|
| Genes with nonzero total counts | 31,860 |
| Significant genes | 3,853 |
| Upregulated genes | 2,135 |
| Downregulated genes | 1,718 |

The results indicate a substantial transcriptional response to dexamethasone in the analyzed airway smooth muscle cells.

The direction of differential expression was defined as dexamethasone relative to untreated control.

### 5.2 Established glucocorticoid-responsive genes

Three biologically relevant genes were examined in detail.

| Gene | log2 fold change | Adjusted p-value | Direction |
|---|---:|---:|---|
| CRISPLD2 | +2.630907 | 6.248125 × 10⁻⁴⁷ | Upregulated |
| DUSP1 | +2.968112 | 1.284323 × 10⁻¹²⁴ | Upregulated |
| KLF15 | +4.544458 | 9.171339 × 10⁻¹⁰³ | Upregulated |

All three genes showed strong positive expression changes following dexamethasone treatment.

**CRISPLD2** was a key gene in the original Himes et al. study and was also recovered as significantly upregulated in this analysis.

**DUSP1** is associated with regulation of MAPK signaling and showed strong upregulation following dexamethasone treatment.

**KLF15** showed a substantial positive fold change, supporting its identification as another strongly dexamethasone-responsive gene.

### 5.3 PCA and sample relationships

PCA of variance-stabilized expression data showed treatment-associated separation.

| Component | Variance explained |
|---|---:|
| PC1 | 49% |
| PC2 | 24% |
| Combined | 73% |

The first two principal components explained 73% of the observed variance.

The sample-distance heatmap also showed treatment-associated clustering.

These visualizations support the presence of a treatment-associated expression pattern. They should be interpreted alongside the paired experimental design and the formal DESeq2 results.

### 5.4 Gene Ontology enrichment

The GO Biological Process analysis identified:

| Enrichment result | Number of significant terms |
|---|---:|
| Upregulated gene set | 387 |
| Downregulated gene set | 410 |

#### Upregulated genes

Prominent enriched biological processes included:

- Cell-substrate adhesion.
- Cellular response to peptide hormone stimulus.
- Actin filament organization.
- Response to peptide hormone.
- Oxidative stress response.
- Cell-matrix adhesion.
- Extracellular matrix organization.
- Muscle system process.

These results suggest that dexamethasone-associated transcriptional changes involve cellular adhesion, cytoskeletal organization, extracellular matrix biology and responses to hormonal stimuli.

#### Downregulated genes

Prominent enriched processes included:

- Ear development.
- Mesenchyme development.
- Sensory organ morphogenesis.
- Inner ear development.
- Extracellular matrix organization.
- Mesenchymal cell differentiation.
- Ossification.
- Tissue remodeling.
- Epithelial-mesenchymal transition-related processes.

Developmental GO terms such as ear development should not be interpreted as evidence of a direct effect on ear tissue. Such terms can arise because genes involved in broader developmental and mesenchymal processes are shared across multiple annotated biological processes.

Similarly, enrichment of a GO term does not establish that the entire process is activated or inhibited. The analysis identifies over-representation of genes associated with the term.

#### Biological interpretation

The enrichment results point to changes in several interconnected biological themes:

1. Cell adhesion and interaction with the extracellular matrix.
2. Cytoskeletal and actin organization.
3. Hormone-responsive transcription.
4. Mesenchymal and developmental gene programs.
5. Tissue remodeling.

These findings are relevant to the biology of airway smooth muscle cells, although enrichment analysis alone cannot establish the underlying mechanisms.

### 5.5 Donor-level expression consistency

Eight selected genes were compared across all four cell lines.

| Direction | Genes |
|---|---|
| Increased in all four cell lines | FAM107A, ITGA10, PDPN, ROCK1, MYL9 |
| Decreased in all four cell lines | COL1A1, POSTN, MMP10 |

All 32 gene-by-cell-line comparisons agreed in direction with the corresponding DESeq2 treatment effect.

This provides a descriptive indication that the selected expression changes were not driven solely by one cell line.

However, these comparisons do not replace formal statistical testing or establish generalizability beyond the four cell lines.

---

## 6. Comparison with the Original Himes et al. Study

The original Cuffdiff analysis identified 316 significant genes.

The comparison with the DESeq2 results initially revealed differences in gene identifiers and the number of significant genes. Gene-symbol alias reconciliation was therefore performed before assessing overlap.

### 6.1 Significant gene recovery

| Comparison metric | Result |
|---|---:|
| Original significant Cuffdiff genes | 316 |
| DESeq2 significant genes mapped to symbols | 3,719 |
| Direct significant gene overlap | 286 |
| Original-only significant genes before alias recovery | 30 |
| Original genes recovered after alias mapping | 307 |
| Original significant genes recovered | 97.15% |

Alias mapping recovered 21 of the 30 original-only genes.

The remaining nine were not recovered through the alias mapping performed in this analysis.

### 6.2 Direction-of-change agreement

All 286 directly overlapping genes showed concordant directions of change after accounting for the opposite original fold-change convention.

All 21 additional genes recovered through alias mapping also showed concordant directions.

Overall:

**307 of 307 recovered genes had matching directions of change.**

### 6.3 Fold-change correlation

For the 307 recovered significant genes, fold-change correlation was:

| Metric | Correlation |
|---|---:|
| Pearson | 0.996168 |
| Spearman | 0.9921175 |

These values indicate strong agreement in estimated fold changes among the recovered significant genes.

This correlation was calculated on the selected recovered significant gene set, not across the entire transcriptome. It should therefore not be interpreted as genome-wide independent validation.

### 6.4 Interpretation

The high recovery rate and direction agreement suggest that the DESeq2 analysis reproduces much of the original study's significant gene-level signal.

Differences in the total number of significant genes may reflect differences in:

- Differential expression methods.
- Statistical assumptions and dispersion estimation.
- Gene annotation and identifier versions.
- Gene-symbol changes and aliases.
- Filtering and multiple-testing behavior.

The original study used TopHat 2.0.4, Cufflinks 2.0.2 and Cuffdiff 2.0.2, with a different annotation framework.

The comparison therefore demonstrates methodological agreement while also highlighting the importance of gene identifier harmonization.

---

## 7. Discussion

The analysis identified a broad transcriptional response to dexamethasone in primary human airway smooth muscle cells.

Several established glucocorticoid-responsive genes, including CRISPLD2, DUSP1 and KLF15, were strongly upregulated.

The enrichment analysis suggests that the response involves biological processes associated with cell adhesion, cytoskeletal organization, extracellular matrix biology, hormone responses and mesenchymal differentiation.

These functional categories are relevant to the structural and remodeling properties of airway smooth muscle cells. However, the enrichment results describe associations among differentially expressed genes and do not establish causal mechanisms.

The donor-level comparison showed consistent directions of change for eight selected genes across all four cell lines. This provides an additional descriptive view of the treatment response, while the DESeq2 model remains the primary statistical analysis.

The comparison with the original Cuffdiff analysis recovered 307 of the original 316 significant genes after gene-symbol alias reconciliation. All recovered genes showed concordant directions of change after harmonizing fold-change conventions.

Taken together, the findings support the reproducibility of major transcriptional responses reported in the original study while providing additional functional and donor-level characterization.

---

## 8. Limitations

Several limitations should be considered when interpreting the results.

1. **Small biological sample size:** The analysis includes four paired cell lines. Although the paired design accounts for cell-line baseline differences, the number of biological replicates is limited.

2. **Reference annotation:** The analysis uses GRCh37 and Ensembl release 75. Results may differ with newer reference genomes and annotations.

3. **Methodological differences:** DESeq2 and Cuffdiff use different statistical frameworks, so exact agreement in significance calls is not expected.

4. **Gene identifier reconciliation:** Gene-symbol aliases and annotation changes can affect apparent overlap between studies.

5. **GO interpretation:** Enrichment results identify associations and do not establish causality, pathway activation or pathway inhibition.

6. **Same-dataset comparison:** Agreement with the original study is a methodological comparison using the same underlying dataset, not validation in an independent cohort.

7. **Selected donor-level genes:** The donor-level consistency analysis was performed on eight selected genes and should not be generalized to every differentially expressed gene.

---

## 9. Reproducibility and Workflow Execution

### 9.1 Workflow overview

The analysis follows this sequence:

1. Retrieve SRA sequencing data.
2. Convert SRA files to FASTQ.
3. Perform initial read-quality assessment.
4. Trim adapters and filter reads.
5. Perform post-trimming quality assessment.
6. Align reads to the GRCh37 reference genome.
7. Sort, index and validate BAM files.
8. Quantify gene-level read counts.
9. Construct the count matrix and sample metadata.
10. Perform DESeq2 differential expression analysis.
11. Generate expression visualizations.
12. Perform GO Biological Process enrichment.
13. Compare selected genes across cell lines.
14. Compare DESeq2 results with the original Cuffdiff results.

### 9.2 Environment management

The project records command-line dependencies in `environment.yml` and R dependencies in `renv.lock`.

The R environment was verified using R 4.6.2, matching the version recorded in `renv.lock` and the analysis session information. `renv::status()` reported: 'No issues found -- the project is in a consistent state.' Running the project with a different R version, such as R 4.5.3, may report a version mismatch.

The command-line environment is managed through the Conda environment named `rnaseq`.

Machine-specific paths are kept in local configuration rather than embedded in shared scripts.

### 9.3 Data and repository organization

The repository contains sample metadata, configuration, analysis scripts, reports and portable analysis outputs.

Large raw FASTQ files, BAM files and reference genome assets are maintained outside the Git repository. These files must be obtained from the relevant public archives and configured locally before reproducing the complete workflow.

The project includes:

- Sample metadata in `samples.csv`.
- Command-line dependency specification in `environment.yml`.
- R dependency lockfile in `renv.lock`.
- Shared and local path configuration.
- Shell scripts for sequencing data processing.
- R scripts for differential expression and downstream analysis.
- QC reports and alignment summaries.
- Count matrices and result tables.
- Analysis reports and session information.

### 9.4 Reproducibility considerations

A reproducible execution requires the same sample accessions, reference genome, annotation release, software environments and analysis parameters.

The use of explicit configuration files and dependency records helps separate the analysis workflow from machine-specific storage locations.

The original results documented in this report are outputs of the completed analysis. Re-running the workflow may regenerate these outputs.

---

## 10. Conclusion

This project implemented a bulk RNA-seq workflow to investigate dexamethasone-responsive gene expression in primary human airway smooth muscle cells using GEO dataset GSE52778.

The analysis identified 3,853 significant genes, including strong upregulation of CRISPLD2, DUSP1 and KLF15. Functional enrichment highlighted changes in adhesion, cytoskeletal organization, extracellular matrix biology and mesenchymal-associated processes.

Donor-level comparisons showed consistent expression-change directions for eight selected genes across all four cell lines.

Comparison with the original Himes et al. Cuffdiff results recovered 307 of 316 original significant genes after alias reconciliation, with concordant directions of change among all recovered genes.

Overall, the project demonstrates an end-to-end computational workflow for bulk RNA-seq analysis, including sequencing data preprocessing, alignment, gene quantification, differential expression, functional interpretation and comparison with published transcriptomic results.

---

## 11. References

Himes, B. E., et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* PLOS ONE.

https://doi.org/10.1371/journal.pone.0099625

Gene Expression Omnibus. GSE52778.

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778

DESeq2: Love, M. I., Huber, W., and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.

https://doi.org/10.1186/s13059-014-0550-8

HISAT2: Kim, D., et al. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37, 907–915.

https://doi.org/10.1038/s41587-019-0201-4

clusterProfiler: Wu, T., et al. (2021). clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. *The Innovation*, 2(3), 100141.

https://doi.org/10.1016/j.xinn.2021.100141
