# Reproducibility Guide

## Dexamethasone RNA-seq Analysis — GSE52778

This document describes how to reproduce the RNA-seq processing and downstream analysis in this repository, from public sequencing reads through differential expression and functional enrichment.

The analysis uses paired-end RNA-seq data from human airway smooth muscle cells treated with dexamethasone or left untreated.

---

## 1. Project overview

**Study:** GSE52778
**Organism:** *Homo sapiens*
**Reference genome:** GRCh37
**Gene annotation:** Ensembl release 75
**Experimental design:** Four paired cell lines, each with an untreated and dexamethasone-treated sample.

The differential expression model accounts for the paired cell-line structure:

```r
~ cell_line + treatment
```

The workflow consists of:

1. Downloading sequencing reads from the Sequence Read Archive (SRA).
2. Quality control and adapter/quality trimming.
3. Alignment to GRCh37 using HISAT2.
4. Gene-level read counting using featureCounts.
5. Differential expression analysis using DESeq2.
6. Gene identifier mapping and GO Biological Process enrichment.
7. Selected pathway-gene interpretation.
8. Donor-level expression comparison.
9. Comparison with the original study's Cuffdiff results.

## 2. Repository setup

Clone the repository:

```bash
git clone https://github.com/hamsinig/dexamethasone-rnaseq-analysis.git
cd dexamethasone-rnaseq-analysis
```

The repository contains analysis scripts, configuration files, sample metadata, reference splice-site/exon helper files, result tables, figures, and the original-study comparison input.

Large sequencing files, genome reference files, and HISAT2 index files are stored separately and are not included in the repository.

## 3. Sample metadata

The eight samples are defined in `samples.csv`.

| Sample | SRA accession | Cell line | Treatment |
|---|---|---|---|
| control_1 | SRR1039508 | N61311 | Untreated |
| dex_1 | SRR1039509 | N61311 | Dexamethasone |
| control_2 | SRR1039512 | N052611 | Untreated |
| dex_2 | SRR1039513 | N052611 | Dexamethasone |
| control_3 | SRR1039516 | N080611 | Untreated |
| dex_3 | SRR1039517 | N080611 | Dexamethasone |
| control_4 | SRR1039520 | N061011 | Untreated |
| dex_4 | SRR1039521 | N061011 | Dexamethasone |

Each cell line contributes one untreated and one treated sample.

## 4. Software requirements

### 4.1 Command-line environment

Create the Conda environment:

```bash
conda env create -f environment.yml
conda activate rnaseq
```

The environment specification includes:

- Python 3.11
- SRA Toolkit
- FastQC
- fastp
- HISAT2
- Subread / featureCounts
- SAMtools
- MultiQC
- pandas
- matplotlib

Confirm tool availability:

```bash
for tool in prefetch fasterq-dump fastqc fastp hisat2 hisat2-build samtools featureCounts; do
    printf '%-20s' "$tool"
    command -v "$tool" || echo "NOT FOUND"
done
```

### 4.2 R environment

The R analysis uses the package versions recorded in `renv.lock`.

The environment used for the completed analysis was:

- R 4.6.2
- Bioconductor 3.23
- DESeq2 1.52.0
- clusterProfiler 4.20.3
- AnnotationDbi 1.74.0
- org.Hs.eg.db

Use a compatible R installation matching the version recorded in `renv.lock`.

Restore the R environment from the repository root:

```r
install.packages("renv")
renv::restore()
renv::status()
```

The `renv.lock` file is the package-version reference for the R analysis. Do not regenerate or overwrite it as part of an ordinary reproduction run.

## 5. Data and reference setup

### 5.1 Configure the data directory

The project uses `config/paths.sh` to resolve its data directories. Machine-specific configuration belongs in the ignored file `config/local_paths.sh`.

Create that file:

```bash
cat > config/local_paths.sh <<'EOF'
: "${DATA_DIR:=/path/to/dexamethasone-rnaseq}"
EOF
```

Replace `/path/to/dexamethasone-rnaseq` with the directory where the external data will be stored.

Load the configuration:

```bash
source config/paths.sh
```

The expected directory structure is:

```text
dexamethasone-rnaseq/
├── raw/
│   └── fastq/
├── trimmed/
├── reference/
│   └── hisat2_index/
├── aligned/
├── counts/
├── logs/
└── tmp/
```

### 5.2 Reference genome and annotation

The completed analysis used the GRCh37 primary assembly and Ensembl release 75 gene annotation.

| File | Reference |
|---|---|
| `Homo_sapiens.GRCh37.75.dna.primary_assembly.fa` | GRCh37 primary assembly FASTA |
| `Homo_sapiens.GRCh37.75.gtf` | Ensembl release 75 gene annotation |

Expected locations:

```text
$REFERENCE_DIR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa
$REFERENCE_DIR/Homo_sapiens.GRCh37.75.gtf
```

The original reference files used in the completed analysis had these SHA-256 checksums:

```text
3a3872e7bdd1532fdbfbc3afd70c04ff8a12a109319ae050c91d962f32e16a4f  Homo_sapiens.GRCh37.75.dna.primary_assembly.fa
84a3e413718ccfb793943a5c62b794042b51fc617808665518486b6a944156a  Homo_sapiens.GRCh37.75.gtf
```

Download the corresponding files from the Ensembl release 75 archive:

```bash
source config/paths.sh
mkdir -p "$REFERENCE_DIR"

curl -fL   https://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz   -o "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"

curl -fL   https://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz   -o "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.gtf.gz"

gzip -dk "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz"
gzip -dk "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.gtf.gz"
```

Verify the uncompressed files:

```bash
shasum -a 256 \
  "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa" \
  "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.gtf"
```

The checksums should match the values listed above. Do not substitute a GRCh38 reference or a different Ensembl annotation release.

**Provenance note:** The exact original download commands were not recovered from the project history. The URLs above identify the corresponding Ensembl release 75 archive files; the checksums provide a way to verify that the downloaded files match those used for the completed analysis.

### 5.3 HISAT2 index

The alignment script expects the HISAT2 index prefix:

```text
$REFERENCE_DIR/hisat2_index/grch37
```

The completed analysis used the eight-component `.ht2` index:

```text
grch37.1.ht2
grch37.2.ht2
grch37.3.ht2
grch37.4.ht2
grch37.5.ht2
grch37.6.ht2
grch37.7.ht2
grch37.8.ht2
```

The repository also contains the helper files used by the alignment workflow:

```text
data/reference/splice_sites.txt
data/reference/exons.txt
```

The alignment workflow passes `splice_sites.txt` to HISAT2 as the known-splice-site input. The gene-counting workflow uses the Ensembl GTF. The exon helper file is retained in the repository as part of the reference-preparation assets.

To rebuild the index from the same GRCh37 FASTA, run:

```bash
source config/paths.sh
mkdir -p "$REFERENCE_DIR/hisat2_index"

hisat2-build \
  -p 4 \
  --ss "$SPLICE_SITES" \
  --exon "$EXONS" \
  "$REFERENCE_DIR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa" \
  "$HISAT2_INDEX"
```

This is a reproducible index-build procedure for the supplied FASTA and helper files. The exact command used to create the historical index was not recovered, so this should not be interpreted as a record of the original build command.

Check that the index can be read:

```bash
hisat2-inspect "$HISAT2_INDEX" >/dev/null
```

The alignment script also checks for all eight index components before starting alignment.

## 6. Download and preprocess sequencing reads

The preprocessing script accepts one SRA accession at a time:

```bash
bash scripts/preprocess_sample.sh SRR1039508
```

It performs the following steps:

1. Downloads the SRA accession using `prefetch`.
2. Converts the SRA file to paired FASTQ files using `fasterq-dump`.
3. Runs FastQC on the raw reads.
4. Trims adapters and low-quality reads using fastp.
5. Runs FastQC on the trimmed reads.
6. Generates QC summary tables and comparison reports.

The script uses four threads and the following fastp filtering parameters:

- Qualified quality Phred threshold: 20
- Maximum unqualified percentage: 20
- Maximum ambiguous bases: 5
- Minimum read length: 30
- Paired-end adapter detection enabled

To process all eight accessions in `samples.csv`:

```bash
tail -n +2 samples.csv | cut -d',' -f2 | while read -r accession; do
    bash scripts/preprocess_sample.sh "$accession"
done
```

The script writes raw FASTQ files under `$FASTQ_DIR`, trimmed reads under `$TRIMMED_DIR`, and QC reports under `reports/qc/`.

## 7. Read alignment

After preprocessing all eight samples, run:

```bash
bash scripts/align_samples.sh
```

The script processes all accessions in `samples.csv` by default. It can also process a single accession:

```bash
bash scripts/align_samples.sh SRR1039508
```

The alignment workflow uses:

- HISAT2
- Four threads
- The GRCh37 HISAT2 index
- The known splice-site file `data/reference/splice_sites.txt`
- SAMtools sorting and indexing

The resulting coordinate-sorted BAM files and their indexes are stored under:

```text
$DATA_DIR/aligned/
```

The script validates temporary BAM files using `samtools quickcheck` before publishing the final files.

## 8. Gene-level read counting

Once all eight BAM files are available, run:

```bash
bash scripts/count_reads.sh
```

The script reads sample accessions from `samples.csv` and uses featureCounts with the following settings:

```bash
featureCounts \
    -T 4 \
    -p \
    --countReadPairs \
    -s 0 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$TMP_OUTPUT" \
    "${BAMS[@]}"
```

These settings specify:

- Paired-end sequencing.
- Counting read pairs as fragments.
- Unstranded counting (`-s 0`).
- Exon-level features.
- Grouping by Ensembl `gene_id`.

The output files are:

```text
results/counts/gene_counts.txt
results/counts/gene_counts.txt.summary
```

**Important:** The counting script refuses to overwrite existing count outputs. The repository already contains the completed count matrix. If you want to regenerate it, first back up or move the existing `gene_counts.txt` and `gene_counts.txt.summary` files outside the output location; then rerun the counting script. Do not delete the committed count matrix unless you have a verified backup.

## 9. Differential expression analysis

Run:

```bash
Rscript scripts/differential_expression.R
```

The script uses DESeq2 and the paired design:

```r
~ cell_line + treatment
```

Inputs:

```text
results/counts/gene_counts.txt
samples.csv
```

Principal outputs:

```text
results/tables/differential_expression/
├── deseq2_all_results.csv
├── deseq2_significant_results.csv
├── normalized_counts.csv
├── dds_object.rds
└── session_info.txt
```

Figures:

```text
results/figures/
├── dispersion_plot.png
├── ma_plot.png
├── pca_samples.png
└── sample_distance_heatmap.png
```

The script supports `--force` to intentionally replace existing outputs.

## 10. Functional enrichment analysis

Run the following scripts in order:

### 10.1 Prepare enrichment gene lists

```bash
Rscript scripts/prepare_enrichment_lists.R
```

This generates upregulated and downregulated gene lists and the background gene list.

### 10.2 Map Ensembl identifiers

```bash
Rscript scripts/map_enrichment_ids.R
```

This uses AnnotationDbi and org.Hs.eg.db to map Ensembl identifiers to gene identifiers used for enrichment.

### 10.3 Run GO Biological Process enrichment

```bash
Rscript scripts/run_go_enrichment.R
```

This uses clusterProfiler and org.Hs.eg.db to perform GO Biological Process enrichment and generate enrichment tables and plots.

The enrichment outputs are stored under:

```text
results/tables/enrichment/
results/figures/
```

The differential-expression, enrichment-list preparation, identifier-mapping, GO-enrichment, and original-study comparison scripts support `--force` for intentional output replacement. The donor-level comparison script uses staged output and backup/rollback handling but does not accept `--force`. The selected pathway-gene interpretation script does not accept command-line arguments and writes its outputs directly.

Use `--force` only when you intend to regenerate outputs. Check the relevant script before rerunning it over existing results.

## 11. Additional analyses

After the enrichment outputs have been generated, run the remaining analyses.

### 11.1 Selected pathway-gene interpretation

```bash
Rscript scripts/build_gene_interpretation_table.R
```

This produces:

```text
results/tables/enrichment/selected_pathway_gene_interpretation.csv
results/tables/enrichment/unmapped_pathway_genes.csv
```

### 11.2 Donor-level expression comparison

```bash
Rscript scripts/compare_donor_expression.R
```

This compares the expression direction of selected genes across the four paired cell lines.

Outputs:

```text
results/tables/enrichment/donor_level_expression_comparison.csv
results/tables/enrichment/donor_level_expression_summary.csv
```

### 11.3 Comparison with the original study

The original Cuffdiff result file is included in the repository:

```text
results/tables/original_study/GSE52778_Dex_vs_Untreated_gene_exp.diff.gz
```

Run:

```bash
Rscript scripts/compare_original_deseq2.R
```

This compares the DESeq2 results with the original study's Cuffdiff results, including identifier reconciliation and fold-change direction checks.

The comparison outputs are written under:

```text
results/tables/original_study/
```

The script supports `--force` when existing comparison outputs should intentionally be replaced.

**Interpretation note:** This is a comparison against results from the same study and dataset, not an independent external validation.

## 12. Expected results

The completed analysis reported:

| Result | Value |
|---|---:|
| Genes tested by DESeq2 | 31,860 |
| Significant genes | 3,853 |
| Upregulated genes | 2,135 |
| Downregulated genes | 1,718 |
| Upregulated GO BP terms | 387 |
| Downregulated GO BP terms | 410 |

Selected genes with positive dexamethasone-associated log2 fold changes included:

- CRISPLD2
- DUSP1
- KLF15

The donor-level comparison evaluated eight selected genes across four cell lines. All 32 gene-by-donor expression directions agreed with the corresponding DESeq2 treatment-effect direction.

The comparison with the original Cuffdiff results recovered 307 of 316 original significant genes after direct and alias-based matching. This comparison should not be interpreted as independent validation.

These values are reference results for checking a reproduction. Small differences can arise from software versions, reference differences, or changes in the analysis environment.

## 13. Reproducing only the downstream analysis

The repository includes the gene-count matrix and the original Cuffdiff comparison input. Therefore, the statistical and downstream analyses can be reproduced without downloading the raw sequencing reads or rebuilding the alignment files.

For a downstream-only run:

1. Clone the repository.
2. Restore the R environment using `renv`.
3. Confirm that `results/counts/gene_counts.txt` is present.
4. Run the differential expression script.
5. Run the enrichment scripts in order.
6. Run the selected pathway, donor-level, and original-study comparison scripts.

This route reproduces the statistical and downstream analyses from the committed count matrix. It does not independently reproduce the raw-read processing, alignment, or counting stages.

The repository also contains previously generated downstream outputs. Several scripts stop when their output files already exist unless `--force` is supported and supplied. Before rerunning a script, inspect its existing outputs and its overwrite behavior. Do not use `--force` indiscriminately; it intentionally replaces outputs.

## 14. Reproducibility and limitations

- The raw FASTQ, trimmed FASTQ, BAM, reference FASTA, GTF, and HISAT2 index files are not distributed in the repository.
- The sample accessions and metadata are recorded in `samples.csv`.
- Machine-specific data paths are configured through the ignored `config/local_paths.sh`.
- The GRCh37 FASTA and Ensembl 75 GTF checksums are recorded in this document.
- The original HISAT2 index-generation command and original reference download commands were not recovered.
- The analysis uses four paired cell lines, which limits the biological sample size.
- The original-study comparison uses results from the same dataset and is not independent validation.
- Reproducing the exact numerical results requires matching the reference files, software versions, parameters, and input data.

For the biological interpretation, methods, results, and limitations, refer to `reports/final_analysis_report.md`.

---

## 15. Main scripts

| Script | Purpose |
|---|---|
| `preprocess_sample.sh` | SRA download, FASTQ conversion, QC and trimming |
| `align_samples.sh` | HISAT2 alignment and BAM sorting/indexing |
| `count_reads.sh` | featureCounts gene-level counting |
| `differential_expression.R` | DESeq2 analysis |
| `prepare_enrichment_lists.R` | Prepare enrichment gene lists |
| `map_enrichment_ids.R` | Map Ensembl identifiers |
| `run_go_enrichment.R` | GO Biological Process enrichment |
| `build_gene_interpretation_table.R` | Interpret selected pathway genes |
| `compare_donor_expression.R` | Donor-level expression comparison |
| `compare_original_deseq2.R` | Compare with original Cuffdiff results |
