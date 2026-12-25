
#!/usr/bin/env Rscript

# ============================================================
# Donor-level expression comparison
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
#
# Four paired airway smooth muscle cell lines.
# Eight preselected genes.
#
# Donor-level log2 ratios are descriptive comparisons,
# not independent statistical tests.
# ============================================================

# ------------------------------------------------------------
# 1. Load shared project configuration
# ------------------------------------------------------------

script_arg <- grep(
    "^--file=",
    commandArgs(trailingOnly = FALSE),
    value = TRUE
)

if (length(script_arg) != 1) {
    stop("Run this script using Rscript.")
}

script_file <- normalizePath(
    sub("^--file=", "", script_arg)
)

script_dir <- dirname(script_file)
PROJECT_DIR <- normalizePath(file.path(script_dir, ".."))

source(file.path(script_dir, "project_config.R"))

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

# ------------------------------------------------------------
# 2. Define inputs and outputs
# ------------------------------------------------------------

de_dir <- "results/tables/differential_expression"
enrichment_dir <- "results/tables/enrichment"

normalized_file <- file.path(
    de_dir,
    "normalized_counts.csv"
)

de_file <- file.path(
    de_dir,
    "deseq2_all_results.csv"
)

detailed_output <- file.path(
    enrichment_dir,
    "donor_level_expression_comparison.csv"
)

summary_output <- file.path(
    enrichment_dir,
    "donor_level_expression_summary.csv"
)

output_files <- c(detailed_output, summary_output)

# ------------------------------------------------------------
# 3. Define genes and paired donor samples
# ------------------------------------------------------------

genes_of_interest <- c(
    "FAM107A",
    "ITGA10",
    "PDPN",
    "ROCK1",
    "MYL9",
    "COL1A1",
    "POSTN",
    "MMP10"
)

donor_pairs <- data.frame(
    donor = c("N61311", "N052611", "N080611", "N061011"),
    untreated = c(
        "SRR1039508",
        "SRR1039512",
        "SRR1039516",
        "SRR1039520"
    ),
    dex = c(
        "SRR1039509",
        "SRR1039513",
        "SRR1039517",
        "SRR1039521"
    ),
    stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 4. Validate input files
# ------------------------------------------------------------

required_files <- c(normalized_file, de_file)

missing_files <- required_files[
    !file.exists(required_files)
]

if (length(missing_files) > 0) {
    stop(
        "Required input files are missing:\n",
        paste(missing_files, collapse = "\n")
    )
}

if (!dir.exists(enrichment_dir)) {
    stop("Enrichment output directory does not exist: ", enrichment_dir)
}

cat("\nLoading normalized counts...\n")

counts <- read.csv(
    normalized_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

if (ncol(counts) < 2) {
    stop("Normalized counts must contain gene IDs and sample columns.")
}

colnames(counts)[1] <- "gene_id"

if (
    any(is.na(counts$gene_id)) ||
    any(counts$gene_id == "")
) {
    stop("Missing or empty gene IDs in normalized counts.")
}

counts$gene_id <- sub(
    "\\.[0-9]+$",
    "",
    counts$gene_id
)

if (anyDuplicated(counts$gene_id)) {
    stop("Duplicate Ensembl IDs found in normalized counts.")
}

required_samples <- c(
    donor_pairs$untreated,
    donor_pairs$dex
)

missing_samples <- setdiff(
    required_samples,
    colnames(counts)
)

if (length(missing_samples) > 0) {
    stop(
        "Missing sample columns in normalized counts: ",
        paste(missing_samples, collapse = ", ")
    )
}

# Validate numeric, finite, non-negative normalized counts.

for (sample in required_samples) {
    values <- suppressWarnings(
        as.numeric(counts[[sample]])
    )

    if (
        any(is.na(values)) ||
        any(!is.finite(values)) ||
        any(values < 0)
    ) {
        stop(
            "Invalid normalized count values in sample: ",
            sample
        )
    }

    counts[[sample]] <- values
}

# ------------------------------------------------------------
# 5. Load and validate DESeq2 results
# ------------------------------------------------------------

cat("Loading DESeq2 results...\n")

de <- read.csv(
    de_file,
    stringsAsFactors = FALSE
)

required_de_columns <- c(
    "gene_id",
    "log2FoldChange",
    "padj"
)

missing_de_columns <- setdiff(
    required_de_columns,
    colnames(de)
)

if (length(missing_de_columns) > 0) {
    stop(
        "Missing required DESeq2 columns: ",
        paste(missing_de_columns, collapse = ", ")
    )
}

de$gene_id <- sub(
    "\\.[0-9]+$",
    "",
    de$gene_id
)

if (
    any(is.na(de$gene_id)) ||
    any(de$gene_id == "")
) {
    stop("Missing or empty gene IDs in DESeq2 results.")
}

if (anyDuplicated(de$gene_id)) {
    stop("Duplicate Ensembl IDs found in DESeq2 results.")
}

de$log2FoldChange <- suppressWarnings(
    as.numeric(de$log2FoldChange)
)

de$padj <- suppressWarnings(
    as.numeric(de$padj)
)

# ------------------------------------------------------------
# 6. Map gene symbols to Ensembl IDs
# ------------------------------------------------------------

cat("Mapping gene symbols to Ensembl IDs...\n")

mapping <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = genes_of_interest,
    keytype = "SYMBOL",
    columns = c("ENSEMBL")
)

mapping <- unique(
    mapping[
        !is.na(mapping$ENSEMBL),
        ,
        drop = FALSE
    ]
)

mapping_counts <- table(mapping$SYMBOL)

ambiguous <- names(
    mapping_counts[mapping_counts > 1]
)

if (length(ambiguous) > 0) {
    stop(
        "Ambiguous gene symbol mappings: ",
        paste(ambiguous, collapse = ", ")
    )
}

missing_genes <- setdiff(
    genes_of_interest,
    mapping$SYMBOL
)

if (length(missing_genes) > 0) {
    stop(
        "Could not map these genes: ",
        paste(missing_genes, collapse = ", ")
    )
}

mapping$ENSEMBL <- sub(
    "\\.[0-9]+$",
    "",
    mapping$ENSEMBL
)

# ------------------------------------------------------------
# 7. Match genes with DESeq2 results
# ------------------------------------------------------------

cat("Matching genes with DESeq2 results...\n")

gene_info <- merge(
    mapping,
    de,
    by.x = "ENSEMBL",
    by.y = "gene_id",
    all.x = TRUE,
    sort = FALSE
)

if (nrow(gene_info) != length(genes_of_interest)) {
    stop("Unexpected number of genes after DESeq2 matching.")
}

if (anyDuplicated(gene_info$SYMBOL)) {
    stop("Duplicate gene symbols after DESeq2 matching.")
}

if (
    any(is.na(gene_info$log2FoldChange)) ||
    any(!is.finite(gene_info$log2FoldChange))
) {
    stop("Some selected genes have missing or invalid DESeq2 fold changes.")
}

if (
    any(is.na(gene_info$padj)) ||
    any(!is.finite(gene_info$padj))
) {
    stop("Some selected genes have missing or invalid adjusted p-values.")
}

# Verify all selected genes have normalized count rows.

missing_count_ids <- setdiff(
    gene_info$ENSEMBL,
    counts$gene_id
)

if (length(missing_count_ids) > 0) {
    stop(
        "Selected genes missing from normalized counts: ",
        paste(missing_count_ids, collapse = ", ")
    )
}

# ------------------------------------------------------------
# 8. Calculate donor-level expression comparisons
# ------------------------------------------------------------

cat("Calculating donor-level expression...\n")

comparison_list <- list()

for (i in seq_len(nrow(gene_info))) {

    symbol <- gene_info$SYMBOL[i]
    ensembl <- gene_info$ENSEMBL[i]

    gene_counts <- counts[
        counts$gene_id == ensembl,
        ,
        drop = FALSE
    ]

    if (nrow(gene_counts) != 1) {
        stop("Expected exactly one normalized count row for ", symbol)
    }

    for (j in seq_len(nrow(donor_pairs))) {

        donor <- donor_pairs$donor[j]

        untreated_sample <- donor_pairs$untreated[j]
        dex_sample <- donor_pairs$dex[j]

        untreated_count <- gene_counts[[untreated_sample]]
        dex_count <- gene_counts[[dex_sample]]

        # Preserve the original descriptive log2 ratio.
        # The pseudocount avoids division by zero.

        donor_log2fc <- log2(
            (dex_count + 1) /
            (untreated_count + 1)
        )

        comparison_list[[length(comparison_list) + 1]] <-
            data.frame(
                gene = symbol,
                ensembl_id = ensembl,
                donor = donor,
                untreated_sample = untreated_sample,
                dex_sample = dex_sample,
                untreated_normalized_count = untreated_count,
                dex_normalized_count = dex_count,
                expression_difference = dex_count - untreated_count,
                donor_log2_fold_change = donor_log2fc,
                stringsAsFactors = FALSE
            )
    }
}

donor_results <- do.call(
    rbind,
    comparison_list
)

expected_comparisons <- length(genes_of_interest) *
    nrow(donor_pairs)

if (nrow(donor_results) != expected_comparisons) {
    stop(
        "Unexpected number of donor comparisons. Expected ",
        expected_comparisons,
        ", observed ",
        nrow(donor_results)
    )
}

if (any(!is.finite(donor_results$donor_log2_fold_change))) {
    stop("Non-finite donor-level fold changes detected.")
}

# ------------------------------------------------------------
# 9. Add overall DESeq2 statistics
# ------------------------------------------------------------

de_stats <- gene_info[
    ,
    c("SYMBOL", "log2FoldChange", "padj")
]

colnames(de_stats) <- c(
    "gene",
    "DESeq2_log2FoldChange",
    "DESeq2_padj"
)

donor_results <- merge(
    donor_results,
    de_stats,
    by = "gene",
    all.x = TRUE,
    sort = FALSE
)

donor_results$donor_direction <- ifelse(
    donor_results$donor_log2_fold_change > 0,
    "Increased",
    ifelse(
        donor_results$donor_log2_fold_change < 0,
        "Decreased",
        "Unchanged"
    )
)

donor_results$DESeq2_significance <- ifelse(
    donor_results$DESeq2_padj < 0.05,
    "Significant",
    "Not significant"
)

# ------------------------------------------------------------
# 10. Arrange detailed results
# ------------------------------------------------------------

donor_results <- donor_results[
    order(
        match(donor_results$gene, genes_of_interest),
        match(donor_results$donor, donor_pairs$donor)
    ),
    ,
    drop = FALSE
]

# ------------------------------------------------------------
# 11. Summarize consistency across donors
# ------------------------------------------------------------

summary_list <- lapply(
    split(donor_results, donor_results$gene),

    function(x) {

        data.frame(
            gene = x$gene[1],

            DESeq2_log2FoldChange =
                x$DESeq2_log2FoldChange[1],

            DESeq2_padj =
                x$DESeq2_padj[1],

            donors_increased = sum(
                x$donor_log2_fold_change > 0
            ),

            donors_decreased = sum(
                x$donor_log2_fold_change < 0
            ),

            mean_donor_log2_fold_change = mean(
                x$donor_log2_fold_change
            ),

            median_donor_log2_fold_change = median(
                x$donor_log2_fold_change
            ),

            stringsAsFactors = FALSE
        )
    }
)

donor_summary <- do.call(
    rbind,
    summary_list
)

donor_summary <- donor_summary[
    match(
        genes_of_interest,
        donor_summary$gene
    ),
    ,
    drop = FALSE
]

if (
    nrow(donor_summary) != length(genes_of_interest) ||
    any(is.na(donor_summary$gene))
) {
    stop("Donor summary does not contain all expected genes.")
}

# ------------------------------------------------------------
# 12. Stage outputs before publication
# ------------------------------------------------------------

cat("Preparing output tables...\n")

staged_files <- tempfile(
    pattern = "donor_comparison_",
    tmpdir = enrichment_dir,
    fileext = ".csv"
)

backup_files <- tempfile(
    pattern = "donor_comparison_backup_",
    tmpdir = enrichment_dir,
    fileext = ".csv"
)

published <- logical(length(output_files))
backed_up <- logical(length(output_files))

cleanup_files <- c(staged_files, backup_files)

on.exit(
    unlink(cleanup_files[file.exists(cleanup_files)]),
    add = TRUE
)

write.csv(
    donor_results,
    staged_files[1],
    row.names = FALSE
)

write.csv(
    donor_summary,
    staged_files[2],
    row.names = FALSE
)

if (!all(file.exists(staged_files))) {
    stop("Failed to create all staged output files.")
}

# ------------------------------------------------------------
# 13. Publish outputs with rollback protection
# ------------------------------------------------------------

tryCatch({

    for (i in seq_along(output_files)) {

        if (file.exists(output_files[i])) {

            if (!file.copy(
                output_files[i],
                backup_files[i],
                overwrite = TRUE
            )) {
                stop(
                    "Could not back up existing output: ",
                    output_files[i]
                )
            }

            backed_up[i] <- TRUE
        }
    }

    for (i in seq_along(output_files)) {

        if (!file.rename(
            staged_files[i],
            output_files[i]
        )) {
            stop(
                "Could not publish output: ",
                output_files[i]
            )
        }

        published[i] <- TRUE
    }

}, error = function(e) {

    for (i in rev(seq_along(output_files))) {

        if (published[i] && file.exists(output_files[i])) {
            unlink(output_files[i])
        }

        if (backed_up[i] && file.exists(backup_files[i])) {

            file.copy(
                backup_files[i],
                output_files[i],
                overwrite = TRUE
            )
        }
    }

    stop(
        "Output publication failed; rollback attempted. ",
        conditionMessage(e)
    )
})

# ------------------------------------------------------------
# 14. Print detailed results
# ------------------------------------------------------------

cat("\n========================================\n")
cat("DONOR-LEVEL EXPRESSION COMPARISON\n")
cat("========================================\n")

print(
    donor_results[
        ,
        c(
            "gene",
            "donor",
            "untreated_normalized_count",
            "dex_normalized_count",
            "donor_log2_fold_change",
            "donor_direction"
        )
    ],
    row.names = FALSE
)

# ------------------------------------------------------------
# 15. Print consistency summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("CONSISTENCY ACROSS FOUR DONORS\n")
cat("========================================\n")

print(
    donor_summary,
    row.names = FALSE
)

# ------------------------------------------------------------
# 16. Final validation
# ------------------------------------------------------------

cat("\n========================================\n")
cat("VALIDATION SUMMARY\n")
cat("========================================\n")

cat(
    "Genes analysed:",
    length(unique(donor_results$gene)),
    "\n"
)

cat(
    "Donor comparisons:",
    nrow(donor_results),
    "\n"
)

cat(
    "Expected comparisons:",
    expected_comparisons,
    "\n"
)

cat(
    "All DESeq2 adjusted p-values available:",
    all(!is.na(donor_results$DESeq2_padj)),
    "\n"
)

cat(
    "All output files published:",
    all(file.exists(output_files)),
    "\n"
)

cat("Detailed output:", detailed_output, "\n")
cat("Summary output:", summary_output, "\n")

cat("\nDonor-level analysis completed successfully.\n")
