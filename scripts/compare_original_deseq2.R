
#!/usr/bin/env Rscript

# ============================================================
# Compare original Himes et al. Cuffdiff results with DESeq2
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
#
# Safety features:
# - Validates input files and required columns
# - Checks gene identifiers and statistical values
# - Refuses to overwrite existing outputs by default
# - Supports explicit --force replacement
# - Stages outputs before publication
# ============================================================

# ------------------------------------------------------------
# 1. Locate project and load configuration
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
    sub("^--file=", "", script_arg),
    mustWork = TRUE
)

script_dir <- dirname(script_file)

PROJECT_DIR <- normalizePath(
    file.path(script_dir, ".."),
    mustWork = TRUE
)

source(file.path(script_dir, "project_config.R"))

# ------------------------------------------------------------
# 2. Parse arguments
# ------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

unknown_args <- setdiff(args, "--force")

if (length(unknown_args) > 0) {
    stop(
        "Unknown argument(s): ",
        paste(unknown_args, collapse = ", "),
        "\nSupported argument: --force"
    )
}

force_overwrite <- "--force" %in% args

# ------------------------------------------------------------
# 3. Load packages
# ------------------------------------------------------------

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

# ------------------------------------------------------------
# 4. Define paths
# ------------------------------------------------------------

output_dir <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "original_study"
)

original_file <- file.path(
    output_dir,
    "GSE52778_Dex_vs_Untreated_gene_exp.diff.gz"
)

deseq_file <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "differential_expression",
    "deseq2_all_results.csv"
)

output_names <- c(
    "overlapping_significant_genes.csv",
    "original_only_significant_genes.csv",
    "deseq2_only_significant_genes.csv"
)

output_paths <- file.path(output_dir, output_names)

# ------------------------------------------------------------
# 5. Validate inputs
# ------------------------------------------------------------

for (input_file in c(original_file, deseq_file)) {

    if (!file.exists(input_file)) {
        stop("Required input file not found: ", input_file)
    }

    if (file.info(input_file)$size == 0) {
        stop("Input file is empty: ", input_file)
    }
}

# ------------------------------------------------------------
# 6. Check existing outputs
# ------------------------------------------------------------

existing_outputs <- output_paths[file.exists(output_paths)]

if (length(existing_outputs) > 0 && !force_overwrite) {
    stop(
        "The following output files already exist:\n",
        paste(existing_outputs, collapse = "\n"),
        "\n\nNo files were changed.\n",
        "Use --force only if you intentionally want to replace them."
    )
}

# ------------------------------------------------------------
# 7. Read original Cuffdiff results
# ------------------------------------------------------------

cat("Loading original Cuffdiff results...\n")

original <- read.delim(
    gzfile(original_file),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

original_required <- c(
    "gene",
    "significant",
    "log2(fold_change)"
)

missing_original <- setdiff(
    original_required,
    colnames(original)
)

if (length(missing_original) > 0) {
    stop(
        "Missing columns in original Cuffdiff results: ",
        paste(missing_original, collapse = ", ")
    )
}

if (nrow(original) == 0) {
    stop("Original Cuffdiff results contain no rows.")
}

# ------------------------------------------------------------
# 8. Read DESeq2 results
# ------------------------------------------------------------

cat("Loading our DESeq2 results...\n")

deseq <- read.csv(
    deseq_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

deseq_required <- c(
    "gene_id",
    "log2FoldChange",
    "padj"
)

missing_deseq <- setdiff(
    deseq_required,
    colnames(deseq)
)

if (length(missing_deseq) > 0) {
    stop(
        "Missing columns in DESeq2 results: ",
        paste(missing_deseq, collapse = ", ")
    )
}

if (nrow(deseq) == 0) {
    stop("DESeq2 results contain no rows.")
}

if (anyNA(deseq$gene_id) ||
    any(trimws(deseq$gene_id) == "")) {
    stop("DESeq2 results contain missing gene IDs.")
}

if (anyDuplicated(deseq$gene_id)) {
    stop("Duplicate Ensembl IDs found in DESeq2 results.")
}

# ------------------------------------------------------------
# 9. Prepare original significant genes
# ------------------------------------------------------------

original_sig <- original[
    original$significant == "yes" &
        !is.na(original$gene) &
        original$gene != "",
    ,
    drop = FALSE
]

original_sig <- original_sig[
    !duplicated(original_sig$gene),
    ,
    drop = FALSE
]

if (nrow(original_sig) == 0) {
    stop("No significant original-study genes found.")
}

# Original Cuffdiff log2FC is Untreated relative to Dex.
# Reverse its sign to express both analyses as Dex relative
# to untreated.

original_sig$dex_log2FC <- -original_sig[["log2(fold_change)"]]

if (any(
    !is.na(original_sig$dex_log2FC) &
        !is.finite(original_sig$dex_log2FC)
)) {
    stop("Non-finite fold changes found in original results.")
}

original_sig$dex_direction <- ifelse(
    original_sig$dex_log2FC > 0,
    "Up",
    "Down"
)

# ------------------------------------------------------------
# 10. Map Ensembl IDs to gene symbols
# ------------------------------------------------------------

cat("Mapping Ensembl IDs to gene symbols...\n")

mapping <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(deseq$gene_id),
    keytype = "ENSEMBL",
    columns = "SYMBOL"
)

mapping <- mapping[
    !is.na(mapping$SYMBOL) &
        !is.na(mapping$ENSEMBL),
    ,
    drop = FALSE
]

if (nrow(mapping) == 0) {
    stop("No Ensembl-to-symbol mappings were returned.")
}

# ------------------------------------------------------------
# 11. Join gene symbols to DESeq2 results
# ------------------------------------------------------------

de_symbol <- merge(
    mapping,
    deseq,
    by.x = "ENSEMBL",
    by.y = "gene_id"
)

if (nrow(de_symbol) == 0) {
    stop("No DESeq2 genes could be joined to gene symbols.")
}

# If multiple Ensembl IDs map to one symbol,
# retain the entry with the smallest adjusted p-value.

de_symbol <- de_symbol[
    order(de_symbol$padj, na.last = TRUE),
    ,
    drop = FALSE
]

de_symbol <- de_symbol[
    !duplicated(de_symbol$SYMBOL),
    ,
    drop = FALSE
]

# ------------------------------------------------------------
# 12. Identify significant DESeq2 genes
# ------------------------------------------------------------

de_sig <- de_symbol[
    !is.na(de_symbol$padj) &
        de_symbol$padj < 0.05,
    ,
    drop = FALSE
]

if (nrow(de_sig) == 0) {
    stop("No significant DESeq2 genes found at padj < 0.05.")
}

de_sig$dex_direction <- ifelse(
    de_sig$log2FoldChange > 0,
    "Up",
    "Down"
)

# ------------------------------------------------------------
# 13. Compare significant gene sets
# ------------------------------------------------------------

original_symbols <- unique(original_sig$gene)
deseq_symbols <- unique(de_sig$SYMBOL)

overlap_symbols <- intersect(
    original_symbols,
    deseq_symbols
)

original_only <- setdiff(
    original_symbols,
    deseq_symbols
)

deseq_only <- setdiff(
    deseq_symbols,
    original_symbols
)

overlap_table <- merge(
    original_sig,
    de_sig,
    by.x = "gene",
    by.y = "SYMBOL"
)

overlap_table$direction_agrees <-
    overlap_table$dex_direction.x ==
    overlap_table$dex_direction.y

# ------------------------------------------------------------
# 14. Prepare output tables
# ------------------------------------------------------------

output_tables <- list(
    overlap_table,
    data.frame(gene = original_only),
    data.frame(gene = deseq_only)
)

# ------------------------------------------------------------
# 15. Create staging directory
# ------------------------------------------------------------

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stage_dir <- tempfile(
    pattern = ".compare_original_",
    tmpdir = output_dir
)

if (!dir.create(stage_dir)) {
    stop("Could not create temporary staging directory.")
}

backup_dir <- file.path(stage_dir, "backup")

if (!dir.create(backup_dir)) {
    unlink(stage_dir, recursive = TRUE)
    stop("Could not create temporary backup directory.")
}

stage_paths <- file.path(stage_dir, output_names)
backup_paths <- file.path(backup_dir, output_names)

# ------------------------------------------------------------
# 16. Write staged outputs
# ------------------------------------------------------------

for (i in seq_along(output_tables)) {

    write.csv(
        output_tables[[i]],
        stage_paths[i],
        row.names = FALSE
    )
}

if (!all(file.exists(stage_paths)) ||
    any(file.info(stage_paths)$size == 0)) {
    unlink(stage_dir, recursive = TRUE)
    stop("One or more staged output files are missing or empty.")
}

# ------------------------------------------------------------
# 17. Publish outputs with rollback protection
# ------------------------------------------------------------

backed_up <- integer(0)
published <- integer(0)

publish_error <- tryCatch({

    if (force_overwrite) {
        for (i in seq_along(output_paths)) {
            if (file.exists(output_paths[i])) {
                if (!file.rename(output_paths[i], backup_paths[i])) {
                    stop(
                        "Could not back up existing output: ",
                        output_paths[i]
                    )
                }

                backed_up <- c(backed_up, i)
            }
        }
    }

    for (i in seq_along(output_paths)) {
        if (!file.rename(stage_paths[i], output_paths[i])) {
            stop(
                "Could not publish output: ",
                output_paths[i]
            )
        }

        published <- c(published, i)
    }

    NULL

}, error = function(e) {
    conditionMessage(e)
})

if (!is.null(publish_error)) {

    for (i in rev(published)) {
        if (file.exists(output_paths[i])) {
            unlink(output_paths[i])
        }
    }

    restore_failures <- character(0)

    for (i in rev(backed_up)) {
        if (!file.rename(backup_paths[i], output_paths[i])) {
            restore_failures <- c(
                restore_failures,
                output_paths[i]
            )
        }
    }

    if (length(restore_failures) == 0) {
        unlink(stage_dir, recursive = TRUE)
    }

    stop(
        "Output publication failed: ",
        publish_error,
        if (length(restore_failures) > 0) {
            paste0(
                "\nWARNING: Could not restore original files:\n",
                paste(restore_failures, collapse = "\n"),
                "\nTemporary backup retained at: ",
                stage_dir
            )
        } else {
            "\nOriginal outputs were restored where applicable."
        }
    )
}

unlink(stage_dir, recursive = TRUE)

# ------------------------------------------------------------
# 18. Print summary
# ------------------------------------------------------------

cat("\n========================================\n")
cat("ORIGINAL STUDY vs DESeq2 COMPARISON\n")
cat("========================================\n")

cat("Original significant genes:", length(original_symbols), "\n")
cat("DESeq2 significant genes:", length(deseq_symbols), "\n")
cat("Overlapping significant genes:", length(overlap_symbols), "\n")
cat("Original-only significant genes:", length(original_only), "\n")
cat("DESeq2-only significant genes:", length(deseq_only), "\n")

cat(
    "Overlap as % of original significant genes:",
    round(
        100 * length(overlap_symbols) /
            length(original_symbols),
        2
    ),
    "%\n"
)

cat(
    "Overlap as % of DESeq2 significant genes:",
    round(
        100 * length(overlap_symbols) /
            length(deseq_symbols),
        2
    ),
    "%\n"
)

cat("\n===== DIRECTION AGREEMENT =====\n")

cat(
    "Overlapping genes with agreeing direction:",
    sum(overlap_table$direction_agrees, na.rm = TRUE),
    "\n"
)

cat(
    "Overlapping genes with disagreeing direction:",
    sum(!overlap_table$direction_agrees, na.rm = TRUE),
    "\n"
)

cat("\nComparison files saved in:", output_dir, "\n")
cat("Comparison completed successfully.\n")
