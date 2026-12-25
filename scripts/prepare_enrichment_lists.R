
#!/usr/bin/env Rscript

# ============================================================
# Prepare gene lists for pathway enrichment
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
#
# Safety features:
# - Validates input files and required columns
# - Checks gene identifiers and duplicate rows
# - Refuses to overwrite existing outputs by default
# - Supports explicit --force replacement
# - Stages all outputs before publishing them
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
    stop(
        "Run this script using Rscript so its location can be detected."
    )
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
# 2. Parse command-line arguments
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
# 3. Define input and output paths
# ------------------------------------------------------------

results_file <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "differential_expression",
    "deseq2_all_results.csv"
)

output_dir <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "enrichment"
)

output_names <- c(
    "upregulated_genes.csv",
    "downregulated_genes.csv",
    "background_ensembl_ids.txt",
    "upregulated_ensembl_ids.txt",
    "downregulated_ensembl_ids.txt"
)

output_paths <- file.path(output_dir, output_names)

# ------------------------------------------------------------
# 4. Validate input
# ------------------------------------------------------------

if (!file.exists(results_file)) {
    stop("DESeq2 input file not found: ", results_file)
}

if (file.info(results_file)$size == 0) {
    stop("DESeq2 input file is empty.")
}

res <- read.csv(
    results_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required_columns <- c(
    "gene_id",
    "pvalue",
    "padj",
    "log2FoldChange"
)

missing_columns <- setdiff(
    required_columns,
    colnames(res)
)

if (length(missing_columns) > 0) {
    stop(
        "Missing required DESeq2 columns: ",
        paste(missing_columns, collapse = ", ")
    )
}

if (nrow(res) == 0) {
    stop("DESeq2 results contain no rows.")
}

if (anyNA(res$gene_id) || any(trimws(res$gene_id) == "")) {
    stop("DESeq2 results contain missing or empty gene IDs.")
}

if (anyDuplicated(res$gene_id)) {
    stop("Duplicate gene IDs found in DESeq2 results.")
}

if (!is.numeric(res$pvalue) ||
    !is.numeric(res$padj) ||
    !is.numeric(res$log2FoldChange)) {
    stop("DESeq2 statistical columns must be numeric.")
}

if (any(
    !is.na(res$pvalue) &
    (!is.finite(res$pvalue) | res$pvalue < 0 | res$pvalue > 1)
)) {
    stop("Invalid values found in the pvalue column.")
}

if (any(
    !is.na(res$padj) &
    (!is.finite(res$padj) | res$padj < 0 | res$padj > 1)
)) {
    stop("Invalid values found in the padj column.")
}

if (any(
    !is.na(res$log2FoldChange) &
    !is.finite(res$log2FoldChange)
)) {
    stop("Non-finite values found in log2FoldChange.")
}

# ------------------------------------------------------------
# 5. Check existing outputs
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
# 6. Prepare enrichment gene lists
# ------------------------------------------------------------

background <- subset(
    res,
    !is.na(pvalue)
)

significant <- subset(
    res,
    !is.na(padj) & padj < 0.05
)

upregulated <- subset(
    significant,
    log2FoldChange > 0
)

downregulated <- subset(
    significant,
    log2FoldChange < 0
)

if (nrow(background) == 0) {
    stop("No genes available for the tested-gene background.")
}

if (nrow(significant) == 0) {
    stop("No significant genes found at padj < 0.05.")
}

if (nrow(upregulated) + nrow(downregulated) != nrow(significant)) {
    stop(
        "Significant-gene direction check failed. ",
        "Some significant genes may have zero or missing fold changes."
    )
}

# ------------------------------------------------------------
# 7. Create output directory and staging area
# ------------------------------------------------------------

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stage_dir <- tempfile(
    pattern = ".prepare_enrichment_",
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
# 8. Write staged outputs
# ------------------------------------------------------------

write.csv(
    upregulated,
    stage_paths[1],
    row.names = FALSE
)

write.csv(
    downregulated,
    stage_paths[2],
    row.names = FALSE
)

writeLines(
    as.character(background$gene_id),
    stage_paths[3]
)

writeLines(
    as.character(upregulated$gene_id),
    stage_paths[4]
)

writeLines(
    as.character(downregulated$gene_id),
    stage_paths[5]
)

if (!all(file.exists(stage_paths))) {
    unlink(stage_dir, recursive = TRUE)
    stop("One or more staged output files were not created.")
}

if (any(file.info(stage_paths)$size == 0)) {
    unlink(stage_dir, recursive = TRUE)
    stop("One or more staged output files are empty.")
}

# ------------------------------------------------------------
# 9. Publish outputs with rollback protection
# ------------------------------------------------------------

backed_up <- integer(0)
published <- integer(0)

publish_error <- tryCatch({

    # Move existing outputs into the temporary backup.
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

    # Publish staged outputs.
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

    # Remove any newly published files.
    for (i in rev(published)) {
        if (file.exists(output_paths[i])) {
            unlink(output_paths[i])
        }
    }

    # Restore the original files.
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
                "\nWARNING: Could not restore these original files:\n",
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
# 10. Print summary
# ------------------------------------------------------------

cat("\n===== ENRICHMENT GENE LISTS =====\n")

cat("Genes with non-NA p-values:", nrow(background), "\n")
cat("Significant genes:", nrow(significant), "\n")
cat("Upregulated genes:", nrow(upregulated), "\n")
cat("Downregulated genes:", nrow(downregulated), "\n")

cat("\nOutput directory:", output_dir, "\n")
cat("All five output files were published successfully.\n")
