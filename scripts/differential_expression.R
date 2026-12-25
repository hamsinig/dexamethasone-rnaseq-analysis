#!/usr/bin/env Rscript

# ============================================================
# Differential Expression Analysis
# Project: Dexamethasone RNA-seq Analysis
# Dataset: GSE52778
# Study: Himes et al. (2014)
#
# Comparison: Dexamethasone vs Untreated
# Design: ~ cell_line + treatment
# Method: DESeq2
#
# Four paired human airway smooth muscle cell lines.
#
# Safety:
#   - Refuses to overwrite existing outputs by default.
#   - Use --force to intentionally replace existing outputs.
#   - Generates outputs in a staging directory.
#   - Attempts rollback if publication fails.
# ============================================================


# ------------------------------------------------------------
# 1. Locate project and load shared configuration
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
    sub("^--file=", "", script_arg)
)

script_dir <- dirname(script_file)

PROJECT_DIR <- normalizePath(
    file.path(script_dir, "..")
)

source(
    file.path(script_dir, "project_config.R")
)


# ------------------------------------------------------------
# 2. Parse command-line arguments
# ------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) > 1 ||
    (length(args) == 1 && args[1] != "--force")) {
    stop(
        "Usage: Rscript scripts/differential_expression.R [--force]"
    )
}

force_overwrite <- identical(args, "--force")

if (force_overwrite) {
    message(
        "WARNING: --force supplied. Existing expected outputs ",
        "may be replaced after successful analysis."
    )
}


# ------------------------------------------------------------
# 3. Define input and output paths
# ------------------------------------------------------------

counts_file <- file.path(
    PROJECT_DIR,
    "results/counts/gene_counts.txt"
)

metadata_file <- file.path(
    PROJECT_DIR,
    "samples.csv"
)

de_dir <- file.path(
    PROJECT_DIR,
    "results/tables/differential_expression"
)

figure_dir <- file.path(
    PROJECT_DIR,
    "results/figures"
)

de_output_names <- c(
    "deseq2_all_results.csv",
    "deseq2_significant_results.csv",
    "normalized_counts.csv",
    "dds_object.rds",
    "session_info.txt"
)

figure_output_names <- c(
    "dispersion_plot.png",
    "ma_plot.png",
    "pca_samples.png",
    "sample_distance_heatmap.png"
)

final_output_paths <- c(
    file.path(de_dir, de_output_names),
    file.path(figure_dir, figure_output_names)
)


# ------------------------------------------------------------
# 4. Validate input files before creating outputs
# ------------------------------------------------------------

if (!file.exists(counts_file)) {
    stop("FeatureCounts matrix not found: ", counts_file)
}

if (!file.exists(metadata_file)) {
    stop("Sample metadata not found: ", metadata_file)
}


# ------------------------------------------------------------
# 5. Check for existing outputs
# ------------------------------------------------------------

existing_outputs <- final_output_paths[
    file.exists(final_output_paths)
]

if (length(existing_outputs) > 0 && !force_overwrite) {
    stop(
        paste0(
            "\nExisting DESeq2 outputs were found. ",
            "Nothing has been changed.\n\n",
            "If you intentionally want to regenerate them, ",
            "run the script with --force.\n\n",
            "Existing files:\n",
            paste(existing_outputs, collapse = "\n")
        )
    )
}

if (length(existing_outputs) > 0 && force_overwrite) {
    message(
        length(existing_outputs),
        " existing output file(s) will be backed up before replacement."
    )
}


# ------------------------------------------------------------
# 6. Load required packages
# ------------------------------------------------------------

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(pheatmap)
})


# ------------------------------------------------------------
# 7. Load and validate sample metadata
# ------------------------------------------------------------

cat("\nSTEP 1: Loading sample metadata\n")

metadata <- read.csv(
    metadata_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required_columns <- c(
    "sample_id",
    "srr_accession",
    "cell_line",
    "treatment"
)

if (!all(required_columns %in% colnames(metadata))) {
    stop(
        "Metadata must contain: ",
        paste(required_columns, collapse = ", ")
    )
}

if (anyNA(metadata[, required_columns])) {
    stop("Missing values found in required metadata columns.")
}

if (anyDuplicated(metadata$sample_id)) {
    stop("Duplicate sample IDs found in metadata.")
}

if (anyDuplicated(metadata$srr_accession)) {
    stop("Duplicate SRA accessions found in metadata.")
}

if (nrow(metadata) != 8) {
    stop(
        "Expected 8 samples, found ",
        nrow(metadata)
    )
}

if (!setequal(
    unique(metadata$treatment),
    c("untreated", "dexamethasone")
)) {
    stop(
        "Treatment values must be exactly untreated and dexamethasone."
    )
}

rownames(metadata) <- metadata$sample_id

metadata$cell_line <- factor(
    metadata$cell_line
)

metadata$treatment <- factor(
    metadata$treatment,
    levels = c("untreated", "dexamethasone")
)

if (anyNA(metadata$cell_line) ||
    anyNA(metadata$treatment)) {
    stop("Invalid or missing cell_line/treatment values.")
}

if (any(table(metadata$cell_line) != 2)) {
    stop("Expected exactly two samples per cell line.")
}

if (any(table(metadata$cell_line, metadata$treatment) != 1)) {
    stop(
        "Each cell line must have one untreated and one ",
        "dexamethasone sample."
    )
}

cat("Samples loaded:", nrow(metadata), "\n")
cat("Cell lines:", nlevels(metadata$cell_line), "\n")

print(metadata)


# ------------------------------------------------------------
# 8. Load and validate featureCounts matrix
# ------------------------------------------------------------

cat("\nSTEP 2: Loading featureCounts matrix\n")

fc <- read.delim(
    counts_file,
    comment.char = "#",
    stringsAsFactors = FALSE,
    check.names = FALSE
)

# featureCounts output contains six annotation columns:
# Geneid, Chr, Start, End, Strand, Length.

annotation_columns <- c(
    "Geneid",
    "Chr",
    "Start",
    "End",
    "Strand",
    "Length"
)

if (!all(annotation_columns %in% colnames(fc))) {
    stop(
        "Unexpected featureCounts format. ",
        "Expected the six standard annotation columns."
    )
}

if (anyDuplicated(fc$Geneid)) {
    stop("Duplicate Geneid entries found in featureCounts.")
}

count_columns <- setdiff(
    colnames(fc),
    annotation_columns
)

if (length(count_columns) != nrow(metadata)) {
    stop(
        "Expected ",
        nrow(metadata),
        " sample count columns, found ",
        length(count_columns)
    )
}

count_matrix <- as.matrix(
    fc[, count_columns, drop = FALSE]
)

# featureCounts stores full BAM paths in its column names.
# Convert them to sample accessions.

count_sample_names <- basename(
    colnames(count_matrix)
)

count_sample_names <- sub(
    "\\.sorted\\.bam$",
    "",
    count_sample_names
)

if (anyDuplicated(count_sample_names)) {
    stop("Duplicate sample names found in count matrix.")
}

colnames(count_matrix) <- count_sample_names

# Check that count matrix and metadata contain the same samples.

if (!setequal(
    colnames(count_matrix),
    rownames(metadata)
)) {
    stop(
        "Count matrix samples do not match metadata samples.\n",
        "Count matrix: ",
        paste(colnames(count_matrix), collapse = ", "),
        "\nMetadata: ",
        paste(rownames(metadata), collapse = ", ")
    )
}

# Explicitly align count columns with metadata row order.

count_matrix <- count_matrix[
    ,
    rownames(metadata),
    drop = FALSE
]

stopifnot(
    identical(
        colnames(count_matrix),
        rownames(metadata)
    )
)

# Validate that counts are non-negative integers.

storage.mode(count_matrix) <- "numeric"

if (anyNA(count_matrix) ||
    any(!is.finite(count_matrix)) ||
    any(count_matrix < 0) ||
    any(count_matrix != floor(count_matrix))) {
    stop(
        "Count matrix must contain finite, ",
        "non-negative integer counts."
    )
}

storage.mode(count_matrix) <- "integer"

rownames(count_matrix) <- fc$Geneid

cat("Genes in count matrix:", nrow(count_matrix), "\n")
cat("Samples in count matrix:", ncol(count_matrix), "\n")
cat("Sample order verified.\n")


# ------------------------------------------------------------
# 9. Create staging directories
# ------------------------------------------------------------

# The staging directory is inside the project so that file
# renames during publication remain on the same filesystem.

stage_root <- tempfile(
    pattern = ".deseq2_staging_",
    tmpdir = PROJECT_DIR
)

if (!dir.create(stage_root)) {
    stop("Could not create temporary staging directory.")
}

stage_de_dir <- file.path(stage_root, "differential_expression")
stage_figure_dir <- file.path(stage_root, "figures")

if (!dir.create(stage_de_dir) ||
    !dir.create(stage_figure_dir)) {
    unlink(stage_root, recursive = TRUE)
    stop("Could not create staging output directories.")
}




# ------------------------------------------------------------
# 10. Construct DESeq2 dataset
# ------------------------------------------------------------

cat("\nSTEP 3: Constructing DESeq2 dataset\n")

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~ cell_line + treatment
)

# Remove genes with zero counts across all samples.

keep <- rowSums(counts(dds)) > 0

dds <- dds[keep, ]

cat(
    "Genes retained after removing all-zero genes:",
    nrow(dds),
    "\n"
)


# ------------------------------------------------------------
# 11. Run DESeq2
# ------------------------------------------------------------

cat("\nSTEP 4: Running DESeq2\n")

dds <- DESeq(dds)

cat("DESeq2 model fitting completed.\n")


# ------------------------------------------------------------
# 12. Extract differential expression results
# ------------------------------------------------------------

cat("\nSTEP 5: Extracting treatment results\n")

res <- results(
    dds,
    contrast = c(
        "treatment",
        "dexamethasone",
        "untreated"
    ),
    alpha = 0.05
)

res_df <- as.data.frame(res)

res_df$gene_id <- rownames(res_df)

res_df <- res_df[
    ,
    c(
        "gene_id",
        "baseMean",
        "log2FoldChange",
        "lfcSE",
        "stat",
        "pvalue",
        "padj"
    )
]

res_df <- res_df[
    order(res_df$padj, na.last = TRUE),
]

# Significance threshold: adjusted p-value < 0.05.

significant_genes <- res_df[
    !is.na(res_df$padj) &
        res_df$padj < 0.05,
    ,
    drop = FALSE
]

upregulated_genes <- significant_genes[
    significant_genes$log2FoldChange > 0,
    ,
    drop = FALSE
]

downregulated_genes <- significant_genes[
    significant_genes$log2FoldChange < 0,
    ,
    drop = FALSE
]

cat("\n===== DIFFERENTIAL EXPRESSION SUMMARY =====\n")

cat("Total genes tested:", nrow(res_df), "\n")

cat(
    "Genes with valid p-values:",
    sum(!is.na(res_df$pvalue)),
    "\n"
)

cat(
    "Genes with valid adjusted p-values:",
    sum(!is.na(res_df$padj)),
    "\n"
)

cat(
    "Significant genes (padj < 0.05):",
    nrow(significant_genes),
    "\n"
)

cat("Upregulated:", nrow(upregulated_genes), "\n")
cat("Downregulated:", nrow(downregulated_genes), "\n")


# ------------------------------------------------------------
# 13. Save differential expression tables to staging
# ------------------------------------------------------------

cat("\nSTEP 6: Saving differential expression tables\n")

write.csv(
    res_df,
    file.path(stage_de_dir, "deseq2_all_results.csv"),
    row.names = FALSE
)

write.csv(
    significant_genes,
    file.path(stage_de_dir, "deseq2_significant_results.csv"),
    row.names = FALSE
)

# Save size-factor-normalized counts.

normalized_counts <- counts(
    dds,
    normalized = TRUE
)

write.csv(
    as.data.frame(normalized_counts),
    file.path(stage_de_dir, "normalized_counts.csv"),
    quote = FALSE
)

# Save fitted DESeq2 object for downstream analysis.

saveRDS(
    dds,
    file.path(stage_de_dir, "dds_object.rds")
)


# ------------------------------------------------------------
# 14. Dispersion plot
# ------------------------------------------------------------

cat("\nSTEP 7: Generating dispersion plot\n")

png(
    file.path(stage_figure_dir, "dispersion_plot.png"),
    width = 1800,
    height = 1400,
    res = 200
)

plotDispEsts(dds)

dev.off()


# ------------------------------------------------------------
# 15. MA plot
# ------------------------------------------------------------

cat("\nSTEP 8: Generating MA plot\n")

png(
    file.path(stage_figure_dir, "ma_plot.png"),
    width = 1800,
    height = 1400,
    res = 200
)

plotMA(
    res,
    alpha = 0.05,
    main = "Dexamethasone vs Untreated"
)

dev.off()


# ------------------------------------------------------------
# 16. PCA plot
# ------------------------------------------------------------

cat("\nSTEP 9: Generating PCA plot\n")

vsd <- vst(
    dds,
    blind = FALSE
)

pca_data <- plotPCA(
    vsd,
    intgroup = c("treatment", "cell_line"),
    returnData = TRUE
)

percent_variance <- round(
    100 * attr(pca_data, "percentVar")
)

pca_plot <- ggplot(
    pca_data,
    aes(
        x = PC1,
        y = PC2,
        color = treatment,
        shape = cell_line
    )
) +
    geom_point(size = 4) +
    labs(
        title = "PCA of RNA-seq samples",
        x = paste0(
            "PC1: ",
            percent_variance[1],
            "% variance"
        ),
        y = paste0(
            "PC2: ",
            percent_variance[2],
            "% variance"
        ),
        color = "Treatment",
        shape = "Cell line"
    ) +
    theme_classic(base_size = 13)

ggsave(
    filename = file.path(
        stage_figure_dir,
        "pca_samples.png"
    ),
    plot = pca_plot,
    width = 8,
    height = 6,
    dpi = 300
)


# ------------------------------------------------------------
# 17. Sample distance heatmap
# ------------------------------------------------------------

cat("\nSTEP 10: Generating sample distance heatmap\n")

sample_distances <- dist(
    t(assay(vsd))
)

sample_distance_matrix <- as.matrix(
    sample_distances
)

rownames(sample_distance_matrix) <- colnames(vsd)
colnames(sample_distance_matrix) <- colnames(vsd)

annotation_col <- as.data.frame(
    colData(vsd)[
        ,
        c("treatment", "cell_line"),
        drop = FALSE
    ]
)

rownames(annotation_col) <- colnames(vsd)

png(
    file.path(
        stage_figure_dir,
        "sample_distance_heatmap.png"
    ),
    width = 1800,
    height = 1600,
    res = 200
)

pheatmap(
    sample_distance_matrix,
    clustering_distance_rows = sample_distances,
    clustering_distance_cols = sample_distances,
    annotation_col = annotation_col,
    annotation_row = annotation_col,
    main = "Sample-to-sample distances",
    border_color = NA
)

dev.off()


# ------------------------------------------------------------
# 18. Record session information
# ------------------------------------------------------------

cat("\nSTEP 11: Recording session information\n")

writeLines(
    capture.output(sessionInfo()),
    file.path(stage_de_dir, "session_info.txt")
)


# ------------------------------------------------------------
# 19. Validate staged outputs
# ------------------------------------------------------------

staged_output_paths <- c(
    file.path(stage_de_dir, de_output_names),
    file.path(stage_figure_dir, figure_output_names)
)

missing_staged_outputs <- staged_output_paths[
    !file.exists(staged_output_paths)
]

if (length(missing_staged_outputs) > 0) {
    stop(
        "Staging validation failed. Missing output(s):\n",
        paste(missing_staged_outputs, collapse = "\n")
    )
}

empty_staged_outputs <- staged_output_paths[
    file.info(staged_output_paths)$size == 0
]

if (length(empty_staged_outputs) > 0) {
    stop(
        "Staging validation failed. Empty output(s):\n",
        paste(empty_staged_outputs, collapse = "\n")
    )
}

cat("\nAll nine staged outputs exist and are non-empty.\n")


# ------------------------------------------------------------
# 20. Publish outputs with rollback protection
# ------------------------------------------------------------

cat("\nSTEP 12: Publishing completed outputs\n")

if (!dir.exists(de_dir) &&
    !dir.create(de_dir, recursive = TRUE)) {
    stop("Could not create final differential expression directory.")
}

if (!dir.exists(figure_dir) &&
    !dir.create(figure_dir, recursive = TRUE)) {
    stop("Could not create final figure directory.")
}

backup_de_dir <- file.path(stage_root, "backup_de")
backup_figure_dir <- file.path(stage_root, "backup_figures")

dir.create(backup_de_dir)
dir.create(backup_figure_dir)

published_paths <- character()
backed_up_paths <- character()
backup_paths <- character()

rollback_publication <- function() {
    message("Publication failed. Attempting to restore previous outputs.")

    for (path in published_paths) {
        if (file.exists(path)) {
            unlink(path, force = TRUE)
        }
    }

    for (i in rev(seq_along(backed_up_paths))) {
        if (file.exists(backup_paths[i])) {
            restored <- file.rename(
                backup_paths[i],
                backed_up_paths[i]
            )

            if (!restored) {
                warning(
                    "Could not restore backup: ",
                    backed_up_paths[i]
                )
            }
        }
    }
}

publication_error <- NULL

tryCatch({

    # Move existing outputs to the staging backup directory.
    # This happens only after all nine new outputs have been
    # generated and validated.

    for (i in seq_along(final_output_paths)) {
        final_path <- final_output_paths[i]

        if (file.exists(final_path)) {
            if (!force_overwrite) {
                stop(
                    "An output appeared during analysis: ",
                    final_path,
                    ". Refusing to overwrite it."
                )
            }

            backup_dir <- if (i <= length(de_output_names)) {
                backup_de_dir
            } else {
                backup_figure_dir
            }

            backup_path <- file.path(
                backup_dir,
                basename(final_path)
            )

            moved <- file.rename(
                final_path,
                backup_path
            )

            if (!moved) {
                stop("Could not back up existing output: ", final_path)
            }

            backed_up_paths <<- c(
                backed_up_paths,
                final_path
            )

            backup_paths <<- c(
                backup_paths,
                backup_path
            )
        }
    }

    # Publish the staged files.

    for (i in seq_along(final_output_paths)) {
        source_path <- staged_output_paths[i]
        destination_path <- final_output_paths[i]

        moved <- file.rename(
            source_path,
            destination_path
        )

        if (!moved) {
            stop(
                "Could not publish staged output: ",
                destination_path
            )
        }

        published_paths <<- c(
            published_paths,
            destination_path
        )
    }

}, error = function(e) {
    publication_error <<- conditionMessage(e)
})

if (!is.null(publication_error)) {
    rollback_publication()

    stop(
        "Output publication failed: ",
        publication_error,
        "\nCheck the project directory and staging backups."
    )
}

cat("All nine outputs published successfully.\n")
unlink(stage_root, recursive = TRUE, force = TRUE)



# ------------------------------------------------------------
# 21. Final summary
# ------------------------------------------------------------

cat("\n============================================\n")
cat("DIFFERENTIAL EXPRESSION ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("Design: ~ cell_line + treatment\n")
cat("Contrast: dexamethasone vs untreated\n")
cat("Significance threshold: adjusted p-value < 0.05\n")
cat("Genes tested:", nrow(res_df), "\n")
cat("Significant genes:", nrow(significant_genes), "\n")
cat("Upregulated genes:", nrow(upregulated_genes), "\n")
cat("Downregulated genes:", nrow(downregulated_genes), "\n")

cat("\nOutput directory:\n")
cat(de_dir, "\n")

cat("\nFigure directory:\n")
cat(figure_dir, "\n")

cat("\n============================================\n")
