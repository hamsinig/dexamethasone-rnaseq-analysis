
#!/usr/bin/env Rscript

# ============================================================
# GO Biological Process Enrichment Analysis
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
#
# Safety features:
# - Validates mapping inputs
# - Checks gene identifiers and background membership
# - Refuses to overwrite existing outputs by default
# - Supports explicit --force replacement
# - Stages all outputs before publication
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
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(AnnotationDbi)
    library(ggplot2)
})

# ------------------------------------------------------------
# 4. Define paths and output names
# ------------------------------------------------------------

input_dir <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "enrichment"
)

output_dir <- input_dir

figure_dir <- file.path(
    PROJECT_DIR,
    "results",
    "figures",
    "enrichment"
)

table_names <- c(
    "upregulated_GO_BP_enrichment.csv",
    "downregulated_GO_BP_enrichment.csv",
    "upregulated_GO_BP.rds",
    "downregulated_GO_BP.rds"
)

figure_names <- c(
    "upregulated_GO_BP_dotplot.png",
    "upregulated_GO_BP_barplot.png",
    "downregulated_GO_BP_dotplot.png",
    "downregulated_GO_BP_barplot.png"
)

table_paths <- file.path(output_dir, table_names)
figure_paths <- file.path(figure_dir, figure_names)

all_output_paths <- c(table_paths, figure_paths)

# ------------------------------------------------------------
# 5. Validate input files
# ------------------------------------------------------------

input_names <- c(
    "background_gene_mapping.csv",
    "upregulated_gene_mapping.csv",
    "downregulated_gene_mapping.csv"
)

input_paths <- file.path(input_dir, input_names)

missing_files <- input_paths[!file.exists(input_paths)]

if (length(missing_files) > 0) {
    stop(
        "Required mapping files are missing:\n",
        paste(missing_files, collapse = "\n")
    )
}

if (any(file.info(input_paths)$size == 0)) {
    stop("One or more mapping input files are empty.")
}

# ------------------------------------------------------------
# 6. Check existing outputs
# ------------------------------------------------------------

existing_outputs <- all_output_paths[
    file.exists(all_output_paths)
]

if (length(existing_outputs) > 0 && !force_overwrite) {
    stop(
        "The following output files already exist:\n",
        paste(existing_outputs, collapse = "\n"),
        "\n\nNo files were changed.\n",
        "Use --force only if you intentionally want to replace them."
    )
}

# ------------------------------------------------------------
# 7. Read mapping tables
# ------------------------------------------------------------

background_map <- read.csv(
    input_paths[1],
    stringsAsFactors = FALSE
)

up_map <- read.csv(
    input_paths[2],
    stringsAsFactors = FALSE
)

down_map <- read.csv(
    input_paths[3],
    stringsAsFactors = FALSE
)

required_columns <- c(
    "ENSEMBL",
    "ENTREZID",
    "SYMBOL"
)

validate_columns <- function(data, label) {

    missing <- setdiff(
        required_columns,
        colnames(data)
    )

    if (length(missing) > 0) {
        stop(
            "Missing columns in ",
            label,
            ": ",
            paste(missing, collapse = ", ")
        )
    }

    if (nrow(data) == 0) {
        stop(label, " mapping table contains no rows.")
    }
}

validate_columns(background_map, "background")
validate_columns(up_map, "upregulated")
validate_columns(down_map, "downregulated")

# ------------------------------------------------------------
# 8. Prepare Entrez gene lists
# ------------------------------------------------------------

prepare_entrez <- function(data, label) {

    ids <- trimws(as.character(data$ENTREZID))

    ids <- ids[
        !is.na(ids) &
        nzchar(ids)
    ]

    if (length(ids) == 0) {
        stop("No valid Entrez IDs found in ", label)
    }

    unique(ids)
}

background_ids <- prepare_entrez(
    background_map,
    "background"
)

up_ids <- prepare_entrez(
    up_map,
    "upregulated"
)

down_ids <- prepare_entrez(
    down_map,
    "downregulated"
)

# ------------------------------------------------------------
# 9. Validate gene lists
# ------------------------------------------------------------

cat("\n===== INPUT VALIDATION =====\n")

cat("Background genes:", length(background_ids), "\n")
cat("Upregulated genes:", length(up_ids), "\n")
cat("Downregulated genes:", length(down_ids), "\n")

if (any(!up_ids %in% background_ids)) {
    stop("Upregulated genes outside background.")
}

if (any(!down_ids %in% background_ids)) {
    stop("Downregulated genes outside background.")
}

if (length(intersect(up_ids, down_ids)) > 0) {
    stop("Upregulated and downregulated lists overlap.")
}

# ------------------------------------------------------------
# 10. Create staging directories
# ------------------------------------------------------------

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

dir.create(
    figure_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stage_root <- tempfile(
    pattern = ".go_enrichment_",
    tmpdir = output_dir
)

if (!dir.create(stage_root)) {
    stop("Could not create staging directory.")
}

stage_table_dir <- file.path(stage_root, "tables")
stage_figure_dir <- file.path(stage_root, "figures")
backup_dir <- file.path(stage_root, "backup")

for (directory in c(
    stage_table_dir,
    stage_figure_dir,
    backup_dir
)) {
    if (!dir.create(directory)) {
        unlink(stage_root, recursive = TRUE)
        stop("Could not create staging subdirectory: ", directory)
    }
}

stage_table_paths <- file.path(stage_table_dir, table_names)
stage_figure_paths <- file.path(stage_figure_dir, figure_names)

stage_paths <- c(
    stage_table_paths,
    stage_figure_paths
)

backup_paths <- file.path(
    backup_dir,
    basename(all_output_paths)
)

# ------------------------------------------------------------
# 11. Run GO enrichment
# ------------------------------------------------------------

run_go_enrichment <- function(gene_ids, direction, csv_path,
                              dotplot_path, barplot_path) {

    cat("\nRunning GO enrichment for:", direction, "\n")

    result <- enrichGO(
        gene          = gene_ids,
        universe      = background_ids,
        OrgDb         = org.Hs.eg.db,
        keyType       = "ENTREZID",
        ont           = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff  = 0.05,
        qvalueCutoff  = 0.20,
        readable      = TRUE
    )

    result_df <- as.data.frame(result)

    cat("Significant GO terms:", nrow(result_df), "\n")

    write.csv(
        result_df,
        csv_path,
        row.names = FALSE
    )

    if (nrow(result_df) > 0) {

        dot <- dotplot(
            result,
            showCategory = 20
        ) +
            ggtitle(paste(direction, "- GO Biological Process")) +
            theme(
                plot.title = element_text(
                    hjust = 0.5,
                    face = "bold"
                )
            )

        ggsave(
            dotplot_path,
            dot,
            width = 11,
            height = 8,
            dpi = 300
        )

        bar <- barplot(
            result,
            showCategory = 20
        ) +
            ggtitle(paste(direction, "- GO Biological Process")) +
            theme(
                plot.title = element_text(
                    hjust = 0.5,
                    face = "bold"
                )
            )

        ggsave(
            barplot_path,
            bar,
            width = 11,
            height = 8,
            dpi = 300
        )

    } else {
        cat("No significant GO terms found for ", direction, ".\n", sep = "")
    }

    result
}

up_result <- run_go_enrichment(
    up_ids,
    "upregulated",
    stage_table_paths[1],
    stage_figure_paths[1],
    stage_figure_paths[2]
)

down_result <- run_go_enrichment(
    down_ids,
    "downregulated",
    stage_table_paths[2],
    stage_figure_paths[3],
    stage_figure_paths[4]
)

# ------------------------------------------------------------
# 12. Save enrichment objects
# ------------------------------------------------------------

saveRDS(
    up_result,
    stage_table_paths[3]
)

saveRDS(
    down_result,
    stage_table_paths[4]
)

# ------------------------------------------------------------
# 13. Validate staged outputs
# ------------------------------------------------------------

required_staged <- c(
    stage_table_paths
)

if (!all(file.exists(required_staged))) {
    unlink(stage_root, recursive = TRUE)
    stop("One or more staged table outputs were not created.")
}

if (any(file.info(required_staged)$size == 0)) {
    unlink(stage_root, recursive = TRUE)
    stop("One or more staged table outputs are empty.")
}

# Plots are expected only when the corresponding enrichment result
# contains significant terms.
expected_figures <- character(0)

if (nrow(as.data.frame(up_result)) > 0) {
    expected_figures <- c(
        expected_figures,
        stage_figure_paths[1:2]
    )
}

if (nrow(as.data.frame(down_result)) > 0) {
    expected_figures <- c(
        expected_figures,
        stage_figure_paths[3:4]
    )
}

if (length(expected_figures) > 0 &&
    (!all(file.exists(expected_figures)) ||
     any(file.info(expected_figures)$size == 0))) {
    unlink(stage_root, recursive = TRUE)
    stop("One or more expected plot outputs are missing or empty.")
}

# Only publish figures actually generated.
publish_paths <- c(
    table_paths,
    figure_paths[basename(figure_paths) %in%
        basename(expected_figures)]
)

publish_stage_paths <- c(
    stage_table_paths,
    expected_figures
)

publish_backup_paths <- file.path(
    backup_dir,
    basename(publish_paths)
)

# ------------------------------------------------------------
# 14. Publish outputs with rollback protection
# ------------------------------------------------------------

backed_up <- integer(0)
published <- integer(0)

publish_error <- tryCatch({

    if (force_overwrite) {
        for (i in seq_along(publish_paths)) {
            if (file.exists(publish_paths[i])) {
                if (!file.rename(
                    publish_paths[i],
                    publish_backup_paths[i]
                )) {
                    stop(
                        "Could not back up existing output: ",
                        publish_paths[i]
                    )
                }

                backed_up <- c(backed_up, i)
            }
        }
    }

    for (i in seq_along(publish_paths)) {
        if (!file.rename(
            publish_stage_paths[i],
            publish_paths[i]
        )) {
            stop(
                "Could not publish output: ",
                publish_paths[i]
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
        if (file.exists(publish_paths[i])) {
            unlink(publish_paths[i])
        }
    }

    restore_failures <- character(0)

    for (i in rev(backed_up)) {
        if (!file.rename(
            publish_backup_paths[i],
            publish_paths[i]
        )) {
            restore_failures <- c(
                restore_failures,
                publish_paths[i]
            )
        }
    }

    if (length(restore_failures) == 0) {
        unlink(stage_root, recursive = TRUE)
    }

    stop(
        "Output publication failed: ",
        publish_error,
        if (length(restore_failures) > 0) {
            paste0(
                "\nWARNING: Could not restore original files:\n",
                paste(restore_failures, collapse = "\n"),
                "\nTemporary backup retained at: ",
                stage_root
            )
        } else {
            "\nOriginal outputs were restored where applicable."
        }
    )
}

unlink(stage_root, recursive = TRUE)

# ------------------------------------------------------------
# 15. Final summary
# ------------------------------------------------------------

cat("\n===== FINAL ENRICHMENT SUMMARY =====\n")

cat(
    "Upregulated significant terms:",
    nrow(as.data.frame(up_result)),
    "\n"
)

cat(
    "Downregulated significant terms:",
    nrow(as.data.frame(down_result)),
    "\n"
)

cat("\nGO enrichment analysis completed successfully.\n")
