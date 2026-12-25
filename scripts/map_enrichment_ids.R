
#!/usr/bin/env Rscript

# ============================================================
# Map enrichment gene lists from Ensembl to Entrez IDs
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
#
# Safety features:
# - Validates input files and gene identifiers
# - Checks mapping results
# - Refuses to overwrite existing outputs by default
# - Supports explicit --force replacement
# - Stages outputs before publishing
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
# 3. Define paths
# ------------------------------------------------------------

input_dir <- file.path(
    PROJECT_DIR,
    "results",
    "tables",
    "enrichment"
)

input_names <- c(
    "background_ensembl_ids.txt",
    "upregulated_ensembl_ids.txt",
    "downregulated_ensembl_ids.txt"
)

input_paths <- file.path(input_dir, input_names)

output_names <- c(
    "background_gene_mapping.csv",
    "upregulated_gene_mapping.csv",
    "downregulated_gene_mapping.csv"
)

output_paths <- file.path(input_dir, output_names)

# ------------------------------------------------------------
# 4. Validate input files
# ------------------------------------------------------------

missing_files <- input_paths[!file.exists(input_paths)]

if (length(missing_files) > 0) {
    stop(
        "Required gene-list files are missing:\n",
        paste(missing_files, collapse = "\n")
    )
}

if (any(file.info(input_paths)$size == 0)) {
    stop("One or more input gene-list files are empty.")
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
# 6. Load annotation packages
# ------------------------------------------------------------

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

# ------------------------------------------------------------
# 7. Read and validate Ensembl gene lists
# ------------------------------------------------------------

clean_ids <- function(x, label) {

    x <- trimws(x)
    x <- x[nzchar(x)]

    # Remove Ensembl version suffixes if present.
    x <- sub("\\.[0-9]+$", "", x)

    if (length(x) == 0) {
        stop("No valid Ensembl IDs found in ", label)
    }

    if (anyDuplicated(x)) {
        warning(
            "Duplicate Ensembl IDs found in ",
            label,
            "; retaining unique IDs."
        )
    }

    unique(x)
}

background <- clean_ids(
    readLines(input_paths[1], warn = FALSE),
    "background gene list"
)

upregulated <- clean_ids(
    readLines(input_paths[2], warn = FALSE),
    "upregulated gene list"
)

downregulated <- clean_ids(
    readLines(input_paths[3], warn = FALSE),
    "downregulated gene list"
)

# Ensure the directional lists belong to the background.
if (any(!upregulated %in% background)) {
    stop("Upregulated IDs contain genes outside the background.")
}

if (any(!downregulated %in% background)) {
    stop("Downregulated IDs contain genes outside the background.")
}

if (length(intersect(upregulated, downregulated)) > 0) {
    stop("Upregulated and downregulated lists overlap.")
}

# ------------------------------------------------------------
# 8. Define mapping function
# ------------------------------------------------------------

map_ids <- function(ids, label) {

    cat("\nMapping ", label, " genes...\n", sep = "")

    mapping <- AnnotationDbi::select(
        org.Hs.eg.db,
        keys = ids,
        keytype = "ENSEMBL",
        columns = c("ENTREZID", "SYMBOL")
    )

    mapping <- mapping[
        !is.na(mapping$ENTREZID),
        ,
        drop = FALSE
    ]

    if (nrow(mapping) == 0) {
        stop("No Entrez mappings were returned for ", label)
    }

    mapping
}

background_map <- map_ids(background, "background")
up_map <- map_ids(upregulated, "upregulated")
down_map <- map_ids(downregulated, "downregulated")

# ------------------------------------------------------------
# 9. Validate mapping results
# ------------------------------------------------------------

required_mapping_columns <- c(
    "ENSEMBL",
    "ENTREZID",
    "SYMBOL"
)

validate_mapping <- function(mapping, label) {

    missing_columns <- setdiff(
        required_mapping_columns,
        colnames(mapping)
    )

    if (length(missing_columns) > 0) {
        stop(
            "Missing columns in ",
            label,
            " mapping: ",
            paste(missing_columns, collapse = ", ")
        )
    }

    if (anyNA(mapping$ENSEMBL) ||
        anyNA(mapping$ENTREZID)) {
        stop("Missing required identifiers in ", label, " mapping.")
    }

    if (!all(mapping$ENSEMBL %in% c(
        background,
        upregulated,
        downregulated
    ))) {
        stop("Unexpected Ensembl IDs in ", label, " mapping.")
    }
}

validate_mapping(background_map, "background")
validate_mapping(up_map, "upregulated")
validate_mapping(down_map, "downregulated")

# ------------------------------------------------------------
# 10. Create staging directory
# ------------------------------------------------------------

dir.create(
    input_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

stage_dir <- tempfile(
    pattern = ".map_enrichment_",
    tmpdir = input_dir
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
# 11. Write staged mapping tables
# ------------------------------------------------------------

mapping_tables <- list(
    background_map,
    up_map,
    down_map
)

for (i in seq_along(mapping_tables)) {
    write.csv(
        mapping_tables[[i]],
        stage_paths[i],
        row.names = FALSE
    )
}

if (!all(file.exists(stage_paths))) {
    unlink(stage_dir, recursive = TRUE)
    stop("One or more staged mapping files were not created.")
}

if (any(file.info(stage_paths)$size == 0)) {
    unlink(stage_dir, recursive = TRUE)
    stop("One or more staged mapping files are empty.")
}

# ------------------------------------------------------------
# 12. Publish outputs with rollback protection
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
# 13. Print mapping summary
# ------------------------------------------------------------

cat("\n===== MAPPING SUMMARY =====\n")

cat("Background Ensembl IDs:", length(background), "\n")
cat("Mapped background IDs:", length(unique(background_map$ENSEMBL)), "\n")
cat("Unique background Entrez IDs:", length(unique(background_map$ENTREZID)), "\n")

cat("\nUpregulated Ensembl IDs:", length(upregulated), "\n")
cat("Mapped upregulated IDs:", length(unique(up_map$ENSEMBL)), "\n")
cat("Unique upregulated Entrez IDs:", length(unique(up_map$ENTREZID)), "\n")

cat("\nDownregulated Ensembl IDs:", length(downregulated), "\n")
cat("Mapped downregulated IDs:", length(unique(down_map$ENSEMBL)), "\n")
cat("Unique downregulated Entrez IDs:", length(unique(down_map$ENTREZID)), "\n")

cat("\nAll three mapping tables published successfully.\n")
