#!/usr/bin/env Rscript

# ------------------------------------------------------------
# Locate project and load shared configuration
# ------------------------------------------------------------

script_arg <- grep(
    "^--file=",
    commandArgs(trailingOnly = FALSE),
    value = TRUE
)

if (length(script_arg) != 1) {
    stop("Run this script using Rscript so its location can be detected.")
}

script_file <- normalizePath(sub("^--file=", "", script_arg))
script_dir <- dirname(script_file)

PROJECT_DIR <- normalizePath(
    file.path(script_dir, ".."),
    mustWork = TRUE
)

source(file.path(script_dir, "project_config.R"))



# ============================================================
# Gene-level interpretation of enriched GO terms
# Dataset: GSE52778
# Comparison: Dexamethasone vs Untreated
# ============================================================

# ------------------------------------------------------------
# 1. Directories and input files
# ------------------------------------------------------------

enrichment_dir <- "results/tables/enrichment"
de_dir <- "results/tables/differential_expression"
output_dir <- "results/tables/enrichment"

de_file <- file.path(de_dir, "deseq2_all_results.csv")

# ------------------------------------------------------------
# 2. Load DESeq2 results and annotation mappings
# ------------------------------------------------------------

de <- read.csv(de_file, stringsAsFactors = FALSE)

up_map <- read.csv(
    file.path(enrichment_dir, "upregulated_gene_mapping.csv"),
    stringsAsFactors = FALSE
)

down_map <- read.csv(
    file.path(enrichment_dir, "downregulated_gene_mapping.csv"),
    stringsAsFactors = FALSE
)

# Combine annotation mappings
gene_map <- unique(rbind(up_map, down_map))

# Remove Ensembl version suffixes if present
de$gene_id <- sub("\\.[0-9]+$", "", de$gene_id)
gene_map$ENSEMBL <- sub("\\.[0-9]+$", "", gene_map$ENSEMBL)

# ------------------------------------------------------------
# 3. Load selected GO enrichment results
# ------------------------------------------------------------

up_go <- read.csv(
    file.path(enrichment_dir, "upregulated_GO_BP_enrichment.csv"),
    stringsAsFactors = FALSE
)

down_go <- read.csv(
    file.path(enrichment_dir, "downregulated_GO_BP_enrichment.csv"),
    stringsAsFactors = FALSE
)

# Select the four biological processes we want to investigate
selected_up_terms <- c(
    "cell-substrate adhesion",
    "actin filament organization"
)

selected_down_terms <- c(
    "extracellular matrix organization",
    "mesenchyme development"
)

# ------------------------------------------------------------
# 4. Extract genes belonging to selected GO terms
# ------------------------------------------------------------

extract_term_genes <- function(go_data, selected_terms, direction) {

    selected <- go_data[
        go_data$Description %in% selected_terms,
        ,
        drop = FALSE
    ]

    if (nrow(selected) == 0) {
        stop("None of the requested GO terms were found: ", direction)
    }

    output <- lapply(seq_len(nrow(selected)), function(i) {

        symbols <- unlist(
            strsplit(selected$geneID[i], "/", fixed = TRUE)
        )

        data.frame(
            GO_term = selected$Description[i],
            enrichment_direction = direction,
            SYMBOL = symbols,
            stringsAsFactors = FALSE
        )
    })

    do.call(rbind, output)
}

up_genes <- extract_term_genes(
    up_go,
    selected_up_terms,
    "upregulated"
)

down_genes <- extract_term_genes(
    down_go,
    selected_down_terms,
    "downregulated"
)

term_genes <- rbind(up_genes, down_genes)

# ------------------------------------------------------------
# 5. Map gene symbols to Ensembl IDs
# ------------------------------------------------------------

mapped_genes <- merge(
    term_genes,
    gene_map,
    by = "SYMBOL",
    all.x = TRUE
)

# Remove genes without an Ensembl mapping
unmapped <- mapped_genes[
    is.na(mapped_genes$ENSEMBL),
    ,
    drop = FALSE
]

mapped_genes <- mapped_genes[
    !is.na(mapped_genes$ENSEMBL),
    ,
    drop = FALSE
]

# ------------------------------------------------------------
# 6. Join with DESeq2 results
# ------------------------------------------------------------

interpretation <- merge(
    mapped_genes,
    de,
    by.x = "ENSEMBL",
    by.y = "gene_id",
    all.x = TRUE
)

# Remove duplicate rows
interpretation <- unique(interpretation)

# Add expression direction
interpretation$expression_direction <- ifelse(
    is.na(interpretation$log2FoldChange),
    "Not available",
    ifelse(
        interpretation$log2FoldChange > 0,
        "Increased",
        ifelse(
            interpretation$log2FoldChange < 0,
            "Decreased",
            "Unchanged"
        )
    )
)

# Add significance status
interpretation$significance <- ifelse(
    is.na(interpretation$padj),
    "Not available",
    ifelse(
        interpretation$padj < 0.05,
        "Significant",
        "Not significant"
    )
)

# Arrange columns
interpretation <- interpretation[
    ,
    c(
        "GO_term",
        "enrichment_direction",
        "SYMBOL",
        "ENSEMBL",
        "ENTREZID",
        "baseMean",
        "log2FoldChange",
        "lfcSE",
        "stat",
        "pvalue",
        "padj",
        "expression_direction",
        "significance"
    )
]

interpretation <- interpretation[
    order(
        interpretation$GO_term,
        interpretation$padj
    ),
]

# ------------------------------------------------------------
# 7. Save results
# ------------------------------------------------------------

output_file <- file.path(
    output_dir,
    "selected_pathway_gene_interpretation.csv"
)

write.csv(
    interpretation,
    output_file,
    row.names = FALSE
)

write.csv(
    unmapped,
    file.path(output_dir, "unmapped_pathway_genes.csv"),
    row.names = FALSE
)

# ------------------------------------------------------------
# 8. Print summary
# ------------------------------------------------------------

cat("\n===== GENE INTERPRETATION SUMMARY =====\n")

cat("Genes across selected GO terms:", nrow(term_genes), "\n")

cat(
    "Mapped gene-term records:",
    nrow(interpretation),
    "\n"
)

cat(
    "Records with significant DE:",
    sum(interpretation$padj < 0.05, na.rm = TRUE),
    "\n"
)

cat(
    "Unmapped gene-term records:",
    nrow(unmapped),
    "\n"
)

cat("\n===== EXPRESSION DIRECTION =====\n")
print(table(interpretation$expression_direction))

cat("\n===== SELECTED PATHWAY GENES =====\n")

print(
    interpretation[
        ,
        c(
            "GO_term",
            "SYMBOL",
            "log2FoldChange",
            "padj",
            "expression_direction"
        )
    ],
    row.names = FALSE
)

cat("\nSaved:", output_file, "\n")
