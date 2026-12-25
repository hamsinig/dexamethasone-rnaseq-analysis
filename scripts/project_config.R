# Shared project configuration.
# PROJECT_DIR is set by each analysis script's bootstrap.

if (!exists("PROJECT_DIR", inherits = FALSE)) {
    stop("PROJECT_DIR must be defined before sourcing project_config.R.")
}

PROJECT_DIR <- normalizePath(PROJECT_DIR, mustWork = TRUE)

RESULTS_DIR <- file.path(PROJECT_DIR, "results")
TABLE_DIR <- file.path(RESULTS_DIR, "tables")
FIGURE_DIR <- file.path(RESULTS_DIR, "figures")
REPORT_DIR <- file.path(PROJECT_DIR, "reports")

# Allow existing scripts to use paths relative to the project root.
setwd(PROJECT_DIR)

message("Project directory: ", PROJECT_DIR)
