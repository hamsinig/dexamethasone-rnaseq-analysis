#!/bin/bash

# Locate this configuration file and the repository root.
CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$CONFIG_DIR" rev-parse --show-toplevel 2>/dev/null)"

if [[ -z "$PROJECT_DIR" ]]; then
    echo "ERROR: Could not locate the Git repository." >&2
    return 1 2>/dev/null || exit 1
fi

# Load local machine-specific configuration, if available.
LOCAL_CONFIG="$PROJECT_DIR/config/local_paths.sh"

if [[ -f "$LOCAL_CONFIG" ]]; then
    source "$LOCAL_CONFIG"
fi

# Use a portable default when no local data directory is configured.
: "${DATA_DIR:="$PROJECT_DIR/data_local"}"

export PROJECT_DIR DATA_DIR

export RAW_DIR="$DATA_DIR/raw"
export FASTQ_DIR="$RAW_DIR/fastq"
export TRIMMED_DIR="$DATA_DIR/trimmed"

export REFERENCE_DIR="$DATA_DIR/reference"
export HISAT2_INDEX="$REFERENCE_DIR/hisat2_index/grch37"
export GTF="$REFERENCE_DIR/Homo_sapiens.GRCh37.75.gtf"

export SPLICE_SITES="$PROJECT_DIR/data/reference/splice_sites.txt"
export EXONS="$PROJECT_DIR/data/reference/exons.txt"

export ALIGNED_DIR="$DATA_DIR/aligned"
export TMP_DIR="$DATA_DIR/tmp"

export REPORT_DIR="$PROJECT_DIR/reports"
export RESULTS_DIR="$PROJECT_DIR/results"
export FIGURE_DIR="$RESULTS_DIR/figures"
export TABLE_DIR="$RESULTS_DIR/tables"
export COUNTS_DIR="$RESULTS_DIR/counts"
export LOG_DIR="$PROJECT_DIR/logs"
