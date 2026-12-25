#!/bin/bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Load shared project configuration
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "$PROJECT_DIR/config/paths.sh"

# Samples processed by this continuation script
SAMPLES=(
    SRR1039517
    SRR1039520
    SRR1039521
)

mkdir -p "$LOG_DIR"

RUN_LOG="$LOG_DIR/remaining_samples_run.log"

exec > >(tee -a "$RUN_LOG") 2>&1

echo "=========================================="
echo "PROCESSING REMAINING RNA-SEQ SAMPLES"
echo "Started: $(date)"
echo "Project: $PROJECT_DIR"
echo "Data: $DATA_DIR"
echo "=========================================="

TOTAL=${#SAMPLES[@]}

for i in "${!SAMPLES[@]}"; do
    SAMPLE="${SAMPLES[$i]}"

    echo
    echo "------------------------------------------"
    echo "Sample $((i + 1))/$TOTAL: $SAMPLE"
    echo "------------------------------------------"

    bash "$SCRIPT_DIR/preprocess_sample.sh" "$SAMPLE"

    echo "SUCCESS: $SAMPLE"
done

echo
echo "=========================================="
echo "ALL REMAINING SAMPLES COMPLETED"
echo "Finished: $(date)"
echo "=========================================="
