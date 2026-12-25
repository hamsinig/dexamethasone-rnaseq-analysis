#!/bin/bash

set -Eeuo pipefail

# ============================================================
# Gene-level read quantification
# Project: Dexamethasone RNA-seq Analysis
# Dataset: GSE52778
#
# Tool: featureCounts
# Input: Coordinate-sorted BAM files
# Output: Gene-level count matrix and assignment summary
#
# Existing outputs are never overwritten.
# Temporary outputs are published only after validation.
# Compatible with macOS Bash 3.2.
# ============================================================


# ------------------------------------------------------------
# 1. Locate project and load configured paths
# ------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "$PROJECT_DIR/config/paths.sh"


# ------------------------------------------------------------
# 2. Define output paths and settings
# ------------------------------------------------------------

THREADS=4

OUTPUT_FILE="$COUNTS_DIR/gene_counts.txt"
SUMMARY_FILE="${OUTPUT_FILE}.summary"

SAMPLES_FILE="$PROJECT_DIR/samples.csv"


# ------------------------------------------------------------
# 3. Validate required software
# ------------------------------------------------------------

if ! command -v featureCounts >/dev/null 2>&1; then
    echo "ERROR: featureCounts is not installed or not in PATH." >&2
    exit 1
fi


# ------------------------------------------------------------
# 4. Validate input files
# ------------------------------------------------------------

if [[ ! -s "$GTF" ]]; then
    echo "ERROR: GTF annotation not found: $GTF" >&2
    exit 1
fi

if [[ ! -s "$SAMPLES_FILE" ]]; then
    echo "ERROR: Sample metadata not found: $SAMPLES_FILE" >&2
    exit 1
fi


# ------------------------------------------------------------
# 5. Read sample accessions from metadata
# ------------------------------------------------------------

SAMPLES=()

while IFS= read -r SAMPLE; do
    [[ -n "$SAMPLE" ]] && SAMPLES+=("$SAMPLE")
done < <(
    awk -F',' '
        NR > 1 && NF >= 2 {
            gsub(/\r/, "", $2)
            print $2
        }
    ' "$SAMPLES_FILE"
)

if [[ ${#SAMPLES[@]} -ne 8 ]]; then
    echo "ERROR: Expected 8 sample accessions;" \
         "found ${#SAMPLES[@]}." >&2
    exit 1
fi

# Check for duplicate accessions.

UNIQUE_SAMPLES=()

for SAMPLE in "${SAMPLES[@]}"; do
    SEEN=false

    for EXISTING in "${UNIQUE_SAMPLES[@]}"; do
        if [[ "$SAMPLE" == "$EXISTING" ]]; then
            SEEN=true
            break
        fi
    done

    if [[ "$SEEN" == true ]]; then
        echo "ERROR: Duplicate sample accession: $SAMPLE" >&2
        exit 1
    fi

    UNIQUE_SAMPLES+=("$SAMPLE")
done


# ------------------------------------------------------------
# 6. Validate all BAM inputs before starting
# ------------------------------------------------------------

BAMS=()

for SAMPLE in "${SAMPLES[@]}"; do

    BAM="$ALIGNED_DIR/${SAMPLE}.sorted.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: Missing or empty BAM: $BAM" >&2
        exit 1
    fi

    BAMS+=("$BAM")

done


# ------------------------------------------------------------
# 7. Protect existing outputs
# ------------------------------------------------------------

if [[ -e "$OUTPUT_FILE" || -e "$SUMMARY_FILE" ]]; then

    echo "ERROR: Existing featureCounts output detected." >&2

    [[ -e "$OUTPUT_FILE" ]] && echo "$OUTPUT_FILE" >&2
    [[ -e "$SUMMARY_FILE" ]] && echo "$SUMMARY_FILE" >&2

    echo "Nothing has been overwritten." >&2
    echo "Inspect or back up existing outputs before regenerating." >&2

    exit 1
fi


# ------------------------------------------------------------
# 8. Create output directory and temporary paths
# ------------------------------------------------------------

mkdir -p "$COUNTS_DIR"

TMP_OUTPUT="${OUTPUT_FILE}.tmp.$$"
TMP_SUMMARY="${TMP_OUTPUT}.summary"

cleanup() {
    rm -f "$TMP_OUTPUT" "$TMP_SUMMARY"
}

trap cleanup EXIT


# ------------------------------------------------------------
# 9. Display execution information
# ------------------------------------------------------------

echo "=========================================="
echo "Gene-level read quantification"
echo "=========================================="

echo "Samples: ${#SAMPLES[@]}"

printf '  %s\n' "${SAMPLES[@]}"

echo "Annotation: $GTF"
echo "Threads: $THREADS"
echo "Output: $OUTPUT_FILE"

echo "=========================================="


# ------------------------------------------------------------
# 10. Run featureCounts
# ------------------------------------------------------------

featureCounts \
    -T "$THREADS" \
    -p \
    --countReadPairs \
    -s 0 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$TMP_OUTPUT" \
    "${BAMS[@]}"


# ------------------------------------------------------------
# 11. Validate temporary outputs
# ------------------------------------------------------------

if [[ ! -s "$TMP_OUTPUT" ]]; then
    echo "ERROR: featureCounts did not produce a count matrix." >&2
    exit 1
fi

if [[ ! -s "$TMP_SUMMARY" ]]; then
    echo "ERROR: featureCounts assignment summary is missing." >&2
    exit 1
fi

echo "Temporary count matrix and summary validated."


# ------------------------------------------------------------
# 12. Publish outputs
# ------------------------------------------------------------

# Recheck destinations in case another process created them.

if [[ -e "$OUTPUT_FILE" || -e "$SUMMARY_FILE" ]]; then
    echo "ERROR: Output appeared during quantification." >&2
    echo "Refusing to overwrite it." >&2
    exit 1
fi

mv "$TMP_OUTPUT" "$OUTPUT_FILE"

if ! mv "$TMP_SUMMARY" "$SUMMARY_FILE"; then
    echo "ERROR: Could not publish featureCounts summary." >&2
    echo "Removing the newly published count matrix." >&2
    rm -f "$OUTPUT_FILE"
    exit 1
fi


# ------------------------------------------------------------
# 13. Final summary
# ------------------------------------------------------------

echo "=========================================="
echo "featureCounts completed successfully."
echo "=========================================="

echo "Count matrix: $OUTPUT_FILE"
echo "Assignment summary: $SUMMARY_FILE"

echo "=========================================="
