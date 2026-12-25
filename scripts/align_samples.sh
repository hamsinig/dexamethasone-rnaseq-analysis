#!/bin/bash

set -Eeuo pipefail

# ============================================================
# HISAT2 alignment pipeline
# Project: Dexamethasone RNA-seq Analysis
# Dataset: GSE52778
#
# Aligns paired-end trimmed FASTQ files.
# Sorts and indexes BAM files using SAMtools.
#
# Existing completed BAMs are skipped.
# Temporary outputs are published only after validation.
# Compatible with macOS Bash 3.2.
# ============================================================


# ------------------------------------------------------------
# 1. Locate project and load configuration
# ------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "$PROJECT_DIR/config/paths.sh"


# ------------------------------------------------------------
# 2. Configuration
# ------------------------------------------------------------

THREADS=4

ALL_SAMPLES=(
    SRR1039508
    SRR1039509
    SRR1039512
    SRR1039513
    SRR1039516
    SRR1039517
    SRR1039520
    SRR1039521
)


# ------------------------------------------------------------
# 3. Parse optional sample argument
# ------------------------------------------------------------

if [[ $# -gt 1 ]]; then
    echo "Usage: bash scripts/align_samples.sh [SRR_ACCESSION]" >&2
    exit 1
fi

if [[ $# -eq 1 ]]; then
    SAMPLE="$1"
    VALID_SAMPLE=false

    for ITEM in "${ALL_SAMPLES[@]}"; do
        if [[ "$ITEM" == "$SAMPLE" ]]; then
            VALID_SAMPLE=true
            break
        fi
    done

    if [[ "$VALID_SAMPLE" != true ]]; then
        echo "ERROR: Unknown sample: $SAMPLE" >&2
        exit 1
    fi

    SAMPLES=("$SAMPLE")
else
    SAMPLES=("${ALL_SAMPLES[@]}")
fi


# ------------------------------------------------------------
# 4. Validate required software
# ------------------------------------------------------------

for TOOL in hisat2 samtools awk; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: Required software not found: $TOOL" >&2
        exit 1
    fi
done


# ------------------------------------------------------------
# 5. Validate reference files
# ------------------------------------------------------------

if [[ ! -s "$SPLICE_SITES" ]]; then
    echo "ERROR: HISAT2 splice-site file not found:" >&2
    echo "$SPLICE_SITES" >&2
    exit 1
fi

# HISAT2 indexes contain eight component files.
# Support both standard .ht2 and large-index .ht2l formats.

INDEX_EXTENSION=""

if [[ -s "${HISAT2_INDEX}.1.ht2" ]]; then
    INDEX_EXTENSION="ht2"
elif [[ -s "${HISAT2_INDEX}.1.ht2l" ]]; then
    INDEX_EXTENSION="ht2l"
else
    echo "ERROR: HISAT2 index not found for prefix:" >&2
    echo "$HISAT2_INDEX" >&2
    exit 1
fi

for INDEX_PART in 1 2 3 4 5 6 7 8; do
    INDEX_FILE="${HISAT2_INDEX}.${INDEX_PART}.${INDEX_EXTENSION}"

    if [[ ! -s "$INDEX_FILE" ]]; then
        echo "ERROR: Missing HISAT2 index component:" >&2
        echo "$INDEX_FILE" >&2
        exit 1
    fi
done


# ------------------------------------------------------------
# 6. Validate all requested FASTQ inputs
# ------------------------------------------------------------

for SAMPLE in "${SAMPLES[@]}"; do
    R1="$TRIMMED_DIR/${SAMPLE}_1.fastq.gz"
    R2="$TRIMMED_DIR/${SAMPLE}_2.fastq.gz"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "ERROR: Missing or empty FASTQ files for $SAMPLE" >&2
        echo "R1: $R1" >&2
        echo "R2: $R2" >&2
        exit 1
    fi
done


# ------------------------------------------------------------
# 7. Define output locations
# ------------------------------------------------------------

ALIGNMENT_LOG_DIR="$LOG_DIR/alignment"
SUMMARY_FILE="$TABLE_DIR/alignment_summary.tsv"

mkdir -p \
    "$ALIGNED_DIR" \
    "$ALIGNMENT_LOG_DIR" \
    "$TABLE_DIR"


# ------------------------------------------------------------
# 8. Temporary-file cleanup
# ------------------------------------------------------------

CURRENT_TMP_BAM=""
CURRENT_TMP_BAM_INDEX=""
CURRENT_SUMMARY_TMP=""

cleanup() {
    if [[ -n "$CURRENT_TMP_BAM" && -e "$CURRENT_TMP_BAM" ]]; then
        rm -f "$CURRENT_TMP_BAM"
    fi

    if [[ -n "$CURRENT_TMP_BAM_INDEX" && -e "$CURRENT_TMP_BAM_INDEX" ]]; then
        rm -f "$CURRENT_TMP_BAM_INDEX"
    fi

    if [[ -n "$CURRENT_SUMMARY_TMP" && -e "$CURRENT_SUMMARY_TMP" ]]; then
        rm -f "$CURRENT_SUMMARY_TMP"
    fi
}

trap cleanup EXIT


# ------------------------------------------------------------
# 9. Update alignment summary
# ------------------------------------------------------------

update_alignment_summary() {
    local SAMPLE_ID="$1"
    local HISAT2_SUMMARY_FILE="$2"

    local READ_PAIRS
    local ALIGNMENT_RATE

    if [[ ! -s "$HISAT2_SUMMARY_FILE" ]]; then
        echo "WARNING: HISAT2 summary unavailable for $SAMPLE_ID."
        return 0
    fi

    READ_PAIRS="$(awk 'NR == 1 {print $1}' "$HISAT2_SUMMARY_FILE")"

    ALIGNMENT_RATE="$(awk '
        /overall alignment rate/ {
            print $1
            exit
        }
    ' "$HISAT2_SUMMARY_FILE")"

    if [[ -z "$READ_PAIRS" || -z "$ALIGNMENT_RATE" ]]; then
        echo "WARNING: Could not extract statistics for $SAMPLE_ID."
        return 0
    fi

    if [[ ! -s "$SUMMARY_FILE" ]]; then
        printf "sample_id\tread_pairs\toverall_alignment_rate\n" \
            > "$SUMMARY_FILE"
    fi

    CURRENT_SUMMARY_TMP="${SUMMARY_FILE}.tmp.$$"

    awk -F '\t' -v sample="$SAMPLE_ID" '
        NR == 1 || $1 != sample
    ' "$SUMMARY_FILE" > "$CURRENT_SUMMARY_TMP"

    printf "%s\t%s\t%s\n" \
        "$SAMPLE_ID" \
        "$READ_PAIRS" \
        "$ALIGNMENT_RATE" \
        >> "$CURRENT_SUMMARY_TMP"

    mv "$CURRENT_SUMMARY_TMP" "$SUMMARY_FILE"
    CURRENT_SUMMARY_TMP=""

    echo "Alignment summary updated for $SAMPLE_ID."
}


# ------------------------------------------------------------
# 10. Initialise alignment summary
# ------------------------------------------------------------

if [[ ! -s "$SUMMARY_FILE" ]]; then
    printf "sample_id\tread_pairs\toverall_alignment_rate\n" \
        > "$SUMMARY_FILE"
fi


# ------------------------------------------------------------
# 11. Align requested samples
# ------------------------------------------------------------

for SAMPLE in "${SAMPLES[@]}"; do

    echo "=========================================="
    echo "ALIGNING: $SAMPLE"
    echo "Started: $(date)"
    echo "=========================================="

    R1="$TRIMMED_DIR/${SAMPLE}_1.fastq.gz"
    R2="$TRIMMED_DIR/${SAMPLE}_2.fastq.gz"

    BAM="$ALIGNED_DIR/${SAMPLE}.sorted.bam"
    BAM_INDEX="${BAM}.bai"

    TMP_BAM="$ALIGNED_DIR/${SAMPLE}.sorted.tmp.bam"
    TMP_BAM_INDEX="${TMP_BAM}.bai"

    HISAT2_SUMMARY="$ALIGNMENT_LOG_DIR/${SAMPLE}_hisat2_summary.txt"
    HISAT2_STDERR="$ALIGNMENT_LOG_DIR/${SAMPLE}_hisat2_stderr.log"
    SORT_LOG="$ALIGNMENT_LOG_DIR/${SAMPLE}_samtools_sort.log"


    # --------------------------------------------------------
    # 11a. Skip completed alignments
    # --------------------------------------------------------

    if [[ -s "$BAM" && -s "$BAM_INDEX" ]]; then

        echo "Completed BAM and index already exist."

        samtools quickcheck -v "$BAM"

        echo "BAM integrity verified. Skipping alignment."

        # Recover summary information if the original HISAT2
        # summary log is still available.

        update_alignment_summary "$SAMPLE" "$HISAT2_SUMMARY"

        continue
    fi


    # --------------------------------------------------------
    # 11b. Detect incomplete previous outputs
    # --------------------------------------------------------

    if [[ -e "$BAM" || -e "$BAM_INDEX" ||
          -e "$TMP_BAM" || -e "$TMP_BAM_INDEX" ]]; then

        echo "ERROR: Partial alignment output exists for $SAMPLE." >&2
        echo "Inspect files before rerunning." >&2

        exit 1
    fi


    # --------------------------------------------------------
    # 11c. Run HISAT2 and SAMtools
    # --------------------------------------------------------

    CURRENT_TMP_BAM="$TMP_BAM"
    CURRENT_TMP_BAM_INDEX="$TMP_BAM_INDEX"

    echo "Running HISAT2..."

    hisat2 \
        -p "$THREADS" \
        -x "$HISAT2_INDEX" \
        -1 "$R1" \
        -2 "$R2" \
        --known-splicesite-infile "$SPLICE_SITES" \
        --summary-file "$HISAT2_SUMMARY" \
        2> "$HISAT2_STDERR" \
    | samtools sort \
        -@ "$THREADS" \
        -T "$ALIGNED_DIR/${SAMPLE}.sorttmp" \
        -o "$TMP_BAM" - \
        2> "$SORT_LOG"


    # --------------------------------------------------------
    # 11d. Validate temporary BAM
    # --------------------------------------------------------

    if [[ ! -s "$TMP_BAM" ]]; then
        echo "ERROR: Temporary BAM was not created." >&2
        exit 1
    fi

    echo "Checking BAM integrity..."

    samtools quickcheck -v "$TMP_BAM"


    # --------------------------------------------------------
    # 11e. Index temporary BAM
    # --------------------------------------------------------

    echo "Indexing BAM..."

    samtools index \
        -@ "$THREADS" \
        -o "$TMP_BAM_INDEX" \
        "$TMP_BAM"

    if [[ ! -s "$TMP_BAM_INDEX" ]]; then
        echo "ERROR: BAM index was not created." >&2
        exit 1
    fi


    # --------------------------------------------------------
    # 11f. Publish validated BAM and index
    # --------------------------------------------------------

    mv "$TMP_BAM" "$BAM"
    CURRENT_TMP_BAM=""

    mv "$TMP_BAM_INDEX" "$BAM_INDEX"
    CURRENT_TMP_BAM_INDEX=""


    # --------------------------------------------------------
    # 11g. Update alignment summary
    # --------------------------------------------------------

    update_alignment_summary "$SAMPLE" "$HISAT2_SUMMARY"


    # --------------------------------------------------------
    # 11h. Completion message
    # --------------------------------------------------------

    echo "Alignment completed: $SAMPLE"
    echo "BAM: $BAM"
    echo "BAM index: $BAM_INDEX"

    cat "$HISAT2_SUMMARY"

    echo "Finished: $(date)"

done


# ------------------------------------------------------------
# 12. Final summary
# ------------------------------------------------------------

echo "=========================================="
echo "ALL REQUESTED ALIGNMENTS COMPLETED"
echo "Finished: $(date)"
echo "Alignment summary: $SUMMARY_FILE"
echo "=========================================="
