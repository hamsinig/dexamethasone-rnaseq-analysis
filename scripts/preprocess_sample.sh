
#!/bin/bash

set -Eeuo pipefail

# ==========================================
# INITIALIZATION
# ==========================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "$PROJECT_DIR/config/paths.sh"

# ==========================================
# INPUT VALIDATION
# ==========================================

if [[ $# -ne 1 ]]; then
    echo "Usage: bash scripts/preprocess_sample.sh SRR_ACCESSION"
    exit 1
fi

SAMPLE="$1"

if [[ ! "$SAMPLE" =~ ^SRR[0-9]+$ ]]; then
    echo "ERROR: Invalid SRA accession: $SAMPLE"
    exit 1
fi

THREADS=4

# ==========================================
# OUTPUT PATHS
# ==========================================

RAW_SRA_DIR="$RAW_DIR/$SAMPLE"
SRA_FILE="$RAW_SRA_DIR/$SAMPLE.sra"

RAW_FASTQ_1="$FASTQ_DIR/${SAMPLE}_1.fastq.gz"
RAW_FASTQ_2="$FASTQ_DIR/${SAMPLE}_2.fastq.gz"

TRIMMED_FASTQ_1="$TRIMMED_DIR/${SAMPLE}_1.fastq.gz"
TRIMMED_FASTQ_2="$TRIMMED_DIR/${SAMPLE}_2.fastq.gz"

RAW_QC_DIR="$REPORT_DIR/qc/raw_fastqc"
TRIMMED_QC_DIR="$REPORT_DIR/qc/trimmed_fastqc"
FASTP_REPORT_DIR="$REPORT_DIR/qc/fastp"
SUMMARY_DIR="$REPORT_DIR/qc/summary"
COMPARISON_DIR="$REPORT_DIR/qc/comparison"

SAMPLE_TMP_DIR="$TMP_DIR/fasterq/$SAMPLE"

LOG_FILE="$LOG_DIR/${SAMPLE}_preprocessing.log"

mkdir -p \
    "$RAW_SRA_DIR" \
    "$FASTQ_DIR" \
    "$TRIMMED_DIR" \
    "$SAMPLE_TMP_DIR" \
    "$RAW_QC_DIR" \
    "$TRIMMED_QC_DIR" \
    "$FASTP_REPORT_DIR" \
    "$SUMMARY_DIR" \
    "$COMPARISON_DIR" \
    "$LOG_DIR"

# ==========================================
# LOGGING
# ==========================================

exec > >(tee -a "$LOG_FILE") 2>&1

echo "=========================================="
echo "RNA-seq preprocessing: $SAMPLE"
echo "Started: $(date)"
echo "=========================================="

# ==========================================
# STEP 1: DOWNLOAD SRA
# ==========================================

echo ""
echo "STEP 1: Downloading SRA"

if [[ -s "$SRA_FILE" ]]; then
    echo "SRA file already exists. Skipping download."
else
    prefetch "$SAMPLE" --output-directory "$RAW_DIR"
fi

if [[ ! -s "$SRA_FILE" ]]; then
    echo "ERROR: SRA file missing or empty: $SRA_FILE"
    exit 1
fi

echo "SRA download verified."

# ==========================================
# STEP 2: CONVERT SRA TO FASTQ
# ==========================================

echo ""
echo "STEP 2: Converting SRA to paired-end FASTQ"

if [[ -s "$RAW_FASTQ_1" && -s "$RAW_FASTQ_2" ]]; then
    echo "Both compressed FASTQ files exist. Skipping conversion."

elif [[ -e "$RAW_FASTQ_1" || -e "$RAW_FASTQ_2" ]]; then
    echo "ERROR: Only one FASTQ output exists."
    echo "Inspect the files before rerunning."
    exit 1

else
    fasterq-dump "$SRA_FILE" \
        --split-files \
        --threads "$THREADS" \
        --temp "$SAMPLE_TMP_DIR" \
        --outdir "$FASTQ_DIR"

    if [[ ! -s "$FASTQ_DIR/${SAMPLE}_1.fastq" ||
          ! -s "$FASTQ_DIR/${SAMPLE}_2.fastq" ]]; then
        echo "ERROR: Expected paired-end FASTQ files were not generated."
        exit 1
    fi

    gzip "$FASTQ_DIR/${SAMPLE}_1.fastq"
    gzip "$FASTQ_DIR/${SAMPLE}_2.fastq"
fi

# ==========================================
# STEP 3: RAW FASTQC
# ==========================================

echo ""
echo "STEP 3: Running raw FastQC"

if [[ -s "$RAW_QC_DIR/${SAMPLE}_1_fastqc.zip" &&
      -s "$RAW_QC_DIR/${SAMPLE}_2_fastqc.zip" ]]; then

    echo "Raw FastQC reports already exist. Skipping."

else
    fastqc \
        --threads "$THREADS" \
        --outdir "$RAW_QC_DIR" \
        "$RAW_FASTQ_1" \
        "$RAW_FASTQ_2"
fi

# ==========================================
# STEP 4: TRIMMING WITH FASTP
# ==========================================

echo ""
echo "STEP 4: Running fastp"

if [[ -s "$TRIMMED_FASTQ_1" &&
      -s "$TRIMMED_FASTQ_2" &&
      -s "$FASTP_REPORT_DIR/${SAMPLE}_fastp.json" &&
      -s "$FASTP_REPORT_DIR/${SAMPLE}_fastp.html" ]]; then

    echo "Trimmed FASTQ and fastp reports already exist. Skipping."

elif [[ -e "$TRIMMED_FASTQ_1" || -e "$TRIMMED_FASTQ_2" ]]; then
    echo "ERROR: Partial fastp output detected."
    echo "Inspect the existing files before rerunning."
    exit 1

else
    fastp \
        --in1 "$RAW_FASTQ_1" \
        --in2 "$RAW_FASTQ_2" \
        --out1 "$TRIMMED_FASTQ_1" \
        --out2 "$TRIMMED_FASTQ_2" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 20 \
        --n_base_limit 5 \
        --length_required 30 \
        --thread "$THREADS" \
        --html "$FASTP_REPORT_DIR/${SAMPLE}_fastp.html" \
        --json "$FASTP_REPORT_DIR/${SAMPLE}_fastp.json"
fi

# ==========================================
# STEP 5: TRIMMED FASTQC
# ==========================================

echo ""
echo "STEP 5: Running trimmed FastQC"

if [[ -s "$TRIMMED_QC_DIR/${SAMPLE}_1_fastqc.zip" &&
      -s "$TRIMMED_QC_DIR/${SAMPLE}_2_fastqc.zip" ]]; then

    echo "Trimmed FastQC reports already exist. Skipping."

else
    fastqc \
        --threads "$THREADS" \
        --outdir "$TRIMMED_QC_DIR" \
        "$TRIMMED_FASTQ_1" \
        "$TRIMMED_FASTQ_2"
fi

# ==========================================
# STEP 6: NUMERICAL QC SUMMARY
# ==========================================

echo ""
echo "STEP 6: Generating QC summaries"

python "$PROJECT_DIR/scripts/summarize_fastqc.py" \
    --sample "$SAMPLE" \
    --raw "$RAW_QC_DIR" \
    --trimmed "$TRIMMED_QC_DIR" \
    --fastp "$FASTP_REPORT_DIR/${SAMPLE}_fastp.json" \
    --output "$SUMMARY_DIR"

# ==========================================
# STEP 7: FASTQC COMPARISON PDF
# ==========================================

echo ""
echo "STEP 7: Generating FastQC comparison PDF"

python "$PROJECT_DIR/scripts/compare_fastqc.py" \
    --sample "$SAMPLE" \
    --raw "$RAW_QC_DIR" \
    --trimmed "$TRIMMED_QC_DIR" \
    --output "$COMPARISON_DIR"

# ==========================================
# COMPLETION
# ==========================================

echo ""
echo "=========================================="
echo "PREPROCESSING COMPLETED: $SAMPLE"
echo "Finished: $(date)"
echo "=========================================="

echo ""
echo "Output summary:"
echo "Raw FASTQ:      $FASTQ_DIR"
echo "Trimmed FASTQ:  $TRIMMED_DIR"
echo "QC reports:     $REPORT_DIR/qc"
echo "Log:            $LOG_FILE"
