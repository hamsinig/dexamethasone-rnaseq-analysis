# Quality Control Report: SRR1039516

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 54,597,940 |
| Total reads after filtering | 49,561,808 |
| Total bases before filtering | 3,439,670,220 |
| Total bases after filtering | 3,120,442,762 |
| Q20 rate before (%) | 96.387 |
| Q20 rate after (%) | 98.948 |
| Q30 rate before (%) | 92.435 |
| Q30 rate after (%) | 95.811 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 49.526 |
| GC content after (%) | 49.000 |
| Reads passed filtering | 49,561,808 |
| Reads failed filtering | 5,036,132 |
| Reads with adapter trimmed | 159,656 |
| Bases trimmed due to adapters | 2,084,778 |
| Duplication rate (%) | 10.655 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 90.776 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 44.7725 | 44.6147 | -0.1578 | % |
| R1 | Final-base mean quality | 30.7427 | 32.3096 | 1.5669 | Phred |
| R1 | GC content | 49 | 49 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.0305 | 0.0176 | -0.0129 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.2303 | 0.1273 | -0.1030 | % |
| R1 | Maximum adapter content: PolyG | 0.0377 | 0.0018 | -0.0359 | % |
| R1 | Maximum per-base N content | 0.7000 | 0.6710 | -0.0290 | % |
| R1 | Mean per-base median quality | 38.9365 | 39.3016 | 0.3651 | Phred |
| R1 | Mean per-base quality | 37.0999 | 37.9995 | 0.8996 | Phred |
| R1 | Minimum per-base mean quality | 30.7427 | 32.3096 | 1.5669 | Phred |
| R1 | Position of maximum N content | 12 | 12 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 31-63 | NA | bp |
| R1 | Total sequences | 27298970 | 24780904 | -2,518,066.0000 | reads |
| R1 | Weighted mean GC | 49.5001 | 49.0100 | -0.4901 | % |
| R2 | Deduplicated percentage | 44.6934 | 44.3692 | -0.3242 | % |
| R2 | Final-base mean quality | 30.9367 | 32.8530 | 1.9163 | Phred |
| R2 | GC content | 49 | 48 | -1.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | -0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.0322 | 0.0180 | -0.0142 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0003 | 0.0000 | % |
| R2 | Maximum adapter content: PolyA | 0.3728 | 0.1776 | -0.1953 | % |
| R2 | Maximum adapter content: PolyG | 0.1040 | 0.0024 | -0.1016 | % |
| R2 | Maximum per-base N content | 0.0002 | 0.0000 | -0.0002 | % |
| R2 | Mean per-base median quality | 38.9683 | 39.3175 | 0.3492 | Phred |
| R2 | Mean per-base quality | 36.7003 | 38.0298 | 1.3295 | Phred |
| R2 | Minimum per-base mean quality | 30.9367 | 32.8530 | 1.9163 | Phred |
| R2 | Position of maximum N content | 9 | 1 | -8.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 6 | 1 | -5.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 30043024 | 24780904 | -5,262,120.0000 | reads |
| R2 | Weighted mean GC | 49.5457 | 48.9967 | -0.5490 | % |

## 4. FastQC module status

| Read | Module | Raw status | Trimmed status |
|---|---|---|---|
| R1 | Adapter Content | PASS | PASS |
| R1 | Basic Statistics | PASS | PASS |
| R1 | Overrepresented sequences | PASS | PASS |
| R1 | Per base N content | PASS | PASS |
| R1 | Per base sequence content | PASS | PASS |
| R1 | Per base sequence quality | PASS | PASS |
| R1 | Per sequence GC content | PASS | PASS |
| R1 | Per sequence quality scores | PASS | PASS |
| R1 | Sequence Duplication Levels | FAIL | FAIL |
| R1 | Sequence Length Distribution | PASS | WARN |
| R2 | Adapter Content | PASS | PASS |
| R2 | Basic Statistics | PASS | PASS |
| R2 | Overrepresented sequences | PASS | PASS |
| R2 | Per base N content | PASS | PASS |
| R2 | Per base sequence content | PASS | PASS |
| R2 | Per base sequence quality | PASS | PASS |
| R2 | Per sequence GC content | PASS | PASS |
| R2 | Per sequence quality scores | PASS | PASS |
| R2 | Sequence Duplication Levels | FAIL | FAIL |
| R2 | Sequence Length Distribution | PASS | WARN |

## 5. Interpretation

### Read quality

Compare the per-base quality profiles and Q20/Q30 rates. Improved average quality after filtering does not necessarily mean that every retained base was individually improved; fastp also removes entire read pairs that fail filtering.

### GC content

Compare the weighted GC percentage before and after trimming. A substantial change may indicate that filtering altered the composition of retained reads.

### Ambiguous bases

Compare maximum per-base N content. Lower N content indicates fewer ambiguous base calls in the retained reads.

### Adapter content

Compare the maximum adapter percentage for each adapter type. A reduction is consistent with successful adapter trimming.

### Sequence duplication

High duplication is common in bulk RNA-seq because highly expressed transcripts generate many identical reads. FastQC duplication estimates should not automatically be interpreted as PCR duplication. Reads were not deduplicated in this workflow.

## 6. Limitations

- FastQC module statuses are heuristic quality flags, not statistical significance tests.
- The FastQC deduplicated percentage is not a direct estimate of PCR duplication.
- fastp and FastQC calculate duplication using different methods.
- This report describes one sequencing sample and should not be generalized to all samples until their QC is complete.
- Alignment-level quality metrics will provide additional evidence about mapping and usable reads.

## 7. Overall assessment

The sequencing data should be assessed using the combined FastQC and fastp results. Final suitability for downstream RNA-seq analysis should also consider alignment rate, mapping quality, gene assignment rate and sample-level consistency.

## 8. Reproducibility

Sample: SRR1039516

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
