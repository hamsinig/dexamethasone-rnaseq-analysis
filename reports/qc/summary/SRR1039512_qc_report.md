# Quality Control Report: SRR1039512

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 56,272,564 |
| Total reads after filtering | 52,314,166 |
| Total bases before filtering | 3,545,171,532 |
| Total bases after filtering | 3,293,699,228 |
| Q20 rate before (%) | 97.366 |
| Q20 rate after (%) | 99.274 |
| Q30 rate before (%) | 94.384 |
| Q30 rate after (%) | 96.882 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 49.795 |
| GC content after (%) | 49.365 |
| Reads passed filtering | 52,314,166 |
| Reads failed filtering | 3,958,398 |
| Reads with adapter trimmed | 166,282 |
| Bases trimmed due to adapters | 2,184,642 |
| Duplication rate (%) | 11.802 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 92.966 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 43.4855 | 43.2762 | -0.2093 | % |
| R1 | Final-base mean quality | 31.4519 | 32.6378 | 1.1859 | Phred |
| R1 | GC content | 49 | 49 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | -0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.0323 | 0.0213 | -0.0110 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.2347 | 0.1298 | -0.1048 | % |
| R1 | Maximum adapter content: PolyG | 0.0427 | 0.0022 | -0.0405 | % |
| R1 | Maximum per-base N content | 0.0179 | 0.0068 | -0.0111 | % |
| R1 | Mean per-base median quality | 39.4444 | 39.5873 | 0.1429 | Phred |
| R1 | Mean per-base quality | 37.6853 | 38.3760 | 0.6908 | Phred |
| R1 | Minimum per-base mean quality | 31.4519 | 32.6378 | 1.1859 | Phred |
| R1 | Position of maximum N content | 25 | 25 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 50 | 50 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 31-63 | NA | bp |
| R1 | Total sequences | 28136282 | 26157083 | -1,979,199.0000 | reads |
| R1 | Weighted mean GC | 49.8259 | 49.4181 | -0.4078 | % |
| R2 | Deduplicated percentage | 44.2521 | 43.2153 | -1.0368 | % |
| R2 | Final-base mean quality | 32.1065 | 33.5136 | 1.4071 | Phred |
| R2 | GC content | 49 | 49 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.0331 | 0.0204 | -0.0127 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0003 | 0.0003 | 0.0000 | % |
| R2 | Maximum adapter content: PolyA | 0.2817 | 0.1393 | -0.1424 | % |
| R2 | Maximum adapter content: PolyG | 0.0824 | 0.0027 | -0.0797 | % |
| R2 | Maximum per-base N content | 0.0002 | 0.0000 | -0.0002 | % |
| R2 | Mean per-base median quality | 39.5079 | 39.6825 | 0.1746 | Phred |
| R2 | Mean per-base quality | 37.4974 | 38.4563 | 0.9590 | Phred |
| R2 | Minimum per-base mean quality | 32.1065 | 33.5136 | 1.4071 | Phred |
| R2 | Position of maximum N content | 14 | 3 | -11.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 1 | 1 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 28136282 | 26157083 | -1,979,199.0000 | reads |
| R2 | Weighted mean GC | 49.7602 | 49.3096 | -0.4506 | % |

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
| R1 | Per tile sequence quality | PASS | PASS |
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
| R2 | Per tile sequence quality | WARN | WARN |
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

Sample: SRR1039512

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
