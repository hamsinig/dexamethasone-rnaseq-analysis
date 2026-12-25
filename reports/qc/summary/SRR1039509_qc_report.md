# Quality Control Report: SRR1039509

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 42,311,414 |
| Total reads after filtering | 39,807,374 |
| Total bases before filtering | 2,665,619,082 |
| Total bases after filtering | 2,505,336,814 |
| Q20 rate before (%) | 97.442 |
| Q20 rate after (%) | 99.180 |
| Q30 rate before (%) | 95.191 |
| Q30 rate after (%) | 97.436 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 49.669 |
| GC content after (%) | 49.574 |
| Reads passed filtering | 39,807,374 |
| Reads failed filtering | 2,504,040 |
| Reads with adapter trimmed | 261,116 |
| Bases trimmed due to adapters | 5,061,093 |
| Duplication rate (%) | 6.703 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 94.082 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 50.4055 | 50.4698 | 0.0643 | % |
| R1 | Final-base mean quality | 33.6222 | 34.6314 | 1.0091 | Phred |
| R1 | GC content | 49 | 49 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.2567 | 0.0025 | -0.2542 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.8728 | 0.3590 | -0.5139 | % |
| R1 | Maximum adapter content: PolyG | 0.0217 | 0.0019 | -0.0198 | % |
| R1 | Maximum per-base N content | 0.3278 | 0.0247 | -0.3031 | % |
| R1 | Mean per-base median quality | 39.6508 | 39.7302 | 0.0794 | Phred |
| R1 | Mean per-base quality | 38.1791 | 38.6959 | 0.5168 | Phred |
| R1 | Minimum per-base mean quality | 33.6222 | 34.6314 | 1.0091 | Phred |
| R1 | Position of maximum N content | 22 | 20 | -2.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 51 | 51 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 1 | 1 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 43 | -9.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 30-63 | NA | bp |
| R1 | Total sequences | 21155707 | 19903687 | -1,252,020.0000 | reads |
| R1 | Weighted mean GC | 49.6750 | 49.6166 | -0.0584 | % |
| R2 | Deduplicated percentage | 53.5844 | 52.6967 | -0.8877 | % |
| R2 | Final-base mean quality | 33.4493 | 34.7220 | 1.2728 | Phred |
| R2 | GC content | 49 | 49 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | -0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.2037 | 0.0477 | -0.1560 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R2 | Maximum adapter content: PolyA | 1.0799 | 0.4581 | -0.6218 | % |
| R2 | Maximum adapter content: PolyG | 0.0494 | 0.0017 | -0.0478 | % |
| R2 | Maximum per-base N content | 10.6808 | 10.5779 | -0.1029 | % |
| R2 | Mean per-base median quality | 39.6667 | 39.7778 | 0.1111 | Phred |
| R2 | Mean per-base quality | 37.5364 | 38.4897 | 0.9532 | Phred |
| R2 | Minimum per-base mean quality | 33.4493 | 34.2843 | 0.8350 | Phred |
| R2 | Position of maximum N content | 9 | 9 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 51 | 51 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 1 | 1 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 21155707 | 19903687 | -1,252,020.0000 | reads |
| R2 | Weighted mean GC | 49.6415 | 49.5348 | -0.1067 | % |

## 4. FastQC module status

| Read | Module | Raw status | Trimmed status |
|---|---|---|---|
| R1 | Adapter Content | PASS | PASS |
| R1 | Basic Statistics | PASS | PASS |
| R1 | Overrepresented sequences | WARN | WARN |
| R1 | Per base N content | PASS | PASS |
| R1 | Per base sequence content | PASS | PASS |
| R1 | Per base sequence quality | PASS | PASS |
| R1 | Per sequence GC content | PASS | PASS |
| R1 | Per sequence quality scores | PASS | PASS |
| R1 | Per tile sequence quality | WARN | WARN |
| R1 | Sequence Duplication Levels | WARN | WARN |
| R1 | Sequence Length Distribution | PASS | WARN |
| R2 | Adapter Content | PASS | PASS |
| R2 | Basic Statistics | PASS | PASS |
| R2 | Overrepresented sequences | WARN | WARN |
| R2 | Per base N content | WARN | WARN |
| R2 | Per base sequence content | PASS | PASS |
| R2 | Per base sequence quality | PASS | PASS |
| R2 | Per sequence GC content | PASS | PASS |
| R2 | Per sequence quality scores | PASS | PASS |
| R2 | Per tile sequence quality | FAIL | FAIL |
| R2 | Sequence Duplication Levels | WARN | WARN |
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

Sample: SRR1039509

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
