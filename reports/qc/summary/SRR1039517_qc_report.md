# Quality Control Report: SRR1039517

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 68,596,520 |
| Total reads after filtering | 62,285,850 |
| Total bases before filtering | 4,321,580,760 |
| Total bases after filtering | 3,921,096,268 |
| Q20 rate before (%) | 96.413 |
| Q20 rate after (%) | 98.908 |
| Q30 rate before (%) | 92.275 |
| Q30 rate after (%) | 95.617 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 49.787 |
| GC content after (%) | 49.191 |
| Reads passed filtering | 62,285,850 |
| Reads failed filtering | 6,310,670 |
| Reads with adapter trimmed | 244,996 |
| Bases trimmed due to adapters | 3,072,668 |
| Duplication rate (%) | 10.085 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 90.800 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 42.9548 | 42.6625 | -0.2923 | % |
| R1 | Final-base mean quality | 30.5108 | 32.1152 | 1.6044 | Phred |
| R1 | GC content | 49 | 49 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.0292 | 0.0174 | -0.0118 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.2315 | 0.1289 | -0.1026 | % |
| R1 | Maximum adapter content: PolyG | 0.0416 | 0.0019 | -0.0397 | % |
| R1 | Maximum per-base N content | 0.6238 | 0.5971 | -0.0267 | % |
| R1 | Mean per-base median quality | 38.7937 | 39.0794 | 0.2857 | Phred |
| R1 | Mean per-base quality | 36.9371 | 37.8730 | 0.9359 | Phred |
| R1 | Minimum per-base mean quality | 30.5108 | 32.1152 | 1.6044 | Phred |
| R1 | Position of maximum N content | 12 | 12 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 22 | 22 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 51 | 51 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 31-63 | NA | bp |
| R1 | Total sequences | 34298260 | 31142925 | -3,155,335.0000 | reads |
| R1 | Weighted mean GC | 49.8019 | 49.2291 | -0.5728 | % |
| R2 | Deduplicated percentage | 43.7617 | 42.5322 | -1.2295 | % |
| R2 | Final-base mean quality | 30.9778 | 32.8049 | 1.8271 | Phred |
| R2 | GC content | 49 | 49 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | -0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.0302 | 0.0170 | -0.0133 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R2 | Maximum adapter content: PolyA | 0.2720 | 0.1413 | -0.1307 | % |
| R2 | Maximum adapter content: PolyG | 0.0725 | 0.0024 | -0.0701 | % |
| R2 | Maximum per-base N content | 0.0001 | 0.0000 | -0.0001 | % |
| R2 | Mean per-base median quality | 38.9683 | 39.1905 | 0.2222 | Phred |
| R2 | Mean per-base quality | 36.7526 | 37.9834 | 1.2308 | Phred |
| R2 | Minimum per-base mean quality | 30.9778 | 32.8049 | 1.8271 | Phred |
| R2 | Position of maximum N content | 12 | 1 | -11.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 1 | 1 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 49 | -3.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 34298260 | 31142925 | -3,155,335.0000 | reads |
| R2 | Weighted mean GC | 49.7696 | 49.1523 | -0.6174 | % |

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
| R1 | Per tile sequence quality | FAIL | FAIL |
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
| R2 | Per tile sequence quality | FAIL | FAIL |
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

Sample: SRR1039517

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
