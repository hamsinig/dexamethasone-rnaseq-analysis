# Quality Control Report: SRR1039521

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 46,975,720 |
| Total reads after filtering | 42,407,628 |
| Total bases before filtering | 2,959,470,360 |
| Total bases after filtering | 2,669,411,202 |
| Q20 rate before (%) | 96.277 |
| Q20 rate after (%) | 99.016 |
| Q30 rate before (%) | 92.038 |
| Q30 rate after (%) | 95.689 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 49.581 |
| GC content after (%) | 48.930 |
| Reads passed filtering | 42,407,628 |
| Reads failed filtering | 4,568,092 |
| Reads with adapter trimmed | 177,712 |
| Bases trimmed due to adapters | 2,408,216 |
| Duplication rate (%) | 9.808 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 90.276 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 47.6892 | 47.3730 | -0.3162 | % |
| R1 | Final-base mean quality | 30.6166 | 32.3108 | 1.6941 | Phred |
| R1 | GC content | 49 | 48 | -1.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0004 | 0.0004 | -0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.0395 | 0.0225 | -0.0170 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.2133 | 0.1215 | -0.0918 | % |
| R1 | Maximum adapter content: PolyG | 0.0404 | 0.0017 | -0.0387 | % |
| R1 | Maximum per-base N content | 0.0146 | 0.0100 | -0.0046 | % |
| R1 | Mean per-base median quality | 38.8254 | 39.0952 | 0.2698 | Phred |
| R1 | Mean per-base quality | 36.9395 | 37.9295 | 0.9900 | Phred |
| R1 | Minimum per-base mean quality | 30.6166 | 32.3108 | 1.6941 | Phred |
| R1 | Position of maximum N content | 25 | 25 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 51 | 51 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 38 | 38 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 31-63 | NA | bp |
| R1 | Total sequences | 23487860 | 21203814 | -2,284,046.0000 | reads |
| R1 | Weighted mean GC | 49.5953 | 48.9787 | -0.6166 | % |
| R2 | Deduplicated percentage | 41.7273 | 47.4191 | 5.6917 | % |
| R2 | Final-base mean quality | 30.9409 | 32.8997 | 1.9587 | Phred |
| R2 | GC content | 49 | 48 | -1.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | -0.0001 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.0406 | 0.0215 | -0.0190 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0003 | 0.0000 | % |
| R2 | Maximum adapter content: PolyA | 0.2565 | 0.1284 | -0.1280 | % |
| R2 | Maximum adapter content: PolyG | 0.0852 | 0.0023 | -0.0829 | % |
| R2 | Maximum per-base N content | 0.0002 | 0.0000 | -0.0002 | % |
| R2 | Mean per-base median quality | 38.9206 | 39.1111 | 0.1905 | Phred |
| R2 | Mean per-base quality | 36.5893 | 37.9486 | 1.3593 | Phred |
| R2 | Minimum per-base mean quality | 30.9409 | 32.8997 | 1.9587 | Phred |
| R2 | Position of maximum N content | 12 | 1 | -11.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 52 | 51 | -1.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 1 | 1 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 41152075 | 21203814 | -19,948,261.0000 | reads |
| R2 | Weighted mean GC | 49.5551 | 48.8817 | -0.6735 | % |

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

Sample: SRR1039521

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
