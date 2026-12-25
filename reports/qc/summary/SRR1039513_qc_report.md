# Quality Control Report: SRR1039513

## 1. Overview

This report compares raw and trimmed paired-end RNA-seq reads using FastQC and fastp.

FastQC was used to assess sequencing quality before and after trimming. fastp statistics were used to evaluate read filtering and adapter removal.

## 2. Fastp filtering summary

| Metric | Value |
|---|---:|
| Fastp version | 1.4.0 |
| Sequencing layout | paired end (63 cycles + 63 cycles) |
| Total reads before filtering | 33,646,176 |
| Total reads after filtering | 30,513,708 |
| Total bases before filtering | 2,119,709,088 |
| Total bases after filtering | 1,921,043,744 |
| Q20 rate before (%) | 96.451 |
| Q20 rate after (%) | 99.054 |
| Q30 rate before (%) | 92.384 |
| Q30 rate after (%) | 95.848 |
| Mean read 1 length before (bp) | 63 |
| Mean read 1 length after (bp) | 62 |
| Mean read 2 length before (bp) | 63 |
| Mean read 2 length after (bp) | 62 |
| GC content before (%) | 48.748 |
| GC content after (%) | 48.165 |
| Reads passed filtering | 30,513,708 |
| Reads failed filtering | 3,132,468 |
| Reads with adapter trimmed | 100,982 |
| Bases trimmed due to adapters | 1,396,904 |
| Duplication rate (%) | 7.433 |
| Insert size peak (bp) | 95 |
| Read retention (%) | 90.690 |

## 3. FastQC numerical comparison

| Read | Metric | Raw | Trimmed | Change | Unit |
|---|---|---:|---:|---:|---|
| R1 | Deduplicated percentage | 51.3910 | 51.2490 | -0.1420 | % |
| R1 | Final-base mean quality | 30.8961 | 32.4758 | 1.5797 | Phred |
| R1 | GC content | 48 | 48 | 0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0003 | -0.0000 | % |
| R1 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | -0.0000 | % |
| R1 | Maximum adapter content: Illumina Universal Adapter | 0.0409 | 0.0255 | -0.0154 | % |
| R1 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0003 | 0.0000 | % |
| R1 | Maximum adapter content: PolyA | 0.2709 | 0.1565 | -0.1144 | % |
| R1 | Maximum adapter content: PolyG | 0.0365 | 0.0018 | -0.0347 | % |
| R1 | Maximum per-base N content | 0.0152 | 0.0115 | -0.0037 | % |
| R1 | Mean per-base median quality | 38.8730 | 39.2063 | 0.3333 | Phred |
| R1 | Mean per-base quality | 37.1025 | 38.0218 | 0.9193 | Phred |
| R1 | Minimum per-base mean quality | 30.8961 | 32.4758 | 1.5797 | Phred |
| R1 | Position of maximum N content | 25 | 25 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 51 | 51 | 0.0000 | base position |
| R1 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 44 | 1 | -43.0000 | base position |
| R1 | Position of maximum adapter: Illumina Universal Adapter | 52 | 49 | -3.0000 | base position |
| R1 | Position of maximum adapter: Nextera Transposase Sequence | 51 | 51 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R1 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R1 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R1 | Read length | 63 | 31-63 | NA | bp |
| R1 | Total sequences | 16823088 | 15256854 | -1,566,234.0000 | reads |
| R1 | Weighted mean GC | 48.7577 | 48.2110 | -0.5468 | % |
| R2 | Deduplicated percentage | 41.2425 | 51.2138 | 9.9713 | % |
| R2 | Final-base mean quality | 31.1346 | 32.8830 | 1.7484 | Phred |
| R2 | GC content | 48 | 48 | 0.0000 | % |
| R2 | Maximum adapter content: Illumina Small RNA 3' Adapter | 0.0003 | 0.0002 | -0.0001 | % |
| R2 | Maximum adapter content: Illumina Small RNA 5' Adapter | 0.0000 | 0.0000 | -0.0000 | % |
| R2 | Maximum adapter content: Illumina Universal Adapter | 0.0409 | 0.0245 | -0.0164 | % |
| R2 | Maximum adapter content: Nextera Transposase Sequence | 0.0002 | 0.0002 | -0.0000 | % |
| R2 | Maximum adapter content: PolyA | 0.3433 | 0.1736 | -0.1697 | % |
| R2 | Maximum adapter content: PolyG | 0.0824 | 0.0027 | -0.0797 | % |
| R2 | Maximum per-base N content | 0.0002 | 0.0000 | -0.0002 | % |
| R2 | Mean per-base median quality | 39.0159 | 39.1905 | 0.1746 | Phred |
| R2 | Mean per-base quality | 36.6925 | 38.0190 | 1.3265 | Phred |
| R2 | Minimum per-base mean quality | 31.1346 | 32.8830 | 1.7484 | Phred |
| R2 | Position of maximum N content | 12 | 1 | -11.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 3' Adapter | 51 | 51 | 0.0000 | base position |
| R2 | Position of maximum adapter: Illumina Small RNA 5' Adapter | 38 | 1 | -37.0000 | base position |
| R2 | Position of maximum adapter: Illumina Universal Adapter | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: Nextera Transposase Sequence | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyA | 52 | 52 | 0.0000 | base position |
| R2 | Position of maximum adapter: PolyG | 52 | 52 | 0.0000 | base position |
| R2 | Positions with mean Q30 or higher | 63.0000 | 63.0000 | 0.0000 | positions |
| R2 | Read length | 63 | 31-63 | NA | bp |
| R2 | Total sequences | 43356464 | 15256854 | -28,099,610.0000 | reads |
| R2 | Weighted mean GC | 48.7254 | 48.1217 | -0.6037 | % |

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
| R1 | Sequence Duplication Levels | WARN | WARN |
| R1 | Sequence Length Distribution | PASS | WARN |
| R2 | Adapter Content | PASS | PASS |
| R2 | Basic Statistics | PASS | PASS |
| R2 | Overrepresented sequences | PASS | PASS |
| R2 | Per base N content | PASS | PASS |
| R2 | Per base sequence content | PASS | PASS |
| R2 | Per base sequence quality | PASS | PASS |
| R2 | Per sequence GC content | PASS | PASS |
| R2 | Per sequence quality scores | PASS | PASS |
| R2 | Sequence Duplication Levels | FAIL | WARN |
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

Sample: SRR1039513

Tools: FastQC and fastp.

Numerical values in this report were extracted from the FastQC ZIP reports and fastp JSON report.
