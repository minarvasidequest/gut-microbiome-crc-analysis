# Dataset Quality Control Summary

## 1. Dataset Overview

The CRC Baxter dataset contained 490 samples and 73 metadata columns. The OTU abundance table contained 122,510 OTUs across the same 490 samples.

The disease groups consisted of:
- CRC: 120 samples
- H: 172 samples
- nonCRC: 198 samples

## 2. Sample ID Validation

Sample identifiers were compared between the metadata and OTU abundance table after converting both sets of identifiers to strings.

All 490 sample identifiers matched exactly. No samples were missing from either dataset.

## 3. OTU Table Integrity

The following quality checks were performed:
- Missing values: 0
- Negative values: 0
- Zero-abundance OTUs: 0
- Zero-read samples: 0
- All abundance values were integers.

These checks indicated that the original OTU table was structurally valid for downstream processing.

## 4. Sequencing Depth Analysis

Sequencing depth was calculated as the sum of OTU counts for each sample.

| Statistic | Reads |
|---|---:|
| Mean | 18,095.14 |
| Median | 10,027.50 |
| Minimum | 751 |
| Maximum | 258,713 |
| Standard deviation | 21,950.77 |

Sequencing depth varied considerably between samples.

## 5. Sequencing Depth Across Disease Groups

| Group | Samples | Mean | Median |
|---|---:|---:|---:|
| CRC | 120 | 17,840.38 | 13,300 |
| H | 172 | 15,713.55 | 9,000 |
| nonCRC | 198 | 20,318.39 | 9,727.50 |

A Kruskal–Wallis test was performed to investigate differences in sequencing-depth distributions across the three disease groups.

- H-statistic: 3.4590
- P-value: 0.17737
- Significance threshold: 0.05

The test did not identify a statistically significant difference in sequencing-depth distributions across the three groups.

This finding does not establish that sequencing depth has no influence on downstream analysis. Appropriate normalization was therefore retained as an important preprocessing consideration.
