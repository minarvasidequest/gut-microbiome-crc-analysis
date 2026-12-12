# OTU Prevalence Analysis

## 1. Overview

The original OTU table contained 122,510 microbial features across 490 samples.

Prevalence was calculated as the number of samples in which an OTU had a nonzero abundance.

## 2. Prevalence Distribution

| Statistic | Result |
|---|---:|
| Total OTUs | 122,510 |
| Mean prevalence | 4.97 samples |
| Median prevalence | 2 samples |
| 25th percentile | 1 sample |
| 75th percentile | 4 samples |
| Maximum prevalence | 488 samples |

A total of 44,328 OTUs appeared in exactly one sample, while 56,021 appeared in 2–5 samples. Only 1,165 OTUs appeared in more than 50 samples.

These findings indicate substantial sparsity in the original OTU table.

## 3. Original Prevalence Filtering

An initial prevalence threshold of 25 samples, approximately 5% of the complete dataset, retained 3,342 OTUs.

- Original OTUs: 122,510
- Retained OTUs: 3,342
- Removed OTUs: 119,168
- Percentage retained: 2.73%
- Percentage removed: 97.27%

## 4. Corrected Training-Only Filtering

For the corrected machine-learning pipeline, prevalence filtering was calculated using the 392 training samples.

The threshold was:

ceil(0.05 × 392) = 20 samples.

This procedure retained 3,502 OTUs. The same selected feature set was then applied to the held-out test samples.

Training-only feature selection was used to reduce information leakage from the test dataset.
