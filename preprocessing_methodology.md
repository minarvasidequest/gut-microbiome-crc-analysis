# Microbiome Data Preprocessing Methodology

## 1. Dataset Splitting

The dataset contained 490 samples. A stratified train-test split was performed using an 80:20 ratio and random state 42.

- Training samples: 392
- Test samples: 98

Stratification preserved the disease-group proportions across both subsets.

## 2. OTU Prevalence Filtering

Prevalence was calculated using only the training samples.

An OTU was retained if it was detected in at least 5% of the training samples.

The threshold was calculated as:

ceil(0.05 × 392) = 20 samples.

This resulted in 3,502 retained OTUs from the original 122,510 features.

The same selected feature set was applied to the test data.

## 3. Relative Abundance Normalization

Following prevalence filtering, raw OTU counts were normalized separately for each sample.

Relative abundance was calculated by dividing each retained OTU count by the total count of all retained OTUs in that sample.

## 4. Normalization Validation

The sum of relative abundances across retained OTUs was verified for every training sample.

All sample-wise sums equalled 1, confirming that the normalization procedure was implemented correctly.

## 5. Leakage Prevention

Prevalence filtering was fitted using training data only. The held-out test data were not used to determine the retained OTU feature set.

This reduced the risk of information leakage during model development.
