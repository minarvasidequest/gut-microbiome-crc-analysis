# Gut Microbiome Composition Analysis for Colorectal Cancer (CRC)

Computational analysis of 16S rRNA gut microbiome sequencing data from the **Baxter Colorectal Cancer (CRC) cohort**, combining Python preprocessing, alpha/beta diversity, and machine learning with R covariate-adjusted statistical modeling.

## Study Cohort & Covariates
- **Full Cohort:** $n = 490$ samples across three disease groups:
  - **CRC:** $120$ samples
  - **Healthy / High-Risk Normal (H):** $172$ samples (including $50$ High Risk Normal)
  - **nonCRC:** $198$ samples (adenoma / advanced adenoma)
- **Complete-Case Beta-Diversity Subset:** $n = 488$ samples after excluding $2$ samples with missing/invalid BMI.
- **Adjusted Covariates:** Standardized age (`Age_s`), standardized BMI (`BMI_s`), standardized sex/gender (`Gender_s`), and disease status (`DiseaseState`).

## Key Findings

### Alpha Diversity
- Shannon diversity showed significant differences across disease groups ($p = 0.0111$), with lower diversity in CRC compared to nonCRC ($p_{\text{BH}} = 0.0074$).

### Beta Diversity & Covariate-Adjusted PERMANOVA (R)
- Covariate-adjusted PERMANOVA (`Age_s`, `BMI_s`, `Gender_s`, `DiseaseState`, $9,999$ permutations, $n = 488$) confirmed a modest but statistically significant effect of `DiseaseState` ($R^2 = 0.00545$, $p = 0.0236$; Lingoes-corrected $p = 0.0240$).
- **Pairwise Comparisons ($p_{\text{BH}}$):**
  - H vs. CRC: $p_{\text{BH}} = 0.0333$ (significant)
  - CRC vs. nonCRC: $p_{\text{BH}} = 0.0371$ (significant)
  - H vs. nonCRC: $p_{\text{BH}} = 0.5150$ (not significant)
- **Multivariate Dispersion (`betadisper`):** No statistically significant dispersion difference across groups ($p = 0.065$).

### Candidate Taxa & Machine Learning
- **Enriched Candidate OTUs:** Identified $7$ genus-level CRC-enriched candidate OTUs across *Parvimonas*, *Porphyromonas*, *Peptostreptococcus*, *Eubacterium*, and *Anaerococcus*.
- **Binary Classification:** A binary Random Forest classifier achieved **$70.3\%$ accuracy** and **$\text{ROC-AUC} = 0.707$** on the held-out test set ($n = 64$).

## Repository Structure
- `*.py` — Python scripts for preprocessing, diversity analysis, statistical testing, taxonomy mapping, and binary ML modeling/evaluation
- `*.R` — R scripts for covariate-adjusted PERMANOVA, Lingoes correction, dispersion, and pairwise post-hoc testing
- `*.png` — Ordination (`pcoa_plot.png`), sequencing depth vs. diversity, and rarefied richness plots
- `literature_review_notes.md` — Literature notes and background context
- `FINAL_REPORT.md` — Summary report of methods, statistical results, and limitations

*(Note: Raw sequencing files, large OTU tables exceeding GitHub's 100 MB file limit, and local CSV data files are excluded via `.gitignore`.)*

## Limitations & Future Work
- A small beta-diversity effect size ($R^2 = 0.00545$) and moderate held-out discrimination ($\text{ROC-AUC} = 0.707$) indicate that 16S compositional profiles alone provide limited standalone classification performance.
- Future work should evaluate independent external cohorts, broader clinical/multi-omic features, and higher-resolution functional or strain-level profiling.
