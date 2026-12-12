# Computational Analysis of Gut Microbiome Composition for Identifying Microbial Signatures Associated with Colorectal Cancer

## 1. Executive Summary
This project analyzes 16S rRNA gut microbiome profiles from the Baxter Colorectal Cancer (CRC) cohort to characterize alpha and beta diversity patterns, evaluate confounding covariates, identify CRC-enriched candidate OTUs, and test binary machine learning classification performance[cite: 1].

## 2. Study Cohort & Covariates
- **Full Cohort:** $n = 490$ samples across CRC ($120$), Healthy/High-Risk Normal (H, $172$, including $50$ High Risk Normal), and nonCRC (adenoma/advanced adenoma, $198$)[cite: 1].
- **Complete-Case Beta-Diversity Subset:** $n = 488$ after excluding $2$ samples with missing/invalid BMI[cite: 1].
- **Covariates Modeled:** Age (`Age_s`), BMI (`BMI_s`), Sex/Gender (`Gender_s`), and disease status (`DiseaseState`)[cite: 1].

## 3. Key Results

### 3.1 Alpha Diversity
- Shannon diversity differed significantly across groups ($p = 0.0111$), with lower diversity in CRC compared to nonCRC ($p_{\text{BH}} = 0.0074$)[cite: 1].

### 3.2 Beta Diversity & Covariate Adjustment
- Covariate-adjusted PERMANOVA (`Age_s`, `BMI_s`, `Gender_s`, `DiseaseState`, $9,999$ permutations, $n = 488$) showed a modest but statistically significant effect of `DiseaseState` ($R^2 = 0.00545$, $p = 0.0236$; Lingoes-corrected $p = 0.0240$)[cite: 1].
- **Pairwise Comparisons ($p_{\text{BH}}$):** H vs. CRC ($p_{\text{BH}} = 0.0333$) and CRC vs. nonCRC ($p_{\text{BH}} = 0.0371$) were statistically significant, whereas H vs. nonCRC was not ($p_{\text{BH}} = 0.5150$)[cite: 1].
- **Dispersion Check:** Multivariate dispersion (`betadisper`) did not show a statistically significant difference ($p = 0.065$)[cite: 1].

### 3.3 Candidate Taxa & Machine Learning
- **Candidate OTUs:** Identified $7$ genus-level CRC-enriched candidate OTUs spanning *Parvimonas*, *Porphyromonas*, *Peptostreptococcus*, *Eubacterium*, and *Anaerococcus*[cite: 1].
- **Binary Classification:** A binary Random Forest classifier achieved $70.3\%$ accuracy and $\text{ROC-AUC} = 0.707$ on the held-out test set ($n = 64$)[cite: 1].

## 4. Limitations & Next Steps
- Modest effect size ($R^2 = 0.00545$) and moderate test-set discrimination ($\text{ROC-AUC} = 0.707$) indicate that 16S composition alone has limited standalone diagnostic accuracy without broader multi-omics or clinical features[cite: 1].
- External validation across independent cohorts and deeper functional/taxonomic resolution remain key priorities[cite: 1].
