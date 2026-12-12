# Literature Review: CRC-Associated Gut Microbiota

## 1. Parvimonas

### Our findings
- Candidate OTU: denovo596
- Taxonomic classification: Parvimonas (genus level)
- Age-adjusted CRC association: FDR-adjusted p = 0.01227
- Random Forest feature importance: 0.142437 (rank 1)
- Mean relative abundance was higher in CRC samples than in H and nonCRC samples.

### Evidence from previous research
- Conde-Pérez et al. (2024): Reported enrichment of Parvimonas in CRC faecal samples and evidence suggesting oral-to-colorectal translocation of P. micra.
- Tumour Colonisation of Parvimonas micra Is Associated with Decreased Survival in Colorectal Cancer Patients (2022): Reported an association between tumour-tissue P. micra colonisation and poorer cancer-specific survival.
- Microbiome confounders and quantitative profiling challenge predicted microbial targets in colorectal cancer development (2024): Reported that the association involving P. micra remained robust after adjustment for several microbiome-related confounders.

### Interpretation
Our results show a positive association between the Parvimonas-assigned OTU and CRC status, including after age adjustment. This is consistent with previous literature investigating P. micra in colorectal cancer. However, our taxonomic assignment is limited to the genus level, so species-level identity and biological mechanisms cannot be inferred.

### References
1. Conde-Pérez et al. (2024), Molecular Oncology. https://pubmed.ncbi.nlm.nih.gov/37558206/
2. Tumour Colonisation of Parvimonas micra Is Associated with Decreased Survival in Colorectal Cancer Patients (2022). https://pubmed.ncbi.nlm.nih.gov/36497419/
3. Microbiome confounders and quantitative profiling challenge predicted microbial targets in colorectal cancer development (2024). https://pmc.ncbi.nlm.nih.gov/articles/PMC11108775/

## 2. Peptostreptococcus

### Our findings
- Candidate OTU: denovo1172
- Taxonomic classification: Peptostreptococcus (genus level)
- Age-adjusted CRC association: FDR-adjusted p = 0.01227
- CRC regression coefficient: +0.000127
- Random Forest feature importance: 0.032698 (rank 7)
- Mean relative abundance was higher in CRC samples than in H and nonCRC samples.

### Evidence from previous research
- 2021: A study identified Peptostreptococcus stomatis as one component of a four-bacteria colorectal cancer biomarker panel, alongside Parvimonas micra, Fusobacterium nucleatum and Akkermansia muciniphila.
- 2024: A study involving 589 patients reported that the association involving Peptostreptococcus anaerobius remained robust after controlling for important microbiome-related confounders.
- 2025: A study reported an association between higher Peptostreptococcus abundance and poorer disease-free survival among colorectal cancer patients.

### Interpretation
Our results indicate a positive association between the Peptostreptococcus-assigned OTU and CRC status, including after adjustment for age. This agrees with published research investigating members of this genus in colorectal cancer. However, the OTU has only been classified to genus level, and its species identity cannot be established from the available taxonomic assignment.

### References
1. Parvimonas micra, Peptostreptococcus stomatis, Fusobacterium nucleatum and Akkermansia muciniphila as a four-bacteria biomarker panel of colorectal cancer (2021). https://pmc.ncbi.nlm.nih.gov/articles/PMC7859180/
2. Microbiome confounders and quantitative profiling challenge predicted microbial targets in colorectal cancer development (2024). https://pmc.ncbi.nlm.nih.gov/articles/PMC11108775/
3. The gut microbiome is associated with disease-free survival in stage I-III colorectal cancer patients (2025). https://pubmed.ncbi.nlm.nih.gov/39887373/

## 3. Porphyromonas

### Our findings
Three candidate OTUs were assigned to the genus Porphyromonas:

- denovo196
- denovo216
- denovo404

All three showed higher mean relative abundance in CRC than in H and nonCRC samples.

Age-adjusted results:

| OTU | CRC coefficient | FDR-adjusted p-value |
|---|---:|---:|
| denovo196 | +0.001908 | 0.07778 |
| denovo216 | +0.002970 | 0.05369 |
| denovo404 | +0.000497 | 0.02036 |

Random Forest importance:
- denovo216: 0.038078 (rank 6)
- denovo404: 0.032175 (rank 8)
- denovo196: Not among the top 20 features

### Evidence from previous research

1. 2021, Nature Communications: Researchers identified Porphyromonas gingivalis and Porphyromonas asaccharolytica as CRC-enriched bacterial species. Experimental studies investigated their role in butyrate secretion, cellular senescence and tumour development.

2. 2025, BMC Cancer: A systematic review of 18 studies involving 4,373 participants found evidence suggesting an association between P. gingivalis and CRC. However, results were inconsistent and the certainty of evidence was rated very low.

3. Prospective cohort research involving three US cohorts found no significant association between genus-level Porphyromonas and overall CRC risk.

### Interpretation

Three OTUs assigned to Porphyromonas showed higher mean relative abundance in CRC samples in our dataset. Of these, denovo404 retained a statistically significant association after age adjustment, while denovo216 and denovo196 did not retain significance after multiple-testing correction.

Previous research has investigated specific Porphyromonas species in CRC, including P. gingivalis and P. asaccharolytica. However, our RDP classifications identify only the genus level. Therefore, we cannot assign these OTUs to either species or infer their specific biological mechanisms.

The conflicting findings across published studies also highlight the importance of cohort characteristics, sample type, sequencing methods and statistical methodology in microbiome research.

### References

1. Gut bacteria identified in colorectal cancer patients promote tumourigenesis via butyrate secretion (2021), Nature Communications. https://www.nature.com/articles/s41467-021-25965-x

2. Is the oral pathogen, Porphyromonas gingivalis, associated to colorectal cancer?: a systematic review (2025), BMC Cancer. https://pubmed.ncbi.nlm.nih.gov/40038641/

3. The human oral microbiome and risk of colorectal cancer within three prospective cohort studies in the United States. https://acsjournals.onlinelibrary.wiley.com/doi/10.1002/cncr.35802

### 4. Anaerococcus

**Candidate OTU:** denovo947  
**Taxonomic assignment:** Anaerococcus  
**Age-adjusted FDR:** 0.07715

Our analysis showed higher mean relative abundance of this OTU in CRC samples compared with both H and nonCRC samples. However, its association did not remain statistically significant after age adjustment.

Previous research has reported greater prevalence of *Anaerococcus* in the intestinal microbiota of CRC patients compared with controls. A separate study investigating microbiome confounders found that *Anaerococcus vaginalis* remained associated with CRC after adjustment for important covariates.

These findings provide some supporting evidence for a possible relationship between the genus and CRC. However, our OTU was identified only at genus level, so it cannot be assigned to *A. vaginalis*. The lack of statistical significance after age adjustment also means that our result should be interpreted cautiously.

**References:**
- [Human Intestinal Lumen and Mucosa-Associated Microbiota in Patients with Colorectal Cancer](https://pmc.ncbi.nlm.nih.gov/articles/3386193/)
- [Microbiome confounders and quantitative profiling challenge predicted microbial targets in colorectal cancer development](https://pubmed.ncbi.nlm.nih.gov/38689063/)

### 5. Eubacterium

**Candidate OTU:** denovo664  
**Taxonomic assignment:** Eubacterium  
**Taxonomic confidence:** 0.68  
**Age-adjusted FDR:** 0.07778

Our analysis identified higher mean relative abundance of this OTU in CRC samples compared with H and nonCRC samples. However, the association did not remain statistically significant after age adjustment. The OTU also did not appear among the top 20 features in the Random Forest importance ranking.

Previous studies report diverse and sometimes contradictory findings for the genus *Eubacterium*. Some research has associated *Eubacterium rectale* with CRC-related inflammation, while other experimental work has demonstrated anti-CRC activity for *Eubacterium callanderi*. Other microbiome studies have reported reduced abundance of particular *Eubacterium* groups in CRC samples.

These differences suggest that biological effects may vary considerably between species and strains within this genus. Consequently, our genus-level result cannot establish whether the detected organism has a harmful, protective, or neutral role in CRC.

**References:**
- [Eubacterium rectale contributes to colorectal cancer initiation via promoting colitis](https://pubmed.ncbi.nlm.nih.gov/33436075/)
- [Gut Microbiota Eubacterium callanderi Exerts Anti-Colorectal Cancer Activity](https://pubmed.ncbi.nlm.nih.gov/36448791/)
- [Alterations of the Gut Microbiome and Fecal Metabolome in Colorectal Cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC9116530/)
- [Pooled analysis of 3,741 stool metagenomes from 18 cohorts](https://doi.org/10.1038/s41591-025-03693-9)

## Anaerococcus (`denovo947`)
- **Project observations:** RDP genus-level assignment (confidence 1.0). Training-set Kruskal-Wallis H = 21.231, raw p = 2.453e-5, BH-adjusted p = 0.012273; higher mean relative abundance in CRC than in H and nonCRC.
- **Literature context:** *Anaerococcus* comprises Gram-positive anaerobic cocci inhabiting the human oral cavity, skin, and gut. Evidence linking *Anaerococcus* to CRC is sparse and inconsistent compared with *Parvimonas* or *Peptostreptococcus*; while occasionally reported as enriched alongside other anaerobic taxa in exploratory 16S studies, it is not a consistently replicated core CRC biomarker.
- **Caveat:** Genus-level assignment only; do not infer species identity or causation.

## Eubacterium (`denovo664`)
- **Project observations:** RDP genus-level assignment (confidence 0.68). Training-set Kruskal-Wallis H = 22.563, raw p = 1.260e-5, BH-adjusted p = 0.007355; higher mean relative abundance in CRC than in H and nonCRC.
- **Literature context:** *Eubacterium* is a broad, functionally heterogeneous genus. Published CRC associations are mixed and species-dependent: several butyrate-producing *Eubacterium* taxa are often depleted in CRC, whereas other lineages show neutral or variable patterns across cohorts.
- **Caveat:** Moderate genus-level confidence (0.68) and taxonomic heterogeneity mean this finding should be interpreted strictly as an exploratory association.
