library(vegan)
setwd("C:/Users/minar/OneDrive/Desktop/30daysofpython")

abundance <- read.csv("bray_abundance_488.csv", row.names = 1, check.names = FALSE)
metadata  <- read.csv("bray_metadata_488.csv", row.names = 1)

metadata$DiseaseState <- factor(metadata$DiseaseState, levels = c("H", "CRC", "nonCRC"))
metadata$Gender_s     <- factor(metadata$Gender_s)
metadata$Age_s        <- as.numeric(metadata$Age_s)
metadata$BMI_s        <- as.numeric(metadata$BMI_s)

bray_dist <- vegdist(abundance, method = "bray")
bray_mat  <- as.matrix(bray_dist)

pairs <- list(
  c("H", "CRC"),
  c("H", "nonCRC"),
  c("CRC", "nonCRC")
)

results <- data.frame(Comparison = character(), F = numeric(), R2 = numeric(), p_raw = numeric())

set.seed(42)
for (p in pairs) {
  keep     <- metadata$DiseaseState %in% p
  sub_meta <- droplevels(metadata[keep, ])
  sub_dist <- as.dist(bray_mat[keep, keep])

  fit <- adonis2(
    sub_dist ~ Age_s + BMI_s + Gender_s + DiseaseState,
    data = sub_meta,
    permutations = 9999,
    by = "margin"
  )

  results <- rbind(results, data.frame(
    Comparison = paste(p[1], "vs", p[2]),
    F          = fit["DiseaseState", "F"],
    R2         = fit["DiseaseState", "R2"],
    p_raw      = fit["DiseaseState", "Pr(>F)"]
  ))
}

results$p_BH <- p.adjust(results$p_raw, method = "BH")
print(results)
write.csv(results, "pairwise_permanova_adjusted_488.csv", row.names = FALSE)
