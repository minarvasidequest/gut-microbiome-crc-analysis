library(vegan)
setwd("C:/Users/minar/OneDrive/Desktop/30daysofpython")

message("Reading data...")
ab <- read.csv("bray_abundance_488.csv", row.names = 1, check.names = FALSE)
md <- read.csv("bray_metadata_488.csv", row.names = 1)

md$DiseaseState <- factor(md$DiseaseState, levels = c("H", "CRC", "nonCRC"))
md$Gender_s     <- factor(md$Gender_s)
md$Age_s        <- as.numeric(md$Age_s)
md$BMI_s        <- as.numeric(md$BMI_s)

message("Computing Bray-Curtis...")
m <- as.matrix(vegdist(ab, method = "bray"))

pairs <- list(
  c("H", "CRC"),
  c("H", "nonCRC"),
  c("CRC", "nonCRC")
)

res <- data.frame()
set.seed(42)

for (p in pairs) {
  message("Testing ", p[1], " vs ", p[2], "...")
  k <- which(md$DiseaseState %in% p)
  sm <- md[k, , drop = FALSE]
  sm$DiseaseState <- droplevels(sm$DiseaseState)
  sd <- as.dist(m[k, k, drop = FALSE])

  fit <- adonis2(
    sd ~ Age_s + BMI_s + Gender_s + DiseaseState,
    data = sm,
    permutations = 999,
    by = "margin"
  )

  res <- rbind(res, data.frame(
    Comparison = paste(p[1], "vs", p[2]),
    F          = fit["DiseaseState", "F"],
    R2         = fit["DiseaseState", "R2"],
    p_raw      = fit["DiseaseState", "Pr(>F)"]
  ))
}

res$p_BH <- p.adjust(res$p_raw, method = "BH")
print(res)

