# Construct DMC-level orthogroup features from the nine strain genomes.
# Orthogroups sharing the same nine-strain presence/absence pattern are
# represented by the first orthogroup, matching the original analysis.

samples <- read.csv("data/processed/model_samples.csv", check.names = FALSE)
og <- read.delim("data/raw/Orthogroups.GeneCount.tsv", check.names = FALSE)

column_map <- c(
  "Pae_T1-8" = "M_T1-8", "Pse_T2-2" = "Q_T2-2", "Bre_T2-11" = "Q_T2-11",
  "Dev_T2-14" = "M_T2-14", "Phy_T2-21" = "Q_T2-21", "Art_T2-23" = "T2-23",
  "Mic_T3-8" = "M-T3-8", "Ach_T5-5" = "Q_T5-5", "Sph_RC1" = "M_Beni17")

presence <- data.frame(Orthogroup = og$Orthogroup, check.names = FALSE)
for (strain in names(column_map)) presence[[strain]] <- as.integer(og[[column_map[[strain]]]] > 0)
presence$Pattern <- apply(presence[names(column_map)], 1, paste0, collapse = "")
representatives <- presence[!duplicated(presence$Pattern), ]

sample_matrix <- as.matrix(samples[names(column_map)])
gene_matrix <- t(as.matrix(representatives[names(column_map)]))
features <- (sample_matrix %*% gene_matrix) > 0
features <- data.frame(SampleID = samples$SampleID, features * 1, check.names = FALSE)
colnames(features)[-1] <- representatives$Orthogroup

write.csv(presence, "data/processed/orthogroup_presence_all.csv", row.names = FALSE)
write.csv(representatives, "data/processed/orthogroup_pattern_representatives.csv", row.names = FALSE)
write.csv(features, "data/processed/dmc_g_orthogroup_features.csv", row.names = FALSE)
