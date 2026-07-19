# Reproduce the 301-sample quality-controlled modeling dataset.
# Run from the repository root.

metadata <- read.delim("data/raw/metadata_SynCom_KU1_834.txt", check.names = FALSE)
metadata <- subset(metadata, Date >= 210428 & !(SynCom %in% c("KU_PN", "KUAS", "TUAT")))

controls <- subset(metadata,
  SynCom == "Control" & Alive == "Yes" & Abnormal == "No" & Temperature == 30)
control_means <- aggregate(cbind(Leaf_FW, Root_FW) ~ Trial, controls, mean)

# The original analysis used the preceding/following available control trials
# when same-trial controls were absent.
control_map <- setNames(control_means$Trial, control_means$Trial)
control_map[c("R25", "R29")] <- c("R24", "R30")

samples <- subset(metadata, SynCom != "Control" | Trial == "R18")
samples <- subset(samples, Alive == "Yes" & Abnormal == "No")
samples$Control_trial <- unname(control_map[samples$Trial])

samples <- merge(samples, control_means, by.x = "Control_trial", by.y = "Trial",
                 all.x = TRUE, suffixes = c("", "_control"), sort = FALSE)
samples$Relative_shoot_FW <- samples$Leaf_FW / samples$Leaf_FW_control
samples$Relative_root_FW <- samples$Root_FW / samples$Root_FW_control
samples$Tomatine <- as.integer(tolower(samples$Chemical) == "tomatine")
samples$Daidzein <- as.integer(tolower(samples$Chemical) == "daidzein")
samples$Temp_scaled <- (samples$Temperature - 30) / (38 - 30)
samples <- samples[!is.na(samples$Relative_shoot_FW), ]

strain_map <- c(
  "Pae_T1-8" = "T1-8", "Pse_T2-2" = "T2-2_New", "Bre_T2-11" = "T2-11",
  "Dev_T2-14" = "T2-14", "Phy_T2-21" = "T2-21", "Art_T2-23" = "T2-23",
  "Mic_T3-8" = "T3-8", "Ach_T5-5" = "T5-5", "Sph_RC1" = "Beni17")

out <- data.frame(
  SampleID = samples$SampleID, Trial = samples$Trial, DMC_ID = samples$SynCom,
  Genotype = samples$Genotype, Chemical = samples$Chemical,
  Temperature_C = samples$Temperature, Shoot_FW_g = samples$Leaf_FW,
  Root_FW_g = samples$Root_FW, Control_trial = samples$Control_trial,
  Control_shoot_FW_g = samples$Leaf_FW_control,
  Control_root_FW_g = samples$Root_FW_control,
  Relative_shoot_FW = samples$Relative_shoot_FW,
  Relative_root_FW = samples$Relative_root_FW,
  check.names = FALSE)
for (new_name in names(strain_map)) out[[new_name]] <- samples[[strain_map[[new_name]]]]
out$Tomatine <- samples$Tomatine
out$Daidzein <- samples$Daidzein
out$Temp_scaled <- samples$Temp_scaled

stopifnot(nrow(out) == 301)
write.csv(out, "data/processed/model_samples.csv", row.names = FALSE)
