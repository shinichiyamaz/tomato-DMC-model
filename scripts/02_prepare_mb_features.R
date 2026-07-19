# Reconstruct model-ready inputs for the microbiome-based (MB) models.
#
# IMPORTANT:
# MB sample selection and order are derived directly from metadata_16S_r.txt,
# matching the historical analysis. Taxonomy and KEGG columns are matched by
# the exact sequencing sample ID (for example, SynCom-KU460_S2), not by KU
# number alone. This preserves resequenced samples and their intended order.
#
# Outputs:
#   data/processed/mb_model_samples.csv
#   data/processed/mb_phylum_counts_filtered.csv
#   data/processed/mb_phylum_clr.csv
#   data/processed/mb_family_counts_filtered.csv
#   data/processed/mb_family_clr.csv
#   data/processed/mb_kegg_pathway_abundance.csv
#   data/processed/mb_kegg_pathway_clr.csv
#   data/processed/mb_feature_summary.csv

suppressPackageStartupMessages(library(microbiome))

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# QIIME 2 metadata contains a second row defining column types. Reading Date as
# numeric automatically converts that row to NA; it is removed below.
metadata <- read.delim(
  "data/raw/metadata_16S_r.txt",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("NA", "")
)
metadata$Date <- suppressWarnings(as.numeric(metadata$Date))
metadata$Temperature <- suppressWarnings(as.numeric(metadata$Temperature))
metadata$Leaf_FW <- suppressWarnings(as.numeric(metadata$Leaf_FW))
metadata$Root_FW <- suppressWarnings(as.numeric(metadata$Root_FW))
metadata <- metadata[!is.na(metadata$Date), , drop = FALSE]

# Historical sample-selection rules from the original MB analysis.
metadata_16s <- metadata[
  metadata$Date >= 210428 &
    !(metadata$SynCom %in% c("KU_PN", "KUAS", "TUAT")) &
    metadata$Experiment != "TUAT",
  , drop = FALSE
]

controls <- metadata_16s[
  metadata_16s$SynCom == "Control" &
    metadata_16s$Experiment == "SynCom" &
    metadata_16s$Alive == "Yes" &
    metadata_16s$Abnormal == "No" &
    metadata_16s$Temperature == 30,
  , drop = FALSE
]

# Preserve first-occurrence trial order, as in unique() in the historical code.
control_trials <- unique(controls$Trial)
control_means <- do.call(rbind, lapply(control_trials, function(trial_id) {
  z <- controls[controls$Trial == trial_id, , drop = FALSE]
  data.frame(
    Trial = trial_id,
    Leaf_FW_control = mean(z$Leaf_FW, na.rm = TRUE),
    Root_FW_control = mean(z$Root_FW, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

samples <- metadata_16s[
  metadata_16s$SynCom != "Control" | metadata_16s$Trial == "R18",
  , drop = FALSE
]
samples <- samples[
  samples$Alive == "Yes" & samples$Abnormal == "No",
  , drop = FALSE
]

# Historical normalization used same-trial controls except for R25 and R29.
control_map <- setNames(control_means$Trial, control_means$Trial)
control_map[c("R25", "R29")] <- c("R24", "R30")
samples$Control_trial <- unname(control_map[samples$Trial])

samples$Leaf_FW_control <- control_means$Leaf_FW_control[
  match(samples$Control_trial, control_means$Trial)
]
samples$Root_FW_control <- control_means$Root_FW_control[
  match(samples$Control_trial, control_means$Trial)
]
samples$Relative_shoot_FW <- samples$Leaf_FW / samples$Leaf_FW_control
samples$Relative_root_FW <- samples$Root_FW / samples$Root_FW_control
samples$Tomatine <- as.integer(tolower(samples$Chemical) == "tomatine")
samples$Daidzein <- as.integer(tolower(samples$Chemical) == "daidzein")
samples$Temp_scaled <- (samples$Temperature - 30) / (38 - 30)
samples <- samples[!is.na(samples$Relative_shoot_FW), , drop = FALSE]

# The historical MB dataset contains 301 unique sequencing samples.
stopifnot(
  nrow(samples) == 301,
  !anyDuplicated(samples$`sample-id`),
  !anyDuplicated(samples$Sample_Name)
)

mb_samples <- data.frame(
  SampleID = samples$`sample-id`,
  Sample_Name = samples$Sample_Name,
  Trial = samples$Trial,
  DMC_ID = samples$SynCom,
  Genotype = samples$Genotype,
  Chemical = samples$Chemical,
  Temperature_C = samples$Temperature,
  Relative_shoot_FW = samples$Relative_shoot_FW,
  Relative_root_FW = samples$Relative_root_FW,
  Tomatine = samples$Tomatine,
  Daidzein = samples$Daidzein,
  Temp_scaled = samples$Temp_scaled,
  Kit = samples$Kit,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
write.csv(
  mb_samples,
  "data/processed/mb_model_samples.csv",
  row.names = FALSE
)

align_exact_sample_ids <- function(table, feature_col, sample_ids) {
  missing_ids <- setdiff(sample_ids, colnames(table))
  duplicated_ids <- sample_ids[duplicated(sample_ids)]
  if (length(missing_ids) > 0L) {
    stop(
      "The feature table is missing sequencing sample IDs: ",
      paste(missing_ids, collapse = ", ")
    )
  }
  if (length(duplicated_ids) > 0L) {
    stop("Duplicated sample IDs in requested order: ",
         paste(unique(duplicated_ids), collapse = ", "))
  }
  aligned <- table[, c(feature_col, sample_ids), drop = FALSE]
  colnames(aligned)[1] <- "Feature"
  aligned
}

prepare_taxonomy <- function(input_path, output_stub, sample_ids) {
  table <- read.delim(
    input_path,
    comment.char = "#",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  aligned <- align_exact_sample_ids(table, "OTU ID", sample_ids)

  values <- as.matrix(aligned[, -1, drop = FALSE])
  storage.mode(values) <- "numeric"

  # Match historical order: remove invariant features, then retain features
  # detected in more than 15 of the 301 samples (Freq > 15).
  keep_variable <- apply(values, 1, sd) > 0
  aligned <- aligned[keep_variable, , drop = FALSE]
  values <- values[keep_variable, , drop = FALSE]
  prevalence <- rowSums(values > 0)
  aligned <- aligned[prevalence > 15, , drop = FALSE]
  values <- values[prevalence > 15, , drop = FALSE]

  # Historical orientation was features x samples before microbiome::transform.
  clr_matrix <- t(microbiome::transform(values, transform = "clr"))
  colnames(clr_matrix) <- aligned$Feature
  rownames(clr_matrix) <- sample_ids

  count_out <- data.frame(
    SampleID = sample_ids,
    t(values),
    check.names = FALSE
  )
  colnames(count_out)[-1] <- aligned$Feature
  clr_out <- data.frame(
    SampleID = sample_ids,
    clr_matrix,
    check.names = FALSE
  )

  write.csv(
    count_out,
    paste0("data/processed/", output_stub, "_counts_filtered.csv"),
    row.names = FALSE
  )
  write.csv(
    clr_out,
    paste0("data/processed/", output_stub, "_clr.csv"),
    row.names = FALSE
  )

  data.frame(
    profile = output_stub,
    n_samples = nrow(clr_out),
    n_features = ncol(clr_out) - 1,
    stringsAsFactors = FALSE
  )
}

prepare_kegg <- function(input_path, sample_ids) {
  table <- read.delim(
    input_path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  aligned <- align_exact_sample_ids(table, "pathway", sample_ids)
  values <- as.matrix(aligned[, -1, drop = FALSE])
  storage.mode(values) <- "numeric"

  # This PICRUSt2 table was pre-filtered before export; no additional
  # prevalence filter was applied in the historical KEGG model.
  clr_matrix <- t(microbiome::transform(values, transform = "clr"))
  colnames(clr_matrix) <- aligned$Feature
  rownames(clr_matrix) <- sample_ids

  abundance_out <- data.frame(
    SampleID = sample_ids,
    t(values),
    check.names = FALSE
  )
  colnames(abundance_out)[-1] <- aligned$Feature
  clr_out <- data.frame(
    SampleID = sample_ids,
    clr_matrix,
    check.names = FALSE
  )

  write.csv(
    abundance_out,
    "data/processed/mb_kegg_pathway_abundance.csv",
    row.names = FALSE
  )
  write.csv(
    clr_out,
    "data/processed/mb_kegg_pathway_clr.csv",
    row.names = FALSE
  )

  data.frame(
    profile = "mb_kegg_pathway",
    n_samples = nrow(clr_out),
    n_features = ncol(clr_out) - 1,
    stringsAsFactors = FALSE
  )
}

sample_ids <- mb_samples$SampleID
summary_table <- rbind(
  prepare_taxonomy("data/raw/taxon-L2_table.txt", "mb_phylum", sample_ids),
  prepare_taxonomy("data/raw/taxon-L5_table.txt", "mb_family", sample_ids),
  prepare_kegg("data/raw/path_abun_unstrat.tsv", sample_ids)
)
write.csv(
  summary_table,
  "data/processed/mb_feature_summary.csv",
  row.names = FALSE
)
print(summary_table)
