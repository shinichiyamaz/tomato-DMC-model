# Fit and evaluate three microbiome-based (MB) model variants over the same
# 50 repeated 70:30 train/test splits:
#   MB-Phylum: phylum-level CLR profile
#   MB-Family: family-level CLR profile
#   MB-KEGG: PICRUSt2-predicted KEGG pathway CLR profile
#
# Each model also includes tomatine, daidzein, and scaled cultivation
# temperature, as described in the Supplementary Methods.
#
# This script is self-contained: all helper functions required for model fitting
# are defined below rather than imported from a separate R/ directory.

suppressPackageStartupMessages({
  library(caret)
  library(glmnet)
})

dir.create("results", showWarnings = FALSE)

# Hyperparameter grid used in the historical analysis.
elastic_net_grid <- function() {
  expand.grid(
    lambda = c(10^(-(3:5)), seq(0.01, 0.09, 0.01), seq(0.1, 1, 0.1), 2:10),
    alpha = seq(0.1, 1.0, 0.1)
  )
}

# Back-transform predictions from the Box-Cox scale.
inverse_boxcox <- function(x, lambda) {
  if (abs(lambda) < 1e-8) {
    return(exp(x))
  }
  (lambda * x + 1)^(1 / lambda)
}

# Fit one Elastic Net model using a stratified 70:30 train/test split.
fit_one_split <- function(data, predictor_names, seed = 1) {
  set.seed(seed)
  train_index <- createDataPartition(
    data$Relative_shoot_FW,
    p = 0.7,
    list = FALSE
  )

  train_df <- data[
    train_index,
    c("Relative_shoot_FW", predictor_names),
    drop = FALSE
  ]
  test_df <- data[
    -train_index,
    c("Relative_shoot_FW", predictor_names),
    drop = FALSE
  ]

  # Estimate the Box-Cox transformation from the training partition only.
  bc <- BoxCoxTrans(train_df$Relative_shoot_FW)
  train_df$Response_bc <- predict(bc, train_df$Relative_shoot_FW)
  model_data <- train_df[, c("Response_bc", predictor_names), drop = FALSE]

  set.seed(1)
  model <- train(
    Response_bc ~ .,
    data = model_data,
    method = "glmnet",
    trControl = trainControl(method = "cv", number = 5),
    tuneGrid = elastic_net_grid()
  )

  prediction_bc <- predict(model, newdata = test_df)
  prediction <- inverse_boxcox(prediction_bc, bc$lambda)

  metrics <- data.frame(
    seed = seed,
    RMSE = RMSE(pred = prediction, obs = test_df$Relative_shoot_FW),
    R2 = R2(pred = prediction, obs = test_df$Relative_shoot_FW),
    n_train = nrow(train_df),
    n_test = nrow(test_df)
  )

  list(
    model = model,
    boxcox = bc,
    metrics = metrics,
    train_ids = data$SampleID[train_index],
    test_ids = data$SampleID[-train_index]
  )
}

samples <- read.csv(
  "data/processed/mb_model_samples.csv",
  check.names = FALSE
)

profile_paths <- c(
  "MB-Phylum" = "data/processed/mb_phylum_clr.csv",
  "MB-Family" = "data/processed/mb_family_clr.csv",
  "MB-KEGG" = "data/processed/mb_kegg_pathway_clr.csv"
)

missing_paths <- profile_paths[!file.exists(profile_paths)]
if (length(missing_paths) > 0) {
  stop(paste(
    "Missing processed MB inputs:",
    paste(missing_paths, collapse = ", "),
    "Run scripts/02_prepare_mb_features.R first; it creates both the MB-specific sample metadata and CLR feature tables."
  ))
}

all_metrics <- list()
for (model_name in names(profile_paths)) {
  profile <- read.csv(
    profile_paths[[model_name]],
    check.names = FALSE
  )
  stopifnot(identical(profile$SampleID, samples$SampleID))

  prefix <- switch(
    model_name,
    "MB-Phylum" = "Phylum__",
    "MB-Family" = "Family__",
    "MB-KEGG" = "KEGG__"
  )
  colnames(profile)[-1] <- paste0(prefix, colnames(profile)[-1])

  model_data <- cbind(
    samples[, c(
      "SampleID",
      "Relative_shoot_FW",
      "Tomatine",
      "Daidzein",
      "Temp_scaled"
    )],
    profile[, -1, drop = FALSE]
  )
  predictors <- setdiff(
    colnames(model_data),
    c("SampleID", "Relative_shoot_FW")
  )

  for (seed in 1:50) {
    fit <- fit_one_split(
      model_data,
      predictors,
      seed = seed
    )
    fit$metrics$model <- model_name
    all_metrics[[length(all_metrics) + 1]] <- fit$metrics

   # if (seed == 1) {
   #   file_stub <- tolower(gsub("-", "_", model_name))
   #   saveRDS(
   #     fit,
   #     paste0("results/", file_stub, "_split_01.rds")
   #   )
   # }
  }
}

metrics <- do.call(rbind, all_metrics)
write.csv(
  metrics,
  "results/model_performance_mb_models.csv",
  row.names = FALSE
)

summary_metrics <- aggregate(
  cbind(RMSE, R2) ~ model,
  metrics,
  function(x) c(mean = mean(x), sd = sd(x))
)
print(summary_metrics)
