# Fit and evaluate the DMC-C and DMC-G models over 50 repeated 70:30 splits.
# The same split seed is used for both models.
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
fit_one_split <- function(data, predictor_names, interaction = FALSE, seed = 1) {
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

  rhs <- if (interaction) ". + .* ." else "."
  # Remove the additional space introduced above so that the historical
  # second-order formula is represented as '. + .*.' exactly.
  rhs <- gsub(" ", "", rhs, fixed = TRUE)
  formula_model <- as.formula(paste("Response_bc ~", rhs))

  model_data <- train_df[, c("Response_bc", predictor_names), drop = FALSE]

  set.seed(1)
  model <- train(
    formula_model,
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
  "data/processed/model_samples.csv",
  check.names = FALSE
)
genes <- read.csv(
  "data/processed/dmc_g_orthogroup_features.csv",
  check.names = FALSE
)

stopifnot(identical(samples$SampleID, genes$SampleID))

strain_cols <- c(
  "Pae_T1-8", "Pse_T2-2", "Bre_T2-11", "Dev_T2-14", "Phy_T2-21",
  "Art_T2-23", "Mic_T3-8", "Ach_T5-5", "Sph_RC1"
)
dmc_c_predictors <- c(
  strain_cols,
  "Tomatine",
  "Daidzein",
  "Temp_scaled"
)

dmc_g <- cbind(
  samples[, c(
    "SampleID",
    "Relative_shoot_FW",
    "Tomatine",
    "Daidzein",
    "Temp_scaled"
  )],
  genes[, -1, drop = FALSE]
)
dmc_g_predictors <- setdiff(
  colnames(dmc_g),
  c("SampleID", "Relative_shoot_FW")
)

all_metrics <- list()
for (seed in 1:50) {
  fit_c <- fit_one_split(
    samples,
    dmc_c_predictors,
    interaction = TRUE,
    seed = seed
  )
  fit_g <- fit_one_split(
    dmc_g,
    dmc_g_predictors,
    interaction = FALSE,
    seed = seed
  )

  fit_c$metrics$model <- "DMC-C"
  fit_g$metrics$model <- "DMC-G"

  all_metrics[[length(all_metrics) + 1]] <- fit_c$metrics
  all_metrics[[length(all_metrics) + 1]] <- fit_g$metrics

  # if (seed == 1) {
  #   saveRDS(fit_c, "results/dmc_c_split_01.rds")
  #   saveRDS(fit_g, "results/dmc_g_split_01.rds")
  # }
}

metrics <- do.call(rbind, all_metrics)
write.csv(
  metrics,
  "results/model_performance_dmc_c_dmc_g.csv",
  row.names = FALSE
)

summary_metrics <- aggregate(
  cbind(RMSE, R2) ~ model,
  metrics,
  function(x) c(mean = mean(x), sd = sd(x))
)
print(summary_metrics)
