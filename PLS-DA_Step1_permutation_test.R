############################################################
# File: PLS-DA_Step1_permutation_test.R
# Role in workflow: PLS-DA permutation-testing script for all three comparisons
#
# High-level data assumptions:
# - Input file is "cTRIO.csv".
# - Each row corresponds to FractionInput for a given
#   (Group, Replicate, Condition, BrainRegion) combination.
# - Repeated rows within the same key are averaged before analysis.
# - The analysis constructs one wide matrix per comparison, with one row per
#   replicate and one feature column per brain region.
# - Binary classification is performed after restricting to brain regions
#   present in both classes being compared, avoiding class-specific missingness
#   as a trivial discriminator.
############################################################

############################################################
# PLS-DA (RAW %) -- HYBRID PERMUTATION TEST
#
# Hybrid design:
# 1) The permutation p-value is computed using a fixed set of CV folds.
#    The observed labels and every label permutation are evaluated on the same
#    fixed folds.
# 2) The number of PLS components is tuned for the observed data and re-tuned
#    independently within each permutation.
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(caret)
  library(pls)
  library(pROC)
  library(ggplot2)
  library(grid)
})

# ----------------
# User settings
# ----------------
set.seed(123)

input_file <- "cTRIO.csv"

cv_folds <- 5
cv_repeats_perm <- 100
n_perm <- 500
max_ncomp <- 10

# One-sided permutation test, with +1 correction.
p_plus1 <- TRUE

# Optional parallel backend for caret fits.
use_parallel <- TRUE
n_cores <- max(1, parallel::detectCores() - 1)

# ----------------
# Plot theme
# ----------------
theme_set(
  theme_classic() +
    theme(
      text = element_text(family = "Arial"),
      axis.ticks.length = unit(-0.2, "cm"),
      axis.ticks = element_line(color = "black"),
      axis.text.x = element_text(margin = margin(t = 5)),
      axis.text.y = element_text(margin = margin(r = 5))
    )
)

# ----------------
# Optional parallel backend
# ----------------
if (use_parallel) {
  suppressPackageStartupMessages(library(doParallel))
  cl <- parallel::makePSOCKcluster(n_cores)
  doParallel::registerDoParallel(cl)
}

on.exit({
  if (use_parallel) {
    try(parallel::stopCluster(cl), silent = TRUE)
    doParallel::registerDoSEQ()
  }
}, add = TRUE)

# ----------------
# Load and deduplicate data
# ----------------
setwd(input_dir)

dat <- read.csv(input_file, stringsAsFactors = FALSE)

dat_unique <- dat %>%
  dplyr::group_by(Group, Replicate, Condition, BrainRegion) %>%
  dplyr::summarise(FractionInput = mean(FractionInput), .groups = "drop")

# ----------------
# Convert a two-class long-format subset into a complete-case wide matrix
# ----------------
make_wide_2class <- function(df, label_col) {

  shared_regions <- df %>%
    dplyr::group_by(BrainRegion) %>%
    dplyr::summarise(
      n_classes = dplyr::n_distinct(.data[[label_col]]),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_classes == 2) %>%
    dplyr::pull(BrainRegion)

  df %>%
    dplyr::filter(BrainRegion %in% shared_regions) %>%
    dplyr::select(Replicate, dplyr::all_of(label_col), BrainRegion, FractionInput) %>%
    tidyr::pivot_wider(names_from = BrainRegion, values_from = FractionInput) %>%
    tidyr::drop_na()
}

# ----------------
# Create fixed repeated CV splits for caret
# ----------------
make_fixed_cv <- function(y, k = 5, repeats = 20, seed = 123) {
  set.seed(seed)
  y <- factor(y)

  idx <- vector("list", length = k * repeats)
  idxOut <- vector("list", length = k * repeats)
  nm <- character(k * repeats)

  for (r in seq_len(repeats)) {
    folds <- caret::createFolds(y, k = k, returnTrain = TRUE)

    for (f in seq_len(k)) {
      j <- (r - 1) * k + f
      idx[[j]] <- folds[[f]]
      idxOut[[j]] <- setdiff(seq_along(y), folds[[f]])
      nm[j] <- paste0("Rep", r, "_Fold", f)
    }
  }

  names(idx) <- nm
  names(idxOut) <- nm

  list(index = idx, indexOut = idxOut, k = k, repeats = repeats)
}

# ----------------
# ncomp grid helper
# ----------------
# The maximum number of PLS components must be valid for the training folds,
# not just for the full dataset. This prevents the tuning grid from including
# ncomp values that are too large for the smaller training sets used inside CV.
make_ncomp_grid <- function(X, cv_obj, max_ncomp = 10) {
  min_train_size <- min(lengths(cv_obj$index))

  max_allowed_ncomp <- min(
    max_ncomp,
    ncol(X),
    min_train_size - 2
  )

  if (max_allowed_ncomp < 1) {
    stop("No valid PLS component value remains after CV training-fold size check.")
  }

  expand.grid(ncomp = seq_len(max_allowed_ncomp))
}

# ----------------
# Fit PLS-DA with fixed folds and return the pooled CV ROC AUC
# ----------------
# The returned AUC is computed after pooling all held-out predictions across
# all fixed folds and repeats. This statistic is used for the permutation test.
fit_pls_cv_auc_fixedfolds <- function(X, y, cv_obj, seed = 123) {

  set.seed(seed)
  y <- factor(y)
  stopifnot(nlevels(y) == 2)

  ctrl <- caret::trainControl(
    method = "cv",
    number = cv_folds,
    classProbs = TRUE,
    summaryFunction = caret::twoClassSummary,
    savePredictions = "final",
    allowParallel = use_parallel,
    index = cv_obj$index,
    indexOut = cv_obj$indexOut
  )

  grid <- make_ncomp_grid(X, cv_obj, max_ncomp = max_ncomp)

  fit <- caret::train(
    x = X,
    y = y,
    method = "pls",
    metric = "ROC",
    trControl = ctrl,
    tuneGrid = grid,
    preProcess = c("center", "scale")
  )

  best_ncomp <- fit$bestTune$ncomp
  pred <- fit$pred
  pred <- pred[pred$ncomp == best_ncomp, , drop = FALSE]

  pos <- levels(y)[1]

  pooled_roc <- pROC::roc(
    response  = pred$obs,
    predictor = pred[[pos]],
    levels    = levels(y),
    direction = "auto",
    quiet     = TRUE
  )

  list(
    pooled_auc = as.numeric(pROC::auc(pooled_roc)),
    best_ncomp = best_ncomp
  )
}

# ----------------
# Hybrid permutation test for one comparison
# ----------------
pls_perm_test_one_hybrid <- function(df_wide, label_col, label_levels,
                                     comparison_name, out_prefix,
                                     seed = 123) {

  set.seed(seed)

  y <- factor(df_wide[[label_col]], levels = label_levels)
  X <- df_wide %>% dplyr::select(-Replicate, -dplyr::all_of(label_col))

  cat("\n==============================\n")
  cat("Running:", comparison_name, "\n")
  cat("Rows used:", nrow(X), "| Regions used:", ncol(X), "\n")
  cat("Positive class:", levels(y)[1], "\n")

  cv_perm <- make_fixed_cv(
    y,
    k = cv_folds,
    repeats = cv_repeats_perm,
    seed = seed + 20
  )

  observed_fit <- fit_pls_cv_auc_fixedfolds(
    X,
    y,
    cv_obj = cv_perm,
    seed = seed + 40
  )

  observed_perm_stat_auc <- observed_fit$pooled_auc

  cat("Observed permutation-reference AUC:", round(observed_perm_stat_auc, 4),
      "| best ncomp:", observed_fit$best_ncomp, "\n")

  perm_auc <- numeric(n_perm)
  perm_best_ncomp <- integer(n_perm)

  for (i in seq_len(n_perm)) {
    y_perm <- factor(sample(as.character(y)), levels = levels(y))

    perm_fit <- fit_pls_cv_auc_fixedfolds(
      X,
      y_perm,
      cv_obj = cv_perm,
      seed = seed + 1000 + i
    )

    perm_auc[i] <- perm_fit$pooled_auc
    perm_best_ncomp[i] <- perm_fit$best_ncomp

    if (i %% 25 == 0) cat("  permutation", i, "/", n_perm, "\n")
  }

  if (p_plus1) {
    pval <- (sum(perm_auc >= observed_perm_stat_auc) + 1) / (n_perm + 1)
  } else {
    pval <- mean(perm_auc >= observed_perm_stat_auc)
  }

  cat("Permutation p-value (one-sided, >=):", signif(pval, 4), "\n")

  perm_df <- data.frame(
    Perm_AUC = perm_auc,
    Perm_best_ncomp = perm_best_ncomp
  )

  write.csv(
    perm_df,
    paste0(out_prefix, "_permAUC_values.csv"),
    row.names = FALSE
  )

  p <- ggplot(perm_df, aes(x = Perm_AUC)) +
    geom_histogram(bins = 50, fill = "grey80", color = "black") +
    geom_vline(xintercept = observed_perm_stat_auc, color = "red", linewidth = 1) +
    labs(
      title = paste0(
        comparison_name,
        "\nObserved permutation-reference AUC=", round(observed_perm_stat_auc, 3),
        " | p=", signif(pval, 3),
        " | n_perm=", n_perm
      ),
      x = "Permuted pooled CV ROC AUC",
      y = "Count"
    )

  ggsave(
    paste0(out_prefix, "_permAUC_hist.svg"),
    p,
    width = 6,
    height = 4
  )

  list(
    comparison = comparison_name,
    n_samples = nrow(X),
    n_regions = ncol(X),
    positive_class = levels(y)[1],
    observed_permutation_reference_auc = observed_perm_stat_auc,
    observed_permutation_reference_best_ncomp = observed_fit$best_ncomp,
    p_value = pval
  )
}

# ================================
# Run all three comparisons
# ================================

# 1) POA Virgin vs BNST Virgin
df1 <- make_wide_2class(
  dat_unique %>% dplyr::filter(Condition == "Virgin", Group %in% c("POA", "BNST")),
  label_col = "Group"
)

res1 <- pls_perm_test_one_hybrid(
  df1,
  label_col = "Group",
  label_levels = c("POA", "BNST"),
  comparison_name = "POA Virgin vs BNST Virgin (PLS-DA, raw %)",
  out_prefix = "PLS_perm_POA_vs_BNST_Virgin_hybrid",
  seed = 123
)

# 2) POA Virgin vs POA Mom
df2 <- make_wide_2class(
  dat_unique %>% dplyr::filter(Group == "POA", Condition %in% c("Virgin", "Mom")),
  label_col = "Condition"
)

res2 <- pls_perm_test_one_hybrid(
  df2,
  label_col = "Condition",
  label_levels = c("Virgin", "Mom"),
  comparison_name = "POA Virgin vs POA Mom (PLS-DA, raw %)",
  out_prefix = "PLS_perm_POA_Virgin_vs_Mom_hybrid",
  seed = 456
)

# 3) BNST Virgin vs BNST Mom
df3 <- make_wide_2class(
  dat_unique %>% dplyr::filter(Group == "BNST", Condition %in% c("Virgin", "Mom")),
  label_col = "Condition"
)

res3 <- pls_perm_test_one_hybrid(
  df3,
  label_col = "Condition",
  label_levels = c("Virgin", "Mom"),
  comparison_name = "BNST Virgin vs BNST Mom (PLS-DA, raw %)",
  out_prefix = "PLS_perm_BNST_Virgin_vs_Mom_hybrid",
  seed = 789
)

# ================================
# Summary table and FDR correction
# ================================

# This table records the statistic used for the permutation test and the
# resulting p-values. Manuscript-facing mean CV ROC AUC ± SD values are
# calculated in the plotting/source-data script.
summary_tbl <- data.frame(
  Comparison = c(res1$comparison, res2$comparison, res3$comparison),
  N_samples  = c(res1$n_samples,  res2$n_samples,  res3$n_samples),
  N_regions  = c(res1$n_regions,  res2$n_regions,  res3$n_regions),
  Positive_Class = c(res1$positive_class, res2$positive_class, res3$positive_class),
  Observed_Permutation_Reference_AUC = c(
    res1$observed_permutation_reference_auc,
    res2$observed_permutation_reference_auc,
    res3$observed_permutation_reference_auc
  ),
  Observed_Permutation_Reference_best_ncomp = c(
    res1$observed_permutation_reference_best_ncomp,
    res2$observed_permutation_reference_best_ncomp,
    res3$observed_permutation_reference_best_ncomp
  ),
  P_value = c(res1$p_value, res2$p_value, res3$p_value)
)

summary_tbl$P_value_FDR <- p.adjust(summary_tbl$P_value, method = "BH")

print(summary_tbl)
write.csv(summary_tbl, "PLS_kfoldCV_permutation_summary_all3_hybrid.csv", row.names = FALSE)

cat("\nDone. Wrote:\n")
cat("  PLS_kfoldCV_permutation_summary_all3_hybrid.csv\n")
