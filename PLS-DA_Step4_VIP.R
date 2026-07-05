############################################################
# File: PLS-DA_Step4_VIP.R
# Role: Plot top 20 VIP scores for each PLS-DA comparison
#
# Required objects from Step 1:
#   - fit_pls_POA_vs_BNST
#   - fit_pls_POA_Virgin_vs_Mom
#   - fit_pls_BNST_Virgin_vs_Mom
#
# Outputs:
#   - FIG_VIP_top20_*.svg
#   - PLS_DA_VIP_scores_all3.csv
############################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(pls)
  library(grid)
})

required_objects <- c(
  "fit_pls_POA_vs_BNST",
  "fit_pls_POA_Virgin_vs_Mom",
  "fit_pls_BNST_Virgin_vs_Mom"
)

missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]

if (length(missing_objects) > 0) {
  stop(
    "Missing required object(s) from Step 1: ",
    paste(missing_objects, collapse = ", "),
    "\nRun Step 1 first, then run this script in the same R session."
  )
}

get_vip_scores <- function(fit, comparison_key) {
  
  best_ncomp <- fit$bestTune$ncomp
  fm <- fit$finalModel
  
  predictors <- rownames(fm$loading.weights)
  if (is.null(predictors)) {
    predictors <- colnames(fit$trainingData)
    predictors <- predictors[predictors != ".outcome"]
  }
  
  W <- as.matrix(fm$loading.weights[, seq_len(best_ncomp), drop = FALSE])
  T_scores <- as.matrix(fm$scores[, seq_len(best_ncomp), drop = FALSE])
  Q_loadings <- as.matrix(fm$Yloadings[, seq_len(best_ncomp), drop = FALSE])
  
  p <- nrow(W)
  SSY <- colSums(T_scores^2) * colSums(Q_loadings^2)
  
  vip <- sqrt(
    p * rowSums(
      sweep(W^2, 2, SSY, FUN = "*")
    ) / sum(SSY)
  )
  
  data.frame(
    Comparison_key = comparison_key,
    BrainRegion = predictors,
    VIP = as.numeric(vip),
    Best_ncomp = best_ncomp
  ) %>%
    arrange(desc(VIP))
}

vip_tbl <- bind_rows(
  get_vip_scores(fit_pls_POA_vs_BNST, "POA_vs_BNST_Virgin"),
  get_vip_scores(fit_pls_POA_Virgin_vs_Mom, "POA_Virgin_vs_Mom"),
  get_vip_scores(fit_pls_BNST_Virgin_vs_Mom, "BNST_Virgin_vs_Mom")
)

write.csv(vip_tbl, "PLS_DA_VIP_scores_all3.csv", row.names = FALSE)

plot_vip_top20 <- function(vip_tbl, comparison_key, out_svg) {
  
  df <- vip_tbl %>%
    filter(Comparison_key == comparison_key) %>%
    slice_max(order_by = VIP, n = 20, with_ties = FALSE) %>%
    arrange(VIP) %>%
    mutate(
      BrainRegion = factor(BrainRegion, levels = BrainRegion)
    )
  
  p <- ggplot(df, aes(x = VIP, y = BrainRegion)) +
    geom_col(width = 0.75, fill = "black") +
    labs(
      x = "VIP score",
      y = NULL
    ) +
    coord_cartesian(clip = "off") +
    theme_classic() +
    theme(
      text = element_text(family = "Arial", color = "black"),
      axis.text = element_text(color = "black"),
      axis.title.x = element_text(color = "black"),
      axis.ticks.length = unit(-0.15, "cm"),
      axis.ticks = element_line(color = "black"),
      plot.margin = margin(5, 15, 5, 5)
    )
  
  ggsave(out_svg, p, width = 5.2, height = 5.6)
  invisible(df)
}

plot_vip_top20(
  vip_tbl,
  comparison_key = "POA_vs_BNST_Virgin",
  out_svg = "FIG_VIP_top20_POA_Virgin_vs_BNST_Virgin.svg"
)

plot_vip_top20(
  vip_tbl,
  comparison_key = "POA_Virgin_vs_Mom",
  out_svg = "FIG_VIP_top20_POA_Virgin_vs_POA_Mom.svg"
)

plot_vip_top20(
  vip_tbl,
  comparison_key = "BNST_Virgin_vs_Mom",
  out_svg = "FIG_VIP_top20_BNST_Virgin_vs_BNST_Mom.svg"
)

cat("\nWrote VIP score table and top 20 VIP SVG plots.\n")