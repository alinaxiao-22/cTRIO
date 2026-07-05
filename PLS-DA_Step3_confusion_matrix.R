############################################################
# File: PLS-DA_Step3_confusion_matrix.R
# Role: Plot true-class-normalized CV confusion matrices
#
# Required objects from Step 1:
#   - fit_pls_POA_vs_BNST
#   - fit_pls_POA_Virgin_vs_Mom
#   - fit_pls_BNST_Virgin_vs_Mom
#
# Output:
#   - FIG_*_confusion_pctTRUE.svg
#
# Matrix values:
#   Percent within each true class.
#   Each true-label column sums to 100%.
############################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(caret)
  library(dplyr)
  library(scales)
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

infer_class_order <- function(class_levels_chr) {
  lv <- unique(class_levels_chr)
  
  if (all(c("Virgin", "Mom") %in% lv)) {
    return(c("Virgin", "Mom"))
  }
  
  has_poa  <- any(grepl("POA",  lv, ignore.case = FALSE))
  has_bnst <- any(grepl("BNST", lv, ignore.case = FALSE))
  
  if (has_poa && has_bnst && length(lv) == 2) {
    poa_level  <- lv[grepl("POA",  lv)]
    bnst_level <- lv[grepl("BNST", lv)]
    return(c(poa_level[1], bnst_level[1]))
  }
  
  sort(lv)
}

plot_confusion_pct_true <- function(fit, title, out_svg,
                                    text_switch_pct = 50,
                                    x_levels = NULL) {
  
  pred <- fit$pred
  bt <- fit$bestTune$ncomp
  pred <- pred[pred$ncomp == bt, , drop = FALSE]
  
  if (is.null(x_levels)) {
    x_levels <- infer_class_order(as.character(unique(pred$obs)))
  }
  
  y_levels <- rev(x_levels)
  
  pred$obs  <- factor(pred$obs,  levels = x_levels)
  pred$pred <- factor(pred$pred, levels = x_levels)
  
  cm <- caret::confusionMatrix(
    data = pred$pred,
    reference = pred$obs
  )
  
  tab <- as.data.frame(cm$table)
  colnames(tab) <- c("Prediction", "Reference", "Count")
  
  tab <- tab %>%
    mutate(
      Reference  = factor(as.character(Reference),  levels = x_levels),
      Prediction = factor(as.character(Prediction), levels = y_levels)
    ) %>%
    group_by(Reference) %>%
    mutate(Percent = 100 * Count / sum(Count)) %>%
    ungroup() %>%
    mutate(
      Label = sprintf("%.1f%%", Percent),
      LabelColor = ifelse(Percent >= text_switch_pct, "white", "black")
    )
  
  p <- ggplot(tab, aes(x = Reference, y = Prediction)) +
    geom_tile(aes(fill = Percent), color = "white", linewidth = 0.6) +
    geom_text(aes(label = Label, color = LabelColor), size = 5) +
    scale_fill_gradientn(
      colours = c("white", "#6BAED6", "#08306B"),
      limits  = c(0, 100),
      oob     = scales::squish,
      name    = "% within\ntrue class"
    ) +
    scale_color_identity() +
    labs(
      title = title,
      x = "True label",
      y = "Predicted label"
    ) +
    coord_equal() +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(family = "Arial", color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
  
  ggsave(out_svg, p, width = 6.0, height = 4.8)
  
  invisible(tab)
}

plot_confusion_pct_true(
  fit_pls_POA_vs_BNST,
  title = "CV Confusion: POA Virgin vs BNST Virgin",
  out_svg = "FIG_POA_Virgin_vs_BNST_Virgin_confusion_pctTRUE.svg"
)

plot_confusion_pct_true(
  fit_pls_POA_Virgin_vs_Mom,
  title = "CV Confusion: POA Virgin vs POA Mom",
  out_svg = "FIG_POA_Virgin_vs_POA_Mom_confusion_pctTRUE.svg"
)

plot_confusion_pct_true(
  fit_pls_BNST_Virgin_vs_Mom,
  title = "CV Confusion: BNST Virgin vs BNST Mom",
  out_svg = "FIG_BNST_Virgin_vs_BNST_Mom_confusion_pctTRUE.svg"
)

cat("\nWrote 3 true-class-normalized confusion-matrix figures.\n")