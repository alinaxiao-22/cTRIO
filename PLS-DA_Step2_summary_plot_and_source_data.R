############################################################
# File: PLS-DA_Step2_summary_plot_and_source_data.R
# Role: Plot PLS-DA classifier performance and export source data
#
# Required objects in the R environment from Step 1:
#   - summary_tbl
#   - fit_pls_POA_vs_BNST
#   - fit_pls_POA_Virgin_vs_Mom
#   - fit_pls_BNST_Virgin_vs_Mom
#
# Outputs:
#   - PLS_DA_CV_AUC_summary_meanSD.svg
#   - PLS_DA_CV_AUC_SourceData.xlsx
############################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(grid)
  library(openxlsx)
})

plot_out  <- "PLS_DA_CV_AUC_summary_meanSD.svg"
excel_out <- "PLS_DA_CV_AUC_SourceData.xlsx"

required_objects <- c(
  "summary_tbl",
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

required_summary_cols <- c("Comparison", "P_value", "P_value_FDR")
missing_summary_cols <- setdiff(required_summary_cols, colnames(summary_tbl))

if (length(missing_summary_cols) > 0) {
  stop(
    "summary_tbl is missing required column(s): ",
    paste(missing_summary_cols, collapse = ", ")
  )
}

extract_resamples <- function(fit, comparison_key) {
  
  required_cols <- c("ROC", "Sens", "Spec", "Resample")
  missing_cols <- setdiff(required_cols, colnames(fit$resample))
  
  if (length(missing_cols) > 0) {
    stop(
      "fit$resample for ", comparison_key,
      " is missing required column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  fit$resample %>%
    dplyr::select(ROC, Sens, Spec, Resample) %>%
    dplyr::mutate(Comparison_key = comparison_key) %>%
    dplyr::select(Comparison_key, ROC, Sens, Spec, Resample)
}

resample_tbl <- bind_rows(
  extract_resamples(fit_pls_POA_vs_BNST, "POA_vs_BNST_Virgin"),
  extract_resamples(fit_pls_POA_Virgin_vs_Mom, "POA_Virgin_vs_Mom"),
  extract_resamples(fit_pls_BNST_Virgin_vs_Mom, "BNST_Virgin_vs_Mom")
)

cv_tbl <- resample_tbl %>%
  group_by(Comparison_key) %>%
  summarise(
    Mean_CV_ROC_AUC = mean(ROC, na.rm = TRUE),
    SD_CV_ROC_AUC   = sd(ROC, na.rm = TRUE),
    N_Resamples     = dplyr::n(),
    .groups = "drop"
  )

plot_df <- summary_tbl %>%
  mutate(
    Comparison_key = case_when(
      grepl("POA Virgin vs BNST Virgin", Comparison) ~ "POA_vs_BNST_Virgin",
      grepl("POA Virgin vs POA Mom", Comparison) ~ "POA_Virgin_vs_Mom",
      grepl("BNST Virgin vs BNST Mom", Comparison) ~ "BNST_Virgin_vs_Mom",
      TRUE ~ Comparison
    )
  ) %>%
  left_join(cv_tbl, by = "Comparison_key") %>%
  mutate(
    Comparison_short = case_when(
      Comparison_key == "POA_vs_BNST_Virgin" ~ "POA vs BNST\nVirgin",
      Comparison_key == "POA_Virgin_vs_Mom" ~ "POA\nVirgin vs Mom",
      Comparison_key == "BNST_Virgin_vs_Mom" ~ "BNST\nVirgin vs Mom",
      TRUE ~ Comparison
    ),
    Comparison_short = factor(
      Comparison_short,
      levels = c(
        "POA vs BNST\nVirgin",
        "POA\nVirgin vs Mom",
        "BNST\nVirgin vs Mom"
      )
    ),
    AUC_label = paste0("AUC = ", round(Mean_CV_ROC_AUC, 3)),
    p_label = paste0("p = ", signif(P_value, 2)),
    ymin = pmax(0, Mean_CV_ROC_AUC - SD_CV_ROC_AUC),
    ymax = pmin(1, Mean_CV_ROC_AUC + SD_CV_ROC_AUC)
  )

plot_df <- as.data.frame(plot_df)
print(plot_df)

p_auc <- ggplot(plot_df, aes(x = Comparison_short, y = Mean_CV_ROC_AUC)) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    linewidth = 0.5,
    color = "gray40"
  ) +
  annotate(
    "text",
    x = "POA vs BNST\nVirgin",
    y = 0.515,
    label = "chance",
    size = 3,
    family = "Arial",
    color = "gray40",
    hjust = 0
  ) +
  scale_x_discrete(drop = FALSE) +
  geom_errorbar(
    aes(ymin = ymin, ymax = ymax),
    width = 0.12,
    linewidth = 0.6,
    color = "black"
  ) +
  geom_point(
    size = 4.5,
    shape = 21,
    fill = "black",
    color = "black"
  ) +
  geom_text(
    aes(label = AUC_label),
    vjust = -0.9,
    size = 3.5,
    family = "Arial"
  ) +
  geom_text(
    aes(label = p_label),
    vjust = -2.4,
    size = 3.2,
    family = "Arial"
  ) +
  coord_cartesian(ylim = c(0, 1.05), clip = "off") +
  labs(
    x = NULL,
    y = "Cross-validated ROC AUC"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial", color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 12, color = "black"),
    axis.ticks.length = unit(-0.15, "cm"),
    axis.ticks = element_line(color = "black"),
    plot.margin = margin(15, 25, 10, 10)
  )

print(p_auc)

ggsave(
  filename = plot_out,
  plot = p_auc,
  width = 4.8,
  height = 3.6,
  device = "svg"
)

cat("\nSaved plot:\n", normalizePath(plot_out), "\n")

figure_summary <- plot_df %>%
  dplyr::select(
    Comparison,
    Comparison_key,
    Mean_CV_ROC_AUC,
    SD_CV_ROC_AUC,
    N_Resamples,
    P_value,
    P_value_FDR
  )

poa_bnst <- resample_tbl %>%
  filter(Comparison_key == "POA_vs_BNST_Virgin") %>%
  select(ROC, Sens, Spec, Resample)

poa_mom <- resample_tbl %>%
  filter(Comparison_key == "POA_Virgin_vs_Mom") %>%
  select(ROC, Sens, Spec, Resample)

bnst_mom <- resample_tbl %>%
  filter(Comparison_key == "BNST_Virgin_vs_Mom") %>%
  select(ROC, Sens, Spec, Resample)

wb <- createWorkbook()

addWorksheet(wb, "Figure_Summary")
writeData(wb, "Figure_Summary", figure_summary)

addWorksheet(wb, "POA_vs_BNST_Virgin")
writeData(wb, "POA_vs_BNST_Virgin", poa_bnst)

addWorksheet(wb, "POA_Virgin_vs_Mom")
writeData(wb, "POA_Virgin_vs_Mom", poa_mom)

addWorksheet(wb, "BNST_Virgin_vs_Mom")
writeData(wb, "BNST_Virgin_vs_Mom", bnst_mom)

saveWorkbook(
  wb,
  excel_out,
  overwrite = TRUE
)

cat("\nSaved source data workbook:\n", normalizePath(excel_out), "\n")