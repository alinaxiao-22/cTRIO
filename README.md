# PLS-DA analysis

## Contents

### Core current scripts

1. **PLS-DA_Step1_permutation_test.R**  
   Runs the three PLS-DA models and performs the hybrid permutation test.  
   Uses fixed CV folds reused across observed and permuted analyses, while re-tuning `ncomp` within each permutation.

2. **PLS-DA_Step2_summary_plot_and_source_data.R**  
   Generates the ROC AUC summary plot and exports figure source data.  
   Reports classifier performance as mean ± SD of `fit$resample$ROC`.

3. **PLS-DA_Step3_confusion_matrix.R**  
   Generates true-class-normalized CV confusion matrices.

4. **PLS-DA_Step4_VIP.R**  
   Extracts VIP scores and generates top-20 VIP plots for each comparison.

---

## Input data

The workflow assumes an input CSV named **`cTRIO.csv`** with at least:

- `Group`
- `Replicate`
- `Condition`
- `BrainRegion`
- `FractionInput`

---

## Shared preprocessing

Step 1 performs the preprocessing:

1. Average duplicated values of `FractionInput` within  
   `(Group, Replicate, Condition, BrainRegion)`.
2. For each binary comparison, keep only brain regions present in both classes.
3. Pivot to a wide replicate-by-region matrix.
4. Drop rows with missing values after pivoting.

The retained feature set can differ across comparisons.

---

## Binary comparisons

1. **POA Virgin vs BNST Virgin**
2. **POA Virgin vs POA Mom**
3. **BNST Virgin vs BNST Mom**

---

## Current workflow

### Step 1
Run **PLS-DA_Step1_permutation_test.R**

Produces:
- `summary_tbl` in the R environment
- fitted model objects:
  - `fit_pls_POA_vs_BNST`
  - `fit_pls_POA_Virgin_vs_Mom`
  - `fit_pls_BNST_Virgin_vs_Mom`
- `PLS_kfoldCV_permutation_summary_all3_hybrid.csv`
- one permutation-value CSV per comparison
- one permutation-histogram SVG per comparison

### Step 2
Run **PLS-DA_Step2_summary_plot_and_source_data.R** in the same R session.

Produces:
- `PLS_DA_CV_AUC_summary_meanSD.svg`
- `PLS_DA_CV_AUC_SourceData.xlsx`

### Step 3
Run **PLS-DA_Step3_confusion_matrix.R** in the same R session.

Produces:
- true-class-normalized confusion matrix SVGs

### Step 4
Run **PLS-DA_Step4_VIP.R** in the same R session.

Produces:
- `PLS_DA_VIP_scores_all3.csv`
- top-20 VIP SVG plots

---

## Notes on ROC AUC reporting

Step 1 performs the permutation test and reports permutation-test statistics.

The manuscript-facing ROC AUC summary is generated in Step 2:
- dot = mean of `fit$resample$ROC`
- error bar = SD of `fit$resample$ROC`
- p-value = permutation p-value from Step 1

This keeps permutation inference separate from figure-level performance reporting.