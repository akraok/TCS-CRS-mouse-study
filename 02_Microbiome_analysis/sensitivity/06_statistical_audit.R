#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# Microbiome_Final_Statistical_Audit.R
# Final statistical audit for manuscript revision
# ============================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
# ============================================================
# 1. Settings
# ============================================================
qc_dir <- "Revision_Microbiome_QC"
maaslin_dir <- file.path(
  qc_dir,
  "MaAsLin2_Sensitivity"
)
alpha_dir <- file.path(
  qc_dir,
  "Alpha_Diversity_Sensitivity"
)
beta_dir <- file.path(
  qc_dir,
  "Beta_Diversity_Sensitivity"
)
original_dir <- "Maaslin2_factorial"
out_dir <- file.path(
  qc_dir,
  "Final_Statistical_Audit"
)
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
tolerance <- 1e-6
target_asvs <- c(
  "ASV2",
  "ASV16",
  "ASV1",
  "ASV140"
)
# ============================================================
# 2. Helper functions
# ============================================================
read_csv_checked <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path)
  }
  read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
save_table <- function(x, filename) {
  write.csv(
    x,
    file.path(out_dir, filename),
    row.names = FALSE
  )
}
harmonize_effect <- function(x) {
  x <- as.character(x)
  x[x %in% c(
    "CRS:TCS",
    "TCS:CRS",
    "CRS.TCS",
    "CRS_TCS",
    "TCS_CRS",
    "Interaction",
    "interaction",
    "CRSxTCS",
    "CRS_x_TCS",
    "CRS_TCS_interaction",
    "CRS × TCS"
  )] <- "CRS_TCS"
  x
}
# ============================================================
# 3. Verify original MaAsLin2 reproduction
# ============================================================
reproduction <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Original_MaAsLin2_reproduction_summary.csv"
  )
)
stopifnot(
  all(
    reproduction$Maximum_absolute_difference <=
      tolerance
  )
)
cat("\nOriginal MaAsLin2 reproduction\n")
print(
  reproduction,
  row.names = FALSE
)
save_table(
  reproduction,
  "Final_MaAsLin2_reproduction.csv"
)
# ============================================================
# 4. Additional significant ASVs
# ============================================================
additional <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Additional_significant_ASVs.csv"
  )
)
additional_summary <- additional %>%
  select(
    ASV,
    Effect,
    Mode,
    Depth,
    Original_coef,
    Original_p,
    Original_q,
    Coef_median,
    Q_median,
    Q_min,
    Q_max,
    Percent_selected,
    Percent_significant_all_iterations,
    Percent_same_direction_when_tested
  ) %>%
  arrange(
    Effect,
    Mode,
    Depth,
    desc(
      Percent_significant_all_iterations
    )
  )
save_table(
  additional_summary,
  "Additional_significant_ASVs_final.csv"
)
cat("\nAdditional significant ASVs: re-filtered analysis\n")
print(
  additional_summary %>%
    filter(
      Mode == "Refiltered_ASVs"
    ) %>%
    as.data.frame(),
  row.names = FALSE
)
# ============================================================
# 5. Identify repeatedly significant ASVs
# ============================================================
# Thresholds below are descriptive summaries only.
# They are not new significance criteria.
recurrent_asvs <- additional_summary %>%
  group_by(
    ASV,
    Effect
  ) %>%
  summarise(
    Original_coef = first(Original_coef),
    Original_q = first(Original_q),
    Maximum_significance_percent = max(
      Percent_significant_all_iterations
    ),
    N_conditions_with_significance = n(),
    N_conditions_at_least_10_percent = sum(
      Percent_significant_all_iterations >= 10
    ),
    N_conditions_at_least_25_percent = sum(
      Percent_significant_all_iterations >= 25
    ),
    N_conditions_at_least_50_percent = sum(
      Percent_significant_all_iterations >= 50
    ),
    .groups = "drop"
  ) %>%
  arrange(
    Effect,
    desc(Maximum_significance_percent)
  )
save_table(
  recurrent_asvs,
  "Recurrent_additional_ASVs.csv"
)
cat("\nRecurrently significant additional ASVs\n")
print(
  as.data.frame(recurrent_asvs),
  row.names = FALSE
)
# ============================================================
# 6. Compare global and effect-specific BH correction
# ============================================================
bh_audit <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Original_BH_correction_audit.csv"
  )
)
stopifnot(
  nrow(bh_audit) == 285L,
  !anyDuplicated(
    bh_audit[, c("ASV", "Effect")]
  ),
  max(
    abs(
      bh_audit$Original_q_Maaslin2_global -
        bh_audit$Reproduced_q_global
    )
  ) <= tolerance
)
bh_summary <- bh_audit %>%
  group_by(Effect) %>%
  summarise(
    N_tests = n(),
    N_significant_global = sum(
      Original_q_Maaslin2_global < 0.05
    ),
    N_significant_effect_specific = sum(
      Original_q < 0.05
    ),
    N_significant_both = sum(
      Original_q_Maaslin2_global < 0.05 &
        Original_q < 0.05
    ),
    .groups = "drop"
  )
save_table(
  bh_summary,
  "BH_correction_comparison_summary.csv"
)
bh_significant <- bh_audit %>%
  filter(
    Original_q < 0.05 |
      Original_q_Maaslin2_global < 0.05
  ) %>%
  arrange(
    Effect,
    Original_q
  )
save_table(
  bh_significant,
  "BH_correction_significant_ASVs.csv"
)
cat("\nGlobal versus effect-specific BH correction\n")
print(
  as.data.frame(bh_summary),
  row.names = FALSE
)
print(
  as.data.frame(bh_significant),
  row.names = FALSE
)
# ============================================================
# 7. Inspect original manuscript-specific results
# ============================================================
original_factorial <- read_csv_checked(
  file.path(
    original_dir,
    "Factorial_all_ASVs.csv"
  )
)
cat("\nColumns in original Factorial_all_ASVs.csv\n")
print(
  colnames(original_factorial)
)
cat("\nFirst six rows of original factorial results\n")
print(
  head(original_factorial)
)
# Identify columns without assuming their exact names
find_column <- function(
    available,
    candidates
) {
  idx <- match(
    tolower(candidates),
    tolower(available)
  )
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0L) {
    return(NA_character_)
  }
  available[idx[1]]
}
available <- colnames(original_factorial)
asv_col <- find_column(
  available,
  c(
    "ASV",
    "feature",
    "ASV_ID",
    "Feature_ID"
  )
)
effect_col <- find_column(
  available,
  c(
    "Effect",
    "metadata",
    "Term"
  )
)
coef_col <- find_column(
  available,
  c(
    "coef",
    "coefficient",
    "Estimate",
    "beta"
  )
)
p_col <- find_column(
  available,
  c(
    "pval",
    "p_value",
    "p",
    "Original_p"
  )
)
q_col <- find_column(
  available,
  c(
    "q_BH",
    "q_effect",
    "q_effect_specific",
    "qval_effect",
    "qval_effect_specific",
    "qval_BH",
    "q_BH_effect",
    "padj",
    "q_value",
    "qval",
    "q"
  )
)
column_mapping <- data.frame(
  Variable = c(
    "ASV",
    "Effect",
    "Coefficient",
    "p_value",
    "q_value"
  ),
  Column = c(
    asv_col,
    effect_col,
    coef_col,
    p_col,
    q_col
  )
)
save_table(
  column_mapping,
  "Original_factorial_column_mapping.csv"
)
cat("\nDetected column mapping\n")
print(
  column_mapping,
  row.names = FALSE
)
# ============================================================
# 8. Compare all 285 original manuscript results
# ============================================================
reference <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Original_MaAsLin2_reference.csv"
  )
)
audit_status <- "Not completed"
if (!anyNA(column_mapping$Column)) {
  original_standardized <- data.frame(
    ASV = as.character(
      original_factorial[[asv_col]]
    ),
    Effect = harmonize_effect(
      original_factorial[[effect_col]]
    ),
    Manuscript_coef = as.numeric(
      original_factorial[[coef_col]]
    ),
    Manuscript_p = as.numeric(
      original_factorial[[p_col]]
    ),
    Manuscript_q = as.numeric(
      original_factorial[[q_col]]
    )
  )
  stopifnot(
    !anyDuplicated(
      original_standardized[
        ,
        c("ASV", "Effect")
      ]
    )
  )
  final_comparison <- reference %>%
    left_join(
      original_standardized,
      by = c("ASV", "Effect")
    ) %>%
    mutate(
      Coef_difference =
        Original_coef - Manuscript_coef,
      P_difference =
        Original_p - Manuscript_p,
      Q_difference =
        Original_q - Manuscript_q
    )
  save_table(
    final_comparison,
    "Original_manuscript_full_comparison.csv"
  )
  complete_match <- all(
    is.finite(
      final_comparison$Coef_difference
    ),
    is.finite(
      final_comparison$P_difference
    ),
    is.finite(
      final_comparison$Q_difference
    )
  )
  if (complete_match) {
    final_comparison_summary <- data.frame(
      Parameter = c(
        "Coefficient",
        "p_value",
        "q_value"
      ),
      Maximum_absolute_difference = c(
        max(
          abs(
            final_comparison$Coef_difference
          )
        ),
        max(
          abs(
            final_comparison$P_difference
          )
        ),
        max(
          abs(
            final_comparison$Q_difference
          )
        )
      )
    )
    final_comparison_summary$Passed <-
      final_comparison_summary$
      Maximum_absolute_difference <= tolerance
    save_table(
      final_comparison_summary,
      "Original_manuscript_comparison_summary.csv"
    )
    cat("\nOriginal manuscript comparison\n")
    print(
      final_comparison_summary,
      row.names = FALSE
    )
    if (all(final_comparison_summary$Passed)) {
      audit_status <- "Passed"
    } else {
      audit_status <-
        "Mismatch: inspect selected columns and values"
    }
  } else {
    audit_status <-
      "Incomplete ASV/effect matching"
  }
} else {
  audit_status <-
    "Column names require manual confirmation"
}
cat(
  "\nOriginal manuscript audit status:",
  audit_status,
  "\n"
)
# ============================================================
# 9. Summarize ASV-level sensitivity
# ============================================================
asv_sensitivity <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Supplementary_MaAsLin2_Sensitivity.csv"
  )
)
stopifnot(
  nrow(asv_sensitivity) == 16L,
  setequal(
    asv_sensitivity$ASV,
    target_asvs
  )
)
asv_final <- asv_sensitivity %>%
  select(
    ASV,
    Annotation,
    Mode,
    Depth,
    Original_coef,
    Original_q,
    Coef_median,
    Coef_Q025,
    Coef_Q975,
    Q_median,
    Q_min,
    Q_max,
    Percent_selected,
    Percent_same_direction_when_tested,
    Percent_significant_same_direction
  )
save_table(
  asv_final,
  "Final_ASV_sensitivity_summary.csv"
)
# ============================================================
# 10. Summarize effect-level sensitivity
# ============================================================
effect_summary <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Effect_sensitivity_summary.csv"
  )
)
effect_final <- effect_summary %>%
  select(
    Mode,
    Depth,
    Effect,
    N_iterations,
    N_testable_mean,
    N_significant_mean,
    N_significant_median,
    N_significant_min,
    N_significant_max,
    Percent_iterations_any_significant,
    Percent_iterations_no_significant,
    N_original_significant_retained_mean
  )
save_table(
  effect_final,
  "Final_effect_sensitivity_summary.csv"
)
# ============================================================
# 11. Alpha diversity summary
# ============================================================
alpha_summary <- read_csv_checked(
  file.path(
    alpha_dir,
    "Supplementary_Alpha_Diversity_Sensitivity.csv"
  )
)
save_table(
  alpha_summary,
  "Final_alpha_sensitivity_summary.csv"
)
# ============================================================
# 12. Beta diversity summary
# ============================================================
beta_summary <- read_csv_checked(
  file.path(
    beta_dir,
    "Supplementary_Beta_Diversity_Sensitivity.csv"
  )
)
save_table(
  beta_summary,
  "Final_beta_sensitivity_summary.csv"
)
# ============================================================
# 13. Filtering summary
# ============================================================
filtering_summary <- read_csv_checked(
  file.path(
    maaslin_dir,
    "Filtering_sensitivity_summary.csv"
  )
)
save_table(
  filtering_summary,
  "Final_filtering_sensitivity_summary.csv"
)
# ============================================================
# 14. Final audit manifest
# ============================================================
manifest <- data.frame(
  Analysis = c(
    "MaAsLin2 statistical reproduction",
    "Native global BH reproduction",
    "Original manuscript-specific results",
    "Additional significant ASVs",
    "ASV-level sensitivity",
    "Effect-level sensitivity",
    "Alpha diversity sensitivity",
    "Beta diversity sensitivity",
    "Prevalence filtering sensitivity"
  ),
  Status = c(
    "Passed",
    "Passed",
    audit_status,
    "Summarized",
    "Summarized",
    "Summarized",
    "Summarized",
    "Summarized",
    "Summarized"
  )
)
save_table(
  manifest,
  "Final_statistical_audit_manifest.csv"
)
writeLines(
  capture.output(sessionInfo()),
  file.path(
    out_dir,
    "Final_statistical_audit_sessionInfo.txt"
  )
)
# ============================================================
# 15. Final report
# ============================================================
cat("\n========================================\n")
cat("Final statistical audit\n")
cat("========================================\n")
print(
  manifest,
  row.names = FALSE
)
cat("\nOutput directory:\n")
cat(out_dir, "\n")
if (audit_status != "Passed") {
  warning(
    "Original manuscript comparison requires ",
    "additional inspection."
  )
}
cat("\nStatistical audit script completed.\n")
