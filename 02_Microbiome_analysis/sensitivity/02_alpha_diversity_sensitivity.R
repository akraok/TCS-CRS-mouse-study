#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(car)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
# ============================================================
# 1. Settings
# ============================================================
input_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
metadata_file <- "../01_Microbiome_preprocessing/data/samplesheet.csv"
out_dir <- "Revision_Microbiome_QC/Alpha_Diversity_Sensitivity"
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
depths <- c(2000, 3000)
n_iterations <- 100
random_seed <- 20261221
set.seed(random_seed)
options(
  contrasts = c("contr.sum", "contr.poly")
)
group_levels <- c(
  "Non-Control",
  "Non-TCS",
  "CRS-Control",
  "CRS-TCS"
)
# ============================================================
# 2. Load ASV count matrix
# ============================================================
ps <- readRDS(input_file)
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
stopifnot(
  nrow(counts) == 32,
  ncol(counts) == 579,
  sum(counts) == 175082,
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts))
)
original_depth <- rowSums(counts)
stopifnot(
  min(original_depth) >= max(depths)
)
cat("Samples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
# ============================================================
# 3. Load metadata from samplesheet.csv
# ============================================================
metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
stopifnot(
  all(c("Name", "Group") %in% colnames(metadata))
)
metadata$Name <- trimws(metadata$Name)
metadata$Group <- trimws(metadata$Group)
stopifnot(
  !anyDuplicated(metadata$Name),
  all(rownames(counts) %in% metadata$Name)
)
metadata <- metadata[
  match(rownames(counts), metadata$Name),
  ,
  drop = FALSE
]
rownames(metadata) <- metadata$Name
stopifnot(
  identical(rownames(counts), metadata$Name),
  all(metadata$Group %in% group_levels)
)
metadata$Group <- factor(
  metadata$Group,
  levels = group_levels
)
metadata$CRS <- factor(
  ifelse(
    metadata$Group %in% c("CRS-Control", "CRS-TCS"),
    "CRS",
    "Non"
  ),
  levels = c("Non", "CRS")
)
metadata$TCS <- factor(
  ifelse(
    metadata$Group %in% c("Non-TCS", "CRS-TCS"),
    "TCS",
    "Control"
  ),
  levels = c("Control", "TCS")
)
stopifnot(
  all(table(metadata$Group) == 8)
)
print(table(metadata$CRS, metadata$TCS))
write.csv(
  metadata,
  file.path(out_dir, "Analysis_metadata.csv"),
  row.names = FALSE
)
# ============================================================
# 4. Function: calculate alpha diversity
# ============================================================
calculate_alpha <- function(mat) {
  # vegan::estimateR uses abundance counts
  richness <- vegan::estimateR(mat)
  result <- data.frame(
    Name = rownames(mat),
    Observed = rowSums(mat > 0),
    Shannon = vegan::diversity(
      mat,
      index = "shannon"
    ),
    Chao1 = as.numeric(
      richness["S.chao1", ]
    ),
    stringsAsFactors = FALSE
  )
  stopifnot(
    identical(result$Name, metadata$Name),
    all(is.finite(result$Observed)),
    all(is.finite(result$Shannon)),
    all(is.finite(result$Chao1))
  )
  result$Group <- metadata$Group
  result$CRS <- metadata$CRS
  result$TCS <- metadata$TCS
  result
}
# ============================================================
# 5. Function: Type III factorial ANOVA
# ============================================================
run_alpha_anova <- function(alpha_df) {
  indices <- c(
    "Shannon",
    "Chao1",
    "Observed"
  )
  effects <- c(
    "CRS",
    "TCS",
    "CRS:TCS"
  )
  results <- lapply(indices, function(index) {
    formula <- as.formula(
      paste(index, "~ CRS * TCS")
    )
    fit <- lm(
      formula,
      data = alpha_df
    )
    aov_table <- as.data.frame(
      car::Anova(
        fit,
        type = 3
      )
    )
    residual_ss <- sum(residuals(fit)^2)
    residual_df <- df.residual(fit)
    data.frame(
      Index = index,
      Effect = effects,
      SS = aov_table[effects, "Sum Sq"],
      DF = aov_table[effects, "Df"],
      Residual_DF = residual_df,
      F_value = aov_table[effects, "F value"],
      p_value = aov_table[effects, "Pr(>F)"],
      Partial_eta2 =
        aov_table[effects, "Sum Sq"] /
        (
          aov_table[effects, "Sum Sq"] +
            residual_ss
        ),
      stringsAsFactors = FALSE
    )
  })
  results <- bind_rows(results)
  # BH correction across Shannon and Chao1
  # separately for each factorial effect
  results$q_BH <- NA_real_
  for (effect in effects) {
    idx <- which(
      results$Effect == effect &
        results$Index %in% c("Shannon", "Chao1")
    )
    results$q_BH[idx] <- p.adjust(
      results$p_value[idx],
      method = "BH"
    )
  }
  # Observed ASVs are supplementary.
  # Their p-values are reported without BH correction.
  results
}
# ============================================================
# 6. Original non-rarefied data
# ============================================================
original_alpha <- calculate_alpha(counts)
original_stats <- run_alpha_anova(
  original_alpha
)
original_stats$Depth <- "Original"
original_stats$Iteration <- 0
write.csv(
  original_alpha,
  file.path(out_dir, "Original_alpha_diversity.csv"),
  row.names = FALSE
)
write.csv(
  original_stats,
  file.path(out_dir, "Original_alpha_ANOVA.csv"),
  row.names = FALSE
)
cat("\nOriginal non-rarefied analysis:\n")
print(
  original_stats,
  row.names = FALSE
)
# ============================================================
# 7. Repeated subsampling
# ============================================================
alpha_results <- vector(
  "list",
  length(depths) * n_iterations
)
anova_results <- vector(
  "list",
  length(depths) * n_iterations
)
counter <- 0
for (depth in depths) {
  cat("\nSubsampling depth:", depth, "\n")
  for (iteration in seq_len(n_iterations)) {
    counter <- counter + 1
    sub_counts <- vegan::rrarefy(
      counts,
      sample = depth
    )
    stopifnot(
      identical(dim(sub_counts), dim(counts)),
      identical(
        rownames(sub_counts),
        rownames(counts)
      ),
      all(rowSums(sub_counts) == depth),
      all(sub_counts <= counts)
    )
    alpha_df <- calculate_alpha(sub_counts)
    stats_df <- run_alpha_anova(alpha_df)
    alpha_df$Depth <- depth
    alpha_df$Iteration <- iteration
    stats_df$Depth <- depth
    stats_df$Iteration <- iteration
    alpha_results[[counter]] <- alpha_df
    anova_results[[counter]] <- stats_df
    if (iteration %% 10 == 0) {
      cat(
        "  Completed:",
        iteration,
        "/",
        n_iterations,
        "\n"
      )
    }
  }
}
alpha_all <- bind_rows(alpha_results)
anova_all <- bind_rows(anova_results)
stopifnot(
  nrow(alpha_all) ==
    length(depths) * n_iterations * nrow(counts),
  nrow(anova_all) ==
    length(depths) * n_iterations * 9
)
write.csv(
  alpha_all,
  file.path(out_dir, "Subsampled_alpha_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  anova_all,
  file.path(out_dir, "Subsampled_ANOVA_all_iterations.csv"),
  row.names = FALSE
)
# ============================================================
# 8. Summary of alpha diversity estimates
# ============================================================
alpha_summary <- alpha_all %>%
  pivot_longer(
    cols = c(Observed, Shannon, Chao1),
    names_to = "Index",
    values_to = "Value"
  ) %>%
  group_by(Depth, Name, Group, Index) %>%
  summarise(
    N_iterations = n(),
    Mean = mean(Value),
    SD = sd(Value),
    Median = median(Value),
    Q025 = quantile(Value, 0.025),
    Q975 = quantile(Value, 0.975),
    Min = min(Value),
    Max = max(Value),
    .groups = "drop"
  )
original_long <- original_alpha %>%
  select(
    Name,
    Observed,
    Shannon,
    Chao1
  ) %>%
  pivot_longer(
    cols = c(Observed, Shannon, Chao1),
    names_to = "Index",
    values_to = "Original_value"
  )
alpha_summary <- alpha_summary %>%
  left_join(
    original_long,
    by = c("Name", "Index")
  ) %>%
  mutate(
    Difference = Mean - Original_value,
    Retention_percent = 100 * Mean / Original_value
  )
write.csv(
  alpha_summary,
  file.path(out_dir, "Alpha_summary_by_sample.csv"),
  row.names = FALSE
)
alpha_overall <- alpha_summary %>%
  group_by(Depth, Index) %>%
  summarise(
    N_samples = n(),
    Original_mean = mean(Original_value),
    Subsampled_mean = mean(Mean),
    Mean_difference = mean(Difference),
    Median_difference = median(Difference),
    Mean_retention_percent = mean(Retention_percent),
    Min_retention_percent = min(Retention_percent),
    Max_retention_percent = max(Retention_percent),
    .groups = "drop"
  )
write.csv(
  alpha_overall,
  file.path(out_dir, "Alpha_overall_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 9. Summary of statistical sensitivity
# ============================================================
safe_median <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  median(x, na.rm = TRUE)
}
safe_min <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  min(x, na.rm = TRUE)
}
safe_max <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  max(x, na.rm = TRUE)
}
safe_quantile <- function(x, prob) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  as.numeric(
    quantile(x, prob, na.rm = TRUE)
  )
}
significant_percent <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  100 * mean(x < 0.05, na.rm = TRUE)
}
anova_summary <- anova_all %>%
  group_by(Depth, Index, Effect) %>%
  summarise(
    N_iterations = n(),
    F_median = median(F_value),
    F_min = min(F_value),
    F_max = max(F_value),
    p_median = median(p_value),
    p_min = min(p_value),
    p_max = max(p_value),
    p_Q025 = quantile(p_value, 0.025),
    p_Q975 = quantile(p_value, 0.975),
    q_median = safe_median(q_BH),
    q_min = safe_min(q_BH),
    q_max = safe_max(q_BH),
    q_Q025 = safe_quantile(q_BH, 0.025),
    q_Q975 = safe_quantile(q_BH, 0.975),
    Percent_p_lt_005 =
      significant_percent(p_value),
    Percent_q_lt_005 =
      significant_percent(q_BH),
    Partial_eta2_median = median(Partial_eta2),
    Partial_eta2_min = min(Partial_eta2),
    Partial_eta2_max = max(Partial_eta2),
    .groups = "drop"
  )
# Add original analysis results
original_reference <- original_stats %>%
  select(
    Index,
    Effect,
    Original_F = F_value,
    Original_p = p_value,
    Original_q = q_BH,
    Original_partial_eta2 = Partial_eta2
  )
anova_summary <- anova_summary %>%
  left_join(
    original_reference,
    by = c("Index", "Effect")
  ) %>%
  mutate(
    Percent_same_q_conclusion = case_when(
      is.na(Original_q) ~ NA_real_,
      Original_q < 0.05 ~ Percent_q_lt_005,
      TRUE ~ 100 - Percent_q_lt_005
    ),
    Percent_same_p_conclusion = ifelse(
      Original_p < 0.05,
      Percent_p_lt_005,
      100 - Percent_p_lt_005
    )
  )
write.csv(
  anova_summary,
  file.path(out_dir, "Alpha_ANOVA_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 10. Supplementary summary table
# ============================================================
supplementary_table <- anova_summary %>%
  filter(
    Index %in% c("Shannon", "Chao1")
  ) %>%
  select(
    Index,
    Effect,
    Depth,
    N_iterations,
    Original_F,
    Original_p,
    Original_q,
    Original_partial_eta2,
    F_median,
    p_median,
    q_median,
    q_min,
    q_max,
    q_Q025,
    q_Q975,
    Partial_eta2_median,
    Percent_q_lt_005,
    Percent_same_q_conclusion
  ) %>%
  arrange(
    Index,
    Effect,
    Depth
  )
write.csv(
  supplementary_table,
  file.path(
    out_dir,
    "Supplementary_Alpha_Diversity_Sensitivity.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 11. Plot distribution of BH-adjusted p-values
# ============================================================
plot_data <- anova_all %>%
  filter(
    Index %in% c("Shannon", "Chao1")
  ) %>%
  mutate(
    Depth = factor(
      Depth,
      levels = depths,
      labels = c("2,000 reads", "3,000 reads")
    ),
    Index = factor(
      Index,
      levels = c("Shannon", "Chao1")
    ),
    Effect = factor(
      Effect,
      levels = c("CRS", "TCS", "CRS:TCS"),
      labels = c(
        "CRS main effect",
        "TCS main effect",
        "CRS × TCS interaction"
      )
    )
  )
original_plot_data <- original_stats %>%
  filter(
    Index %in% c("Shannon", "Chao1")
  ) %>%
  mutate(
    Index = factor(
      Index,
      levels = c("Shannon", "Chao1")
    ),
    Effect = factor(
      Effect,
      levels = c("CRS", "TCS", "CRS:TCS"),
      labels = c(
        "CRS main effect",
        "TCS main effect",
        "CRS × TCS interaction"
      )
    )
  )
p_q <- ggplot(
  plot_data,
  aes(
    x = Depth,
    y = q_BH,
    fill = Depth
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.size = 0.8,
    alpha = 0.8
  ) +
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    color = "red"
  ) +
  geom_hline(
    data = original_plot_data,
    aes(yintercept = q_BH),
    inherit.aes = FALSE,
    linetype = "dotted",
    linewidth = 0.6
  ) +
  facet_grid(
    Index ~ Effect
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = "BH-adjusted p-value"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(
    out_dir,
    "Alpha_sensitivity_q_values.pdf"
  ),
  p_q,
  width = 10,
  height = 6
)
ggsave(
  file.path(
    out_dir,
    "Alpha_sensitivity_q_values.png"
  ),
  p_q,
  width = 10,
  height = 6,
  dpi = 600
)
# ============================================================
# 12. Plot effect size distributions
# ============================================================
p_eta <- ggplot(
  plot_data,
  aes(
    x = Depth,
    y = Partial_eta2,
    fill = Depth
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.size = 0.8,
    alpha = 0.8
  ) +
  geom_hline(
    data = original_plot_data,
    aes(yintercept = Partial_eta2),
    inherit.aes = FALSE,
    linetype = "dotted",
    linewidth = 0.6
  ) +
  facet_grid(
    Index ~ Effect
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = expression("Partial " * eta^2)
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(
    out_dir,
    "Alpha_sensitivity_effect_sizes.pdf"
  ),
  p_eta,
  width = 10,
  height = 6
)
ggsave(
  file.path(
    out_dir,
    "Alpha_sensitivity_effect_sizes.png"
  ),
  p_eta,
  width = 10,
  height = 6,
  dpi = 600
)
# ============================================================
# 13. Save analysis settings
# ============================================================
settings <- data.frame(
  Parameter = c(
    "Input_file",
    "Metadata_file",
    "N_samples",
    "N_ASVs",
    "Original_total_reads",
    "Original_min_depth",
    "Original_max_depth",
    "Subsampling_depths",
    "N_iterations_per_depth",
    "Random_seed",
    "RNG_kind",
    "Subsampling_function",
    "Replacement",
    "Primary_alpha_indices",
    "Supplementary_alpha_index",
    "Statistical_model",
    "ANOVA_type",
    "Multiple_testing_correction",
    "Correction_family",
    "Effect_size",
    "Abundance_filtering",
    "Prevalence_filtering",
    "Sample_exclusion",
    "R_version",
    "phyloseq_version",
    "vegan_version",
    "car_version"
  ),
  Value = c(
    input_file,
    metadata_file,
    nrow(counts),
    ncol(counts),
    sum(counts),
    min(original_depth),
    max(original_depth),
    paste(depths, collapse = ", "),
    n_iterations,
    random_seed,
    paste(RNGkind(), collapse = ", "),
    "vegan::rrarefy",
    "FALSE",
    "Shannon, Chao1",
    "Observed ASVs",
    "Index ~ CRS * TCS",
    "Type III",
    "Benjamini-Hochberg",
    "Shannon and Chao1 within each effect",
    "Partial eta-squared",
    "None",
    "None",
    "None",
    R.version.string,
    as.character(packageVersion("phyloseq")),
    as.character(packageVersion("vegan")),
    as.character(packageVersion("car"))
  )
)
write.csv(
  settings,
  file.path(
    out_dir,
    "Alpha_sensitivity_settings.csv"
  ),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(
    out_dir,
    "Alpha_sensitivity_sessionInfo.txt"
  )
)
# ============================================================
# 14. Final report
# ============================================================
cat("\n========================================\n")
cat("Original alpha diversity ANOVA\n")
cat("========================================\n")
print(
  original_stats,
  row.names = FALSE
)
cat("\n========================================\n")
cat("Alpha diversity retention summary\n")
cat("========================================\n")
print(
  as.data.frame(alpha_overall),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Statistical sensitivity summary\n")
cat("========================================\n")
print(
  supplementary_table %>%
    select(
      Index,
      Effect,
      Depth,
      Original_q,
      q_median,
      q_min,
      q_max,
      Percent_q_lt_005,
      Percent_same_q_conclusion
    ) %>%
    as.data.frame(),
  row.names = FALSE
)
cat("\nAll validation checks passed.\n")
cat("Output directory:", out_dir, "\n")
cat("Analysis completed successfully.\n")
# Singleton and doubleton counts
singleton_doubleton <- data.frame(
  Name = rownames(counts),
  Observed = rowSums(counts > 0),
  Singletons = rowSums(counts == 1),
  Doubletons = rowSums(counts == 2)
)
print(
  singleton_doubleton,
  row.names = FALSE
)
cat(
  "\nTotal within-sample singletons:",
  sum(singleton_doubleton$Singletons),
  "\n"
)
cat(
  "Total within-sample doubletons:",
  sum(singleton_doubleton$Doubletons),
  "\n"
)
cat(
  "Chao1 and Observed identical:",
  isTRUE(
    all.equal(
      original_alpha$Chao1,
      original_alpha$Observed
    )
  ),
  "\n"
)
