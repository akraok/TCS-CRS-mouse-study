#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# Microbiome_Beta_Diversity_Sensitivity.R
#
# Sequencing-depth sensitivity analysis of beta diversity
#
# Triclosan x CRS study
# ============================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(permute)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
# ============================================================
# 1. Settings
# ============================================================
input_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
metadata_file <- "../01_Microbiome_preprocessing/data/samplesheet.csv"
subsampling_dir <- file.path(
  "Revision_Microbiome_QC",
  "Subsampling"
)
out_dir <- file.path(
  "Revision_Microbiome_QC",
  "Beta_Diversity_Sensitivity"
)
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
depths <- c(2000L, 3000L)
n_iterations <- 100L
n_permutations <- 9999L
permutation_seed <- 20261222L
group_levels <- c(
  "Non-Control",
  "Non-TCS",
  "CRS-Control",
  "CRS-TCS"
)
group_colors <- c(
  "Non-Control" = "#C7C7C7",
  "Non-TCS"     = "#666666",
  "CRS-Control" = "#8ECAE6",
  "CRS-TCS"     = "#21618C"
)
# ============================================================
# 2. Load original ASV count table
# ============================================================
ps <- readRDS(input_file)
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
stopifnot(
  nrow(counts) == 32L,
  ncol(counts) == 579L,
  sum(counts) == 175082,
  !anyNA(counts),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  all(rowSums(counts) > 0)
)
original_depth <- rowSums(counts)
stopifnot(
  min(original_depth) == 3376,
  max(original_depth) == 7832
)
cat("\nOriginal ASV count table\n")
cat("----------------------------------------\n")
cat("Samples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
cat("Minimum depth:", min(original_depth), "\n")
cat("Maximum depth:", max(original_depth), "\n")
# ============================================================
# 3. Load metadata from samplesheet.csv
# ============================================================
metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
stopifnot(
  all(c("Name", "Group") %in% colnames(metadata)),
  !anyNA(metadata$Name),
  !anyNA(metadata$Group),
  !anyDuplicated(metadata$Name),
  setequal(metadata$Name, rownames(counts))
)
rownames(metadata) <- metadata$Name
metadata <- metadata[
  rownames(counts),
  ,
  drop = FALSE
]
metadata$Group <- factor(
  metadata$Group,
  levels = group_levels
)
metadata$CRS <- factor(
  ifelse(
    metadata$Group %in% c(
      "CRS-Control",
      "CRS-TCS"
    ),
    "CRS",
    "Non"
  ),
  levels = c("Non", "CRS")
)
metadata$TCS <- factor(
  ifelse(
    metadata$Group %in% c(
      "Non-TCS",
      "CRS-TCS"
    ),
    "TCS",
    "Control"
  ),
  levels = c("Control", "TCS")
)
stopifnot(
  identical(rownames(metadata), rownames(counts)),
  !anyNA(metadata$Group),
  all(table(metadata$Group) == 8L)
)
# Validate expected sample-group assignments
expected_groups <- setNames(
  rep(group_levels, each = 8L),
  sprintf("TC%02d", seq_len(32L))
)
stopifnot(
  all(
    as.character(metadata$Group) ==
      unname(expected_groups[metadata$Name])
  )
)
cat("\nExperimental groups\n")
print(table(metadata$Group))
cat("\nFactorial design\n")
print(table(metadata$CRS, metadata$TCS))
write.csv(
  metadata,
  file.path(out_dir, "Analysis_metadata.csv"),
  row.names = FALSE
)
# ============================================================
# 4. Generate a common permutation matrix
# ============================================================
set.seed(permutation_seed)
permutation_control <- permute::how(
  within = permute::Within(type = "free"),
  nperm = n_permutations
)
permutation_matrix <- permute::shuffleSet(
  n = nrow(counts),
  nset = n_permutations,
  control = permutation_control
)
stopifnot(
  nrow(permutation_matrix) == n_permutations,
  ncol(permutation_matrix) == nrow(counts)
)
saveRDS(
  list(
    permutations = permutation_matrix,
    sample_names = rownames(counts),
    seed = permutation_seed
  ),
  file.path(out_dir, "Permutation_matrix.rds")
)
cat(
  "\nPermutation matrix:",
  nrow(permutation_matrix),
  "x",
  ncol(permutation_matrix),
  "\n"
)
# ============================================================
# 5. Function: extract PERMANOVA results
# ============================================================
extract_permanova <- function(
    fit,
    effects,
    model_name
) {
  tab <- as.data.frame(fit)
  stopifnot(
    all(effects %in% rownames(tab))
  )
  result <- data.frame(
    Analysis = model_name,
    Effect = effects,
    DF = tab[effects, "Df"],
    Residual_DF = tab["Residual", "Df"],
    SumOfSqs = tab[effects, "SumOfSqs"],
    R2 = tab[effects, "R2"],
    F_value = tab[effects, "F"],
    p_value = tab[effects, "Pr(>F)"],
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL
  result
}
# ============================================================
# 6. Function: beta diversity analysis
# ============================================================
run_beta_analysis <- function(mat) {
  stopifnot(
    identical(rownames(mat), rownames(metadata)),
    identical(colnames(mat), colnames(counts)),
    all(rowSums(mat) > 0),
    all(is.finite(mat)),
    all(mat >= 0)
  )
  # ----------------------------------------------------------
  # 6-1. Bray-Curtis dissimilarity
  # ----------------------------------------------------------
  bray <- vegan::vegdist(
    mat,
    method = "bray"
  )
  stopifnot(
    identical(
      attr(bray, "Labels"),
      rownames(metadata)
    ),
    all(is.finite(as.numeric(bray)))
  )
  # ----------------------------------------------------------
  # 6-2. Four-group PERMANOVA
  # ----------------------------------------------------------
  fit_group <- vegan::adonis2(
    bray ~ Group,
    data = metadata,
    permutations = permutation_matrix,
    by = NULL
  )
  result_group <- extract_permanova(
    fit = fit_group,
    effects = "Model",
    model_name = "PERMANOVA_4groups"
  )
  result_group$Effect <- "Group"
  # ----------------------------------------------------------
  # 6-3. Factorial PERMANOVA: CRS first
  # ----------------------------------------------------------
  fit_factorial_CRS_first <- vegan::adonis2(
    bray ~ CRS * TCS,
    data = metadata,
    permutations = permutation_matrix,
    by = "terms"
  )
  result_CRS_first <- extract_permanova(
    fit = fit_factorial_CRS_first,
    effects = c(
      "CRS",
      "TCS",
      "CRS:TCS"
    ),
    model_name = "PERMANOVA_CRS_first"
  )
  # ----------------------------------------------------------
  # 6-4. Factorial PERMANOVA: TCS first
  # ----------------------------------------------------------
  fit_factorial_TCS_first <- vegan::adonis2(
    bray ~ TCS * CRS,
    data = metadata,
    permutations = permutation_matrix,
    by = "terms"
  )
  result_TCS_first <- extract_permanova(
    fit = fit_factorial_TCS_first,
    effects = c(
      "TCS",
      "CRS",
      "TCS:CRS"
    ),
    model_name = "PERMANOVA_TCS_first"
  )
  result_TCS_first$Effect[
    result_TCS_first$Effect == "TCS:CRS"
  ] <- "CRS:TCS"
  # ----------------------------------------------------------
  # 6-5. PERMDISP: four experimental groups
  # ----------------------------------------------------------
  dispersion <- vegan::betadisper(
    bray,
    group = metadata$Group,
    type = "median",
    bias.adjust = FALSE
  )
  dispersion_test <- vegan::permutest(
    dispersion,
    permutations = permutation_matrix,
    pairwise = FALSE
  )
  dispersion_table <- as.data.frame(
    dispersion_test$tab
  )
  result_dispersion <- data.frame(
    Analysis = "PERMDISP_4groups",
    Effect = "Group",
    DF = dispersion_table[1, "Df"],
    Residual_DF = dispersion_table[2, "Df"],
    SumOfSqs = dispersion_table[1, "Sum Sq"],
    R2 = NA_real_,
    F_value = dispersion_table[1, "F"],
    p_value = dispersion_table[1, "Pr(>F)"],
    stringsAsFactors = FALSE
  )
  # ----------------------------------------------------------
  # 6-6. Group-level dispersion estimates
  # ----------------------------------------------------------
  dispersion_df <- data.frame(
    Name = rownames(metadata),
    Group = metadata$Group,
    Distance_to_median = as.numeric(
      dispersion$distances
    )
  )
  dispersion_summary <- dispersion_df %>%
    group_by(Group) %>%
    summarise(
      N_samples = n(),
      Mean_distance = mean(Distance_to_median),
      SD_distance = sd(Distance_to_median),
      Median_distance = median(Distance_to_median),
      .groups = "drop"
    )
  # ----------------------------------------------------------
  # 6-7. Combine results
  # ----------------------------------------------------------
  stats <- bind_rows(
    result_group,
    result_CRS_first,
    result_TCS_first,
    result_dispersion
  )
  stopifnot(
    nrow(stats) == 8L,
    all(is.finite(stats$p_value)),
    all(is.finite(stats$F_value))
  )
  list(
    stats = stats,
    bray = bray,
    dispersion = dispersion_df,
    dispersion_summary = dispersion_summary
  )
}
# ============================================================
# 7. Original non-rarefied count data
# ============================================================
cat("\nRunning original count-based analysis...\n")
original_result <- run_beta_analysis(counts)
original_stats <- original_result$stats
original_stats$Dataset <- "Original_counts"
original_stats$Depth <- NA_integer_
original_stats$Iteration <- 0L
write.csv(
  original_stats,
  file.path(out_dir, "Original_counts_beta_statistics.csv"),
  row.names = FALSE
)
write.csv(
  original_result$dispersion,
  file.path(out_dir, "Original_counts_dispersion_by_sample.csv"),
  row.names = FALSE
)
write.csv(
  original_result$dispersion_summary,
  file.path(out_dir, "Original_counts_dispersion_by_group.csv"),
  row.names = FALSE
)
saveRDS(
  original_result$bray,
  file.path(out_dir, "Original_counts_Bray_Curtis.rds")
)
cat("\nOriginal count-based beta diversity results\n")
print(
  original_stats,
  row.names = FALSE
)
# ============================================================
# 8. Original TSS-normalized data
# ============================================================
cat("\nRunning TSS-normalized analysis...\n")
counts_tss <- sweep(
  counts,
  MARGIN = 1,
  STATS = rowSums(counts),
  FUN = "/"
)
stopifnot(
  all(abs(rowSums(counts_tss) - 1) < 1e-10)
)
tss_result <- run_beta_analysis(counts_tss)
tss_stats <- tss_result$stats
tss_stats$Dataset <- "Original_TSS"
tss_stats$Depth <- NA_integer_
tss_stats$Iteration <- 0L
write.csv(
  tss_stats,
  file.path(out_dir, "Original_TSS_beta_statistics.csv"),
  row.names = FALSE
)
write.csv(
  tss_result$dispersion_summary,
  file.path(out_dir, "Original_TSS_dispersion_by_group.csv"),
  row.names = FALSE
)
saveRDS(
  tss_result$bray,
  file.path(out_dir, "Original_TSS_Bray_Curtis.rds")
)
cat("\nOriginal TSS-normalized beta diversity results\n")
print(
  tss_stats,
  row.names = FALSE
)
# ============================================================
# 9. Compare original counts and TSS-normalized data
# ============================================================
original_comparison <- original_stats %>%
  select(
    Analysis,
    Effect,
    Counts_F = F_value,
    Counts_R2 = R2,
    Counts_p = p_value
  ) %>%
  left_join(
    tss_stats %>%
      select(
        Analysis,
        Effect,
        TSS_F = F_value,
        TSS_R2 = R2,
        TSS_p = p_value
      ),
    by = c("Analysis", "Effect")
  ) %>%
  mutate(
    Same_significance_conclusion =
      (Counts_p < 0.05) == (TSS_p < 0.05)
  )
write.csv(
  original_comparison,
  file.path(out_dir, "Original_counts_vs_TSS.csv"),
  row.names = FALSE
)
# ============================================================
# 10. Load and analyze existing subsampling datasets
# ============================================================
beta_results <- vector(
  "list",
  length(depths) * n_iterations
)
dispersion_results <- vector(
  "list",
  length(depths) * n_iterations
)
distance_results <- vector(
  "list",
  length(depths) * n_iterations
)
counter <- 0L
for (depth in depths) {
  cat("\n========================================\n")
  cat("Subsampling depth:", depth, "\n")
  cat("========================================\n")
  subsampling_file <- file.path(
    subsampling_dir,
    paste0(
      "Subsamples_",
      depth,
      "_reads_",
      n_iterations,
      "_iterations.rds"
    )
  )
  if (!file.exists(subsampling_file)) {
    stop(
      "Subsampling file not found: ",
      subsampling_file
    )
  }
  subsampling_data <- readRDS(
    subsampling_file
  )
  # ----------------------------------------------------------
  # Validate saved subsampling object
  # ----------------------------------------------------------
  stopifnot(
    subsampling_data$depth == depth,
    subsampling_data$n_iterations == n_iterations,
    length(subsampling_data$counts) == n_iterations,
    identical(
      subsampling_data$sample_names,
      rownames(counts)
    ),
    identical(
      subsampling_data$asv_names,
      colnames(counts)
    )
  )
  start_time <- Sys.time()
  for (iteration in seq_len(n_iterations)) {
    counter <- counter + 1L
    # Use existing subsampled count matrix
    sub_counts <- subsampling_data$counts[[iteration]]
    stopifnot(
      identical(dim(sub_counts), dim(counts)),
      identical(rownames(sub_counts), rownames(counts)),
      identical(colnames(sub_counts), colnames(counts)),
      all(rowSums(sub_counts) == depth),
      all(sub_counts >= 0),
      all(sub_counts == floor(sub_counts)),
      all(sub_counts <= counts)
    )
    # --------------------------------------------------------
    # Beta diversity statistics
    # --------------------------------------------------------
    result <- run_beta_analysis(sub_counts)
    stats <- result$stats
    stats$Dataset <- "Subsampled_counts"
    stats$Depth <- depth
    stats$Iteration <- iteration
    beta_results[[counter]] <- stats
    # --------------------------------------------------------
    # Group-level dispersion
    # --------------------------------------------------------
    disp <- result$dispersion_summary
    disp$Depth <- depth
    disp$Iteration <- iteration
    dispersion_results[[counter]] <- disp
    # --------------------------------------------------------
    # Distance matrix similarity
    #
    # Descriptive Spearman correlations, without p-values
    # --------------------------------------------------------
    distance_results[[counter]] <- data.frame(
      Depth = depth,
      Iteration = iteration,
      Spearman_vs_original_counts = cor(
        as.numeric(result$bray),
        as.numeric(original_result$bray),
        method = "spearman"
      ),
      Spearman_vs_original_TSS = cor(
        as.numeric(result$bray),
        as.numeric(tss_result$bray),
        method = "spearman"
      )
    )
    if (iteration %% 10L == 0L) {
      elapsed <- as.numeric(
        difftime(
          Sys.time(),
          start_time,
          units = "mins"
        )
      )
      cat(
        "Completed:",
        iteration,
        "/",
        n_iterations,
        "| Elapsed:",
        round(elapsed, 2),
        "min\n"
      )
    }
  }
  # Save intermediate results after each depth
  completed <- seq_len(counter)
  write.csv(
    bind_rows(beta_results[completed]),
    file.path(out_dir, "Beta_statistics_all_iterations.csv"),
    row.names = FALSE
  )
  write.csv(
    bind_rows(dispersion_results[completed]),
    file.path(out_dir, "Dispersion_all_iterations.csv"),
    row.names = FALSE
  )
  write.csv(
    bind_rows(distance_results[completed]),
    file.path(out_dir, "Distance_similarity_all_iterations.csv"),
    row.names = FALSE
  )
  cat("\nCompleted depth:", depth, "\n")
}
# ============================================================
# 11. Combine all results
# ============================================================
beta_all <- bind_rows(beta_results)
dispersion_all <- bind_rows(dispersion_results)
distance_all <- bind_rows(distance_results)
stopifnot(
  nrow(beta_all) ==
    length(depths) * n_iterations * 8L,
  nrow(dispersion_all) ==
    length(depths) * n_iterations * 4L,
  nrow(distance_all) ==
    length(depths) * n_iterations
)
write.csv(
  beta_all,
  file.path(out_dir, "Beta_statistics_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  dispersion_all,
  file.path(out_dir, "Dispersion_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  distance_all,
  file.path(out_dir, "Distance_similarity_all_iterations.csv"),
  row.names = FALSE
)
# ============================================================
# 12. Statistical sensitivity summary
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
beta_summary <- beta_all %>%
  group_by(Depth, Analysis, Effect) %>%
  summarise(
    N_iterations = n(),
    F_median = median(F_value),
    F_min = min(F_value),
    F_max = max(F_value),
    R2_median = safe_median(R2),
    R2_min = safe_min(R2),
    R2_max = safe_max(R2),
    R2_Q025 = safe_quantile(R2, 0.025),
    R2_Q975 = safe_quantile(R2, 0.975),
    p_median = median(p_value),
    p_min = min(p_value),
    p_max = max(p_value),
    p_Q025 = quantile(p_value, 0.025),
    p_Q975 = quantile(p_value, 0.975),
    Percent_p_lt_005 =
      100 * mean(p_value < 0.05),
    .groups = "drop"
  )
# ------------------------------------------------------------
# Add original count-based results
# ------------------------------------------------------------
original_reference <- original_stats %>%
  select(
    Analysis,
    Effect,
    Original_F = F_value,
    Original_R2 = R2,
    Original_p = p_value
  )
# ------------------------------------------------------------
# Add original TSS-based results
# ------------------------------------------------------------
tss_reference <- tss_stats %>%
  select(
    Analysis,
    Effect,
    TSS_F = F_value,
    TSS_R2 = R2,
    TSS_p = p_value
  )
beta_summary <- beta_summary %>%
  left_join(
    original_reference,
    by = c("Analysis", "Effect")
  ) %>%
  left_join(
    tss_reference,
    by = c("Analysis", "Effect")
  ) %>%
  mutate(
    Percent_same_original_conclusion = ifelse(
      Original_p < 0.05,
      Percent_p_lt_005,
      100 - Percent_p_lt_005
    ),
    Percent_same_TSS_conclusion = ifelse(
      TSS_p < 0.05,
      Percent_p_lt_005,
      100 - Percent_p_lt_005
    ),
    R2_difference_from_original =
      R2_median - Original_R2,
    R2_difference_from_TSS =
      R2_median - TSS_R2
  )
write.csv(
  beta_summary,
  file.path(out_dir, "Beta_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 13. Supplementary table
# ============================================================
supplementary_table <- beta_summary %>%
  filter(
    Analysis %in% c(
      "PERMANOVA_4groups",
      "PERMANOVA_CRS_first",
      "PERMDISP_4groups"
    )
  ) %>%
  select(
    Analysis,
    Effect,
    Depth,
    N_iterations,
    Original_F,
    Original_R2,
    Original_p,
    TSS_F,
    TSS_R2,
    TSS_p,
    F_median,
    R2_median,
    R2_min,
    R2_max,
    p_median,
    p_min,
    p_max,
    Percent_p_lt_005,
    Percent_same_original_conclusion,
    Percent_same_TSS_conclusion
  ) %>%
  arrange(
    Analysis,
    Effect,
    Depth
  )
write.csv(
  supplementary_table,
  file.path(
    out_dir,
    "Supplementary_Beta_Diversity_Sensitivity.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 14. Factor order sensitivity
# ============================================================
order_comparison <- beta_all %>%
  filter(
    Analysis %in% c(
      "PERMANOVA_CRS_first",
      "PERMANOVA_TCS_first"
    )
  ) %>%
  select(
    Depth,
    Iteration,
    Effect,
    Analysis,
    R2,
    p_value
  ) %>%
  pivot_wider(
    names_from = Analysis,
    values_from = c(R2, p_value)
  ) %>%
  mutate(
    R2_difference =
      R2_PERMANOVA_CRS_first -
      R2_PERMANOVA_TCS_first,
    p_difference =
      p_value_PERMANOVA_CRS_first -
      p_value_PERMANOVA_TCS_first,
    Same_significance_conclusion =
      (p_value_PERMANOVA_CRS_first < 0.05) ==
      (p_value_PERMANOVA_TCS_first < 0.05)
  )
order_summary <- order_comparison %>%
  group_by(Depth, Effect) %>%
  summarise(
    N_iterations = n(),
    Max_absolute_R2_difference =
      max(abs(R2_difference)),
    Median_absolute_p_difference =
      median(abs(p_difference)),
    Max_absolute_p_difference =
      max(abs(p_difference)),
    Percent_same_conclusion =
      100 * mean(Same_significance_conclusion),
    .groups = "drop"
  )
write.csv(
  order_comparison,
  file.path(out_dir, "Factor_order_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  order_summary,
  file.path(out_dir, "Factor_order_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 15. Dispersion sensitivity summary
# ============================================================
dispersion_summary <- dispersion_all %>%
  group_by(Depth, Group) %>%
  summarise(
    N_iterations = n(),
    Mean_of_mean_distances =
      mean(Mean_distance),
    Median_of_mean_distances =
      median(Mean_distance),
    Min_mean_distance =
      min(Mean_distance),
    Max_mean_distance =
      max(Mean_distance),
    .groups = "drop"
  ) %>%
  left_join(
    original_result$dispersion_summary %>%
      select(
        Group,
        Original_mean_distance = Mean_distance
      ),
    by = "Group"
  ) %>%
  left_join(
    tss_result$dispersion_summary %>%
      select(
        Group,
        TSS_mean_distance = Mean_distance
      ),
    by = "Group"
  )
write.csv(
  dispersion_summary,
  file.path(out_dir, "Dispersion_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 16. Distance matrix similarity summary
# ============================================================
distance_summary <- distance_all %>%
  group_by(Depth) %>%
  summarise(
    N_iterations = n(),
    Spearman_counts_median =
      median(Spearman_vs_original_counts),
    Spearman_counts_min =
      min(Spearman_vs_original_counts),
    Spearman_counts_max =
      max(Spearman_vs_original_counts),
    Spearman_TSS_median =
      median(Spearman_vs_original_TSS),
    Spearman_TSS_min =
      min(Spearman_vs_original_TSS),
    Spearman_TSS_max =
      max(Spearman_vs_original_TSS),
    .groups = "drop"
  )
write.csv(
  distance_summary,
  file.path(out_dir, "Distance_similarity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 17. Prepare plot data
# ============================================================
plot_levels <- c(
  "Four-group PERMANOVA",
  "CRS main effect",
  "TCS main effect",
  "CRS x TCS interaction",
  "PERMDISP"
)
prepare_plot_data <- function(df) {
  df %>%
    filter(
      Analysis %in% c(
        "PERMANOVA_4groups",
        "PERMANOVA_CRS_first",
        "PERMDISP_4groups"
      )
    ) %>%
    mutate(
      Test = case_when(
        Analysis == "PERMANOVA_4groups" ~
          "Four-group PERMANOVA",
        Analysis == "PERMDISP_4groups" ~
          "PERMDISP",
        Effect == "CRS" ~
          "CRS main effect",
        Effect == "TCS" ~
          "TCS main effect",
        Effect == "CRS:TCS" ~
          "CRS x TCS interaction"
      ),
      Test = factor(
        Test,
        levels = plot_levels
      )
    )
}
plot_data <- prepare_plot_data(beta_all) %>%
  mutate(
    Depth_label = factor(
      Depth,
      levels = depths,
      labels = c(
        "2,000 reads",
        "3,000 reads"
      )
    )
  )
reference_plot <- bind_rows(
  prepare_plot_data(original_stats) %>%
    mutate(Reference = "Original counts"),
  prepare_plot_data(tss_stats) %>%
    mutate(Reference = "Original TSS")
)
# ============================================================
# 18. Plot permutation p-value distributions
# ============================================================
p_pvalue <- ggplot(
  plot_data,
  aes(
    x = Depth_label,
    y = p_value,
    fill = Depth_label
  )
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.size = 0.8
  ) +
  geom_hline(
    yintercept = 0.05,
    color = "red",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_hline(
    data = reference_plot,
    aes(
      yintercept = p_value,
      linetype = Reference
    ),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  facet_wrap(
    ~ Test,
    ncol = 3
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    ),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c(
      "Original counts" = "dotted",
      "Original TSS" = "dotdash"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = "Permutation p-value",
    linetype = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(out_dir, "Beta_sensitivity_p_values.pdf"),
  p_pvalue,
  width = 11,
  height = 7
)
ggsave(
  file.path(out_dir, "Beta_sensitivity_p_values.png"),
  p_pvalue,
  width = 11,
  height = 7,
  dpi = 600
)
# ============================================================
# 19. Plot PERMANOVA R2 distributions
# ============================================================
p_R2 <- ggplot(
  plot_data %>%
    filter(!is.na(R2)),
  aes(
    x = Depth_label,
    y = R2,
    fill = Depth_label
  )
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.size = 0.8
  ) +
  geom_hline(
    data = reference_plot %>%
      filter(!is.na(R2)),
    aes(
      yintercept = R2,
      linetype = Reference
    ),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  facet_wrap(
    ~ Test,
    ncol = 2,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    ),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c(
      "Original counts" = "dotted",
      "Original TSS" = "dotdash"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = expression("PERMANOVA " * R^2),
    linetype = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(out_dir, "Beta_sensitivity_R2.pdf"),
  p_R2,
  width = 9,
  height = 7
)
ggsave(
  file.path(out_dir, "Beta_sensitivity_R2.png"),
  p_R2,
  width = 9,
  height = 7,
  dpi = 600
)
# ============================================================
# 20. Plot group-level dispersion
# ============================================================
dispersion_plot_data <- dispersion_all %>%
  mutate(
    Depth_label = factor(
      Depth,
      levels = depths,
      labels = c(
        "2,000 reads",
        "3,000 reads"
      )
    )
  )
p_dispersion <- ggplot(
  dispersion_plot_data,
  aes(
    x = Group,
    y = Mean_distance,
    fill = Group
  )
) +
  geom_boxplot(
    width = 0.6,
    outlier.size = 0.8
  ) +
  facet_wrap(
    ~ Depth_label,
    nrow = 1
  ) +
  scale_fill_manual(
    values = group_colors
  ) +
  labs(
    x = NULL,
    y = "Mean distance to spatial median"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(out_dir, "Beta_sensitivity_dispersion.pdf"),
  p_dispersion,
  width = 9,
  height = 5
)
ggsave(
  file.path(out_dir, "Beta_sensitivity_dispersion.png"),
  p_dispersion,
  width = 9,
  height = 5,
  dpi = 600
)
# ============================================================
# 21. Plot distance matrix similarity
# ============================================================
distance_plot_data <- distance_all %>%
  pivot_longer(
    cols = c(
      Spearman_vs_original_counts,
      Spearman_vs_original_TSS
    ),
    names_to = "Reference",
    values_to = "Spearman_rho"
  ) %>%
  mutate(
    Depth_label = factor(
      Depth,
      levels = depths,
      labels = c(
        "2,000 reads",
        "3,000 reads"
      )
    ),
    Reference = recode(
      Reference,
      Spearman_vs_original_counts =
        "Original counts",
      Spearman_vs_original_TSS =
        "Original TSS"
    )
  )
p_distance <- ggplot(
  distance_plot_data,
  aes(
    x = Depth_label,
    y = Spearman_rho,
    fill = Depth_label
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.size = 0.8
  ) +
  facet_wrap(
    ~ Reference,
    nrow = 1
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = expression("Spearman " * rho)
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
  file.path(out_dir, "Beta_distance_similarity.pdf"),
  p_distance,
  width = 8,
  height = 5
)
ggsave(
  file.path(out_dir, "Beta_distance_similarity.png"),
  p_distance,
  width = 8,
  height = 5,
  dpi = 600
)
# ============================================================
# 22. Save analysis settings
# ============================================================
settings_list <- list(
  Input_file = input_file,
  Metadata_file = metadata_file,
  Subsampling_directory = subsampling_dir,
  N_samples = nrow(counts),
  N_ASVs = ncol(counts),
  Original_total_reads = sum(counts),
  Original_min_depth = min(original_depth),
  Original_max_depth = max(original_depth),
  Subsampling_depths = paste(
    depths,
    collapse = ", "
  ),
  N_iterations_per_depth = n_iterations,
  Subsampling_source =
    "Previously generated RDS files",
  New_subsampling = "None",
  Distance_metric = "Bray-Curtis",
  Primary_normalization = "None",
  Additional_normalization = "TSS",
  Four_group_model = "Distance ~ Group",
  Factorial_model = "Distance ~ CRS * TCS",
  Factorial_test = "Sequential (by = terms)",
  Factor_order_sensitivity = "Distance ~ TCS * CRS",
  PERMDISP_grouping = "Four experimental groups",
  PERMDISP_type = "Spatial median",
  PERMDISP_bias_adjust = "FALSE",
  N_permutations = n_permutations,
  Permutation_scheme = "Unrestricted",
  Common_permutation_matrix = "TRUE",
  Permutation_seed = permutation_seed,
  RNG_kind = paste(
    RNGkind(),
    collapse = ", "
  ),
  Significance_threshold = 0.05,
  Multiple_testing_correction =
    "None; individual prespecified model terms",
  Distance_similarity =
    "Descriptive Spearman correlation",
  Abundance_filtering = "None",
  Prevalence_filtering = "None",
  Sample_exclusion = "None",
  R_version = R.version.string,
  phyloseq_version = as.character(
    packageVersion("phyloseq")
  ),
  vegan_version = as.character(
    packageVersion("vegan")
  ),
  permute_version = as.character(
    packageVersion("permute")
  )
)
settings <- data.frame(
  Parameter = names(settings_list),
  Value = vapply(
    settings_list,
    as.character,
    FUN.VALUE = character(1)
  ),
  row.names = NULL
)
write.csv(
  settings,
  file.path(out_dir, "Beta_sensitivity_settings.csv"),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "Beta_sensitivity_sessionInfo.txt")
)
# ============================================================
# 23. Final report
# ============================================================
cat("\n========================================\n")
cat("Original counts vs TSS\n")
cat("========================================\n")
print(
  as.data.frame(original_comparison),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Beta diversity sensitivity summary\n")
cat("========================================\n")
print(
  supplementary_table %>%
    select(
      Analysis,
      Effect,
      Depth,
      Original_R2,
      Original_p,
      TSS_p,
      R2_median,
      p_median,
      p_min,
      p_max,
      Percent_p_lt_005,
      Percent_same_original_conclusion
    ) %>%
    as.data.frame(),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Factor order sensitivity\n")
cat("========================================\n")
print(
  as.data.frame(order_summary),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Distance matrix similarity\n")
cat("========================================\n")
print(
  as.data.frame(distance_summary),
  row.names = FALSE
)
cat("\nAll validation checks passed.\n")
cat(
  "Total subsampled datasets analyzed:",
  nrow(distance_all),
  "\n"
)
cat(
  "Total statistical results:",
  nrow(beta_all),
  "\n"
)
cat("Output directory:", out_dir, "\n")
cat("Analysis completed successfully.\n")
