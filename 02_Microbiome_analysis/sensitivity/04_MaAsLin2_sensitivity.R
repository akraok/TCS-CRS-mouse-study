#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# Microbiome_MaAsLin2_Sensitivity.R
#
# Sequencing-depth sensitivity analysis of ASV associations
#
# Triclosan x CRS study
#
# A. Fixed original ASV set
# B. Reapplication of original prevalence filtering
# ============================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(Maaslin2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
# ============================================================
# 1. Settings
# ============================================================
input_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
metadata_file <- "../01_Microbiome_preprocessing/data/samplesheet.csv"
original_maaslin_dir <- "Maaslin2_factorial"
subsampling_dir <- file.path(
  "Revision_Microbiome_QC",
  "Subsampling"
)
out_dir <- file.path(
  "Revision_Microbiome_QC",
  "MaAsLin2_Sensitivity"
)
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
depths <- c(2000L, 3000L)
n_iterations <- 100L
min_abundance <- 0.01
min_prevalence <- 0.20
significance_threshold <- 0.05
tolerance <- 1e-6
group_levels <- c(
  "Non-Control",
  "Non-TCS",
  "CRS-Control",
  "CRS-TCS"
)
effects <- c(
  "CRS",
  "TCS",
  "CRS_TCS"
)
target_asvs <- c(
  "ASV2",
  "ASV16",
  "ASV1",
  "ASV140"
)
target_labels <- c(
  ASV2 = "ASV2: Putative A. muciniphila",
  ASV16 = "ASV16: Unclassified bacterium",
  ASV1 = "ASV1: T. muris",
  ASV140 = "ASV140: Unclassified bacterium"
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
  min(rowSums(counts)) == 3376,
  max(rowSums(counts)) == 7832
)
cat("\nOriginal ASV count table\n")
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
stopifnot(
  !anyNA(metadata$Group),
  all(table(metadata$Group) == 8L),
  identical(rownames(metadata), rownames(counts))
)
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
# Effect coding
metadata$CRS <- ifelse(
  metadata$Group %in% c(
    "CRS-Control",
    "CRS-TCS"
  ),
  0.5,
  -0.5
)
metadata$TCS <- ifelse(
  metadata$Group %in% c(
    "Non-TCS",
    "CRS-TCS"
  ),
  0.5,
  -0.5
)
metadata$CRS_TCS <-
  metadata$CRS * metadata$TCS
model_metadata <- metadata[
  ,
  c("CRS", "TCS", "CRS_TCS"),
  drop = FALSE
]
cat("\nExperimental groups\n")
print(table(metadata$Group))
cat("\nFactorial model coding\n")
print(
  unique(
    metadata[
      ,
      c("Group", "CRS", "TCS", "CRS_TCS")
    ]
  )
)
write.csv(
  metadata,
  file.path(out_dir, "Analysis_metadata.csv"),
  row.names = FALSE
)
# ============================================================
# 4. Reproduce original prevalence filtering
# ============================================================
get_retained_asvs <- function(mat) {
  keep <- colSums(
    mat > min_abundance
  ) >= min_prevalence * nrow(mat)
  colnames(mat)[keep]
}
original_asvs <- get_retained_asvs(counts)
stopifnot(
  length(original_asvs) == 95L,
  all(target_asvs %in% original_asvs)
)
cat("\nOriginal prevalence filtering\n")
cat("Total ASVs:", ncol(counts), "\n")
cat("Retained ASVs:", length(original_asvs), "\n")
cat(
  "Excluded ASVs:",
  ncol(counts) - length(original_asvs),
  "\n"
)
# ============================================================
# 5. Load original MaAsLin2 results
# ============================================================
original_results_file <- file.path(
  original_maaslin_dir,
  "all_results.tsv"
)
stopifnot(
  file.exists(original_results_file)
)
original_maaslin <- read.delim(
  original_results_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
required_columns <- c(
  "feature",
  "metadata",
  "coef",
  "stderr",
  "pval",
  "qval"
)
stopifnot(
  all(
    required_columns %in%
      colnames(original_maaslin)
  ),
  setequal(
    unique(original_maaslin$feature),
    original_asvs
  )
)
cat("\nOriginal MaAsLin2 metadata terms:\n")
print(
  unique(original_maaslin$metadata)
)
# ------------------------------------------------------------
# Harmonize interaction term names
# ------------------------------------------------------------
harmonize_effect <- function(x) {
  x <- as.character(x)
  x[x %in% c(
    "CRS:TCS",
    "TCS:CRS",
    "CRS.TCS",
    "TCS.CRS",
    "CRS_TCS",
    "TCS_CRS",
    "Interaction",
    "interaction",
    "CRSxTCS",
    "CRS_x_TCS",
    "CRS_TCS_interaction"
  )] <- "CRS_TCS"
  x
}
# ------------------------------------------------------------
# Reconstruct original manuscript-specific BH correction
#
# MaAsLin2 native q-values:
# Global BH correction across 285 tests
#
# Manuscript q-values:
# Effect-specific BH correction across 95 ASVs
# ------------------------------------------------------------
original_reference <- original_maaslin %>%
  transmute(
    ASV = feature,
    Effect = harmonize_effect(metadata),
    Original_coef = coef,
    Original_stderr = stderr,
    Original_p = pval,
    Original_q_Maaslin2_global = qval
  ) %>%
  mutate(
    Reproduced_q_global = p.adjust(
      Original_p,
      method = "BH"
    )
  ) %>%
  group_by(Effect) %>%
  mutate(
    Original_q = p.adjust(
      Original_p,
      method = "BH"
    )
  ) %>%
  ungroup()
# Verify MaAsLin2 native global BH correction
global_bh_error <- max(
  abs(
    original_reference$Original_q_Maaslin2_global -
      original_reference$Reproduced_q_global
  )
)
cat(
  "\nMaximum global BH reproduction difference:",
  global_bh_error,
  "\n"
)
stopifnot(
  is.finite(global_bh_error),
  global_bh_error <= tolerance
)
# Save both correction procedures for transparency
bh_correction_audit <- original_reference %>%
  select(
    ASV,
    Effect,
    Original_p,
    Original_q_Maaslin2_global,
    Reproduced_q_global,
    Original_q
  )
write.csv(
  bh_correction_audit,
  file.path(
    out_dir,
    "Original_BH_correction_audit.csv"
  ),
  row.names = FALSE
)
cat("\nComparison of BH correction procedures\n")
print(
  original_reference %>%
    group_by(Effect) %>%
    summarise(
      N_tests = n(),
      N_significant_global = sum(
        Original_q_Maaslin2_global <
          significance_threshold
      ),
      N_significant_effect_specific = sum(
        Original_q <
          significance_threshold
      ),
      .groups = "drop"
    ) %>%
    as.data.frame(),
  row.names = FALSE
)
# Verify the four significant ASVs reported
# in the original manuscript analysis
expected_tcs_q <- c(
  ASV2   = 4.937442e-08,
  ASV16  = 0.003834218,
  ASV1   = 0.004118221,
  ASV140 = 0.03834029
)
tcs_reference_check <- original_reference %>%
  filter(
    Effect == "TCS",
    ASV %in% names(expected_tcs_q)
  )
stopifnot(
  nrow(tcs_reference_check) == 4L,
  all(
    abs(
      tcs_reference_check$Original_q -
        unname(
          expected_tcs_q[tcs_reference_check$ASV]
        )
    ) <= tolerance
  )
)
cat(
  "\nOriginal manuscript-specific BH correction",
  "reproduced successfully.\n"
)
stopifnot(
  setequal(
    unique(original_reference$Effect),
    effects
  ),
  nrow(original_reference) == 95L * 3L,
  !anyDuplicated(
    original_reference[, c("ASV", "Effect")]
  )
)
write.csv(
  original_reference,
  file.path(out_dir, "Original_MaAsLin2_reference.csv"),
  row.names = FALSE
)
# ============================================================
# 6. Read original MaAsLin2 intermediate matrices
# ============================================================
read_maaslin_matrix <- function(
    path,
    sample_ids,
    asv_ids
) {
  stopifnot(file.exists(path))
  x <- read.delim(
    path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  x <- as.matrix(x)
  storage.mode(x) <- "numeric"
  # Detect matrix orientation
  if (
    setequal(rownames(x), sample_ids) &&
    setequal(colnames(x), asv_ids)
  ) {
    mat <- x
  } else if (
    setequal(colnames(x), sample_ids) &&
    setequal(rownames(x), asv_ids)
  ) {
    mat <- t(x)
  } else {
    stop(
      "Cannot identify sample/ASV orientation: ",
      path
    )
  }
  mat <- mat[
    sample_ids,
    asv_ids,
    drop = FALSE
  ]
  stopifnot(
    all(is.finite(mat))
  )
  mat
}
norm_file <- file.path(
  original_maaslin_dir,
  "features",
  "filtered_data_norm.tsv"
)
transformed_file <- file.path(
  original_maaslin_dir,
  "features",
  "filtered_data_norm_transformed.tsv"
)
original_norm <- read_maaslin_matrix(
  norm_file,
  rownames(counts),
  original_asvs
)
original_transformed <- read_maaslin_matrix(
  transformed_file,
  rownames(counts),
  original_asvs
)
# ============================================================
# 7. Verify TSS normalization
# ============================================================
normalize_tss <- function(mat) {
  totals <- rowSums(mat)
  if (any(totals <= 0)) {
    stop(
      "At least one sample has zero total abundance ",
      "after ASV filtering."
    )
  }
  sweep(
    mat,
    MARGIN = 1,
    STATS = totals,
    FUN = "/"
  )
}
original_filtered_counts <- counts[
  ,
  original_asvs,
  drop = FALSE
]
reproduced_norm <- normalize_tss(
  original_filtered_counts
)
norm_error <- max(
  abs(
    reproduced_norm -
      original_norm
  )
)
cat(
  "\nMaximum TSS normalization difference:",
  norm_error,
  "\n"
)
if (norm_error > tolerance) {
  stop(
    "Original TSS normalization could not be reproduced. ",
    "Check the original normalization procedure."
  )
}
# ============================================================
# 8. Identify and verify LOG transformation
# ============================================================
# Candidate transformations are evaluated against
# the actual original MaAsLin2 transformed matrix.
#
# No transformation is accepted without verification.
transform_feature <- function(
    x,
    method
) {
  positive <- x[x > 0]
  if (length(positive) == 0L) {
    return(
      rep(NA_real_, length(x))
    )
  }
  half_min <- min(positive) / 2
  if (method == "log2_add_half_min") {
    return(log2(x + half_min))
  }
  if (method == "log2_replace_zero_half_min") {
    x[x == 0] <- half_min
    return(log2(x))
  }
  if (method == "ln_add_half_min") {
    return(log(x + half_min))
  }
  if (method == "ln_replace_zero_half_min") {
    x[x == 0] <- half_min
    return(log(x))
  }
  if (method == "log10_add_half_min") {
    return(log10(x + half_min))
  }
  if (method == "log10_replace_zero_half_min") {
    x[x == 0] <- half_min
    return(log10(x))
  }
  stop("Unknown transformation method.")
}
transform_matrix <- function(
    mat,
    method
) {
  result <- vapply(
    seq_len(ncol(mat)),
    function(j) {
      transform_feature(
        mat[, j],
        method
      )
    },
    FUN.VALUE = numeric(nrow(mat))
  )
  dimnames(result) <- dimnames(mat)
  result
}
candidate_methods <- c(
  "log2_add_half_min",
  "log2_replace_zero_half_min",
  "ln_add_half_min",
  "ln_replace_zero_half_min",
  "log10_add_half_min",
  "log10_replace_zero_half_min"
)
transformation_audit <- do.call(
  rbind,
  lapply(
    candidate_methods,
    function(method) {
      transformed <- transform_matrix(
        reproduced_norm,
        method
      )
      data.frame(
        Method = method,
        Maximum_absolute_difference = max(
          abs(
            transformed -
              original_transformed
          )
        )
      )
    }
  )
)
transformation_audit <-
  transformation_audit[
    order(
      transformation_audit$
        Maximum_absolute_difference
    ),
    ,
    drop = FALSE
  ]
write.csv(
  transformation_audit,
  file.path(out_dir, "LOG_transformation_audit.csv"),
  row.names = FALSE
)
cat("\nLOG transformation audit\n")
print(
  transformation_audit,
  row.names = FALSE
)
matching_methods <- transformation_audit$Method[
  transformation_audit$
    Maximum_absolute_difference <= tolerance
]
if (length(matching_methods) != 1L) {
  stop(
    "The original LOG transformation could not be ",
    "uniquely identified. Inspect ",
    "LOG_transformation_audit.csv before continuing."
  )
}
selected_transformation <- matching_methods[1]
cat(
  "\nVerified LOG transformation:",
  selected_transformation,
  "\n"
)
# ============================================================
# 9. Function: factorial linear model
# ============================================================
run_factorial_lm <- function(
    transformed,
    correction_n = ncol(transformed)
) {
  stopifnot(
    identical(
      rownames(transformed),
      rownames(model_metadata)
    )
  )
  result_list <- lapply(
    colnames(transformed),
    function(asv) {
      y <- transformed[, asv]
      # All-zero or constant features are not testable.
      if (
        any(!is.finite(y)) ||
        length(unique(y)) < 2L
      ) {
        return(
          data.frame(
            ASV = asv,
            Effect = effects,
            coef = NA_real_,
            stderr = NA_real_,
            p_value = NA_real_,
            Testable = FALSE
          )
        )
      }
      model_df <- model_metadata
      model_df$Abundance <- y
      fit <- lm(
        Abundance ~ CRS + TCS + CRS_TCS,
        data = model_df
      )
      coef_table <- summary(fit)$coefficients
      stopifnot(
        all(effects %in% rownames(coef_table))
      )
      data.frame(
        ASV = asv,
        Effect = effects,
        coef = coef_table[
          effects,
          "Estimate"
        ],
        stderr = coef_table[
          effects,
          "Std. Error"
        ],
        p_value = coef_table[
          effects,
          "Pr(>|t|)"
        ],
        Testable = TRUE,
        row.names = NULL
      )
    }
  )
  result <- bind_rows(result_list)
  result$q_BH <- NA_real_
  # BH correction separately within each factorial effect.
  #
  # For fixed-ASV analysis, the correction family remains
  # the original 95 ASVs, including any untestable features.
  for (effect in effects) {
    idx <- which(
      result$Effect == effect &
        is.finite(result$p_value)
    )
    if (length(idx) > 0L) {
      result$q_BH[idx] <- p.adjust(
        result$p_value[idx],
        method = "BH",
        n = correction_n
      )
    }
  }
  result
}
# ============================================================
# 10. Function: complete ASV analysis
# ============================================================
run_asv_analysis <- function(
    mat,
    selected_asvs
) {
  stopifnot(
    length(selected_asvs) > 0L,
    all(selected_asvs %in% colnames(mat))
  )
  selected_counts <- mat[
    ,
    selected_asvs,
    drop = FALSE
  ]
  normalized <- normalize_tss(
    selected_counts
  )
  transformed <- transform_matrix(
    normalized,
    selected_transformation
  )
  result <- run_factorial_lm(
    transformed,
    correction_n = length(selected_asvs)
  )
  result$Prevalence <- colMeans(
    selected_counts > 0
  )[match(result$ASV, selected_asvs)]
  result$Mean_relative_abundance <-
    colMeans(normalized)[
      match(result$ASV, selected_asvs)
    ]
  result
}
# ============================================================
# 11. Reproduce original MaAsLin2 results
# ============================================================
cat("\nReproducing original MaAsLin2 results...\n")
original_reproduced <- run_asv_analysis(
  counts,
  original_asvs
)
reproduction_audit <- original_reference %>%
  left_join(
    original_reproduced,
    by = c("ASV", "Effect")
  ) %>%
  mutate(
    Coef_difference =
      coef - Original_coef,
    SE_difference =
      stderr - Original_stderr,
    P_difference =
      p_value - Original_p,
    Q_difference =
      q_BH - Original_q
  )
write.csv(
  reproduction_audit,
  file.path(out_dir, "Original_MaAsLin2_reproduction_audit.csv"),
  row.names = FALSE
)
reproduction_summary <- data.frame(
  Parameter = c(
    "Coefficient",
    "Standard_error",
    "p_value",
    "q_value"
  ),
  Maximum_absolute_difference = c(
    max(abs(reproduction_audit$Coef_difference)),
    max(abs(reproduction_audit$SE_difference)),
    max(abs(reproduction_audit$P_difference)),
    max(abs(reproduction_audit$Q_difference))
  )
)
write.csv(
  reproduction_summary,
  file.path(out_dir, "Original_MaAsLin2_reproduction_summary.csv"),
  row.names = FALSE
)
cat("\nOriginal MaAsLin2 reproduction audit\n")
print(
  reproduction_summary,
  row.names = FALSE
)
stopifnot(
  nrow(reproduction_audit) == 285L,
  all(reproduction_audit$Testable),
  all(
    is.finite(
      reproduction_summary$
        Maximum_absolute_difference
    )
  )
)
if (
  any(
    reproduction_summary$
    Maximum_absolute_difference > tolerance
  )
) {
  stop(
    "Original MaAsLin2 results could not be reproduced. ",
    "Do not proceed with sensitivity analysis."
  )
}
cat("\nOriginal MaAsLin2 results reproduced successfully.\n")
# Check original significant ASVs
original_significant <- original_reference %>%
  filter(
    Original_q < significance_threshold
  )
stopifnot(
  nrow(original_significant) == 4L,
  all(original_significant$Effect == "TCS"),
  setequal(
    original_significant$ASV,
    target_asvs
  )
)
cat("\nOriginal significant ASVs\n")
print(
  original_significant,
  row.names = FALSE
)
# ============================================================
# 12. Prepare complete ASV/effect reference grid
# ============================================================
# Include all 579 ASVs so that absence from a model
# can be distinguished from non-significance.
full_reference <- expand.grid(
  ASV = colnames(counts),
  Effect = effects,
  stringsAsFactors = FALSE
) %>%
  left_join(
    original_reference,
    by = c("ASV", "Effect")
  ) %>%
  mutate(
    Originally_tested =
      ASV %in% original_asvs,
    Originally_significant =
      !is.na(Original_q) &
      Original_q < significance_threshold
  )
# ============================================================
# 13. Repeated subsampling sensitivity analyses
# ============================================================
all_results <- vector(
  "list",
  length(depths) * n_iterations * 2L
)
filtering_results <- vector(
  "list",
  length(depths) * n_iterations
)
counter <- 0L
filter_counter <- 0L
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
  stopifnot(
    file.exists(subsampling_file)
  )
  subsampling_data <- readRDS(
    subsampling_file
  )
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
    sub_counts <- subsampling_data$counts[[iteration]]
    stopifnot(
      identical(dim(sub_counts), dim(counts)),
      identical(
        rownames(sub_counts),
        rownames(counts)
      ),
      identical(
        colnames(sub_counts),
        colnames(counts)
      ),
      all(rowSums(sub_counts) == depth),
      all(sub_counts >= 0),
      all(sub_counts == floor(sub_counts)),
      all(sub_counts <= counts)
    )
    # --------------------------------------------------------
    # A. Fixed original ASVs
    # --------------------------------------------------------
    fixed_results <- run_asv_analysis(
      sub_counts,
      original_asvs
    )
    fixed_results$Mode <- "Fixed_ASVs"
    fixed_results$Depth <- depth
    fixed_results$Iteration <- iteration
    fixed_results$N_selected_ASVs <-
      length(original_asvs)
    counter <- counter + 1L
    all_results[[counter]] <- fixed_results
    # --------------------------------------------------------
    # B. Reapply original filtering
    # --------------------------------------------------------
    refiltered_asvs <- get_retained_asvs(
      sub_counts
    )
    stopifnot(
      length(refiltered_asvs) > 0L,
      all(
        refiltered_asvs %in%
          original_asvs
      )
    )
    refiltered_results <- run_asv_analysis(
      sub_counts,
      refiltered_asvs
    )
    refiltered_results$Mode <- "Refiltered_ASVs"
    refiltered_results$Depth <- depth
    refiltered_results$Iteration <- iteration
    refiltered_results$N_selected_ASVs <-
      length(refiltered_asvs)
    counter <- counter + 1L
    all_results[[counter]] <- refiltered_results
    # --------------------------------------------------------
    # Filtering QC
    # --------------------------------------------------------
    filter_counter <- filter_counter + 1L
    filtering_results[[filter_counter]] <-
      data.frame(
        Depth = depth,
        Iteration = iteration,
        N_original_ASVs =
          length(original_asvs),
        N_refiltered_ASVs =
          length(refiltered_asvs),
        N_lost_ASVs =
          length(
            setdiff(
              original_asvs,
              refiltered_asvs
            )
          ),
        N_new_ASVs =
          length(
            setdiff(
              refiltered_asvs,
              original_asvs
            )
          ),
        Original_ASV_retention_percent =
          100 *
          length(
            intersect(
              original_asvs,
              refiltered_asvs
            )
          ) /
          length(original_asvs),
        Lost_ASVs = paste(
          setdiff(
            original_asvs,
            refiltered_asvs
          ),
          collapse = ";"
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
  write.csv(
    bind_rows(
      all_results[seq_len(counter)]
    ),
    file.path(out_dir, "MaAsLin2_all_iterations.csv"),
    row.names = FALSE
  )
  write.csv(
    bind_rows(
      filtering_results[
        seq_len(filter_counter)
      ]
    ),
    file.path(out_dir, "Filtering_all_iterations.csv"),
    row.names = FALSE
  )
}
# ============================================================
# 14. Combine all results
# ============================================================
maaslin_all <- bind_rows(all_results)
filtering_all <- bind_rows(filtering_results)
stopifnot(
  counter ==
    length(depths) * n_iterations * 2L,
  nrow(filtering_all) ==
    length(depths) * n_iterations
)
write.csv(
  maaslin_all,
  file.path(out_dir, "MaAsLin2_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  filtering_all,
  file.path(out_dir, "Filtering_all_iterations.csv"),
  row.names = FALSE
)
# ============================================================
# 15. Complete results for original 95 ASVs
# ============================================================
# ASVs excluded by re-filtering are explicitly recorded.
# They are not silently classified as non-significant.
analysis_grid <- expand.grid(
  ASV = original_asvs,
  Effect = effects,
  Mode = c(
    "Fixed_ASVs",
    "Refiltered_ASVs"
  ),
  Depth = depths,
  Iteration = seq_len(n_iterations),
  stringsAsFactors = FALSE
)
complete_results <- analysis_grid %>%
  left_join(
    maaslin_all,
    by = c(
      "ASV",
      "Effect",
      "Mode",
      "Depth",
      "Iteration"
    )
  ) %>%
  left_join(
    original_reference,
    by = c("ASV", "Effect")
  ) %>%
  mutate(
    Selected = !is.na(Testable),
    Testable = coalesce(
      Testable,
      FALSE
    ),
    Significant = ifelse(
      Testable & is.finite(q_BH),
      q_BH < significance_threshold,
      NA
    ),
    Same_direction = ifelse(
      Testable &
        is.finite(coef) &
        is.finite(Original_coef),
      sign(coef) ==
        sign(Original_coef),
      NA
    ),
    Significant_same_direction = ifelse(
      Testable & is.finite(q_BH),
      Significant & Same_direction,
      FALSE
    ),
    Coef_difference =
      coef - Original_coef
  )
stopifnot(
  nrow(complete_results) ==
    95L * 3L * 2L * 2L * 100L
)
write.csv(
  complete_results,
  file.path(out_dir, "Original_ASVs_complete_iterations.csv"),
  row.names = FALSE
)
# ============================================================
# 16. Filtering sensitivity summary
# ============================================================
filtering_summary <- filtering_all %>%
  group_by(Depth) %>%
  summarise(
    N_iterations = n(),
    N_retained_mean =
      mean(N_refiltered_ASVs),
    N_retained_median =
      median(N_refiltered_ASVs),
    N_retained_min =
      min(N_refiltered_ASVs),
    N_retained_max =
      max(N_refiltered_ASVs),
    N_lost_mean =
      mean(N_lost_ASVs),
    Mean_retention_percent =
      mean(Original_ASV_retention_percent),
    N_new_ASVs_max =
      max(N_new_ASVs),
    .groups = "drop"
  )
write.csv(
  filtering_summary,
  file.path(out_dir, "Filtering_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 17. ASV-level sensitivity summary
# ============================================================
safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  median(x)
}
safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  min(x)
}
safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  max(x)
}
safe_quantile <- function(x, prob) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  as.numeric(
    quantile(x, prob)
  )
}
safe_percent <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  100 * mean(
    x,
    na.rm = TRUE
  )
}
asv_summary <- complete_results %>%
  group_by(
    Mode,
    Depth,
    ASV,
    Effect
  ) %>%
  summarise(
    N_iterations = n(),
    N_selected =
      sum(Selected),
    N_testable =
      sum(Testable),
    N_significant =
      sum(Significant %in% TRUE),
    N_significant_same_direction =
      sum(Significant_same_direction),
    Percent_selected =
      100 * mean(Selected),
    Percent_testable =
      100 * mean(Testable),
    # Denominator: all 100 iterations
    Percent_significant_all_iterations =
      100 *
      sum(Significant %in% TRUE) /
      n(),
    # Denominator: testable iterations only
    Percent_significant_when_tested =
      safe_percent(Significant),
    Percent_same_direction_when_tested =
      safe_percent(Same_direction),
    Percent_significant_same_direction =
      100 *
      mean(Significant_same_direction),
    Coef_median =
      safe_median(coef),
    Coef_min =
      safe_min(coef),
    Coef_max =
      safe_max(coef),
    Coef_Q025 =
      safe_quantile(coef, 0.025),
    Coef_Q975 =
      safe_quantile(coef, 0.975),
    Coef_difference_median =
      safe_median(Coef_difference),
    P_median =
      safe_median(p_value),
    Q_median =
      safe_median(q_BH),
    Q_min =
      safe_min(q_BH),
    Q_max =
      safe_max(q_BH),
    Q_Q025 =
      safe_quantile(q_BH, 0.025),
    Q_Q975 =
      safe_quantile(q_BH, 0.975),
    .groups = "drop"
  ) %>%
  left_join(
    original_reference,
    by = c("ASV", "Effect")
  ) %>%
  mutate(
    Originally_significant =
      Original_q < significance_threshold
  )
write.csv(
  asv_summary,
  file.path(out_dir, "ASV_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 18. Effect-level summary
# ============================================================
effect_iterations <- complete_results %>%
  group_by(
    Mode,
    Depth,
    Iteration,
    Effect
  ) %>%
  summarise(
    N_selected_ASVs =
      sum(Selected),
    N_testable_ASVs =
      sum(Testable),
    N_significant_ASVs =
      sum(Significant %in% TRUE),
    N_significant_positive =
      sum(
        Significant %in% TRUE &
          coef > 0,
        na.rm = TRUE
      ),
    N_significant_negative =
      sum(
        Significant %in% TRUE &
          coef < 0,
        na.rm = TRUE
      ),
    N_original_significant =
      sum(
        Original_q <
          significance_threshold
      ),
    N_original_significant_retained =
      sum(
        Original_q <
          significance_threshold &
          Significant_same_direction
      ),
    N_new_significant =
      sum(
        Original_q >=
          significance_threshold &
          Significant %in% TRUE
      ),
    Minimum_q =
      safe_min(q_BH),
    .groups = "drop"
  )
write.csv(
  effect_iterations,
  file.path(out_dir, "Effect_summary_all_iterations.csv"),
  row.names = FALSE
)
effect_summary <- effect_iterations %>%
  group_by(
    Mode,
    Depth,
    Effect
  ) %>%
  summarise(
    N_iterations = n(),
    N_testable_mean =
      mean(N_testable_ASVs),
    N_significant_mean =
      mean(N_significant_ASVs),
    N_significant_median =
      median(N_significant_ASVs),
    N_significant_min =
      min(N_significant_ASVs),
    N_significant_max =
      max(N_significant_ASVs),
    Percent_iterations_any_significant =
      100 *
      mean(N_significant_ASVs > 0),
    Percent_iterations_no_significant =
      100 *
      mean(N_significant_ASVs == 0),
    N_original_significant_retained_mean =
      mean(
        N_original_significant_retained
      ),
    N_new_significant_mean =
      mean(N_new_significant),
    N_new_significant_max =
      max(N_new_significant),
    Minimum_q_median =
      safe_median(Minimum_q),
    .groups = "drop"
  )
write.csv(
  effect_summary,
  file.path(out_dir, "Effect_sensitivity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 19. Supplementary table: original significant ASVs
# ============================================================
supplementary_table <- asv_summary %>%
  filter(
    ASV %in% target_asvs,
    Effect == "TCS"
  ) %>%
  mutate(
    Annotation = unname(
      target_labels[ASV]
    )
  ) %>%
  select(
    ASV,
    Annotation,
    Mode,
    Depth,
    N_iterations,
    Original_coef,
    Original_stderr,
    Original_p,
    Original_q,
    N_selected,
    N_testable,
    Percent_selected,
    Coef_median,
    Coef_min,
    Coef_max,
    Coef_Q025,
    Coef_Q975,
    Q_median,
    Q_min,
    Q_max,
    Percent_same_direction_when_tested,
    Percent_significant_all_iterations,
    Percent_significant_when_tested,
    Percent_significant_same_direction
  ) %>%
  arrange(
    match(ASV, target_asvs),
    Mode,
    Depth
  )
write.csv(
  supplementary_table,
  file.path(
    out_dir,
    "Supplementary_MaAsLin2_Sensitivity.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 20. Identify additional significant ASVs
# ============================================================
additional_asvs <- asv_summary %>%
  filter(
    !Originally_significant,
    N_significant > 0
  ) %>%
  arrange(
    Mode,
    Depth,
    Effect,
    desc(
      Percent_significant_all_iterations
    )
  )
write.csv(
  additional_asvs,
  file.path(
    out_dir,
    "Additional_significant_ASVs.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 21. Compare coefficient stability across original ASVs
# ============================================================
coefficient_similarity <- complete_results %>%
  group_by(
    Mode,
    Depth,
    Iteration,
    Effect
  ) %>%
  summarise(
    N_comparable = sum(
      is.finite(coef) &
        is.finite(Original_coef)
    ),
    Spearman_rho = {
      keep <- is.finite(coef) &
        is.finite(Original_coef)
      if (sum(keep) >= 3L) {
        cor(
          coef[keep],
          Original_coef[keep],
          method = "spearman"
        )
      } else {
        NA_real_
      }
    },
    .groups = "drop"
  )
coefficient_similarity_summary <-
  coefficient_similarity %>%
  group_by(
    Mode,
    Depth,
    Effect
  ) %>%
  summarise(
    N_iterations = n(),
    N_comparable_mean =
      mean(N_comparable),
    Spearman_median =
      safe_median(Spearman_rho),
    Spearman_min =
      safe_min(Spearman_rho),
    Spearman_max =
      safe_max(Spearman_rho),
    .groups = "drop"
  )
write.csv(
  coefficient_similarity,
  file.path(out_dir, "Coefficient_similarity_all_iterations.csv"),
  row.names = FALSE
)
write.csv(
  coefficient_similarity_summary,
  file.path(out_dir, "Coefficient_similarity_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 22. Prepare plot data
# ============================================================
plot_data <- complete_results %>%
  filter(
    ASV %in% target_asvs,
    Effect == "TCS",
    Testable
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
    Mode_label = factor(
      Mode,
      levels = c(
        "Fixed_ASVs",
        "Refiltered_ASVs"
      ),
      labels = c(
        "Fixed ASVs",
        "Re-filtered ASVs"
      )
    ),
    ASV_label = factor(
      unname(target_labels[ASV]),
      levels = unname(
        target_labels[target_asvs]
      )
    )
  )
reference_plot <- original_reference %>%
  filter(
    ASV %in% target_asvs,
    Effect == "TCS"
  ) %>%
  mutate(
    ASV_label = factor(
      unname(target_labels[ASV]),
      levels = unname(
        target_labels[target_asvs]
      )
    )
  )
# ============================================================
# 23. Plot coefficient distributions
# ============================================================
p_coef <- ggplot(
  plot_data,
  aes(
    x = Depth_label,
    y = coef,
    fill = Depth_label
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.size = 0.8
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_hline(
    data = reference_plot,
    aes(
      yintercept = Original_coef
    ),
    inherit.aes = FALSE,
    linetype = "dotted",
    linewidth = 0.7
  ) +
  facet_grid(
    ASV_label ~ Mode_label,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    )
  ) +
  labs(
    x = "Subsampling depth",
    y = "TCS regression coefficient"
  ) +
  theme_classic(
    base_size = 11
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
    "MaAsLin2_sensitivity_coefficients.pdf"
  ),
  p_coef,
  width = 10,
  height = 10
)
ggsave(
  file.path(
    out_dir,
    "MaAsLin2_sensitivity_coefficients.png"
  ),
  p_coef,
  width = 10,
  height = 10,
  dpi = 600
)
# ============================================================
# 24. Plot q-value distributions
# ============================================================
p_q <- ggplot(
  plot_data %>%
    filter(
      is.finite(q_BH),
      q_BH > 0
    ),
  aes(
    x = Depth_label,
    y = q_BH,
    fill = Depth_label
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.size = 0.8
  ) +
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    color = "red",
    linewidth = 0.5
  ) +
  geom_hline(
    data = reference_plot,
    aes(
      yintercept = Original_q
    ),
    inherit.aes = FALSE,
    linetype = "dotted",
    linewidth = 0.7
  ) +
  facet_grid(
    ASV_label ~ Mode_label
  ) +
  scale_y_log10() +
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
    base_size = 11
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
    "MaAsLin2_sensitivity_q_values.pdf"
  ),
  p_q,
  width = 10,
  height = 10
)
ggsave(
  file.path(
    out_dir,
    "MaAsLin2_sensitivity_q_values.png"
  ),
  p_q,
  width = 10,
  height = 10,
  dpi = 600
)
# ============================================================
# 25. Plot significance retention
# ============================================================
retention_plot_data <- supplementary_table %>%
  mutate(
    ASV_label = factor(
      Annotation,
      levels = rev(
        unname(target_labels[target_asvs])
      )
    ),
    Depth_label = factor(
      Depth,
      levels = depths,
      labels = c(
        "2,000 reads",
        "3,000 reads"
      )
    ),
    Mode_label = factor(
      Mode,
      levels = c(
        "Fixed_ASVs",
        "Refiltered_ASVs"
      ),
      labels = c(
        "Fixed ASVs",
        "Re-filtered ASVs"
      )
    )
  )
p_retention <- ggplot(
  retention_plot_data,
  aes(
    x = ASV_label,
    y = Percent_significant_same_direction,
    fill = Depth_label
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.75
    ),
    width = 0.65
  ) +
  geom_text(
    aes(
      label = paste0(
        round(
          Percent_significant_same_direction
        ),
        "%"
      )
    ),
    position = position_dodge(
      width = 0.75
    ),
    hjust = -0.15,
    size = 3
  ) +
  coord_flip() +
  facet_wrap(
    ~ Mode_label,
    ncol = 1
  ) +
  scale_y_continuous(
    limits = c(0, 112),
    breaks = seq(0, 100, 20)
  ) +
  scale_fill_manual(
    values = c(
      "2,000 reads" = "#BDBDBD",
      "3,000 reads" = "#636363"
    )
  ) +
  labs(
    x = NULL,
    y = paste(
      "Iterations with significant",
      "association in original direction (%)"
    ),
    fill = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )
ggsave(
  file.path(
    out_dir,
    "MaAsLin2_significance_retention.pdf"
  ),
  p_retention,
  width = 9,
  height = 7
)
ggsave(
  file.path(
    out_dir,
    "MaAsLin2_significance_retention.png"
  ),
  p_retention,
  width = 9,
  height = 7,
  dpi = 600
)
# ============================================================
# 26. Save analysis settings
# ============================================================
settings_list <- list(
  Input_file = input_file,
  Metadata_file = metadata_file,
  Original_MaAsLin2_directory =
    original_maaslin_dir,
  Subsampling_directory =
    subsampling_dir,
  N_samples = nrow(counts),
  Original_ASVs = ncol(counts),
  Original_tested_ASVs =
    length(original_asvs),
  Original_total_reads =
    sum(counts),
  Subsampling_depths =
    paste(depths, collapse = ", "),
  N_iterations_per_depth =
    n_iterations,
  Subsampling_source =
    "Previously generated RDS files",
  New_subsampling = "None",
  Analysis_modes =
    "Fixed ASVs and re-filtered ASVs",
  Minimum_abundance =
    min_abundance,
  Minimum_prevalence =
    min_prevalence,
  Filtering_input =
    "Raw ASV counts",
  Filtering_order =
    "Before TSS normalization",
  Normalization = "TSS",
  Transformation =
    selected_transformation,
  Analysis_method =
    "Direct LM reproducing original MaAsLin2 results",
  Model =
    "Abundance ~ CRS + TCS + CRS_TCS",
  CRS_coding =
    "-0.5, +0.5",
  TCS_coding =
    "-0.5, +0.5",
  Interaction_coding =
    "CRS * TCS",
  Standardization =
    "FALSE",
  Multiple_testing_correction =
    "Benjamini-Hochberg",
  Correction_family =
    "ASVs within each factorial effect",
  Fixed_ASV_correction_n =
    length(original_asvs),
  Refiltered_ASV_correction_n =
    "Number of selected ASVs in each iteration",
  Significance_threshold =
    significance_threshold,
  Original_reproduction_tolerance =
    tolerance,
  Original_reproduction_passed =
    "TRUE",
  R_version =
    R.version.string,
  phyloseq_version =
    as.character(
      packageVersion("phyloseq")
    ),
  Maaslin2_version =
    as.character(
      packageVersion("Maaslin2")
    ),
  Native_Maaslin2_BH =
    "Global BH across all 285 tests",
  Manuscript_BH =
    "Effect-specific BH across 95 ASVs",
  Native_global_BH_reproduction_error =
    global_bh_error,
  Reference_q_values =
    "Recalculated effect-specific BH q-values",
  Zero_replacement =
    "Half of the minimum non-zero abundance per ASV",
  Logarithm_base = 2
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
  file.path(out_dir, "MaAsLin2_sensitivity_settings.csv"),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "MaAsLin2_sensitivity_sessionInfo.txt")
)
# ============================================================
# 27. Final report
# ============================================================
cat("\n========================================\n")
cat("Original MaAsLin2 reproduction\n")
cat("========================================\n")
print(
  reproduction_summary,
  row.names = FALSE
)
cat("\n========================================\n")
cat("Filtering sensitivity\n")
cat("========================================\n")
print(
  as.data.frame(filtering_summary),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Effect-level sensitivity\n")
cat("========================================\n")
print(
  as.data.frame(effect_summary),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Original significant ASV sensitivity\n")
cat("========================================\n")
print(
  supplementary_table %>%
    select(
      ASV,
      Mode,
      Depth,
      Original_coef,
      Coef_median,
      Original_q,
      Q_median,
      Q_min,
      Q_max,
      Percent_selected,
      Percent_same_direction_when_tested,
      Percent_significant_same_direction
    ) %>%
    as.data.frame(),
  row.names = FALSE
)
cat("\n========================================\n")
cat("Coefficient similarity\n")
cat("========================================\n")
print(
  as.data.frame(
    coefficient_similarity_summary
  ),
  row.names = FALSE
)
cat("\nAll validation checks passed.\n")
cat(
  "Total subsampled datasets:",
  nrow(filtering_all),
  "\n"
)
cat(
  "Total analysis runs:",
  counter,
  "\n"
)
cat(
  "Output directory:",
  out_dir,
  "\n"
)
cat("Analysis completed successfully.\n")
