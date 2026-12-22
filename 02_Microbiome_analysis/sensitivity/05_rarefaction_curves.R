#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# CRS-TCS microbiome revision
# Microbiome_Rarefaction_Curves.R
#
# Rarefaction curves:
#   1. Observed ASVs
#   2. Shannon diversity
#
# Input:
#   phyloseq_PacBio16S.rds
#   samplesheet.csv
#
# Output:
#   Revision_Microbiome_QC/Rarefaction_Curves/
#
# Sampling:
#   Random subsampling without replacement
#   100 iterations per sample and sequencing depth
#
# Original ASV counts and taxonomy are not modified.
# ============================================================
# ============================================================
# 0. Settings
# ============================================================
rds_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
metadata_file <- "../01_Microbiome_preprocessing/data/samplesheet.csv"
out <- file.path(
  "Revision_Microbiome_QC",
  "Rarefaction_Curves"
)
n_iterations <- 100L
depth_step <- 250L
reference_depths <- c(2000L, 3000L)
random_seed <- 20261221L
figure_dpi <- 600
groups <- c(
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
# 1. Required packages
# ============================================================
packages <- c(
  "phyloseq",
  "vegan",
  "ggplot2",
  "patchwork"
)
missing_packages <- packages[
  !vapply(
    packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]
if (length(missing_packages)) {
  stop(
    "Install the required packages: ",
    paste(missing_packages, collapse = ", ")
  )
}
library(ggplot2)
dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)
if (!dir.exists(out)) {
  stop("Cannot create output directory: ", out)
}
# ============================================================
# 2. Load and validate metadata
# ============================================================
if (!file.exists(rds_file)) {
  stop("RDS file not found: ", rds_file)
}
if (!file.exists(metadata_file)) {
  stop("Metadata file not found: ", metadata_file)
}
expected <- data.frame(
  Name = sprintf("TC%02d", 1:32),
  Group = rep(groups, each = 8),
  stringsAsFactors = FALSE
)
meta <- read.csv(
  metadata_file,
  colClasses = "character",
  check.names = FALSE
)
if (
  !all(c("Name", "Group") %in% names(meta)) ||
  anyDuplicated(names(meta))
) {
  stop(
    "samplesheet.csv must contain unique Name and Group columns."
  )
}
meta <- meta[, c("Name", "Group"), drop = FALSE]
meta$Name <- trimws(meta$Name)
meta$Group <- gsub(
  "_",
  "-",
  trimws(meta$Group)
)
validate_ids <- function(ids, source) {
  if (
    !length(ids) ||
    anyNA(ids) ||
    any(!nzchar(trimws(ids))) ||
    anyDuplicated(ids)
  ) {
    stop(source, " contains invalid or duplicate IDs.")
  }
}
validate_ids(meta$Name, "../01_Microbiome_preprocessing/data/samplesheet.csv")
if (!setequal(meta$Name, expected$Name)) {
  stop("Expected sample IDs TC01 through TC32.")
}
meta <- meta[
  match(expected$Name, meta$Name),
  ,
  drop = FALSE
]
if (
  anyNA(meta$Group) ||
  !identical(meta$Group, expected$Group)
) {
  stop("Sample-to-group assignments do not match.")
}
meta$Group <- factor(
  meta$Group,
  levels = groups
)
cat("\n===== Sample allocation =====\n")
print(table(meta$Group))
# ============================================================
# 3. Load and validate the original ASV count table
# ============================================================
ps <- readRDS(rds_file)
if (!inherits(ps, "phyloseq")) {
  stop("The RDS file must contain a phyloseq object.")
}
otu <- phyloseq::otu_table(ps)
counts <- as(otu, "matrix")
if (phyloseq::taxa_are_rows(otu)) {
  counts <- t(counts)
}
validate_ids(
  rownames(counts),
  "ASV count table sample IDs"
)
validate_ids(
  colnames(counts),
  "ASV count table ASV IDs"
)
if (!setequal(rownames(counts), meta$Name)) {
  stop("Sample IDs differ between metadata and ASV table.")
}
counts <- counts[
  meta$Name,
  ,
  drop = FALSE
]
if (
  !is.numeric(counts) ||
  any(!is.finite(counts)) ||
  any(counts < 0 | counts != floor(counts))
) {
  stop(
    "The ASV table must contain nonnegative integer counts."
  )
}
depth <- rowSums(counts)
if (any(depth == 0)) {
  stop("One or more samples contain zero reads.")
}
# Confirm the original manuscript dataset.
stopifnot(
  nrow(counts) == 32L,
  ncol(counts) == 579L,
  sum(counts) == 175082,
  min(depth) == 3376,
  max(depth) == 7832
)
cat("\n===== Original ASV count table =====\n")
cat("Samples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
cat("Minimum depth:", min(depth), "\n")
cat("Maximum depth:", max(depth), "\n")
cat("Mean depth:", mean(depth), "\n")
cat("Median depth:", median(depth), "\n")
cat(
  "Globally singleton ASVs:",
  sum(colSums(counts) == 1),
  "\n"
)
if (any(depth < max(reference_depths))) {
  stop("Not all samples reach the reference depths.")
}
# ============================================================
# 4. Original diversity values
# ============================================================
original_diversity <- data.frame(
  Name = meta$Name,
  Group = meta$Group,
  Total_reads = unname(depth),
  Observed_ASVs = rowSums(counts > 0),
  Shannon = vegan::diversity(
    counts,
    index = "shannon"
  )
)
write.csv(
  original_diversity,
  file.path(
    out,
    "Original_sample_diversity.csv"
  ),
  row.names = FALSE
)
cat("\n===== Original sample diversity =====\n")
print(
  original_diversity,
  row.names = FALSE
)
# ============================================================
# 5. Generate rarefaction curves
# ============================================================
# For each sample:
#
# 1. Generate sequencing depths in increments of 250 reads.
# 2. Include 2000 and 3000 reads explicitly.
# 3. Include the original sequencing depth.
# 4. Perform 100 independent subsampling iterations at
#    each depth without replacement.
# 5. Calculate Observed ASVs and Shannon diversity.
#
# At the original sequencing depth, the diversity values
# are deterministic and do not require random subsampling.
set.seed(random_seed)
rarefaction_results <- vector(
  "list",
  nrow(counts)
)
for (i in seq_len(nrow(counts))) {
  sample_id <- rownames(counts)[i]
  sample_group <- as.character(meta$Group[i])
  x <- counts[i, ]
  # Remove zero-count entries for computational efficiency.
  # No detected ASVs are excluded.
  x <- x[x > 0]
  sample_depth <- sum(x)
  depth_grid <- sort(
    unique(
      c(
        seq(
          from = depth_step,
          to = sample_depth,
          by = depth_step
        ),
        reference_depths[
          reference_depths <= sample_depth
        ],
        sample_depth
      )
    )
  )
  cat(
    "\nProcessing:",
    sample_id,
    "| Group:",
    sample_group,
    "| Reads:",
    sample_depth,
    "| Depth points:",
    length(depth_grid),
    "\n"
  )
  sample_results <- lapply(
    depth_grid,
    function(d) {
      if (d == sample_depth) {
        observed <- rep(
          length(x),
          n_iterations
        )
        shannon <- rep(
          vegan::diversity(x, index = "shannon"),
          n_iterations
        )
      } else {
        # Replicate the original count vector.
        # Each row is subsampled independently.
        input_matrix <- matrix(
          rep(x, times = n_iterations),
          nrow = n_iterations,
          byrow = TRUE
        )
        rare_counts <- vegan::rrarefy(
          input_matrix,
          sample = d
        )
        stopifnot(
          all(rowSums(rare_counts) == d)
        )
        observed <- rowSums(
          rare_counts > 0
        )
        shannon <- vegan::diversity(
          rare_counts,
          index = "shannon"
        )
      }
      data.frame(
        Name = sample_id,
        Group = sample_group,
        Original_depth = sample_depth,
        Subsample_depth = d,
        Iteration = seq_len(n_iterations),
        Observed_ASVs = observed,
        Shannon = shannon,
        stringsAsFactors = FALSE
      )
    }
  )
  rarefaction_results[[i]] <- do.call(
    rbind,
    sample_results
  )
}
rare_raw <- do.call(
  rbind,
  rarefaction_results
)
rownames(rare_raw) <- NULL
rare_raw$Group <- factor(
  rare_raw$Group,
  levels = groups
)
stopifnot(
  all(is.finite(rare_raw$Observed_ASVs)),
  all(is.finite(rare_raw$Shannon)),
  all(
    rare_raw$Subsample_depth <=
      rare_raw$Original_depth
  )
)
write.csv(
  rare_raw,
  file.path(
    out,
    "Rarefaction_iterations.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 6. Summarize rarefaction curves
# ============================================================
# Calculate the mean, SD, median and central 95% interval
# across random subsampling iterations.
#
# These intervals describe subsampling variability.
# They are not biological confidence intervals.
summarize_values <- function(x) {
  c(
    Mean = mean(x),
    SD = sd(x),
    Median = median(x),
    Q025 = unname(quantile(x, 0.025)),
    Q975 = unname(quantile(x, 0.975))
  )
}
split_data <- split(
  rare_raw,
  interaction(
    rare_raw$Name,
    rare_raw$Subsample_depth,
    drop = TRUE
  )
)
rare_summary <- do.call(
  rbind,
  lapply(
    split_data,
    function(dat) {
      obs <- summarize_values(
        dat$Observed_ASVs
      )
      sha <- summarize_values(
        dat$Shannon
      )
      data.frame(
        Name = dat$Name[1],
        Group = as.character(dat$Group[1]),
        Original_depth = dat$Original_depth[1],
        Subsample_depth = dat$Subsample_depth[1],
        N_iterations = nrow(dat),
        Observed_mean = obs["Mean"],
        Observed_SD = obs["SD"],
        Observed_median = obs["Median"],
        Observed_Q025 = obs["Q025"],
        Observed_Q975 = obs["Q975"],
        Shannon_mean = sha["Mean"],
        Shannon_SD = sha["SD"],
        Shannon_median = sha["Median"],
        Shannon_Q025 = sha["Q025"],
        Shannon_Q975 = sha["Q975"],
        row.names = NULL
      )
    }
  )
)
rownames(rare_summary) <- NULL
rare_summary$Group <- factor(
  rare_summary$Group,
  levels = groups
)
rare_summary <- rare_summary[
  order(
    rare_summary$Name,
    rare_summary$Subsample_depth
  ),
  ,
  drop = FALSE
]
stopifnot(
  all(rare_summary$N_iterations == n_iterations)
)
write.csv(
  rare_summary,
  file.path(
    out,
    "Rarefaction_curve_summary.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 7. Validate original-depth endpoints
# ============================================================
endpoint <- rare_summary[
  rare_summary$Subsample_depth ==
    rare_summary$Original_depth,
  ,
  drop = FALSE
]
endpoint <- endpoint[
  match(original_diversity$Name, endpoint$Name),
  ,
  drop = FALSE
]
stopifnot(
  nrow(endpoint) == 32L,
  identical(
    endpoint$Name,
    original_diversity$Name
  ),
  isTRUE(
    all.equal(
      endpoint$Observed_mean,
      unname(original_diversity$Observed_ASVs),
      check.attributes = FALSE
    )
  ),
  isTRUE(
    all.equal(
      endpoint$Shannon_mean,
      unname(original_diversity$Shannon),
      check.attributes = FALSE
    )
  )
)
cat(
  "\nOriginal-depth endpoint validation: PASSED\n"
)
# ============================================================
# 8. Evaluate diversity at 2000 and 3000 reads
# ============================================================
reference_summary <- rare_summary[
  rare_summary$Subsample_depth %in%
    reference_depths,
  ,
  drop = FALSE
]
original_index <- match(
  reference_summary$Name,
  original_diversity$Name
)
reference_summary$Original_observed <-
  original_diversity$Observed_ASVs[
    original_index
  ]
reference_summary$Original_shannon <-
  original_diversity$Shannon[
    original_index
  ]
reference_summary$Observed_retention_percent <-
  100 *
  reference_summary$Observed_mean /
  reference_summary$Original_observed
reference_summary$Shannon_retention_percent <-
  ifelse(
    reference_summary$Original_shannon > 0,
    100 *
      reference_summary$Shannon_mean /
      reference_summary$Original_shannon,
    NA_real_
  )
reference_summary$Shannon_difference <-
  reference_summary$Shannon_mean -
  reference_summary$Original_shannon
stopifnot(
  nrow(reference_summary) ==
    32L * length(reference_depths)
)
write.csv(
  reference_summary,
  file.path(
    out,
    "Reference_depths_by_sample.csv"
  ),
  row.names = FALSE
)
# ============================================================
# 9. Summarize diversity retention across samples
# ============================================================
retention_summary <- do.call(
  rbind,
  lapply(
    reference_depths,
    function(d) {
      dat <- reference_summary[
        reference_summary$Subsample_depth == d,
        ,
        drop = FALSE
      ]
      data.frame(
        Depth = d,
        N_samples = nrow(dat),
        Observed_retention_mean =
          mean(dat$Observed_retention_percent),
        Observed_retention_median =
          median(dat$Observed_retention_percent),
        Observed_retention_min =
          min(dat$Observed_retention_percent),
        Observed_retention_max =
          max(dat$Observed_retention_percent),
        Shannon_retention_mean =
          mean(dat$Shannon_retention_percent),
        Shannon_retention_median =
          median(dat$Shannon_retention_percent),
        Shannon_retention_min =
          min(dat$Shannon_retention_percent),
        Shannon_retention_max =
          max(dat$Shannon_retention_percent),
        Shannon_difference_median =
          median(dat$Shannon_difference)
      )
    }
  )
)
write.csv(
  retention_summary,
  file.path(
    out,
    "Reference_depths_retention_summary.csv"
  ),
  row.names = FALSE
)
cat("\n===== Diversity retention at reference depths =====\n")
print(
  retention_summary,
  row.names = FALSE,
  digits = 4
)
# ============================================================
# 10. Plot rarefaction curves
# ============================================================
# Each line represents one mouse.
# Lines are colored according to experimental group.
#
# Vertical dashed lines indicate the sequencing depths
# selected for subsequent sensitivity analyses.
#
# Curves show the mean across 100 subsampling iterations.
make_rarefaction_plot <- function(
    variable,
    y_label
) {
  ggplot(
    rare_summary,
    aes(
      x = Subsample_depth,
      y = .data[[variable]],
      group = Name,
      color = Group
    )
  ) +
    geom_vline(
      xintercept = reference_depths,
      linetype = "dashed",
      color = "grey45",
      linewidth = 0.5
    ) +
    geom_line(
      linewidth = 0.65,
      alpha = 0.85
    ) +
    scale_color_manual(
      values = group_colors,
      breaks = groups,
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = seq(
        0,
        8000,
        by = 2000
      ),
      labels = scales::label_comma(),
      limits = c(0, 8000),
      expand = expansion(
        mult = c(0.01, 0.02)
      )
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.02, 0.05)
      )
    ) +
    labs(
      x = "Sequencing depth (reads/sample)",
      y = y_label,
      color = NULL
    ) +
    theme_classic(
      base_size = 13
    ) +
    theme(
      axis.text = element_text(
        color = "black",
        size = 11
      ),
      axis.title = element_text(
        color = "black",
        size = 13
      ),
      axis.line = element_line(
        linewidth = 0.6
      ),
      axis.ticks = element_line(
        linewidth = 0.6
      ),
      legend.position = "bottom",
      legend.text = element_text(
        size = 11
      ),
      plot.margin = margin(
        10, 10, 10, 10
      )
    )
}
p_observed <- make_rarefaction_plot(
  variable = "Observed_mean",
  y_label = "Observed ASVs"
)
p_shannon <- make_rarefaction_plot(
  variable = "Shannon_mean",
  y_label = "Shannon diversity"
)
# ============================================================
# 11. Combine plots
# ============================================================
combined_plot <- patchwork::wrap_plots(
  p_observed,
  p_shannon,
  ncol = 2,
  guides = "collect"
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )
combined_plot <- combined_plot &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(
      size = 15,
      face = "bold"
    )
  )
# ============================================================
# 12. Save figures
# ============================================================
save_figure <- function(
    plot,
    filename,
    width,
    height
) {
  stem <- file.path(
    out,
    filename
  )
  ggsave(
    filename = paste0(stem, ".png"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = figure_dpi,
    bg = "white"
  )
  ggsave(
    filename = paste0(stem, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
}
save_figure(
  plot = p_observed,
  filename = "Rarefaction_Observed_ASVs",
  width = 5.5,
  height = 4.5
)
save_figure(
  plot = p_shannon,
  filename = "Rarefaction_Shannon",
  width = 5.5,
  height = 4.5
)
save_figure(
  plot = combined_plot,
  filename = "Rarefaction_Observed_ASVs_Shannon",
  width = 10,
  height = 4.8
)
# ============================================================
# 13. Save analysis settings and session information
# ============================================================
settings <- data.frame(
  Parameter = c(
    "Input_RDS",
    "Metadata",
    "N_samples",
    "N_ASVs",
    "Total_reads",
    "Minimum_depth",
    "Maximum_depth",
    "Depth_step",
    "Iterations_per_depth",
    "Reference_depths",
    "Sampling_method",
    "Random_seed",
    "Shannon_logarithm",
    "Curve_summary",
    "ASV_filtering"
  ),
  Value = c(
    rds_file,
    metadata_file,
    nrow(counts),
    ncol(counts),
    sum(counts),
    min(depth),
    max(depth),
    depth_step,
    n_iterations,
    paste(reference_depths, collapse = ";"),
    "Random sampling without replacement",
    random_seed,
    "Natural logarithm",
    "Mean across subsampling iterations",
    "No abundance or prevalence filtering"
  ),
  stringsAsFactors = FALSE
)
write.csv(
  settings,
  file.path(
    out,
    "Rarefaction_analysis_settings.csv"
  ),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(
    out,
    "Rarefaction_sessionInfo.txt"
  )
)
# ============================================================
# 14. Completion
# ============================================================
cat("\n============================================\n")
cat("Rarefaction analysis completed.\n")
cat("============================================\n")
cat("\nSamples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
cat("Iterations per depth:", n_iterations, "\n")
cat("Total iteration records:", nrow(rare_raw), "\n")
cat("Total curve points:", nrow(rare_summary), "\n")
cat("\n===== Reference-depth summary =====\n")
print(
  retention_summary,
  row.names = FALSE,
  digits = 4
)
cat(
  "\nOutput directory:\n",
  normalizePath(out),
  "\n"
)
print(combined_plot)
