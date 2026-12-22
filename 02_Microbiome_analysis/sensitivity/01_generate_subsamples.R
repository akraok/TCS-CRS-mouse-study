#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# Microbiome_Generate_Subsamples.R
#
# Repeated random subsampling without replacement
# for sequencing-depth sensitivity analyses
#
# Triclosan x CRS study
# ============================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
})
# ============================================================
# 1. Settings
# ============================================================
input_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
out_dir <- file.path(
  "Revision_Microbiome_QC",
  "Subsampling"
)
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
depths <- c(2000L, 3000L)
n_iterations <- 100L
random_seed <- 20261221L
set.seed(random_seed)
# ============================================================
# 2. Load original phyloseq object
# ============================================================
ps <- readRDS(input_file)
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
# ============================================================
# Load metadata from samplesheet.csv
# ============================================================
metadata <- read.csv(
  "../01_Microbiome_preprocessing/data/samplesheet.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
# Validate sample IDs
stopifnot(
  "Name" %in% colnames(metadata),
  "Group" %in% colnames(metadata),
  !anyNA(metadata$Name),
  !anyDuplicated(metadata$Name),
  setequal(metadata$Name, rownames(counts))
)
rownames(metadata) <- metadata$Name
# Match metadata order to ASV count table
metadata <- metadata[
  rownames(counts),
  ,
  drop = FALSE
]
# Set experimental group order
metadata$Group <- factor(
  metadata$Group,
  levels = c(
    "Non-Control",
    "Non-TCS",
    "CRS-Control",
    "CRS-TCS"
  )
)
# Validate experimental groups
stopifnot(
  identical(rownames(metadata), rownames(counts)),
  !anyNA(metadata$Group),
  all(table(metadata$Group) == 8L)
)
cat("\nSample metadata loaded from samplesheet.csv\n")
print(table(metadata$Group))
taxonomy <- as(tax_table(ps), "matrix")
taxonomy <- taxonomy[
  colnames(counts),
  ,
  drop = FALSE
]
# ============================================================
# 3. Validate input data
# ============================================================
stopifnot(
  !anyNA(counts),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  identical(rownames(counts), rownames(metadata)),
  identical(colnames(counts), rownames(taxonomy)),
  nrow(counts) == 32L,
  ncol(counts) == 579L,
  sum(counts) == 175082
)
original_depth <- rowSums(counts)
original_observed <- rowSums(counts > 0)
original_shannon <- vegan::diversity(
  counts,
  index = "shannon"
)
if (min(original_depth) < max(depths)) {
  stop(
    "At least one sample has fewer reads ",
    "than the requested subsampling depth."
  )
}
cat("\nOriginal dataset\n")
cat("------------------------------\n")
cat("Samples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
cat("Minimum depth:", min(original_depth), "\n")
cat("Maximum depth:", max(original_depth), "\n")
# ============================================================
# 4. Save original dataset
# ============================================================
original_data <- list(
  counts = counts,
  metadata = metadata,
  taxonomy = taxonomy,
  original_depth = original_depth,
  original_observed = original_observed,
  original_shannon = original_shannon
)
saveRDS(
  original_data,
  file.path(out_dir, "Original_microbiome_data.rds")
)
# ============================================================
# 5. Generate repeated subsamples
# ============================================================
qc_list <- vector(
  "list",
  length(depths) * n_iterations
)
qc_index <- 1L
for (depth in depths) {
  cat(
    "\nGenerating subsamples:",
    depth,
    "reads/sample\n"
  )
  subsamples <- vector(
    "list",
    n_iterations
  )
  names(subsamples) <- sprintf(
    "Iteration_%03d",
    seq_len(n_iterations)
  )
  for (i in seq_len(n_iterations)) {
    # Random subsampling without replacement
    rare_counts <- vegan::rrarefy(
      counts,
      sample = depth
    )
    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------
    stopifnot(
      identical(dim(rare_counts), dim(counts)),
      identical(rownames(rare_counts), rownames(counts)),
      identical(colnames(rare_counts), colnames(counts)),
      all(rowSums(rare_counts) == depth),
      all(rare_counts >= 0),
      all(rare_counts == floor(rare_counts)),
      all(rare_counts <= counts)
    )
    subsamples[[i]] <- rare_counts
    # --------------------------------------------------------
    # Quality control
    # --------------------------------------------------------
    observed <- rowSums(rare_counts > 0)
    shannon <- vegan::diversity(
      rare_counts,
      index = "shannon"
    )
    qc_list[[qc_index]] <- data.frame(
      Depth = depth,
      Iteration = i,
      N_samples = nrow(rare_counts),
      N_ASV_columns = ncol(rare_counts),
      N_detected_ASVs = sum(colSums(rare_counts) > 0),
      Total_reads = sum(rare_counts),
      Min_reads = min(rowSums(rare_counts)),
      Max_reads = max(rowSums(rare_counts)),
      Mean_observed = mean(observed),
      Mean_shannon = mean(shannon),
      Mean_observed_retention_percent =
        mean(observed / original_observed * 100),
      Mean_shannon_retention_percent =
        mean(shannon / original_shannon * 100)
    )
    qc_index <- qc_index + 1L
    if (i %% 10L == 0L) {
      cat(
        "  Completed:",
        i,
        "/",
        n_iterations,
        "\n"
      )
    }
  }
  # ----------------------------------------------------------
  # Save all iterations at this sequencing depth
  # ----------------------------------------------------------
  subsampling_data <- list(
    depth = depth,
    n_iterations = n_iterations,
    random_seed = random_seed,
    sample_names = rownames(counts),
    asv_names = colnames(counts),
    counts = subsamples
  )
  output_file <- file.path(
    out_dir,
    paste0(
      "Subsamples_",
      depth,
      "_reads_",
      n_iterations,
      "_iterations.rds"
    )
  )
  saveRDS(
    subsampling_data,
    output_file,
    compress = TRUE
  )
  cat("Saved:", output_file, "\n")
}
# ============================================================
# 6. Export quality control results
# ============================================================
qc <- do.call(rbind, qc_list)
write.csv(
  qc,
  file.path(out_dir, "Subsampling_QC_all_iterations.csv"),
  row.names = FALSE
)
# ============================================================
# 7. Summarize quality control results
# ============================================================
qc_summary <- do.call(
  rbind,
  lapply(depths, function(depth) {
    x <- qc[qc$Depth == depth, ]
    data.frame(
      Depth = depth,
      N_iterations = nrow(x),
      N_samples = unique(x$N_samples),
      N_ASV_columns = unique(x$N_ASV_columns),
      Total_reads_per_iteration = unique(x$Total_reads),
      Detected_ASVs_mean = mean(x$N_detected_ASVs),
      Detected_ASVs_min = min(x$N_detected_ASVs),
      Detected_ASVs_max = max(x$N_detected_ASVs),
      Observed_mean = mean(x$Mean_observed),
      Shannon_mean = mean(x$Mean_shannon),
      Observed_retention_mean =
        mean(x$Mean_observed_retention_percent),
      Shannon_retention_mean =
        mean(x$Mean_shannon_retention_percent)
    )
  })
)
write.csv(
  qc_summary,
  file.path(out_dir, "Subsampling_QC_summary.csv"),
  row.names = FALSE
)
# ============================================================
# 8. Save sample manifest
# ============================================================
sample_manifest <- data.frame(
  Sample_ID = rownames(counts),
  Original_reads = original_depth,
  Original_observed_ASVs = original_observed,
  Original_Shannon = original_shannon,
  metadata,
  row.names = NULL,
  check.names = FALSE
)
write.csv(
  sample_manifest,
  file.path(out_dir, "Subsampling_sample_manifest.csv"),
  row.names = FALSE
)
# ============================================================
# 9. Save analysis settings
# ============================================================
settings <- data.frame(
  Parameter = c(
    "Input_file",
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
    "Abundance_filtering",
    "Prevalence_filtering",
    "Sample_exclusion",
    "phyloseq_version",
    "vegan_version",
    "Metadata_file"
  ),
  Value = c(
    input_file,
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
    "None",
    "None",
    "None",
    as.character(packageVersion("phyloseq")),
    as.character(packageVersion("vegan")),
    "../01_Microbiome_preprocessing/data/samplesheet.csv"
  )
)
write.csv(
  settings,
  file.path(out_dir, "Subsampling_settings.csv"),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "Subsampling_sessionInfo.txt")
)
# ============================================================
# 10. Final report
# ============================================================
cat("\n========================================\n")
cat("Subsampling QC summary\n")
cat("========================================\n")
print(
  qc_summary,
  row.names = FALSE
)
cat("\nAll validation checks passed.\n")
cat("Total subsampled datasets:", nrow(qc), "\n")
cat("Output directory:", out_dir, "\n")
cat("Analysis completed successfully.\n")
