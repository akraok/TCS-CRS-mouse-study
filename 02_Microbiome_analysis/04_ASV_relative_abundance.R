#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# TCS_ASV_relative_abundance.R
#
# Relative abundance of TCS-associated ASVs:
#
#   ASV1   : Taurinivorans muris
#   ASV2   : Putative Akkermansia muciniphila
#   ASV16  : Unclassified bacterium
#   ASV140 : Unclassified bacterium
#
# Four groups, n = 8 per group.
#
# Relative abundance (%) =
#   ASV reads / total ASV reads per sample * 100
#
# Statistical results are imported from the factorial
# MaAsLin2 model:
#
#   ASV abundance ~ TCS + CRS + CRS_TCS
#
# Effect-specific BH q-values for the TCS main effect
# are used.
#
# Statistical results are checked against the
# corresponding main forest plot.
#
# No additional statistical tests are performed.
#
# Combined figure:
#   Four ASVs arranged horizontally.
#   Width: 12 inches
#   Height: 3.6 inches
#   Resolution: 600 dpi
#   No panel tags.
#   Larger taxonomic labels.
#   Horizontal two-line group labels.
#   Y-axis title displayed only in the first panel.
#   Independent y-axis scales.
#   All y-axes start at zero.
#
# Required packages:
#   phyloseq
#   ggplot2
#   patchwork
#   ggtext
# ============================================================
# ============================================================
# 0. Settings
# ============================================================
rds_file <- "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds"
metadata_file <- "../01_Microbiome_preprocessing/data/samplesheet.csv"
maaslin_file <- file.path(
  "Maaslin2_factorial",
  "TCS_main_effect_all_ASVs.csv"
)
forest_file <- file.path(
  "Maaslin2_factorial",
  "TCS_main_effect_forestplot_q005_plot_data.csv"
)
out <- "TCS_ASV_relative_abundance"
target_ids <- c(
  "ASV1",
  "ASV2",
  "ASV16",
  "ASV140"
)
strict_q <- 0.05
show_q_values <- TRUE
individual_width <- 4.5
individual_height <- 4.8
combined_width <- 12
combined_height <- 3.6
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
group_labels <- c(
  "Non-Control" = "Non-\nControl",
  "Non-TCS"     = "Non-\nTCS",
  "CRS-Control" = "CRS-\nControl",
  "CRS-TCS"     = "CRS-\nTCS"
)
# Y-axis settings
y_axis_start <- 0
y_axis_headroom <- 1.15
y_axis_n_breaks <- 5
# ============================================================
# 1. Required packages
# ============================================================
packages <- c(
  "phyloseq",
  "ggplot2",
  "patchwork",
  "ggtext"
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
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}
library(ggplot2)
library(patchwork)
dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)
if (!dir.exists(out)) {
  stop(
    "Cannot create output directory: ",
    out
  )
}
write_table <- function(dat, filename) {
  write.csv(
    dat,
    file.path(out, filename),
    row.names = FALSE,
    na = ""
  )
}
# ============================================================
# 2. Read metadata and phyloseq object
# ============================================================
if (!file.exists(rds_file)) {
  stop(
    "RDS file not found: ",
    rds_file
  )
}
if (!file.exists(metadata_file)) {
  stop(
    "Metadata file not found: ",
    metadata_file
  )
}
expected <- data.frame(
  Name = sprintf("TC%02d", 1:32),
  Group = rep(groups, each = 8),
  stringsAsFactors = FALSE
)
header <- readLines(
  metadata_file,
  n = 1L,
  warn = FALSE
)
separator <- if (
  any(grepl("\t", header, fixed = TRUE))
) {
  "\t"
} else {
  ","
}
meta <- read.table(
  metadata_file,
  header = TRUE,
  sep = separator,
  quote = "\"",
  comment.char = "",
  colClasses = "character",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
names(meta) <- trimws(names(meta))
if (
  !all(c("Name", "Group") %in% names(meta)) ||
  anyDuplicated(names(meta))
) {
  stop(
    paste(
      "samplesheet.csv must contain",
      "unique Name and Group columns."
    )
  )
}
meta <- meta[
  ,
  c("Name", "Group"),
  drop = FALSE
]
meta$Name <- trimws(meta$Name)
meta$Group <- trimws(meta$Group)
meta$Group <- gsub(
  "_",
  "-",
  meta$Group
)
ps <- readRDS(rds_file)
if (!inherits(ps, "phyloseq")) {
  stop(
    "The RDS must contain a phyloseq object."
  )
}
ps_ids <- phyloseq::sample_names(ps)
# ============================================================
# 3. Validate sample IDs and group assignments
# ============================================================
validate_ids <- function(ids, source) {
  if (
    !length(ids) ||
    anyNA(ids) ||
    any(!nzchar(trimws(ids))) ||
    anyDuplicated(ids)
  ) {
    stop(
      source,
      " has missing, blank or duplicate IDs."
    )
  }
}
show_ids <- function(ids) {
  if (length(ids)) {
    paste(ids, collapse = ", ")
  } else {
    "(none)"
  }
}
validate_ids(
  meta$Name,
  "../01_Microbiome_preprocessing/data/samplesheet.csv"
)
validate_ids(
  ps_ids,
  "phyloseq"
)
validate_ids(
  target_ids,
  "Target ASVs"
)
cat("\n===== Sample ID checks =====\n")
cat(
  "phyloseq:",
  length(ps_ids),
  "| samplesheet:",
  nrow(meta),
  "\n"
)
cat(
  "Only in phyloseq:",
  show_ids(setdiff(ps_ids, meta$Name)),
  "\n"
)
cat(
  "Only in samplesheet:",
  show_ids(setdiff(meta$Name, ps_ids)),
  "\n"
)
cat(
  "Expected IDs missing from phyloseq:",
  show_ids(setdiff(expected$Name, ps_ids)),
  "\n"
)
cat(
  "Expected IDs missing from samplesheet:",
  show_ids(setdiff(expected$Name, meta$Name)),
  "\n"
)
cat(
  "Unexpected phyloseq IDs:",
  show_ids(setdiff(ps_ids, expected$Name)),
  "\n"
)
cat(
  "Unexpected samplesheet IDs:",
  show_ids(setdiff(meta$Name, expected$Name)),
  "\n"
)
if (
  !setequal(ps_ids, expected$Name) ||
  !setequal(meta$Name, expected$Name)
) {
  stop(
    paste(
      "Resolve sample ID discrepancies.",
      "Expected TC01 through TC32."
    )
  )
}
meta <- meta[
  match(expected$Name, meta$Name),
  ,
  drop = FALSE
]
wrong_group <- is.na(meta$Group) |
  meta$Group != expected$Group
if (any(wrong_group)) {
  print(
    data.frame(
      Name = meta$Name,
      observed = meta$Group,
      expected = expected$Group
    )[wrong_group, ],
    row.names = FALSE
  )
  stop(
    "Resolve sample-to-group discrepancies."
  )
}
meta$Group <- factor(
  meta$Group,
  levels = groups
)
meta$CRS <- factor(
  sub("-.*$", "", meta$Group),
  levels = c("Non", "CRS")
)
meta$TCS <- factor(
  sub("^.*-", "", meta$Group),
  levels = c("Control", "TCS")
)
cat("\n===== Group allocation =====\n")
print(
  table(meta$CRS, meta$TCS)
)
stopifnot(
  nrow(meta) == 32L,
  all(table(meta$Group) == 8L)
)
# ============================================================
# 4. Extract the original ASV count table
# ============================================================
otu <- phyloseq::otu_table(ps)
counts <- as(
  otu,
  "matrix"
)
if (phyloseq::taxa_are_rows(otu)) {
  counts <- t(counts)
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
    paste(
      "The ASV table must contain finite,",
      "nonnegative integer counts."
    )
  )
}
validate_ids(
  colnames(counts),
  "ASV count table"
)
missing_asvs <- setdiff(
  target_ids,
  colnames(counts)
)
if (length(missing_asvs)) {
  stop(
    "Target ASVs not found: ",
    show_ids(missing_asvs)
  )
}
depth <- rowSums(counts)
if (any(depth == 0)) {
  stop(
    "Zero total reads in: ",
    show_ids(meta$Name[depth == 0])
  )
}
cat("\n===== ASV count table =====\n")
cat(
  "Samples:",
  nrow(counts),
  "\n"
)
cat(
  "Total ASVs:",
  ncol(counts),
  "\n"
)
cat(
  "Total reads:",
  sum(counts),
  "\n"
)
# ============================================================
# 5. Calculate relative abundance
# ============================================================
abundance <- do.call(
  rbind,
  lapply(
    target_ids,
    function(asv) {
      asv_reads <- counts[, asv]
      data.frame(
        Name = meta$Name,
        Group = meta$Group,
        CRS = meta$CRS,
        TCS = meta$TCS,
        ASV_ID = asv,
        Total_reads = unname(depth),
        ASV_reads = unname(asv_reads),
        Relative_abundance_pct =
          unname(100 * asv_reads / depth),
        stringsAsFactors = FALSE
      )
    }
  )
)
rownames(abundance) <- NULL
abundance$Group <- factor(
  abundance$Group,
  levels = groups
)
abundance$ASV_ID <- factor(
  abundance$ASV_ID,
  levels = target_ids
)
stopifnot(
  nrow(abundance) ==
    nrow(meta) * length(target_ids),
  all(
    table(
      abundance$ASV_ID,
      abundance$Group
    ) == 8L
  ),
  all(abundance$Relative_abundance_pct >= 0),
  all(abundance$Relative_abundance_pct <= 100)
)
# ============================================================
# 6. Taxonomic labels
# ============================================================
annotation <- data.frame(
  ASV_ID = target_ids,
  Taxon_display = c(
    "Taurinivorans muris",
    "Putative Akkermansia muciniphila",
    "Unclassified bacterium",
    "Unclassified bacterium"
  ),
  Taxonomy_source = c(
    "Original reference database",
    "Supplementary BLASTn",
    "Unresolved",
    "Unresolved"
  ),
  stringsAsFactors = FALSE
)
abundance$Taxon_display <-
  annotation$Taxon_display[
    match(
      as.character(abundance$ASV_ID),
      annotation$ASV_ID
    )
  ]
tax <- phyloseq::tax_table(
  ps,
  errorIfNULL = FALSE
)
if (!is.null(tax)) {
  tax <- as(tax, "matrix")
  original_taxonomy <- data.frame(
    ASV_ID = target_ids,
    tax[
      match(target_ids, rownames(tax)),
      ,
      drop = FALSE
    ],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(original_taxonomy) <- NULL
  write_table(
    original_taxonomy,
    "Target_ASVs_original_taxonomy.csv"
  )
}
write_table(
  annotation,
  "Target_ASVs_display_annotation.csv"
)
# ============================================================
# 7. Import existing factorial MaAsLin2 results
# ============================================================
if (!file.exists(maaslin_file)) {
  stop(
    "Factorial MaAsLin2 result file not found: ",
    maaslin_file
  )
}
maaslin <- read.csv(
  maaslin_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
required_columns <- c(
  "ASV_ID",
  "metadata",
  "coef",
  "stderr",
  "pval",
  "q_BH"
)
if (
  !all(required_columns %in% names(maaslin))
) {
  stop(
    paste(
      "Required columns are missing from",
      "factorial MaAsLin2 results."
    )
  )
}
if (
  anyNA(maaslin$metadata) ||
  !all(maaslin$metadata == "TCS")
) {
  stop(
    "The result file must contain TCS main effects only."
  )
}
validate_ids(
  maaslin$ASV_ID,
  "Factorial MaAsLin2 results"
)
maaslin$q_TCS_BH <- maaslin$q_BH
invalid_q <- !is.na(maaslin$q_BH) &
  (
    !is.finite(maaslin$q_BH) |
      maaslin$q_BH < 0 |
      maaslin$q_BH > 1
  )
if (any(invalid_q)) {
  stop(
    "Invalid q-values in factorial MaAsLin2 results."
  )
}
significant_ids <- maaslin$ASV_ID[
  is.finite(maaslin$q_BH) &
    maaslin$q_BH < strict_q
]
cat(
  "\n===== Significant TCS-associated ASVs =====\n"
)
print(significant_ids)
if (!setequal(target_ids, significant_ids)) {
  cat("\nSignificant ASVs:\n")
  print(significant_ids)
  cat("\nTarget ASVs:\n")
  print(target_ids)
  stop(
    paste(
      "Target ASVs do not match",
      "the significant TCS-associated ASVs."
    )
  )
}
result_index <- match(
  target_ids,
  maaslin$ASV_ID
)
if (anyNA(result_index)) {
  stop(
    "Target ASVs missing from factorial MaAsLin2 results."
  )
}
target_results <- maaslin[
  result_index,
  ,
  drop = FALSE
]
if (
  any(!is.finite(target_results$q_TCS_BH)) ||
  any(target_results$q_TCS_BH < 0) ||
  any(target_results$q_TCS_BH >= strict_q)
) {
  stop(
    "One or more target ASVs do not meet q < 0.05."
  )
}
if (
  any(!is.finite(target_results$coef)) ||
  any(!is.finite(target_results$stderr)) ||
  any(target_results$stderr < 0) ||
  any(!is.finite(target_results$pval)) ||
  any(target_results$pval < 0) ||
  any(target_results$pval > 1)
) {
  stop(
    "Invalid factorial MaAsLin2 statistical estimates."
  )
}
if ("Taxon_display" %in% names(target_results)) {
  target_results$Taxon_display_factorial <-
    target_results$Taxon_display
}
target_results$Taxon_display <-
  annotation$Taxon_display[
    match(
      target_results$ASV_ID,
      annotation$ASV_ID
    )
  ]
target_results$Taxonomy_source <-
  annotation$Taxonomy_source[
    match(
      target_results$ASV_ID,
      annotation$ASV_ID
    )
  ]
result_index <- match(
  as.character(abundance$ASV_ID),
  target_results$ASV_ID
)
abundance$MaAsLin2_coef <-
  target_results$coef[result_index]
abundance$MaAsLin2_pval <-
  target_results$pval[result_index]
abundance$q_TCS_BH <-
  target_results$q_TCS_BH[result_index]
# ============================================================
# 7.1. Verify consistency with the main forest plot
# ============================================================
if (!file.exists(forest_file)) {
  stop(
    "Forest plot data file not found: ",
    forest_file
  )
}
forest_data <- read.csv(
  forest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
forest_required <- c(
  "ASV_ID",
  "metadata",
  "coef",
  "stderr",
  "pval",
  "q_BH"
)
if (
  !all(forest_required %in% names(forest_data))
) {
  stop(
    "Required columns are missing from forest plot data."
  )
}
if (
  anyNA(forest_data$metadata) ||
  !all(forest_data$metadata == "TCS")
) {
  stop(
    "The forest plot data must contain TCS main effects only."
  )
}
validate_ids(
  forest_data$ASV_ID,
  "Forest plot data"
)
if (!setequal(target_ids, forest_data$ASV_ID)) {
  stop(
    "ASV IDs do not match the main forest plot."
  )
}
forest_index <- match(
  target_ids,
  forest_data$ASV_ID
)
comparison <- data.frame(
  ASV_ID = target_ids,
  q_Relative_abundance =
    target_results$q_TCS_BH,
  q_Forest_plot =
    forest_data$q_BH[forest_index],
  coef_Relative_abundance =
    target_results$coef,
  coef_Forest_plot =
    forest_data$coef[forest_index],
  SE_Relative_abundance =
    target_results$stderr,
  SE_Forest_plot =
    forest_data$stderr[forest_index],
  p_Relative_abundance =
    target_results$pval,
  p_Forest_plot =
    forest_data$pval[forest_index],
  stringsAsFactors = FALSE
)
same_numeric <- function(x, y) {
  is.finite(x) &
    is.finite(y) &
    (
      abs(x - y) <=
        1e-10 * pmax(
          abs(x),
          abs(y),
          .Machine$double.eps
        )
    )
}
comparison$Identical_q <- same_numeric(
  comparison$q_Relative_abundance,
  comparison$q_Forest_plot
)
comparison$Identical_coef <- same_numeric(
  comparison$coef_Relative_abundance,
  comparison$coef_Forest_plot
)
comparison$Identical_SE <- same_numeric(
  comparison$SE_Relative_abundance,
  comparison$SE_Forest_plot
)
comparison$Identical_p <- same_numeric(
  comparison$p_Relative_abundance,
  comparison$p_Forest_plot
)
cat(
  "\n===== Consistency with the main forest plot =====\n"
)
print(
  comparison,
  row.names = FALSE
)
write_table(
  comparison,
  "Forestplot_consistency_check.csv"
)
if (
  !all(comparison$Identical_q) ||
  !all(comparison$Identical_coef) ||
  !all(comparison$Identical_SE) ||
  !all(comparison$Identical_p)
) {
  stop(
    "Statistical results differ from the main forest plot."
  )
}
if ("Taxon_display" %in% names(forest_data)) {
  forest_taxon <- forest_data$Taxon_display[
    forest_index
  ]
  taxonomy_matches <- !is.na(forest_taxon) &
    forest_taxon == target_results$Taxon_display
  if (!all(taxonomy_matches)) {
    warning(
      "Taxonomic display labels differ from the forest plot."
    )
  }
}
cat(
  "\nAll statistical results match the main forest plot.\n"
)
write_table(
  target_results,
  "Target_ASVs_MaAsLin2_results.csv"
)
# ============================================================
# 8. Descriptive statistics
# ============================================================
summary_df <- do.call(
  rbind,
  lapply(
    target_ids,
    function(asv) {
      do.call(
        rbind,
        lapply(
          groups,
          function(group) {
            x <- abundance$Relative_abundance_pct[
              abundance$ASV_ID == asv &
                abundance$Group == group
            ]
            data.frame(
              ASV_ID = asv,
              Taxon_display =
                annotation$Taxon_display[
                  match(asv, annotation$ASV_ID)
                ],
              Group = group,
              n = length(x),
              n_detected = sum(x > 0),
              Detection_rate_pct =
                100 * mean(x > 0),
              mean_pct = mean(x),
              SD_pct = sd(x),
              SEM_pct = sd(x) / sqrt(length(x)),
              median_pct = median(x),
              Q1_pct = unname(quantile(x, 0.25)),
              Q3_pct = unname(quantile(x, 0.75)),
              IQR_pct = IQR(x),
              min_pct = min(x),
              max_pct = max(x),
              stringsAsFactors = FALSE
            )
          }
        )
      )
    }
  )
)
rownames(summary_df) <- NULL
stopifnot(
  nrow(summary_df) ==
    length(target_ids) * length(groups),
  all(summary_df$n == 8L)
)
cat(
  "\n===== Relative abundance summary =====\n"
)
print(
  summary_df,
  row.names = FALSE
)
# ============================================================
# 9. Export individual and summary data
# ============================================================
write_table(
  abundance,
  "TCS_ASVs_abundance_by_sample.csv"
)
write_table(
  summary_df,
  "TCS_ASVs_group_summary.csv"
)
for (asv in target_ids) {
  write_table(
    subset(
      abundance,
      ASV_ID == asv
    ),
    paste0(
      asv,
      "_relative_abundance.csv"
    )
  )
}
wide_df <- cbind(
  meta,
  Total_reads = unname(depth)
)
for (asv in target_ids) {
  wide_df[[paste0(asv, "_reads")]] <-
    unname(counts[, asv])
  wide_df[[paste0(asv, "_RA_pct")]] <-
    unname(100 * counts[, asv] / depth)
}
write_table(
  wide_df,
  "TCS_ASVs_relative_abundance_wide.csv"
)
# ============================================================
# 10. Figure titles
# ============================================================
plot_titles <- list(
  ASV1 = paste0(
    "<b>ASV1</b><br>",
    "<i>Taurinivorans muris</i><br>",
    "&nbsp;"
  ),
  ASV2 = paste0(
    "<b>ASV2</b><br>",
    "Putative<br>",
    "<i>Akkermansia muciniphila</i>"
  ),
  ASV16 = paste0(
    "<b>ASV16</b><br>",
    "Unclassified bacterium<br>",
    "&nbsp;"
  ),
  ASV140 = paste0(
    "<b>ASV140</b><br>",
    "Unclassified bacterium<br>",
    "&nbsp;"
  )
)
if (!all(target_ids %in% names(plot_titles))) {
  stop(
    "Figure titles missing for target ASVs."
  )
}
# ============================================================
# 11. Format MaAsLin2 q-values
# ============================================================
format_q <- function(q) {
  if (!is.finite(q)) {
    return("q = NA")
  }
  if (q < 0.001) {
    return(
      paste0(
        "q = ",
        formatC(
          q,
          format = "e",
          digits = 2
        )
      )
    )
  }
  paste0(
    "q = ",
    sprintf("%.4f", q)
  )
}
# ============================================================
# 12. Individual boxplot function
# ============================================================
make_plot <- function(asv) {
  dat <- abundance[
    abundance$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  q <- target_results$q_TCS_BH[
    match(asv, target_results$ASV_ID)
  ]
  subtitle <- if (show_q_values) {
    paste0(
      "TCS: ",
      format_q(q)
    )
  } else {
    NULL
  }
  y_max <- max(
    dat$Relative_abundance_pct
  )
  if (y_max <= 0) {
    y_max <- 1
  }
  # All panels start at zero.
  # Headroom is added above the maximum observation.
  y_upper <- max(
    y_max * y_axis_headroom,
    1
  )
  y_breaks <- pretty(
    c(y_axis_start, y_upper),
    n = y_axis_n_breaks
  )
  y_breaks <- y_breaks[
    y_breaks >= y_axis_start &
      y_breaks <= y_upper
  ]
  panel <- ggplot(
    dat,
    aes(
      x = Group,
      y = Relative_abundance_pct,
      fill = Group
    )
  ) +
    geom_boxplot(
      width = 0.60,
      outlier.shape = NA,
      color = "black",
      linewidth = 0.50
    ) +
    geom_point(
      shape = 21,
      size = 2.3,
      stroke = 0.35,
      color = "black",
      position = position_jitter(
        width = 0.12,
        height = 0,
        seed = 32
      )
    ) +
    scale_fill_manual(
      values = group_colors,
      drop = FALSE
    ) +
    scale_x_discrete(
      limits = groups,
      labels = group_labels,
      drop = FALSE
    ) +
    scale_y_continuous(
      breaks = y_breaks,
      limits = c(0, y_upper),
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    labs(
      title = plot_titles[[asv]],
      subtitle = subtitle,
      x = NULL,
      y = "Relative abundance (%)"
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      legend.position = "none",
      plot.title = ggtext::element_markdown(
        size = 13,
        hjust = 0.5,
        color = "black",
        lineheight = 1.05,
        margin = margin(b = 3)
      ),
      plot.subtitle = element_text(
        size = 11,
        hjust = 0.5,
        color = "black",
        margin = margin(b = 5)
      ),
      axis.text.x = element_text(
        size = 10,
        angle = 0,
        hjust = 0.5,
        vjust = 1,
        lineheight = 0.95,
        color = "black"
      ),
      axis.text.y = element_text(
        size = 11,
        color = "black"
      ),
      axis.title.y = element_text(
        size = 12,
        color = "black"
      ),
      axis.line = element_line(
        color = "black",
        linewidth = 0.6
      ),
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.6
      ),
      plot.margin = margin(
        t = 4,
        r = 3,
        b = 3,
        l = 3
      )
    )
  panel
}
# ============================================================
# 13. Save PNG and PDF
# ============================================================
save_figure <- function(
    panel,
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
    plot = panel,
    width = width,
    height = height,
    units = "in",
    dpi = figure_dpi,
    bg = "white",
    limitsize = FALSE
  )
  if (capabilities("cairo")) {
    ggsave(
      filename = paste0(stem, ".pdf"),
      plot = panel,
      width = width,
      height = height,
      units = "in",
      device = grDevices::cairo_pdf,
      bg = "white",
      limitsize = FALSE
    )
  } else {
    ggsave(
      filename = paste0(stem, ".pdf"),
      plot = panel,
      width = width,
      height = height,
      units = "in",
      device = "pdf",
      useDingbats = FALSE,
      bg = "white",
      limitsize = FALSE
    )
  }
}
# ============================================================
# 14. Generate individual plots
# ============================================================
plots <- setNames(
  lapply(
    target_ids,
    make_plot
  ),
  target_ids
)
for (asv in target_ids) {
  save_figure(
    panel = plots[[asv]],
    filename = paste0(
      asv,
      "_relative_abundance"
    ),
    width = individual_width,
    height = individual_height
  )
}
# ============================================================
# 15. Combined figure without panel tags
# ============================================================
combined_plots <- plots
for (asv in target_ids[-1]) {
  combined_plots[[asv]] <-
    combined_plots[[asv]] +
    theme(
      axis.title.y = element_blank()
    )
}
p_combined <- wrap_plots(
  combined_plots,
  ncol = length(target_ids),
  nrow = 1,
  widths = rep(
    1,
    length(target_ids)
  )
)
save_figure(
  panel = p_combined,
  filename = "TCS_ASVs_relative_abundance_combined",
  width = combined_width,
  height = combined_height
)
# ============================================================
# 16. Report obsolete tagged figures
# ============================================================
obsolete_files <- list.files(
  out,
  pattern =
    "^TCS_ASVs_relative_abundance_Fig5_EFGH?\\.(png|pdf)$",
  full.names = TRUE
)
if (length(obsolete_files)) {
  cat(
    "\nPrevious tagged figures detected.\n",
    "Use the new combined figure instead:\n",
    sep = ""
  )
  print(obsolete_files)
}
# ============================================================
# 17. Save analysis settings and session information
# ============================================================
settings <- data.frame(
  Parameter = c(
    "Target_ASVs",
    "Number_of_target_ASVs",
    "Number_of_samples",
    "Samples_per_group",
    "Number_of_abundance_observations",
    "Relative_abundance_denominator",
    "Transformation",
    "Pseudocount",
    "Additional_statistical_tests",
    "MaAsLin2_model",
    "Statistical_effect",
    "Multiple_testing_correction",
    "Statistical_annotation",
    "Significance_threshold",
    "MaAsLin2_result_file",
    "Forestplot_data_file",
    "Forestplot_consistency_check",
    "Show_q_values",
    "Panel_tags",
    "Individual_figure_width_in",
    "Individual_figure_height_in",
    "Combined_figure_width_in",
    "Combined_figure_height_in",
    "Figure_dpi",
    "Taxonomic_title_font_size_pt",
    "ASV_identifier_style",
    "Scientific_name_style",
    "Group_label_layout",
    "Combined_y_axis_title",
    "Y_axis_scales",
    "Y_axis_start",
    "Y_axis_headroom"
  ),
  Value = c(
    paste(target_ids, collapse = ", "),
    as.character(length(target_ids)),
    as.character(nrow(meta)),
    "8",
    as.character(nrow(abundance)),
    "Total reads across all ASVs per sample",
    "None",
    "None",
    "None",
    "ASV abundance ~ TCS + CRS + CRS_TCS",
    "TCS main effect",
    "BH separately across ASVs for each factorial effect",
    "Effect-specific BH q-values from factorial MaAsLin2",
    as.character(strict_q),
    maaslin_file,
    forest_file,
    "Passed",
    as.character(show_q_values),
    "None",
    as.character(individual_width),
    as.character(individual_height),
    as.character(combined_width),
    as.character(combined_height),
    as.character(figure_dpi),
    "13",
    "Bold",
    "Italic",
    "Horizontal, two lines",
    "First panel only",
    "Independent for each ASV",
    "0%",
    "15%"
  ),
  stringsAsFactors = FALSE
)
write_table(
  settings,
  "TCS_ASVs_plot_settings.csv"
)
writeLines(
  capture.output(sessionInfo()),
  file.path(
    out,
    "sessionInfo.txt"
  )
)
# ============================================================
# 18. Completion
# ============================================================
cat(
  "\n============================================\n"
)
cat(
  "TCS-associated ASV plots completed.\n"
)
cat(
  "============================================\n"
)
cat(
  "\nTarget ASVs:",
  show_ids(target_ids),
  "\n"
)
cat(
  "\nNumber of mice:",
  nrow(meta),
  "\n"
)
cat(
  "Number of target ASVs:",
  length(target_ids),
  "\n"
)
cat(
  "Number of abundance observations:",
  nrow(abundance),
  "\n"
)
cat(
  "\nStatistical model:\n",
  "ASV abundance ~ TCS + CRS + CRS_TCS\n",
  sep = ""
)
cat(
  "\nMaAsLin2 results:\n",
  maaslin_file,
  "\n",
  sep = ""
)
cat(
  "\nTCS main-effect BH q-values:\n"
)
print(
  target_results[
    ,
    c(
      "ASV_ID",
      "Taxon_display",
      "coef",
      "stderr",
      "pval",
      "q_TCS_BH"
    )
  ],
  row.names = FALSE
)
cat(
  "\nForest plot consistency check: PASSED\n"
)
cat(
  "\nIndividual figures:\n"
)
cat(
  paste0(
    target_ids,
    "_relative_abundance.png/pdf",
    collapse = "\n"
  ),
  "\n"
)
cat(
  "\nCombined figures:\n",
  "TCS_ASVs_relative_abundance_combined.png/pdf\n",
  sep = ""
)
cat(
  "\nCombined figure dimensions:",
  combined_width,
  "x",
  combined_height,
  "inches\n"
)
cat(
  "\nPNG resolution:",
  combined_width * figure_dpi,
  "x",
  combined_height * figure_dpi,
  "pixels\n"
)
cat(
  "\nY-axis settings:\n",
  "- All panels start at zero\n",
  "- Independent scales for each ASV\n",
  "- 15% headroom above maximum observation\n",
  sep = ""
)
cat(
  "\nFigure layout:\n",
  "- Four horizontally arranged ASVs\n",
  "- Taxonomic labels: 13 pt\n",
  "- Bold ASV identifiers\n",
  "- Italicized scientific names\n",
  "- Horizontal two-line group labels\n",
  "- Y-axis title in the first panel only\n",
  "- No panel tags\n",
  sep = ""
)
cat(
  "\nResults saved to:\n",
  normalizePath(out),
  "\n",
  sep = ""
)
print(p_combined)
