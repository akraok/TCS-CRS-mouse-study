#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# Maaslin2_Conversion_32.R
#
# Association between ASV abundance and TCS formation
# in the ex vivo TCS-G deconjugation assay.
#
# Model:
#   ASV abundance ~ Conversion + CRS + TCS
#
# Conversion:
#   TCS formed after 10 min incubation (uM)
#
# Required packages:
#   phyloseq, Maaslin2, ggplot2, patchwork
# ============================================================
# ============================================================
# 0. Settings
# ============================================================
args <- commandArgs(trailingOnly = TRUE)
reuse_results <- "--reuse-results" %in% args
args <- args[args != "--reuse-results"]
if (length(args) > 3L) {
  stop("Expected at most three arguments.")
}
paths <- c(
  "../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds",
  "../01_Microbiome_preprocessing/data/samplesheet.csv",
  "Maaslin2_Conversion_32"
)
paths[seq_along(args)] <- args
rds_file <- paths[1]
metadata_file <- paths[2]
out <- paths[3]
conversion_file <- Sys.getenv("TCS_CONVERSION_CSV", unset = "data/Conversion.csv")
strict_q <- 0.05
exploratory_q <- 0.25
figure_dpi <- 600
forest_width <- 6.5
# NULL: Automatically identify the active condition
# Alternatively, specify the exact label in the Heat column.
active_heat_label <- NULL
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
fdr_colors <- c(
  "q < 0.05" = "#FF0000",
  "0.05 <= q <= 0.25" = "#DF7900"
)
# ============================================================
# 1. Required packages
# ============================================================
packages <- c(
  "phyloseq",
  "ggplot2",
  "patchwork"
)
if (!reuse_results) {
  packages <- c(packages, "Maaslin2")
}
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
library(patchwork)
dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)
# ============================================================
# 2. Helper functions
# ============================================================
read_input <- function(filename) {
  if (!file.exists(filename)) {
    stop("Input file not found: ", filename)
  }
  header <- readLines(
    filename,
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
  dat <- read.table(
    filename,
    header = TRUE,
    sep = separator,
    quote = "\"",
    comment.char = "",
    colClasses = "character",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM",
    na.strings = c("", "NA")
  )
  names(dat) <- trimws(names(dat))
  if (anyDuplicated(names(dat))) {
    stop("Duplicate column names: ", filename)
  }
  dat
}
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
normalize_group <- function(x) {
  gsub("_", "-", trimws(x))
}
to_numeric <- function(x) {
  suppressWarnings(as.numeric(trimws(x)))
}
write_table <- function(dat, filename) {
  write.csv(
    dat,
    file.path(out, filename),
    row.names = FALSE,
    na = ""
  )
}
format_q <- function(q) {
  if (!is.finite(q)) {
    return("NA")
  }
  if (q < 0.001) {
    return(formatC(q, format = "e", digits = 2))
  }
  sprintf("%.4f", q)
}
save_figure <- function(
    panel,
    filename,
    width,
    height
) {
  stem <- file.path(out, filename)
  ggsave(
    paste0(stem, ".png"),
    panel,
    width = width,
    height = height,
    units = "in",
    dpi = figure_dpi,
    bg = "white",
    limitsize = FALSE
  )
  if (capabilities("cairo")) {
    ggsave(
      paste0(stem, ".pdf"),
      panel,
      width = width,
      height = height,
      device = grDevices::cairo_pdf,
      bg = "white",
      limitsize = FALSE
    )
  } else {
    ggsave(
      paste0(stem, ".pdf"),
      panel,
      width = width,
      height = height,
      device = "pdf",
      useDingbats = FALSE,
      bg = "white",
      limitsize = FALSE
    )
  }
}
# ============================================================
# 3. Read phyloseq and samplesheet
# ============================================================
ps <- readRDS(rds_file)
if (!inherits(ps, "phyloseq")) {
  stop("The RDS must contain a phyloseq object.")
}
meta <- read_input(metadata_file)
if (!all(c("Name", "Group") %in% names(meta))) {
  stop("samplesheet.csv must contain Name and Group.")
}
# Ignore any old Conversion column in samplesheet.csv.
meta <- meta[, c("Name", "Group")]
meta$Name <- trimws(meta$Name)
meta$Group <- normalize_group(meta$Group)
expected <- data.frame(
  Name = sprintf("TC%02d", 1:32),
  Group = rep(groups, each = 8),
  stringsAsFactors = FALSE
)
ps_ids <- phyloseq::sample_names(ps)
validate_ids(meta$Name, "../01_Microbiome_preprocessing/data/samplesheet.csv")
validate_ids(ps_ids, "phyloseq")
if (
  !setequal(meta$Name, expected$Name) ||
  !setequal(ps_ids, expected$Name)
) {
  stop("Expected exactly TC01 through TC32.")
}
meta <- meta[
  match(expected$Name, meta$Name),
  ,
  drop = FALSE
]
if (
  anyNA(meta$Group) ||
  any(meta$Group != expected$Group)
) {
  stop("Unexpected sample-to-group allocation.")
}
# ============================================================
# 4. Read Conversion.csv
# ============================================================
raw <- read_input(conversion_file)
cat("\n===== Conversion.csv columns =====\n")
print(names(raw))
required_columns <- c(
  "Time",
  "No",
  "Group",
  "Heat",
  "Data_TCS"
)
if (
  !all(required_columns %in% names(raw))
) {
  stop(
    "Conversion.csv must contain: ",
    paste(required_columns, collapse = ", ")
  )
}
# ------------------------------------------------------------
# 4.1. Detect reversed No and Group columns
# ------------------------------------------------------------
no_as_group <- normalize_group(raw$No)
group_as_group <- normalize_group(raw$Group)
score_no <- sum(
  no_as_group %in% groups
)
score_group <- sum(
  group_as_group %in% groups
)
if (score_no > score_group) {
  message(
    "Detected reversed No and Group columns. Correcting."
  )
  temp <- raw$No
  raw$No <- raw$Group
  raw$Group <- temp
}
raw$Group <- normalize_group(raw$Group)
raw$No <- to_numeric(raw$No)
raw$Data_TCS <- to_numeric(raw$Data_TCS)
raw$Heat <- trimws(raw$Heat)
# Accept time values such as 10, 10 min or 10min.
raw$Time_min <- to_numeric(
  sub(
    "\\s*min(ute)?s?\\s*$",
    "",
    trimws(raw$Time),
    ignore.case = TRUE
  )
)
# ------------------------------------------------------------
# 4.2. Exclude blank/reference rows
# ------------------------------------------------------------
valid_sample <-
  is.finite(raw$No) &
  raw$No %in% 1:32 &
  raw$Group %in% groups
raw <- raw[
  which(valid_sample),
  ,
  drop = FALSE
]
# Select the 10-min incubation data only.
raw <- raw[
  which(raw$Time_min == 10),
  ,
  drop = FALSE
]
if (!nrow(raw)) {
  stop("No valid 10-min incubation data found.")
}
raw$Name <- sprintf(
  "TC%02d",
  as.integer(raw$No)
)
expected_group <- expected$Group[
  match(raw$Name, expected$Name)
]
if (any(raw$Group != expected_group)) {
  stop("Group allocation mismatch in Conversion.csv.")
}
cat("\n===== Heat conditions =====\n")
print(
  table(
    raw$Heat,
    useNA = "ifany"
  )
)
if (
  anyNA(raw$Heat) ||
  any(!nzchar(raw$Heat))
) {
  stop("Missing Heat labels in valid samples.")
}
if (
  any(!is.finite(raw$Data_TCS)) ||
  any(raw$Data_TCS < 0)
) {
  stop("Invalid Data_TCS values.")
}
# ------------------------------------------------------------
# 4.3. Summarize Heat conditions
# ------------------------------------------------------------
heat_levels <- unique(raw$Heat)
heat_summary <- do.call(
  rbind,
  lapply(heat_levels, function(h) {
    dat <- raw[
      raw$Heat == h,
      ,
      drop = FALSE
    ]
    data.frame(
      Heat = h,
      n = nrow(dat),
      n_unique = length(unique(dat$Name)),
      n_positive = sum(dat$Data_TCS > 0),
      mean_TCS = mean(dat$Data_TCS),
      min_TCS = min(dat$Data_TCS),
      max_TCS = max(dat$Data_TCS),
      stringsAsFactors = FALSE
    )
  })
)
cat("\n===== Heat condition summary =====\n")
print(
  heat_summary,
  row.names = FALSE
)
write_table(
  heat_summary,
  "Conversion_heat_condition_summary.csv"
)
# ------------------------------------------------------------
# 4.4. Identify active and heat-inactivated samples
# ------------------------------------------------------------
# Automatic identification is allowed only when:
#
# - Two Heat conditions are present.
# - Each condition contains exactly 32 samples.
# - One condition has zero TCS in all 32 samples.
# - The other has positive TCS in all 32 samples.
#
# Otherwise, explicitly set active_heat_label in Section 0.
if (is.null(active_heat_label)) {
  if (
    nrow(heat_summary) != 2L ||
    any(heat_summary$n != 32L) ||
    any(heat_summary$n_unique != 32L)
  ) {
    stop(
      "Cannot identify active samples automatically. ",
      "Check Heat labels and set active_heat_label."
    )
  }
  active_candidates <- heat_summary$Heat[
    heat_summary$n_positive == 32L
  ]
  inactive_candidates <- heat_summary$Heat[
    heat_summary$n_positive == 0L
  ]
  if (
    length(active_candidates) != 1L ||
    length(inactive_candidates) != 1L
  ) {
    stop(
      "Active condition is ambiguous. ",
      "Set active_heat_label explicitly."
    )
  }
  active_heat_label <- active_candidates[1]
}
if (!active_heat_label %in% heat_levels) {
  stop("Specified active_heat_label was not found.")
}
cat(
  "\nSelected active Heat condition:",
  active_heat_label,
  "\n"
)
active <- raw[
  raw$Heat == active_heat_label,
  ,
  drop = FALSE
]
validate_ids(
  active$Name,
  "Active Conversion samples"
)
if (!setequal(active$Name, expected$Name)) {
  stop("Active samples must include TC01-TC32.")
}
active <- active[
  match(meta$Name, active$Name),
  ,
  drop = FALSE
]
if (any(active$Group != meta$Group)) {
  stop("Group mismatch after matching Conversion data.")
}
# Conversion is the measured TCS concentration
# after the 10-min reaction.
#
# No additional dilution correction.
# No protein normalization.
# No subtraction of heat-inactivated values.
meta$Conversion <- active$Data_TCS
if (
  any(!is.finite(meta$Conversion)) ||
  any(meta$Conversion < 0)
) {
  stop("Invalid Conversion values.")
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
rownames(meta) <- meta$Name
cat("\n===== Conversion metadata =====\n")
print(
  meta,
  row.names = FALSE
)
cat("\n===== Sample allocation =====\n")
print(table(meta$CRS, meta$TCS))
stopifnot(
  nrow(meta) == 32L,
  all(table(meta$Group) == 8L)
)
write_table(
  meta,
  "Conversion_metadata.csv"
)
conversion_summary <- do.call(
  rbind,
  lapply(groups, function(g) {
    x <- meta$Conversion[
      meta$Group == g
    ]
    data.frame(
      Group = g,
      n = length(x),
      Mean = mean(x),
      SD = sd(x),
      Median = median(x),
      Min = min(x),
      Max = max(x)
    )
  })
)
cat("\n===== Conversion group summary =====\n")
print(
  conversion_summary,
  row.names = FALSE
)
write_table(
  conversion_summary,
  "Conversion_group_summary.csv"
)
# ============================================================
# 5. Prepare ASV count table
# ============================================================
otu <- phyloseq::otu_table(ps)
counts <- as(otu, "matrix")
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
  stop("Invalid ASV count table.")
}
depth <- rowSums(counts)
if (any(depth <= 0)) {
  stop("Zero total reads detected.")
}
counts <- counts[
  ,
  colSums(counts) > 0,
  drop = FALSE
]
counts_original <- counts
asv_ids <- colnames(counts)
validate_ids(asv_ids, "ASV table")
feature_map <- data.frame(
  feature = make.names(
    asv_ids,
    unique = TRUE
  ),
  ASV_ID = asv_ids,
  stringsAsFactors = FALSE
)
colnames(counts) <- feature_map$feature
model_meta <- meta[
  ,
  c("Conversion", "CRS", "TCS")
]
design <- model.matrix(
  ~ Conversion + CRS + TCS,
  data = model_meta
)
if (qr(design)$rank < ncol(design)) {
  stop("Conversion is collinear with group covariates.")
}
stopifnot(
  identical(
    rownames(counts),
    rownames(model_meta)
  )
)
manifest <- cbind(
  meta,
  Reads = unname(depth)
)
cat("\n===== ASV count table =====\n")
cat("Samples:", nrow(counts), "\n")
cat("ASVs:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")
# ============================================================
# 6. Run MaAsLin2
# ============================================================
result_file <- file.path(
  out,
  "all_results.tsv"
)
manifest_file <- file.path(
  out,
  "sample_manifest.csv"
)
map_file <- file.path(
  out,
  "asv_id_map.csv"
)
if (!reuse_results) {
  write_table(
    manifest,
    "sample_manifest.csv"
  )
  write_table(
    feature_map,
    "asv_id_map.csv"
  )
  Maaslin2::Maaslin2(
    input_data = as.data.frame(
      counts,
      optional = TRUE
    ),
    input_metadata = model_meta,
    output = out,
    fixed_effects = c(
      "Conversion",
      "CRS",
      "TCS"
    ),
    reference = c(
      "CRS,Non",
      "TCS,Control"
    ),
    normalization = "TSS",
    transform = "LOG",
    analysis_method = "LM",
    min_abundance = 0.01,
    min_prevalence = 0.20,
    correction = "BH",
    max_significance = 0.25,
    standardize = FALSE,
    plot_scatter = FALSE,
    plot_heatmap = FALSE
  )
} else {
  if (
    !all(
      file.exists(
        c(
          result_file,
          manifest_file,
          map_file
        )
      )
    )
  ) {
    stop("Existing results or manifest files not found.")
  }
  old_manifest <- read.csv(
    manifest_file,
    stringsAsFactors = FALSE
  )
  current_manifest <- as.data.frame(
    lapply(
      manifest,
      function(x) {
        if (is.factor(x)) {
          as.character(x)
        } else {
          x
        }
      }
    ),
    stringsAsFactors = FALSE
  )
  old_map <- read.csv(
    map_file,
    stringsAsFactors = FALSE
  )
  if (
    !isTRUE(
      all.equal(
        old_manifest,
        current_manifest,
        check.attributes = FALSE,
        tolerance = 1e-8
      )
    )
  ) {
    stop(
      "Conversion metadata differs from saved results. ",
      "Run MaAsLin2 again."
    )
  }
  if (
    !isTRUE(
      all.equal(
        old_map,
        feature_map,
        check.attributes = FALSE
      )
    )
  ) {
    stop("ASV mapping differs from saved results.")
  }
  message("Reusing existing MaAsLin2 results.")
}
if (!file.exists(result_file)) {
  stop("MaAsLin2 result file not found.")
}
# ============================================================
# 7. Extract Conversion coefficients
# ============================================================
res <- read.delim(
  result_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "\"",
  comment.char = ""
)
required_result_columns <- c(
  "feature",
  "metadata",
  "coef",
  "stderr",
  "pval",
  "qval"
)
if (
  !all(
    required_result_columns %in% names(res)
  )
) {
  stop("Invalid MaAsLin2 result file.")
}
conv <- res[
  which(res$metadata == "Conversion"),
  ,
  drop = FALSE
]
if (!nrow(conv)) {
  stop("No Conversion coefficients found.")
}
if (anyDuplicated(conv$feature)) {
  stop("Duplicate Conversion coefficients.")
}
id_index <- match(
  conv$feature,
  feature_map$feature
)
if (anyNA(id_index)) {
  stop("Failed to match original ASV IDs.")
}
conv$ASV_ID <- feature_map$ASV_ID[
  id_index
]
names(conv)[
  names(conv) == "qval"
] <- "q_MaAsLin2"
# BH correction across Conversion coefficients only.
conv$q_Conversion_BH <- p.adjust(
  conv$pval,
  method = "BH"
)
conv$Significant <-
  conv$q_Conversion_BH < strict_q
conv$Direction <- ifelse(
  conv$coef > 0,
  "Positive association",
  ifelse(
    conv$coef < 0,
    "Negative association",
    "Zero"
  )
)
conv$Model <-
  "ASV abundance ~ Conversion + CRS + TCS"
conv <- conv[
  order(
    conv$q_Conversion_BH,
    -abs(conv$coef)
  ),
  ,
  drop = FALSE
]
rownames(conv) <- NULL
# ============================================================
# 8. Taxonomic annotation
# ============================================================
tax <- phyloseq::tax_table(
  ps,
  errorIfNULL = FALSE
)
conv$Taxon_original <- conv$ASV_ID
conv$Taxonomically_identified <- FALSE
if (!is.null(tax)) {
  tax <- as(tax, "matrix")
  annotation <- tax[
    match(conv$ASV_ID, rownames(tax)),
    ,
    drop = FALSE
  ]
  clean_rank <- function(rank, prefix) {
    rank_index <- match(
      tolower(rank),
      tolower(colnames(annotation))
    )
    if (is.na(rank_index)) {
      return(
        rep(NA_character_, nrow(conv))
      )
    }
    x <- trimws(
      sub(
        prefix,
        "",
        annotation[, rank_index],
        ignore.case = TRUE
      )
    )
    # Preserve GTDB species identifiers:
    # e.g. Suilimivivens sp009917455
    placeholder <- grepl(
      paste0(
        "^(NA|N/A|unknown|unassigned)$",
        "|uncultured|unclassified",
        "|metagenome|bacterium|organism"
      ),
      x,
      ignore.case = TRUE
    )
    x[
      is.na(x) |
        x == "" |
        placeholder
    ] <- NA_character_
    x
  }
  genus <- clean_rank(
    "Genus",
    "^g__"
  )
  species <- clean_rank(
    "Species",
    "^s__"
  )
  has_genus <- !is.na(genus)
  has_species <- has_genus &
    !is.na(species)
  # If Species contains only the epithet or sp identifier,
  # prepend the genus.
  needs_genus <- has_species &
    !grepl(" ", species, fixed = TRUE)
  species[needs_genus] <- paste(
    genus[needs_genus],
    species[needs_genus]
  )
  conv$Taxon_original[has_genus] <-
    paste0(
      genus[has_genus],
      " (Genus)"
    )
  conv$Taxon_original[has_species] <-
    species[has_species]
  conv$Taxonomically_identified <-
    has_genus
  tax_df <- as.data.frame(
    annotation,
    stringsAsFactors = FALSE
  )
  rownames(tax_df) <- NULL
  names(tax_df) <- paste0(
    "Tax_",
    colnames(annotation)
  )
  conv <- cbind(
    conv,
    tax_df
  )
}
conv$Taxon_display <- ifelse(
  conv$Taxonomically_identified,
  conv$Taxon_original,
  "Unclassified bacterium"
)
conv$Taxonomy_source <- ifelse(
  conv$Taxonomically_identified,
  "Original reference database",
  "Unresolved"
)
# Supplementary BLASTn annotation
conv$Taxon_display[
  conv$ASV_ID == "ASV2"
] <- "Putative Akkermansia muciniphila"
conv$Taxonomy_source[
  conv$ASV_ID == "ASV2"
] <- "Supplementary BLASTn"
conv$Taxon_display[
  conv$ASV_ID == "ASV16"
] <- "Unclassified bacterium"
conv$Display_identified <-
  conv$Taxonomically_identified |
  conv$ASV_ID == "ASV2"
conv$Display_identified[
  conv$ASV_ID == "ASV16"
] <- FALSE
# Display provisional GTDB species clusters at genus level.
# Preserve the original taxonomy in Taxon_original and Tax_Species.
provisional_species <- grepl(
  " sp[.0-9]",
  conv$Taxon_original
) & conv$Taxonomically_identified
conv$Taxon_display[provisional_species] <- paste0(
  sub(
    " .*",
    "",
    conv$Taxon_original[provisional_species]
  ),
  " (Genus)"
)
# Compatibility with previous output files
conv$Taxon <- conv$Taxon_display
# ============================================================
# 9. Statistical subsets
# ============================================================
strict <- subset(
  conv,
  !is.na(q_Conversion_BH) &
    q_Conversion_BH < strict_q
)
exploratory <- subset(
  conv,
  !is.na(q_Conversion_BH) &
    q_Conversion_BH <= exploratory_q
)
identified <- subset(
  exploratory,
  Display_identified
)
# Include every significant ASV, even if unclassified.
# At the exploratory threshold, display identified ASVs.
plot_exploratory <- subset(
  conv,
  !is.na(q_Conversion_BH) &
    (
      q_Conversion_BH < strict_q |
        (
          q_Conversion_BH <= exploratory_q &
            Display_identified
        )
    )
)
write_table(
  conv,
  "Conversion_all_ASVs.csv"
)
write_table(
  strict,
  "Conversion_associated_ASVs_q005.csv"
)
write_table(
  exploratory,
  "Conversion_associated_ASVs_q025.csv"
)
write_table(
  identified,
  "Conversion_associated_identified_ASVs_q025.csv"
)
write_table(
  plot_exploratory,
  "Conversion_exploratory_plot_ASVs.csv"
)
# ============================================================
# 10. Targeted ASV1 analysis
# ============================================================
target_id <- "ASV1"
target <- data.frame(
  ASV_ID = target_id,
  n = nrow(meta),
  n_detected = NA_integer_,
  coef = NA_real_,
  lower_95 = NA_real_,
  upper_95 = NA_real_,
  partial_r = NA_real_,
  p_nominal = NA_real_,
  status = "Not fitted"
)
if (target_id %in% asv_ids) {
  target_counts <- counts_original[, target_id]
  target$n_detected <- sum(target_counts > 0)
  rel <- target_counts / unname(depth)
  if (any(rel > 0)) {
    rel[rel == 0] <- min(rel[rel > 0]) / 2
    if (length(unique(rel)) > 1L) {
      target_data <- model_meta
      target_data$log2_relative_abundance <-
        log2(rel)
      targeted_fit <- lm(
        log2_relative_abundance ~
          Conversion + CRS + TCS,
        data = target_data
      )
      estimate <- summary(
        targeted_fit
      )$coefficients["Conversion", ]
      interval <- confint(
        targeted_fit,
        "Conversion"
      )
      target$coef <- estimate[["Estimate"]]
      target$lower_95 <- interval[1]
      target$upper_95 <- interval[2]
      target$p_nominal <-
        estimate[["Pr(>|t|)"]]
      target$partial_r <- cor(
        residuals(
          lm(
            Conversion ~ CRS + TCS,
            data = target_data
          )
        ),
        residuals(
          lm(
            log2_relative_abundance ~ CRS + TCS,
            data = target_data
          )
        )
      )
      target$status <- "Fitted"
    }
  }
}
write_table(
  target,
  "Conversion_ASV1_targeted.csv"
)
cat("\n===== Targeted ASV1 analysis =====\n")
print(
  target,
  row.names = FALSE
)
# Extract MaAsLin2 results for the three TCS-associated ASVs.
tcs_target <- conv[
  conv$ASV_ID %in% c(
    "ASV1",
    "ASV2",
    "ASV16"
  ),
  ,
  drop = FALSE
]
write_table(
  tcs_target,
  "Conversion_TCS_associated_ASVs.csv"
)
# ============================================================
# 11. Taxon label functions
# ============================================================
make_taxon_expression <- function(taxon) {
  if (
    identical(
      taxon,
      "Unclassified bacterium"
    )
  ) {
    return(
      bquote(plain(.(taxon)))
    )
  }
  if (grepl("^Putative ", taxon)) {
    species_name <- sub(
      "^Putative ",
      "",
      taxon
    )
    return(
      bquote(
        plain("Putative") ~
          italic(.(species_name))
      )
    )
  }
  if (grepl(" \\(Genus\\)$", taxon)) {
    genus_name <- sub(
      " \\(Genus\\)$",
      "",
      taxon
    )
    return(
      bquote(
        italic(.(genus_name)) ~
          plain("(Genus)")
      )
    )
  }
  # Genus italicized, GTDB sp identifier in plain text.
  if (grepl(" sp[.0-9]", taxon)) {
    genus_name <- sub(
      " .*",
      "",
      taxon
    )
    species_id <- sub(
      "^[^ ]+ ",
      "",
      taxon
    )
    return(
      bquote(
        italic(.(genus_name)) ~
          plain(.(species_id))
      )
    )
  }
  bquote(
    italic(.(taxon))
  )
}
make_forest_label <- function(taxon, asv) {
  taxon_expr <- make_taxon_expression(taxon)
  asv_label <- paste0("[", asv, "]")
  bquote(
    .(taxon_expr) ~ plain(.(asv_label))
  )
}
make_panel_title <- function(taxon, asv) {
  taxon_expr <- make_taxon_expression(taxon)
  as.expression(
    bquote(
      atop(
        plain(.(asv)),
        "(" * .(taxon_expr) * ")"
      )
    )
  )
}
# ============================================================
# 12. Forest plots
# ============================================================
save_forest <- function(
    dat,
    filename,
    main_figure = FALSE
) {
  dat <- dat[
    is.finite(dat$coef) &
      is.finite(dat$stderr) &
      dat$stderr >= 0 &
      is.finite(dat$q_Conversion_BH),
    ,
    drop = FALSE
  ]
  if (!nrow(dat)) {
    message(
      "No ASVs meet criteria: ",
      filename
    )
    return(invisible(NULL))
  }
  dat <- dat[
    order(dat$coef),
    ,
    drop = FALSE
  ]
  dat$Label <- factor(
    dat$ASV_ID,
    levels = dat$ASV_ID
  )
  labels <- lapply(
    seq_len(nrow(dat)),
    function(i) {
      make_forest_label(
        dat$Taxon_display[i],
        dat$ASV_ID[i]
      )
    }
  )
  names(labels) <- dat$ASV_ID
  dat$FDR <- factor(
    ifelse(
      dat$q_Conversion_BH < strict_q,
      "q < 0.05",
      "0.05 <= q <= 0.25"
    ),
    levels = names(fdr_colors)
  )
  dat$Lower <- dat$coef - dat$stderr
  dat$Upper <- dat$coef + dat$stderr
  dat$q_label <- paste0(
    "q = ",
    vapply(
      dat$q_Conversion_BH,
      format_q,
      character(1)
    )
  )
  x_min <- min(0, dat$Lower)
  x_max <- max(0, dat$Upper)
  x_range <- max(
    x_max - x_min,
    0.001
  )
  q_x <- x_max + 0.04 * x_range
  x_lower <- x_min - 0.05 * x_range
  x_upper <- q_x + 0.32 * x_range
  x_breaks <- pretty(
    c(x_min, x_max),
    n = 5
  )
  x_breaks <- x_breaks[
    x_breaks >= x_lower &
      x_breaks <= x_max + 0.05 * x_range
  ]
  panel <- ggplot(
    dat,
    aes(
      x = coef,
      y = Label,
      color = FDR
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey50",
      linewidth = 0.6
    ) +
    geom_errorbar(
      aes(
        xmin = Lower,
        xmax = Upper
      ),
      orientation = "y",
      width = 0.18,
      linewidth = 0.8
    ) +
    geom_point(
      size = 3.2
    ) +
    geom_text(
      aes(
        x = q_x,
        label = q_label
      ),
      color = "black",
      hjust = 0,
      size = 3.4
    ) +
    scale_color_manual(
      values = fdr_colors
    ) +
    scale_y_discrete(
      labels = function(x) {
        as.expression(
          unname(labels[x])
        )
      }
    ) +
    scale_x_continuous(
      breaks = x_breaks,
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    coord_cartesian(
      xlim = c(x_lower, x_upper),
      clip = "off"
    ) +
    labs(
      x = "MaAsLin2 coefficient",
      y = NULL,
      color = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text = element_text(
        color = "black"
      ),
      axis.ticks.y = element_blank(),
      legend.position = if (main_figure) {
        "none"
      } else {
        "bottom"
      },
      plot.margin = margin(
        10, 20, 10, 10
      )
    )
  width <- if (main_figure) {
    forest_width
  } else {
    8
  }
  height <- max(
    2.8,
    1.8 + 0.40 * nrow(dat)
  )
  save_figure(
    panel,
    filename,
    width,
    height
  )
  write_table(
    dat,
    paste0(
      filename,
      "_plot_data.csv"
    )
  )
  print(panel)
  invisible(panel)
}
p_forest_strict <- save_forest(
  strict,
  "Conversion_forestplot_q005",
  main_figure = TRUE
)
p_forest_exploratory <- save_forest(
  plot_exploratory,
  "Conversion_forestplot_q025",
  main_figure = FALSE
)
# ============================================================
# 13. Relative abundance of significant ASVs
# ============================================================
# Select significant ASVs automatically.
target_ids <- strict$ASV_ID
if (length(target_ids)) {
  abundance <- do.call(
    rbind,
    lapply(target_ids, function(asv) {
      data.frame(
        Name = meta$Name,
        Group = meta$Group,
        CRS = meta$CRS,
        TCS = meta$TCS,
        Conversion = meta$Conversion,
        ASV_ID = asv,
        Total_reads = unname(depth),
        ASV_reads = unname(
          counts_original[, asv]
        ),
        Relative_abundance_pct = unname(
          100 *
            counts_original[, asv] /
            depth
        ),
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(abundance) <- NULL
  abundance$Group <- factor(
    abundance$Group,
    levels = groups
  )
  write_table(
    abundance,
    "Conversion_significant_ASVs_abundance.csv"
  )
} else {
  abundance <- NULL
  message(
    "No significant ASVs. Scatterplots skipped."
  )
}
# ============================================================
# 14. Raw Spearman correlations
# ============================================================
# Descriptive analysis of ASVs selected by MaAsLin2.
# These are not independent confirmatory tests.
spearman_results <- NULL
if (!is.null(abundance)) {
  spearman_results <- do.call(
    rbind,
    lapply(target_ids, function(asv) {
      dat <- abundance[
        abundance$ASV_ID == asv,
        ,
        drop = FALSE
      ]
      if (
        length(unique(dat$Conversion)) < 2L ||
        length(
          unique(dat$Relative_abundance_pct)
        ) < 2L
      ) {
        return(
          data.frame(
            ASV_ID = asv,
            n = nrow(dat),
            rho = NA_real_,
            p_raw = NA_real_
          )
        )
      }
      test <- cor.test(
        dat$Conversion,
        dat$Relative_abundance_pct,
        method = "spearman",
        exact = FALSE
      )
      data.frame(
        ASV_ID = asv,
        n = nrow(dat),
        rho = unname(test$estimate),
        p_raw = test$p.value
      )
    })
  )
  spearman_results$q_BH <- p.adjust(
    spearman_results$p_raw,
    method = "BH"
  )
  write_table(
    spearman_results,
    "Conversion_significant_ASVs_Spearman.csv"
  )
  cat("\n===== Unadjusted Spearman correlations =====\n")
  print(
    spearman_results,
    row.names = FALSE
  )
}
# ============================================================
# 15. Raw scatterplots
# ============================================================
# Plot measured TCS formation vs raw relative abundance.
# No log transformation or jitter.
make_raw_plot <- function(asv) {
  dat <- abundance[
    abundance$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  result <- strict[
    strict$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  stat <- spearman_results[
    spearman_results$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  subtitle <- paste0(
    "Spearman \u03C1 = ",
    sprintf("%.3f", stat$rho),
    "\n",
    "Unadjusted p = ",
    format.pval(
      stat$p_raw,
      digits = 3,
      eps = 0.0001
    )
  )
  ggplot(
    dat,
    aes(
      x = Conversion,
      y = Relative_abundance_pct
    )
  ) +
    geom_point(
      aes(fill = Group),
      shape = 21,
      size = 2.8,
      stroke = 0.45,
      color = "black"
    ) +
    scale_fill_manual(
      values = group_colors,
      limits = groups,
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 5),
      expand = expansion(
        mult = c(0.05, 0.05)
      )
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.04, 0.12)
      )
    ) +
    labs(
      title = make_panel_title(
        result$Taxon_display,
        asv
      ),
      subtitle = subtitle,
      x = "TCS formation (\u00B5M)",
      y = "Relative abundance (%)",
      fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 12,
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 10,
        hjust = 0.5,
        margin = margin(b = 8)
      ),
      axis.text = element_text(
        color = "black"
      ),
      legend.position = "bottom",
      plot.margin = margin(
        10, 10, 10, 10
      )
    )
}
raw_plots <- list()
if (!is.null(abundance)) {
  for (asv in target_ids) {
    raw_plots[[asv]] <- make_raw_plot(asv)
    save_figure(
      raw_plots[[asv]] +
        theme(legend.position = "none"),
      paste0(
        "Conversion_",
        asv,
        "_raw_scatter"
      ),
      width = 4.5,
      height = 4.5
    )
  }
  ncol_plot <- min(
    length(raw_plots),
    3
  )
  nrow_plot <- ceiling(
    length(raw_plots) / ncol_plot
  )
  p_raw_combined <- wrap_plots(
    raw_plots,
    ncol = ncol_plot,
    guides = "collect"
  ) &
    theme(
      legend.position = "bottom"
    )
  save_figure(
    p_raw_combined,
    "Conversion_significant_ASVs_raw_scatter",
    width = 4.5 * ncol_plot,
    height = 4.5 * nrow_plot
  )
  print(p_raw_combined)
}
# ============================================================
# 16. Locate transformed MaAsLin2 data
# ============================================================
# Different MaAsLin2 versions may use different
# file names or directory structures.
transformed_candidates <- list.files(
  out,
  pattern = "transformed.*\\.(tsv|txt|csv)$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)
preferred_file <- file.path(
  out,
  "features",
  "transformed_data.tsv"
)
if (file.exists(preferred_file)) {
  transformed_candidates <- unique(
    c(
      preferred_file,
      transformed_candidates
    )
  )
}
read_transformed <- function(filename) {
  separator <- if (
    grepl("\\.csv$", filename, ignore.case = TRUE)
  ) {
    ","
  } else {
    "\t"
  }
  dat <- read.table(
    filename,
    header = TRUE,
    sep = separator,
    row.names = 1,
    check.names = FALSE,
    quote = "\"",
    comment.char = ""
  )
  mat <- as.matrix(dat)
  if (all(meta$Name %in% rownames(mat))) {
    mat <- mat[
      meta$Name,
      ,
      drop = FALSE
    ]
  } else if (
    all(meta$Name %in% colnames(mat))
  ) {
    mat <- t(mat)
    mat <- mat[
      meta$Name,
      ,
      drop = FALSE
    ]
  } else {
    stop("Sample IDs not found in transformed table.")
  }
  if (
    !is.numeric(mat) ||
    any(!is.finite(mat))
  ) {
    stop("Invalid transformed feature data.")
  }
  mat
}
transformed <- NULL
transformed_source <- NA_character_
if (length(transformed_candidates)) {
  for (filename in transformed_candidates) {
    candidate <- tryCatch(
      read_transformed(filename),
      error = function(e) {
        message(
          filename,
          ": ",
          conditionMessage(e)
        )
        NULL
      }
    )
    if (!is.null(candidate)) {
      transformed <- candidate
      transformed_source <- filename
      break
    }
  }
}
if (is.null(transformed)) {
  message(
    "Transformed feature table unavailable. ",
    "Adjusted scatterplots will be skipped."
  )
} else {
  cat(
    "\nTransformed feature table:",
    transformed_source,
    "\n"
  )
}
# ============================================================
# 17. Adjusted partial regression data
# ============================================================
# Residualize both variables against CRS and TCS.
#
# X:
#   Conversion ~ CRS + TCS
#
# Y:
#   Transformed ASV abundance ~ CRS + TCS
#
# The partial regression slope must reproduce
# the original MaAsLin2 coefficient.
make_adjusted_data <- function(asv) {
  if (is.null(transformed)) {
    return(NULL)
  }
  feature <- feature_map$feature[
    match(asv, feature_map$ASV_ID)
  ]
  if (!feature %in% colnames(transformed)) {
    message(
      "Feature absent from transformed table: ",
      asv
    )
    return(NULL)
  }
  result <- conv[
    conv$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  dat <- meta
  dat$Transformed_abundance <- unname(
    transformed[, feature]
  )
  full_fit <- lm(
    Transformed_abundance ~
      Conversion + CRS + TCS,
    data = dat,
    na.action = na.fail
  )
  estimate <- summary(
    full_fit
  )$coefficients["Conversion", ]
  coef_match <- isTRUE(
    all.equal(
      unname(estimate[["Estimate"]]),
      result$coef,
      tolerance = 1e-5
    )
  )
  p_match <- isTRUE(
    all.equal(
      unname(estimate[["Pr(>|t|)"]]),
      result$pval,
      tolerance = 1e-5
    )
  )
  if (!coef_match || !p_match) {
    warning(
      "Model reproduction failed for ",
      asv,
      ". Adjusted plot skipped."
    )
    return(NULL)
  }
  dat$Conversion_residual <- unname(
    residuals(
      lm(
        Conversion ~ CRS + TCS,
        data = dat
      )
    )
  )
  dat$Abundance_residual <- unname(
    residuals(
      lm(
        Transformed_abundance ~ CRS + TCS,
        data = dat
      )
    )
  )
  dat$ASV_ID <- asv
  dat$MaAsLin2_coef <- result$coef
  dat$MaAsLin2_p <- result$pval
  dat$q_Conversion_BH <-
    result$q_Conversion_BH
  partial_fit <- lm(
    Abundance_residual ~
      Conversion_residual,
    data = dat
  )
  partial_slope <- unname(
    coef(partial_fit)[
      "Conversion_residual"
    ]
  )
  if (
    !isTRUE(
      all.equal(
        partial_slope,
        result$coef,
        tolerance = 1e-5
      )
    )
  ) {
    warning(
      "Partial slope mismatch for ",
      asv
    )
    return(NULL)
  }
  dat$Partial_r <- cor(
    dat$Conversion_residual,
    dat$Abundance_residual
  )
  dat
}
# ============================================================
# 18. Adjusted partial regression plots
# ============================================================
make_adjusted_plot <- function(dat, asv) {
  result <- conv[
    conv$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  beta <- result$coef
  q <- result$q_Conversion_BH
  subtitle <- paste0(
    "Coefficient = ",
    sprintf("%.3f", beta),
    "\n",
    "q = ",
    format_q(q)
  )
  ggplot(
    dat,
    aes(
      x = Conversion_residual,
      y = Abundance_residual
    )
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey75",
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = 0,
      color = "grey75",
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_abline(
      intercept = 0,
      slope = beta,
      color = "black",
      linewidth = 0.8
    ) +
    geom_point(
      aes(fill = Group),
      shape = 21,
      size = 2.8,
      stroke = 0.45,
      color = "black"
    ) +
    scale_fill_manual(
      values = group_colors,
      limits = groups,
      drop = FALSE
    ) +
    labs(
      title = make_panel_title(
        result$Taxon_display,
        asv
      ),
      subtitle = subtitle,
      x = "TCS formation residual (\u00B5M)",
      y = "Log-abundance residual",
      fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 12,
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 10,
        hjust = 0.5,
        margin = margin(b = 8)
      ),
      axis.text = element_text(
        color = "black"
      ),
      legend.position = "bottom",
      plot.margin = margin(
        10, 10, 10, 10
      )
    )
}
adjusted_data <- list()
adjusted_plots <- list()
if (
  !is.null(transformed) &&
  length(target_ids)
) {
  for (asv in target_ids) {
    dat <- make_adjusted_data(asv)
    if (is.null(dat)) {
      next
    }
    adjusted_data[[asv]] <- dat
    adjusted_plots[[asv]] <-
      make_adjusted_plot(dat, asv)
    save_figure(
      adjusted_plots[[asv]] +
        theme(legend.position = "none"),
      paste0(
        "Conversion_",
        asv,
        "_adjusted_scatter"
      ),
      width = 4.5,
      height = 4.5
    )
  }
}
if (length(adjusted_data)) {
  adjusted_df <- do.call(
    rbind,
    adjusted_data
  )
  rownames(adjusted_df) <- NULL
  write_table(
    adjusted_df,
    "Conversion_significant_ASVs_adjusted_data.csv"
  )
  ncol_plot <- min(
    length(adjusted_plots),
    3
  )
  nrow_plot <- ceiling(
    length(adjusted_plots) / ncol_plot
  )
  p_adjusted_combined <- wrap_plots(
    adjusted_plots,
    ncol = ncol_plot,
    guides = "collect"
  ) &
    theme(
      legend.position = "bottom"
    )
  save_figure(
    p_adjusted_combined,
    "Conversion_significant_ASVs_adjusted_scatter",
    width = 4.5 * ncol_plot,
    height = 4.5 * nrow_plot
  )
  print(p_adjusted_combined)
}
# ============================================================
# 19. Analysis settings
# ============================================================
settings <- data.frame(
  Parameter = c(
    "Model",
    "Number_of_samples",
    "Conversion_source",
    "Conversion_variable",
    "Conversion_unit",
    "Incubation_time_min",
    "Active_Heat_label",
    "Normalization",
    "Transformation",
    "Analysis_method",
    "Minimum_abundance",
    "Minimum_prevalence",
    "Standardize",
    "Multiple_testing_correction",
    "Transformed_feature_source",
    "Reuse_results"
  ),
  Value = c(
    "ASV abundance ~ Conversion + CRS + TCS",
    "32",
    conversion_file,
    "Data_TCS",
    "uM",
    "10",
    active_heat_label,
    "TSS",
    "LOG",
    "LM",
    "0.01",
    "0.20",
    "FALSE",
    "BH across Conversion coefficients",
    transformed_source,
    as.character(reuse_results)
  ),
  stringsAsFactors = FALSE
)
write_table(
  settings,
  "Conversion_analysis_settings.csv"
)
writeLines(
  capture.output(sessionInfo()),
  file.path(out, "sessionInfo.txt")
)
# ============================================================
# 20. Final report
# ============================================================
cat(
  "\n============================================\n"
)
cat(
  "Conversion MaAsLin2 analysis completed.\n"
)
cat(
  "============================================\n"
)
cat(
  "\nNumber of samples:",
  nrow(meta),
  "\n"
)
cat(
  "Tested Conversion coefficients:",
  nrow(conv),
  "\n"
)
cat(
  "ASVs with q < 0.05:",
  nrow(strict),
  "\n"
)
cat(
  "ASVs with q <= 0.25:",
  nrow(exploratory),
  "\n"
)
cat(
  "Adjusted scatterplots generated:",
  length(adjusted_plots),
  "\n"
)
cat(
  "\n===== Significant Conversion-associated ASVs =====\n"
)
print(
  strict[
    ,
    c(
      "ASV_ID",
      "Taxon_display",
      "coef",
      "stderr",
      "pval",
      "q_Conversion_BH"
    )
  ],
  row.names = FALSE
)
cat(
  "\n===== Top 20 Conversion associations =====\n"
)
print(
  head(
    conv[
      ,
      c(
        "ASV_ID",
        "Taxon_display",
        "coef",
        "stderr",
        "pval",
        "q_Conversion_BH"
      )
    ],
    20
  ),
  row.names = FALSE
)
cat(
  "\n===== TCS-associated ASVs =====\n"
)
print(
  tcs_target[
    ,
    c(
      "ASV_ID",
      "Taxon_display",
      "coef",
      "pval",
      "q_Conversion_BH"
    )
  ],
  row.names = FALSE
)
cat(
  "\n===== Targeted ASV1 analysis =====\n"
)
print(
  target,
  row.names = FALSE
)
cat(
  "\nResults saved to:\n",
  normalizePath(out),
  "\n",
  sep = ""
)
# ============================================================
# 21. Supplementary Figure
# Relative abundances of Conversion-associated ASVs
# ============================================================
library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
# Convert to relative abundance (%)
ps_rel <- transform_sample_counts(
  ps,
  function(x) 100 * x / sum(x)
)
# Extract ASV abundance matrix
otu <- as(
  otu_table(ps_rel),
  "matrix"
)
# Ensure ASVs are rows
if (!taxa_are_rows(ps_rel)) {
  otu <- t(otu)
}
# Convert to long format
abundance <- as.data.frame(otu) %>%
  rownames_to_column("ASV_ID") %>%
  pivot_longer(
    cols = -ASV_ID,
    names_to = "Sample",
    values_to = "Relative_abundance"
  )
# Target ASVs
supp_ids <- c("ASV29", "ASV28")
stopifnot(
  all(supp_ids %in% abundance$ASV_ID)
)
# Extract target ASVs
supp_abundance <- abundance %>%
  filter(ASV_ID %in% supp_ids)
print(head(supp_abundance))
supp_ids <- c("ASV29", "ASV28")
stopifnot(
  all(supp_ids %in% abundance$ASV_ID)
)
supp_titles <- list(
  ASV29 = expression(
    atop(
      plain("ASV29"),
      "(" * italic("Suilimivivens") ~
        plain("(Genus)") * ")"
    )
  ),
  ASV28 = expression(
    atop(
      plain("ASV28"),
      "(" * italic("Paramuribaculum") ~
        plain("(Genus)") * ")"
    )
  )
)
make_group_abundance_plot <- function(asv) {
  dat <- abundance[
    abundance$ASV_ID == asv,
    ,
    drop = FALSE
  ]
  stopifnot(nrow(dat) == 32L)
  dat$Group <- factor(
    dat$Group,
    levels = groups
  )
  ggplot(
    dat,
    aes(
      x = Group,
      y = Relative_abundance_pct,
      fill = Group
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      linewidth = 0.55,
      color = "black"
    ) +
    geom_point(
      shape = 21,
      size = 2.7,
      stroke = 0.4,
      color = "black",
      position = position_jitter(
        width = 0.13,
        height = 0,
        seed = 32
      )
    ) +
    scale_fill_manual(
      values = group_colors,
      limits = groups,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.035, 0.12)
      )
    ) +
    labs(
      title = supp_titles[[asv]],
      x = NULL,
      y = "Relative abundance (%)"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 12,
        hjust = 0.5,
        margin = margin(b = 10)
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        color = "black"
      ),
      axis.text.y = element_text(
        color = "black"
      ),
      axis.title.y = element_text(
        margin = margin(r = 8)
      ),
      legend.position = "none",
      plot.margin = margin(
        10, 10, 10, 10
      )
    )
}
# Individual panels
p_ASV29 <- make_group_abundance_plot("ASV29")
p_ASV28 <- make_group_abundance_plot("ASV28")
# Combined Supplementary Figure
p_supp_abundance <- (
  p_ASV29 | p_ASV28
) +
  plot_layout(
    widths = c(1, 1)
  ) +
  plot_annotation(
    tag_levels = "A"
  )
p_supp_abundance <- p_supp_abundance &
  theme(
    plot.tag = element_text(
      size = 16,
      face = "bold"
    )
  )
# Save individual panels
save_figure(
  p_ASV29,
  "Conversion_ASV29_relative_abundance",
  width = 4.5,
  height = 4.8
)
save_figure(
  p_ASV28,
  "Conversion_ASV28_relative_abundance",
  width = 4.5,
  height = 4.8
)
# Save combined Supplementary Figure
save_figure(
  p_supp_abundance,
  "FigS_Conversion_ASVs_relative_abundance",
  width = 9,
  height = 4.8
)
# Save descriptive statistics
supp_summary <- do.call(
  rbind,
  lapply(supp_ids, function(asv) {
    do.call(
      rbind,
      lapply(groups, function(g) {
        dat <- abundance[
          abundance$ASV_ID == asv &
            abundance$Group == g,
          ,
          drop = FALSE
        ]
        x <- dat$Relative_abundance_pct
        data.frame(
          ASV_ID = asv,
          Group = g,
          n = length(x),
          n_detected = sum(x > 0),
          Detection_pct = 100 * mean(x > 0),
          Mean = mean(x),
          SD = sd(x),
          Median = median(x),
          Q1 = unname(quantile(x, 0.25)),
          Q3 = unname(quantile(x, 0.75)),
          Min = min(x),
          Max = max(x)
        )
      })
    )
  })
)
write_table(
  supp_summary,
  "Conversion_ASVs_group_abundance_summary.csv"
)
print(supp_summary, row.names = FALSE)
print(p_supp_abundance)
