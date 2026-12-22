#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# Usage: Rscript beta_diversity_CRS_TCS.R [phyloseq.rds [samplesheet.csv [output_dir]]]
# Required packages: Bioconductor phyloseq, CRAN vegan, ggplot2.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Expected at most three arguments: RDS, CSV, output directory.")
paths <- c("../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds", "../01_Microbiome_preprocessing/data/samplesheet.csv", "beta_diversity_CRS_TCS")
paths[seq_along(args)] <- args
packages <- c("phyloseq", "vegan", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
library(ggplot2)
# 1. Validate IDs and the prespecified allocation, including TC32.
groups <- c("Non-Control", "Non-TCS", "CRS-Control", "CRS-TCS")
group_colors <- c(
  "Non-Control" = "#C7C7C7",
  "Non-TCS"     = "#666666",
  "CRS-Control" = "#8ECAE6",
  "CRS-TCS"     = "#21618C"
)
expected <- data.frame(
  Name = sprintf("TC%02d", 1:32),
  Group = rep(groups, each = 8)
)
meta <- read.csv(paths[2], colClasses = "character", check.names = FALSE)
if (!all(c("Name", "Group") %in% names(meta)) || anyDuplicated(names(meta))) {
  stop("samplesheet.csv must contain unique Name and Group columns.")
}
meta <- meta[c("Name", "Group")]
meta$Name <- trimws(meta$Name)
meta$Group <- trimws(meta$Group)
ps <- readRDS(paths[1])
if (!inherits(ps, "phyloseq")) stop("The RDS must contain a phyloseq object.")
ps_ids <- phyloseq::sample_names(ps)
validate_ids <- function(ids, source) {
  if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop(source, " has missing, blank or duplicate sample IDs.")
  }
}
show_ids <- function(ids) if (length(ids)) paste(ids, collapse = ", ") else "(none)"
validate_ids(meta$Name, "../01_Microbiome_preprocessing/data/samplesheet.csv")
validate_ids(ps_ids, "phyloseq")
cat("\n===== Sample ID checks =====\n")
cat("phyloseq:", length(ps_ids), "| samplesheet:", nrow(meta), "\n")
cat("Only in phyloseq:", show_ids(setdiff(ps_ids, meta$Name)), "\n")
cat("Only in samplesheet:", show_ids(setdiff(meta$Name, ps_ids)), "\n")
cat("Expected IDs missing from phyloseq:", show_ids(setdiff(expected$Name, ps_ids)), "\n")
cat("Expected IDs missing from samplesheet:", show_ids(setdiff(expected$Name, meta$Name)), "\n")
cat("Unexpected phyloseq IDs:", show_ids(setdiff(ps_ids, expected$Name)), "\n")
cat("Unexpected samplesheet IDs:", show_ids(setdiff(meta$Name, expected$Name)), "\n")
if (!setequal(ps_ids, expected$Name) || !setequal(meta$Name, expected$Name)) {
  stop("Resolve the ID discrepancies before analysis. Expected all IDs TC01 through TC32.")
}
meta <- meta[match(expected$Name, meta$Name), , drop = FALSE]
wrong_group <- is.na(meta$Group) | meta$Group != expected$Group
if (any(wrong_group)) {
  print(data.frame(Name = meta$Name, observed = meta$Group, expected = expected$Group)[wrong_group, ],
        row.names = FALSE)
  stop("Resolve the sample-to-group discrepancies before analysis.")
}
meta$Group <- factor(meta$Group, levels = groups)
meta$CRS <- factor(sub("-.*$", "", meta$Group), levels = c("Non", "CRS"))
meta$TCS <- factor(sub("^.*-", "", meta$Group), levels = c("Control", "TCS"))
print(table(meta$CRS, meta$TCS))
cat("Included:", meta$Name[meta$Name == "TC32"], "(CRS-TCS)\n")
# 2. Bray-Curtis on ASV counts, as in the source script.
# The same distance object is used for ordination and the global tests.
otu <- phyloseq::otu_table(ps)
counts <- as(otu, "matrix")
if (phyloseq::taxa_are_rows(otu)) counts <- t(counts)
counts <- counts[meta$Name, , drop = FALSE]
if (!is.numeric(counts) || any(!is.finite(counts)) ||
    any(counts < 0 | counts != floor(counts))) {
  stop("The ASV table must contain finite, nonnegative integer counts.")
}
depth <- rowSums(counts)
if (any(depth == 0)) stop("Zero reads in: ", show_ids(names(depth)[depth == 0]))
depth_df <- cbind(meta, Reads = unname(depth))
print(aggregate(Reads ~ Group, data = depth_df, FUN = median), row.names = FALSE)
bray <- vegan::vegdist(counts, method = "bray")
stopifnot(identical(attr(bray, "Labels"), meta$Name))
if (all(bray == 0)) stop("All Bray-Curtis distances are zero.")
# 3. NMDS and PERMANOVA. This validated design is balanced with eight per cell.
# Sequential terms have orthogonal design columns in this balanced 2 x 2.
n_perm <- 9999L
set.seed(123)
nmds <- vegan::metaMDS(bray, k = 2, trymax = 200, trace = FALSE)
sites <- vegan::scores(nmds, display = "sites", choices = 1:2)
stopifnot(setequal(rownames(sites), meta$Name))
colnames(sites) <- c("NMDS1", "NMDS2")
scores_df <- cbind(meta, sites[meta$Name, , drop = FALSE])
nmds_df <- data.frame(stress = nmds$stress, dimensions = 2, repeated_best = nmds$converged > 0)
set.seed(124)
factorial_fit <- vegan::adonis2(bray ~ CRS * TCS, data = meta, permutations = n_perm, by = "terms")
set.seed(124)
group_fit <- vegan::adonis2(bray ~ Group, data = meta, permutations = n_perm)
with_term <- function(tbl) data.frame(Term = rownames(tbl), tbl, row.names = NULL, check.names = FALSE)
factorial_df <- with_term(factorial_fit)
group_df <- with_term(group_fit)
# 4. Four simple comparisons, matching the alpha diversity contrasts.
# Each test uses the two-group distance submatrix and a fresh permutation test.
comparisons <- data.frame(
  Effect = c("TCS within Non", "TCS within CRS", "CRS within Control", "CRS within TCS"),
  Group1 = c("Non-Control", "CRS-Control", "Non-Control", "Non-TCS"),
  Group2 = c("Non-TCS", "CRS-TCS", "CRS-Control", "CRS-TCS")
)
bray_matrix <- as.matrix(bray)
set.seed(125)
simple_results <- lapply(seq_len(nrow(comparisons)), function(i) {
  comparison <- comparisons[i, ]
  dat <- meta[meta$Group %in% c(comparison$Group1, comparison$Group2), , drop = FALSE]
  dat$Group <- droplevels(dat$Group)
  pair_dist <- as.dist(bray_matrix[dat$Name, dat$Name])
  if (all(pair_dist == 0)) stop("All pairwise distances are zero for ", comparison$Effect)
  fit <- vegan::adonis2(pair_dist ~ Group, data = dat, permutations = n_perm)
  cbind(comparison, data.frame(
    n1 = sum(dat$Group == comparison$Group1), n2 = sum(dat$Group == comparison$Group2),
    df = fit$Df[1], R2 = fit$R2[1], F = fit$F[1], p_raw = fit[["Pr(>F)"]][1]
  ))
})
simple_df <- do.call(rbind, simple_results)
simple_df$p_BH <- p.adjust(simple_df$p_raw, method = "BH")
# 5. PERMDISP by four groups, using distances to spatial medians.
disp <- vegan::betadisper(bray, meta$Group, type = "median")
disp_anova <- with_term(anova(disp))
set.seed(126)
disp_perm <- with_term(vegan::permutest(disp, permutations = n_perm)$tab)
disp_tukey <- with_term(TukeyHSD(disp)$group)
stopifnot(length(disp$distances) == nrow(meta))
disp_df <- cbind(meta, Distance_to_median = unname(disp$distances))
# 6. Save tables and the NMDS plot.
out <- paths[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out)) stop("Cannot create the output directory: ", out)
tables <- list(
  sequencing_depth = depth_df, nmds_coordinates = scores_df, nmds_fit = nmds_df,
  permanova_factorial = factorial_df, permanova_group = group_df,
  permanova_simple_effects = simple_df, dispersion_by_sample = disp_df,
  dispersion_anova = disp_anova, permdisp_permutation = disp_perm,
  dispersion_pairwise_tukey = disp_tukey
)
for (table_name in names(tables)) {
  write.csv(tables[[table_name]], file.path(out, paste0(table_name, ".csv")), row.names = FALSE)
}
write.csv(bray_matrix, file.path(out, "bray_curtis_distances.csv"))
p_text <- function(p) format.pval(p, digits = 3, eps = 0.0001)
effects <- c("CRS", "TCS", "CRS:TCS")
effect_rows <- match(effects, factorial_df$Term)
factorial_label <- paste(
  sprintf("%s p = %s", c("CRS", "TCS", "CRS x TCS"),
          p_text(factorial_df[["Pr(>F)"]][effect_rows])),
  collapse = "   "
)
group_label <- sprintf("Four-group PERMANOVA: R2 = %.3f, p = %s",
                       group_df$R2[1], p_text(group_df[["Pr(>F)"]][1]))
# PERMDISP annotation for Figure 4B
permdisp_p <- disp_perm[["Pr(>F)"]][
  match("Groups", disp_perm$Term)
]
if (length(permdisp_p) != 1L || !is.finite(permdisp_p)) {
  stop("PERMDISP permutation p-value could not be extracted.")
}
permdisp_label <- sprintf(
  "PERMDISP: p = %s",
  p_text(permdisp_p)
)
plot <- ggplot(scores_df, aes(NMDS1, NMDS2)) +
  stat_ellipse(
    aes(color = Group),
    type = "norm",
    level = 0.95,
    linewidth = 0.75,
    show.legend = FALSE
  ) +
  geom_point(
    aes(fill = Group),
    shape = 21,
    size = 3,
    stroke = 0.45
  ) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  coord_cartesian() +
  labs(
    title = "Bray-Curtis NMDS",
    subtitle = paste(
      group_label,
      factorial_label,
      permdisp_label,
      sep = "\n"
    ),
    fill = NULL
  ) +
  guides(
    fill = guide_legend(
      ncol = 1,
      title = sprintf("Stress = %.3f", nmds$stress),
      title.position = "bottom",
      title.hjust = 0
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    aspect.ratio = 0.65,
    legend.position = "right",
    legend.direction = "vertical",
    legend.title = element_text(size = 10, face = "plain"),
    legend.text = element_text(size = 10),
    legend.key.size = grid::unit(5, "mm"),
    legend.spacing.y = grid::unit(2, "mm"),
    legend.box.margin = margin(0, 0, 0, 5),
    plot.title = element_text(size = 13),
    plot.subtitle = element_text(size = 10),
    plot.margin = margin(8, 8, 8, 8)
  )
stem <- file.path(out, "nmds_bray_curtis_CRS_TCS")
ggsave(
  paste0(stem, ".png"),
  plot,
  width = 8,
  height = 4.5,
  dpi = 600,
  bg = "white"
)
ggsave(
  paste0(stem, ".pdf"),
  plot,
  width = 8,
  height = 4.5,
  bg = "white"
)
cat("\n===== NMDS =====\n")
print(nmds_df, row.names = FALSE)
cat("\n===== Factorial PERMANOVA (sequential terms; raw p-values) =====\n")
print(factorial_df, row.names = FALSE)
cat("\n===== Four-group PERMANOVA =====\n")
print(group_df, row.names = FALSE)
cat("\n===== Simple-effect PERMANOVA (BH across four tests) =====\n")
print(simple_df, row.names = FALSE)
cat("\n===== Dispersion ANOVA and permutation test =====\n")
print(disp_anova, row.names = FALSE)
print(disp_perm, row.names = FALSE)
cat("\n===== Pairwise dispersion (Tukey adjusted) =====\n")
print(disp_tukey, row.names = FALSE)
cat("\nResults:", normalizePath(out), "\n")

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
