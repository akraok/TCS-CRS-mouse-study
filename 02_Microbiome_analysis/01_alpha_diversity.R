#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# Usage: Rscript alpha_diversity_CRS_TCS.R [phyloseq.rds [samplesheet.csv [output_dir]]]
# Use the original, untrimmed ASV count table, retaining singleton ASVs.
# Required packages: Bioconductor phyloseq, CRAN car, emmeans, ggplot2, patchwork.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Expected at most three arguments: RDS, CSV, output directory.")
paths <- c("../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds", "../01_Microbiome_preprocessing/data/samplesheet.csv", "alpha_diversity_CRS_TCS")
paths[seq_along(args)] <- args
packages <- c("phyloseq", "car", "emmeans", "ggplot2", "patchwork")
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
indices <- c("Shannon", "Chao1")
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
# 2. Calculate both indices directly from the input ASV counts.
counts <- as(phyloseq::otu_table(ps), "matrix")
if (!is.numeric(counts) || any(!is.finite(counts)) ||
    any(counts < 0 | counts != floor(counts))) {
  stop("The ASV table must contain finite, nonnegative integer counts.")
}
depth <- phyloseq::sample_sums(ps)
if (any(depth == 0)) {
  stop("Zero reads in: ", show_ids(names(depth)[depth == 0]))
}
richness <- phyloseq::estimate_richness(ps, measures = indices)
if (anyDuplicated(rownames(richness)) || !setequal(rownames(richness), meta$Name)) {
  stop("The diversity result IDs do not match the sample sheet.")
}
diversity <- cbind(meta, richness[match(meta$Name, rownames(richness)), indices, drop = FALSE])
for (index in indices) {
  invalid <- !is.finite(diversity[[index]])
  if (any(invalid)) {
    stop(index, " is undefined for: ", show_ids(diversity$Name[invalid]))
  }
}
# 3. Descriptive statistics, Type III ANOVA and four simple effects.
# Each simple effect is the second level minus the first level.
terms <- c("CRS", "TCS", "CRS:TCS")
analyse <- function(index) {
  dat <- diversity
  dat$Diversity <- dat[[index]]
  summary <- do.call(rbind, lapply(groups, function(group) {
    x <- dat$Diversity[dat$Group == group]
    data.frame(Index = index, Group = group, n = length(x),
               mean = mean(x), sd = sd(x), sem = sd(x) / sqrt(length(x)),
               median = median(x), IQR = IQR(x))
  }))
  fit <- lm(Diversity ~ CRS * TCS, data = dat, na.action = na.fail,
            contrasts = list(CRS = contr.sum(2), TCS = contr.sum(2)))
  if (length(unique(dat$Diversity)) == 1L ||
      sum(residuals(fit)^2) <= .Machine$double.eps * sum((dat$Diversity - mean(dat$Diversity))^2)) {
    stop(index, ": no estimable residual variance for ANOVA.")
  }
  a <- car::Anova(fit, type = 3)
  anova <- data.frame(Index = index, Term = terms, SumSq = a[terms, "Sum Sq"],
                      df = a[terms, "Df"], df_residual = df.residual(fit),
                      SS_residual = deviance(fit), F = a[terms, "F value"],
                      p_raw = a[terms, "Pr(>F)"])
  # Build contrast coefficients from the actual emmeans grid order.
  emm <- emmeans::emmeans(fit, ~ CRS * TCS)
  grid <- as.data.frame(emm)
  cells <- paste(grid$CRS, grid$TCS, sep = "-")
  compare <- function(higher, lower) {
    as.numeric(cells == higher) - as.numeric(cells == lower)
  }
  comparisons <- list(
    "TCS within Non" = compare("Non-TCS", "Non-Control"),
    "TCS within CRS" = compare("CRS-TCS", "CRS-Control"),
    "CRS within Control" = compare("CRS-Control", "Non-Control"),
    "CRS within TCS" = compare("CRS-TCS", "Non-TCS")
  )
  tests <- emmeans::contrast(emm, method = comparisons)
  simple <- as.data.frame(summary(tests, infer = c(TRUE, TRUE), adjust = "none"))
  names(simple)[names(simple) == "p.value"] <- "p_raw"
  simple <- cbind(
    Index = index,
    higher = c("Non-TCS", "CRS-TCS", "CRS-Control", "CRS-TCS"),
    lower = c("Non-Control", "CRS-Control", "Non-Control", "Non-TCS"),
    simple
  )
  simple$p_BH <- p.adjust(simple$p_raw, method = "BH")
  list(summary = summary, anova = anova, simple = simple)
}
results <- lapply(indices, analyse)
summary_df <- do.call(rbind, lapply(results, "[[", "summary"))
anova_df <- do.call(rbind, lapply(results, "[[", "anova"))
simple_df <- do.call(rbind, lapply(results, "[[", "simple"))
anova_df$p_BH <- ave(anova_df$p_raw, anova_df$Term,
                     FUN = function(x) p.adjust(x, method = "BH"))
# 4. Write tables and a combined figure with one panel per index.
out <- paths[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out)) stop("Cannot create the output directory: ", out)
write_table <- function(x, file) {
  write.csv(x, file.path(out, file), row.names = FALSE)
}
write_table(diversity, "alpha_diversity_by_sample.csv")
write_table(summary_df, "alpha_diversity_summary.csv")
write_table(anova_df, "alpha_diversity_type3_anova.csv")
write_table(simple_df, "alpha_diversity_simple_effects.csv")
format_p <- function(p) format.pval(p, digits = 3, eps = 0.0001)
make_panel <- function(index) {
  plot_dat <- diversity
  plot_dat$Diversity <- plot_dat[[index]]
  a <- anova_df[anova_df$Index == index, ]
  s <- simple_df[simple_df$Index == index, ]
  anova_labels <- paste(c("CRS", "TCS", "CRS x TCS"), format_p(a$p_BH), sep = " = ")
  simple_labels <- paste(s$contrast, format_p(s$p_BH), sep = " = ")
  ggplot(plot_dat, aes(x = Group, y = Diversity, fill = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA) +
    geom_point(shape = 21, size = 2.5, stroke = 0.35,
               position = position_jitter(width = 0.13, height = 0, seed = 32)) +
    scale_fill_manual(values = group_colors) +
    labs(x = NULL, y = index,
         subtitle = paste("Type III ANOVA, BH-adjusted p\n", paste(anova_labels, collapse = "   "), sep = ""),
         caption = paste("Simple effects, BH-adjusted p",
                         paste(simple_labels[1:2], collapse = "   "),
                         paste(simple_labels[3:4], collapse = "   "), sep = "\n")) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none",
          plot.caption = element_text(hjust = 0),
          plot.subtitle = element_text(margin = margin(b = 10)))
}
figure <- patchwork::wrap_plots(lapply(indices, make_panel), ncol = 2)
stem <- file.path(out, "alpha_diversity_shannon_chao1")
ggsave(paste0(stem, ".png"), figure, width = 9, height = 5.2, dpi = 300, bg = "white")
ggsave(paste0(stem, ".pdf"), figure, width = 9, height = 5.2, bg = "white")
cat("\n===== Descriptive statistics =====\n")
print(summary_df, row.names = FALSE)
cat("\n===== Type III ANOVA (BH across both indices within each term) =====\n")
print(anova_df, row.names = FALSE)
cat("\n===== Simple effects (BH across four contrasts within each index) =====\n")
cat("Estimates are higher minus lower. CI columns give unadjusted 95% intervals.\n")
print(simple_df, row.names = FALSE)
cat("\nResults:", normalizePath(out), "\n")

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
