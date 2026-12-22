#!/usr/bin/env Rscript
# Public reproducibility version. Run from 02_Microbiome_analysis/.
# ============================================================
# TCS2: Generate supplementary microbiome tables
# Uses existing analysis outputs only
# No re-analysis of DADA2 or MaAsLin2
# ============================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
})
# ------------------------------------------------------------
# 1. Directories
# ------------------------------------------------------------
outdir <- "Supplementary_Tables"
if (!dir.exists(outdir)) {
  dir.create(outdir)
}
# ------------------------------------------------------------
# 2. Load existing data
# ------------------------------------------------------------
ps <- readRDS("../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds")
qc <- read.delim(
  "data/QC_results.txt",
  header = TRUE,
  check.names = FALSE
)
# ------------------------------------------------------------
# 3. Table S1: Sequencing QC
# ------------------------------------------------------------
depth <- data.frame(
  Sample = names(sample_sums(ps)),
  Retained_reads = as.numeric(sample_sums(ps))
)
asv_count <- data.frame(
  Sample = taxa_names(ps),
  stringsAsFactors = FALSE
)
# Number of detected ASVs per sample
asv_per_sample <- data.frame(
  Sample = sample_names(ps),
  ASV_count = apply(
    as(otu_table(ps), "matrix"),
    MARGIN = if (taxa_are_rows(ps)) 2 else 1,
    FUN = function(x) sum(x > 0)
  )
)
table_S1 <- qc %>%
  rename(
    Sample = SampleName,
    Clean_reads = Clean_num,
    Total_bases = `Base(nt)`,
    Average_read_length = `Avglen(nt)`
  ) %>%
  left_join(depth, by = "Sample") %>%
  left_join(asv_per_sample, by = "Sample") %>%
  mutate(
    Read_retention_percent =
      round(100 * Retained_reads / Clean_reads, 2)
  ) %>%
  arrange(Sample)
write.csv(
  table_S1,
  file.path(outdir, "Table_S1_Sequencing_QC.csv"),
  row.names = FALSE
)
print(table_S1)
# ------------------------------------------------------------
# 4. Table S2: Rarefaction and alpha sensitivity
# ------------------------------------------------------------
rare_file <- paste0(
  "Revision_Microbiome_QC/",
  "Rarefaction_Curves/Rarefaction_curve_summary.csv"
)
rare <- read.csv(rare_file)
rare_2000_3000 <- rare %>%
  filter(Subsample_depth %in% c(2000, 3000)) %>%
  select(
    Name,
    Group,
    Original_depth,
    Subsample_depth,
    N_iterations,
    Observed_mean,
    Observed_SD,
    Shannon_mean,
    Shannon_SD
  ) %>%
  arrange(Name, Subsample_depth)
alpha_sensitivity <- read.csv(
  paste0(
    "Revision_Microbiome_QC/",
    "Alpha_Diversity_Sensitivity/",
    "Supplementary_Alpha_Diversity_Sensitivity.csv"
  )
)
write.csv(
  rare_2000_3000,
  file.path(outdir, "Table_S2A_Rarefaction.csv"),
  row.names = FALSE
)
write.csv(
  alpha_sensitivity,
  file.path(outdir, "Table_S2B_Alpha_Sensitivity.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 5. Table S3: Beta diversity sensitivity
# ------------------------------------------------------------
beta_sensitivity <- read.csv(
  paste0(
    "Revision_Microbiome_QC/",
    "Beta_Diversity_Sensitivity/",
    "Supplementary_Beta_Diversity_Sensitivity.csv"
  )
)
write.csv(
  beta_sensitivity,
  file.path(outdir, "Table_S3_Beta_Sensitivity.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 6. Table S4: MaAsLin2 sensitivity
# ------------------------------------------------------------
maaslin_sensitivity <- read.csv(
  paste0(
    "Revision_Microbiome_QC/",
    "MaAsLin2_Sensitivity/",
    "Supplementary_MaAsLin2_Sensitivity.csv"
  )
)
write.csv(
  maaslin_sensitivity,
  file.path(outdir, "Table_S4_MaAsLin2_Sensitivity.csv"),
  row.names = FALSE
)
# ------------------------------------------------------------
# 8. Summary
# ------------------------------------------------------------
cat("\n====================================\n")
cat("Supplementary tables generated\n")
cat("====================================\n")
cat("Samples:", nsamples(ps), "\n")
cat("ASVs:", ntaxa(ps), "\n")
cat("Total retained reads:", sum(sample_sums(ps)), "\n")
cat("Mean retained reads:",
    round(mean(sample_sums(ps))), "\n")
cat("\nOutput files:\n")
print(list.files(outdir))
