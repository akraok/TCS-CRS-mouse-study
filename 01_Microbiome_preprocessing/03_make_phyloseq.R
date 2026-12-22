#!/usr/bin/env Rscript
# Reconstruct the analysis object from archived study inputs.
suppressPackageStartupMessages({
  library(phyloseq)
  library(Biostrings)
})
out <- "preprocessing_output"
dir.create(out, showWarnings = FALSE)

counts <- as.matrix(read.csv("data/ASV_table_nochim.csv",
                             row.names = 1, check.names = FALSE))
tax <- as.matrix(read.csv("data/taxonomy_final.csv",
                          row.names = 1, check.names = FALSE,
                          colClasses = "character"))
seqs <- readDNAStringSet("data/ASV_sequences.fasta")
names(seqs) <- sub(" .*", "", names(seqs))

# Require identical ASV sets; do not silently discard any taxa.
stopifnot(is.numeric(counts), all(is.finite(counts)),
          all(counts >= 0), all(counts == floor(counts)),
          !anyDuplicated(colnames(counts)), !anyDuplicated(names(seqs)),
          setequal(colnames(counts), rownames(tax)),
          setequal(colnames(counts), names(seqs)),
          nrow(counts) == 32L, ncol(counts) == 579L,
          sum(counts) == 175082)
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
stopifnot(all(ranks %in% colnames(tax)))
ids <- colnames(counts)
tax <- tax[ids, ranks, drop = FALSE]
seqs <- seqs[ids]

# The original analysis object did not contain sample_data.
# Sample group assignments are supplied separately in data/samplesheet.csv.
physeq <- phyloseq(otu_table(counts, taxa_are_rows = FALSE),
                   tax_table(tax), seqs)
stopifnot(nsamples(physeq) == nrow(counts),
          ntaxa(physeq) == ncol(counts),
          sum(taxa_sums(physeq)) == sum(counts))
saveRDS(physeq, file.path(out, "phyloseq_PacBio16S.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_phyloseq.txt"))
cat("Saved phyloseq object:", nsamples(physeq), "samples;",
    ntaxa(physeq), "ASVs.\n")
