#!/usr/bin/env Rscript
# Run from 01_Microbiome_preprocessing/.
# Input: 00.CleanData/<sample_id>/*.fastq.gz (one file per sample).
suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

out <- "preprocessing_output"
dir.create(file.path(out, "filtered"), recursive = TRUE, showWarnings = FALSE)
sample_dirs <- list.dirs("00.CleanData", recursive = FALSE, full.names = TRUE)
stopifnot(length(sample_dirs) == 32L)
sample_ids <- basename(sample_dirs)
fastq <- vapply(sample_dirs, function(d) {
  f <- list.files(d, pattern = "\\.fastq\\.gz$", full.names = TRUE)
  stopifnot(length(f) == 1L)
  f
}, character(1))
names(fastq) <- sample_ids
filtered <- file.path(out, "filtered", paste0(sample_ids, "_filt.fastq.gz"))
dd <- setNames(vector("list", length(sample_ids)), sample_ids)
tracking <- matrix(0, nrow = length(sample_ids), ncol = 2,
                   dimnames = list(sample_ids, c("input", "filtered")))

for (i in seq_along(fastq)) {
  tracking[i, ] <- filterAndTrim(
    fwd = fastq[i], filt = filtered[i],
    minLen = 1400, maxLen = 2000, maxEE = 50, truncQ = 0,
    rm.phix = FALSE, compress = TRUE, multithread = TRUE
  )[1, ]
}
for (i in seq_along(filtered)) {
  dd[[i]] <- dada(derepFastq(filtered[i]), err = NULL,
                  selfConsist = TRUE, multithread = TRUE, pool = FALSE)
}
seqtab <- makeSequenceTable(dd)
seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = TRUE)

# Recover study-specific ASV IDs by exact sequence matching.
# The archived FASTA is required to preserve the IDs used in the manuscript.
archived <- readDNAStringSet("data/ASV_sequences.fasta")
archived_sequences <- as.character(archived)
stopifnot(!anyDuplicated(names(archived)), !anyDuplicated(archived_sequences),
          setequal(colnames(seqtab_nochim), archived_sequences))
seqtab_nochim <- seqtab_nochim[, archived_sequences, drop = FALSE]
colnames(seqtab_nochim) <- names(archived)
writeXStringSet(archived, file.path(out, "ASV_sequences.fasta"))
write.csv(seqtab_nochim, file.path(out, "ASV_table_nochim.csv"), quote = FALSE)

# Verify regenerated counts against the archived study count table.
ref <- as.matrix(read.csv("data/ASV_table_nochim.csv", row.names = 1,
                          check.names = FALSE))
stopifnot(setequal(rownames(ref), rownames(seqtab_nochim)),
          setequal(colnames(ref), colnames(seqtab_nochim)))
ref <- ref[rownames(seqtab_nochim), colnames(seqtab_nochim), drop = FALSE]
stopifnot(all(ref == seqtab_nochim))

track <- data.frame(tracking,
                    denoised = rowSums(seqtab)[sample_ids],
                    nonchimeric = rowSums(seqtab_nochim)[sample_ids])
write.csv(track, file.path(out, "read_tracking.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_DADA2.txt"))
cat("Verified exact ASV count-table reproduction:",
    nrow(seqtab_nochim), "samples;", ncol(seqtab_nochim), "ASVs;",
    sum(seqtab_nochim), "reads.\n")
