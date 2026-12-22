#!/usr/bin/env Rscript
# Re-run automated taxonomic assignment; do not overwrite the curated table.
suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
  library(DECIPHER)
  library(foreach)
  library(doParallel)
})
out <- "preprocessing_output"
dir.create(out, showWarnings = FALSE)
asv <- readDNAStringSet("data/ASV_sequences.fasta")
ids <- names(asv)
stopifnot(!anyDuplicated(ids))
silva_train <- "reference/silva_nr_v138_train_set.fa.gz"
silva_species <- "reference/silva_species_assignment_v138.fa.gz"
gtdb_train <- "reference/GTDB_DECIPHER_trainingSet_50k.RData"
stopifnot(all(file.exists(c(silva_train, silva_species, gtdb_train))))
chunks <- split(seq_along(asv), ceiling(seq_along(asv) / 500))

# SILVA v138 taxonomy and species assignment.
silva <- do.call(rbind, lapply(chunks, function(idx) {
  tax <- assignTaxonomy(asv[idx], refFasta = silva_train,
                       tryRC = TRUE, multithread = TRUE)
  addSpecies(tax, refFasta = silva_species, allowMultiple = TRUE)
}))
rownames(silva) <- ids
write.csv(silva, file.path(out, "taxonomy_silva_v138.csv"))

# GTDB classification using the original custom DECIPHER training set.
ref_env <- new.env(parent = emptyenv())
loaded <- load(gtdb_train, envir = ref_env)
key <- grep("trainingSet", loaded, value = TRUE)
stopifnot(length(key) == 1L)
trainingSet <- get(key, envir = ref_env, inherits = FALSE)

classify_gtdb <- function() {
  cl <- parallel::makeCluster(length(chunks))
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  })
  registerDoParallel(cl)
  foreach(idx = chunks, .packages = c("DECIPHER", "Biostrings"),
          .export = c("asv", "trainingSet"), .inorder = TRUE) %dopar% {
    IdTaxa(asv[idx], trainingSet, strand = "both",
           processors = 1, verbose = FALSE)
  }
}
gtdb <- unlist(classify_gtdb(), recursive = FALSE, use.names = FALSE)
stopifnot(length(gtdb) == length(asv))

# Map explicit GTDB rank prefixes, rather than ordinal positions.
prefix <- c(Kingdom = "d__", Phylum = "p__", Class = "c__",
            Order = "o__", Family = "f__", Genus = "g__", Species = "s__")
tax <- matrix(NA_character_, nrow = length(ids), ncol = length(prefix),
              dimnames = list(ids, names(prefix)))
for (i in seq_along(gtdb)) {
  labels <- as.character(gtdb[[i]]$taxon)
  for (j in seq_along(prefix)) {
    hits <- labels[startsWith(labels, prefix[j])]
    if (length(hits)) tax[i, j] <- substring(hits[1], 4)
  }
}
tax[is.na(tax[, "Kingdom"]), "Kingdom"] <- "Bacteria"
write.csv(tax, file.path(out, "taxonomy_GTDB_50k_fixed.csv"))

# Preserve the original GTDB-first rule: fill missing species from SILVA.
missing_species <- is.na(tax[, "Species"]) | tax[, "Species"] == ""
tax[missing_species, "Species"] <- silva[missing_species, "Species"]
write.csv(tax, file.path(out, "taxonomy_automated.csv"))

# The study used manual curation after automated assignment.
# data/taxonomy_final.csv is the archived, authoritative study annotation.
# Automated classification is stochastic; exact reclassification is not guaranteed.
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_taxonomy.txt"))
cat("Automated annotation completed. The archived final taxonomy was not changed.\n")
