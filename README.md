# Full-length 16S rRNA gene preprocessing

This directory documents the PacBio full-length 16S rRNA gene preprocessing
used in the mouse chronic restraint stress (CRS) × dietary triclosan (TCS)
study. Run the scripts in R from this directory.

## Files required

Place the original study files in `data/` without changing ASV IDs or counts:

- `ASV_table_nochim.csv`: unrarefied, nonchimeric ASV count table (samples in
  rows, ASVs in columns; sample IDs in the first column).
- `ASV_sequences.fasta`: original sequences with study-specific ASV IDs.
- `taxonomy_final.csv`: final curated taxonomic assignments (ASVs in rows;
  Kingdom, Phylum, Class, Order, Family, Genus, Species).
- `samplesheet.csv`: sample IDs and experimental group assignments used by
  downstream statistical analyses.

These files are not generated from mock data or included in the script bundle;
the original study files must be supplied by the authors.

## Reconstruct the study analysis object

Required R packages: phyloseq and Biostrings.

```sh
Rscript 03_make_phyloseq.R
```

Expected dimensions: 32 samples, 579 ASVs and 175,082 nonchimeric reads.
The output is `preprocessing_output/phyloseq_PacBio16S.rds`. Sample metadata
are provided separately in the sample sheet, consistent with the original
analysis object.

## Reprocess sequences (optional)

Use the original study clean FASTQ files (one gzipped FASTQ per sample;
`00.CleanData/<sample_id>/*.fastq.gz`). The raw sequencing data accession
should be cited in the manuscript and repository-level README; any
provider preprocessing before these clean reads is outside this R workflow.

Required R packages: dada2 and Biostrings.

```sh
Rscript 01_make_ASV_PacBio16S.R
```

This script preserves the original filtering, per-sample self-consistent
DADA2 inference and consensus chimera removal parameters. Regenerated ASV IDs
are matched by exact sequence to the archived FASTA. Counts are compared
against the archived count table. Read tracking and session information
are saved in the output directory. A mismatch stops the script.

## Re-run automated taxonomy (optional)

Required R packages: dada2, DECIPHER, Biostrings, foreach and doParallel.

Supply the exact reference files used in the study in `reference/`:

- `silva_nr_v138_train_set.fa.gz`
- `silva_species_assignment_v138.fa.gz`
- `GTDB_DECIPHER_trainingSet_50k.RData` (original custom GTDB R226 training set)

```sh
Rscript 02_assign_taxonomy.R
```

SILVA classification and DECIPHER IdTaxa classification are performed in
chunks of 500 ASVs. GTDB rank prefixes are used to construct the fixed-rank
table; missing GTDB species assignments are supplemented by SILVA species
assignments. This is a GTDB-first annotation rule, not a formal consensus
classification. The archived final taxonomy also incorporates manual curation
and is used to reconstruct the study object. The automated output is written
separately as `taxonomy_automated.csv`; it does not overwrite the archived
final taxonomy. Exact automated taxonomic assignments may depend on the
original training set, software versions and stochastic classification.
The training-set construction workflow is not included here. For independent
taxonomic reclassification, the exact trained reference must be supplied
or made accessible where redistribution is permitted.

## Reproducibility

The scripts use relative paths and record session information on execution.
For exact software-version information, the original analysis sessionInfo
should be supplied if available. Use the archived ASV table, sequences,
taxonomy and sample sheet to reproduce the downstream statistical analyses.
The scripts do not perform downstream statistical tests.
