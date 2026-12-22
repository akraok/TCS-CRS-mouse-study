# Microbiome statistical analysis

Analysis scripts for the full-length 16S rRNA gene data from the mouse
chronic restraint stress (CRS) × dietary triclosan (TCS) study.

This folder contains the statistical analyses and figure-generation
scripts derived from the study's analysis scripts, including the
sequencing-depth sensitivity analyses performed during manuscript revision.
Run each command from this directory (`02_Microbiome_analysis/`).
The four experimental groups contain eight mice each (32 mice total).

## Inputs

The archived ASV count table, sequences, curated taxonomy and sample
metadata are provided under
[`../01_Microbiome_preprocessing/data/`](../01_Microbiome_preprocessing/data/).
First reconstruct the original, unrarefied analysis object:

```sh
cd ../01_Microbiome_preprocessing
Rscript 03_make_phyloseq.R
cd ../02_Microbiome_analysis
```

The analysis scripts read the following files by relative paths:

- `../01_Microbiome_preprocessing/preprocessing_output/phyloseq_PacBio16S.rds`
- `../01_Microbiome_preprocessing/data/samplesheet.csv`

Expected input dimensions: 32 samples, 579 ASVs and 175,082 nonchimeric
reads. Preserve the archived ASV identifiers and sample-to-group mapping.
The sample sheet contains `Name` (TC01–TC32) and `Group`.

Two additional input files are required only for the analyses indicated below:

- `data/Conversion.csv`: original sample-level ex vivo conversion data
  containing `Time`, `No`, `Group`, `Heat` and `Data_TCS` (µM).
  Used by script 05. The path may alternatively be set via the
  `TCS_CONVERSION_CSV` environment variable. The 10-min active-extract
  measurements are used, not protein-normalized or background-subtracted
  values. The original active and heat-inactivated rows are needed for
  automatic recognition of the active condition.
- `data/QC_results.txt`: original tab-delimited sequencing QC table with
  `SampleName`, `Clean_num`, `Base(nt)` and `Avglen(nt)`. Used only by
  the optional supplementary-table assembly script.

These two study data files are not supplied by this script bundle. They must
be added from the original study records before running the relevant scripts.

## Software

The manuscript reports R 4.5.1. Use the original analysis package versions
where available (particularly MaAsLin2 and vegan). Required packages:

- Bioconductor: phyloseq, Maaslin2.
- CRAN: car, emmeans, ggplot2, ggtext, patchwork, vegan, permute, dplyr,
  tidyr, tibble, scales.

See the preprocessing README for the additional packages used to construct
the phyloseq object. The analysis scripts record session information.
The output of stochastic procedures may depend on the R and package versions.

## Figure 4 and associated tests

Run the scripts in this order:

```sh
Rscript 01_alpha_diversity.R
Rscript 02_beta_diversity.R
Rscript 03_MaAsLin2_factorial.R
Rscript 04_ASV_relative_abundance.R
```

| Script | Analysis | Key output |
|---|---|---|
| 01 | Figure 4A: Shannon and Chao1; Type III two-way ANOVA and simple effects | `alpha_diversity_CRS_TCS/` |
| 02 | Figure 4B: Bray–Curtis NMDS, factorial and four-group PERMANOVA, PERMDISP, pairwise simple effects | `beta_diversity_CRS_TCS/` |
| 03 | Figure 4C: factorial MaAsLin2, complete coefficient tables, TCS main-effect forest plot | `Maaslin2_factorial/` |
| 04 | Figure 4D: relative abundances of ASV1, ASV2, ASV16 and ASV140 with annotations imported from script 03 | `TCS_ASV_relative_abundance/` |

Alpha diversity: Benjamini–Hochberg (BH) adjustment across the two
diversity indices separately for each factorial effect; adjustment across
the four simple-effect comparisons within each index. The primary
beta-diversity analysis uses Bray–Curtis dissimilarities from the original
unnormalized counts. Primary permutation tests use 9,999 permutations.

The factorial MaAsLin2 analysis uses TSS normalization, LOG transformation,
linear models, minimum abundance 0.01, minimum prevalence 0.20, and no
standardization. CRS and TCS are effect-coded as −0.5 and +0.5, with their
product representing the interaction. BH correction is applied separately
across tested ASVs for each factorial effect (95 ASVs per effect in the
original analysis). MaAsLin2's original q-values are also retained for
comparison. The reported ASV-specific q-values are taken from the
effect-specific correction. Taxonomic display labels, including the
archived supplementary BLASTn annotations for ASV2 and ASV16, are applied
after hypothesis testing and do not alter the count table or the correction
family.

The main figure files (PNG/PDF) are:

- `alpha_diversity_CRS_TCS/alpha_diversity_shannon_chao1.*`
- `beta_diversity_CRS_TCS/nmds_bray_curtis_CRS_TCS.*`
- `Maaslin2_factorial/TCS_main_effect_forestplot_q005.*`
- `TCS_ASV_relative_abundance/TCS_ASVs_relative_abundance_combined.*`

Script 03 runs MaAsLin2 from the archived counts by default. Script 04 uses
the results and plot-data table produced by script 03; it does not perform
another abundance hypothesis test.

## Association with ex vivo TCS formation

After adding the original conversion measurements, run:

```sh
Rscript 05_ASV_TCS_formation_associations.R
```

This reproduces the study's MaAsLin2 model relating ASV abundance to TCS
formation after 10 min of incubation, adjusted for CRS and TCS exposure.
BH adjustment is performed across the Conversion coefficients.
Full results, additional descriptive analyses and plots are saved in
`Maaslin2_Conversion_32/`. Exploratory outputs are not independent
confirmatory tests.

## Sequencing-depth sensitivity analyses

These scripts preserve the original resampling and analysis settings.
Run after script 03, from `02_Microbiome_analysis/` (not from the
`sensitivity/` subdirectory):

```sh
Rscript sensitivity/01_generate_subsamples.R
Rscript sensitivity/02_alpha_diversity_sensitivity.R
Rscript sensitivity/03_beta_diversity_sensitivity.R
Rscript sensitivity/04_MaAsLin2_sensitivity.R
Rscript sensitivity/05_rarefaction_curves.R
Rscript sensitivity/06_statistical_audit.R
```

The original sensitivity procedures use 100 random subsampling iterations
at 2,000 and 3,000 reads per sample. The original random seeds and statistical
methods are retained. These analyses include alternatives to the primary
beta-diversity distance calculation and term order, and comparisons using
fixed and re-filtered ASV sets in the MaAsLin2 sensitivity analysis.
The latter requires the original-model feature files generated by script 03.
These analyses can take substantial time.

Outputs are stored under `Revision_Microbiome_QC/`. The last script
checks agreement with the full-depth factorial analysis and assembles
the statistical audit. It is a verification step, not an additional
independent hypothesis test.

Optional: after adding the sequencing QC report and completing the above
scripts, assemble the supplementary microbiome data tables:

```sh
Rscript sensitivity/07_supplementary_tables.R
```

This generates CSV files under `Supplementary_Tables/`; file names reflect
the internal table numbering and need not match the final manuscript
supplementary table numbers.

## Reproducibility and scope

The public scripts retain the original statistical models, filtering,
correction procedures, sample IDs, stochastic settings and relevant
figure-generation code. Local absolute paths were replaced by relative
paths, reuse of precomputed factorial results is disabled by default,
and redundant factorial plots and Excel packaging were omitted.
The separate additive MaAsLin2 model without an interaction is not the
final factorial analysis and is not included here.

Derived output directories are excluded from Git. The original ASV-level
inputs and the original experimental measurements should be archived,
rather than relying on plots or model output alone. This folder covers the
microbiome analyses; the other outcomes of the experiment require their
own statistical scripts and data.
