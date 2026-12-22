# Statistical analysis

This directory contains streamlined R code documenting the statistical analyses
of non-microbiome outcomes in the mouse CRS × dietary triclosan (TCS) study.
The code retains the analytical models and multiple-testing procedures used in
the revised manuscript. Plotting, manuscript-table formatting, intermediate
working files, and obsolete analyses have been omitted. Microbiome preprocessing
and analysis are documented separately in the repository.

## Scripts

| Script | Analysis |
| --- | --- |
| 01_body_weight.R | Longitudinal linear mixed-effects models; estimated marginal means and planned contrasts; group-specific residual-variance sensitivity analysis |
| 02_factorial_ANOVA.R | Food intake, estimated TCS intake, liver weight, colon length, intestinal permeability, colonic qPCR, SCFAs, tryptophan-related metabolites, and ex vivo TCS formation |
| 03_PAS_analysis.R | Binary logistic regression, Firth regression, and exact stratified Cochran–Mantel–Haenszel tests |
| 04_TCS_concentrations.R | Welch's t-tests for TCS and TCS-G concentrations, BH correction across ten comparisons |
| 05_correlation_analysis.R | Spearman correlation and standardized regressions with HC3 covariance estimates; family-wise and global BH correction |

`00_common.R` provides shared input and statistical helper functions.

## Running the scripts

R version used in the study: 4.5.1. Required packages:
`dplyr`, `tidyr`, `emmeans`, `lmerTest`, `lme4`, `nlme`, `car`,
`sandwich`, `lmtest`, and `logistf`.

Experimental measurement files are **not included in this directory**.
To run a script, supply the corresponding original study CSV files (protocol for
access is stated in the manuscript's Data Availability Statement). Place these
in a local `CSV/` directory or specify their location with `TCS_DATA_DIR`.
Files and required columns:

| Input | Required columns |
| --- | --- |
| BW.csv | No, Group, Week, BW |
| Chow.csv | No, Group, Week, Chow |
| Sac.csv | No, Group, Liver, Colon_length |
| FITC.csv | Group, Data (No if available) |
| Colon_qPCR.csv | No, Group, Targets, Data |
| SCFA.csv | No, Group, SCFA, Data |
| Indole.csv | No, Group, Indole, Data |
| Conversion.csv | No, Group, Time, Heat, TCS-G, Data_TCS, Data_TCS-G |
| PAS.csv | No, Group, Score |
| TCS.csv | No, Group, Tissue, Compound, Data |

`No` identifies individual mice. Group labels are Non_Control, Non_TCS,
CRS_Control, and CRS_TCS (hyphen-separated forms are also accepted).
Measurements should retain the original units and values. In particular, BW is
in g, Chow in g per 7-day interval (weeks 3–6), and conversion concentrations are
in µM. Week 2 BW is measured before initiation of dietary TCS exposure.
The original Conversion.csv may have the No and Group headers interchanged; the
script recognizes and corrects that layout.

Run from this directory, for example:

```sh
Rscript 01_body_weight.R
Rscript 02_factorial_ANOVA.R
Rscript 03_PAS_analysis.R
Rscript 04_TCS_concentrations.R
Rscript 05_correlation_analysis.R
```

The scripts write numerical results and session information to `results/` by
default. Both the local inputs and generated results are excluded by
`.gitignore`. The scripts use original study measurements, not simulated data.

## Analysis conventions

- Week is categorical and mouse is a random intercept. Absolute body weights
  in weeks 2–6 are analyzed by a homoscedastic REML mixed model with
  Satterthwaite degrees of freedom. A group-specific residual variance REML
  model is used for sensitivity analysis; ML fits are compared by likelihood
  ratio. The four week-specific contrasts are corrected jointly across 20
  comparisons, with unadjusted 95% CIs. Relative body weights and alternative
  observation windows are also analyzed.
- Factorial ANOVA uses sum-to-zero contrasts and Type III tests. Colonic qPCR
  is analyzed on the log2 scale. Conventional raw-scale ANOVA is the primary
  metabolite analysis; log2 and HC3 models are sensitivity analyses. BH
  adjustment is performed separately for each outcome family and each effect
  under each model. The total SCFA composite is separate from the six-analyte
  family. Holm correction across the selected metabolites' simple effects is
  applied jointly. Metabolite and conversion estimates have unadjusted 95% CIs.
- PAS score 2 is the event and score 3 the reference; centered factor coding is
  used. Ex vivo TCS formation inference is limited to active cecal extracts
  incubated with TCS-G for 10 min.
- TCS and TCS-G are compared between TCS-exposed groups; mean differences are
  CRS-TCS minus Non-TCS.
- The exploratory associations comprise 28 models in five families. Analyses
  using intestinal TCS/TCS-G are restricted to TCS-exposed mice and adjusted
  for CRS; all-mouse conversion–metabolite models adjust for CRS, TCS, and
  their interaction. BH correction is applied to HC3 p-values within each
  family and across all 28 analyses.

The scripts have been consolidated from the original working code for
distribution. Exact numerical agreement with the archived study outputs should
be verified using the original data and software environment before release.
