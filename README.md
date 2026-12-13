# Circulating Cardiac Troponin T and Troponin I and Mortality Risk in Chronic Kidney Disease: An Updated Systematic Review and Dose-Response Meta-Analysis

This repository contains the verified extracted datasets and analytical scripts in R and Stata supporting the statistical analyses for the manuscript *"Circulating Cardiac Troponin T and Troponin I and Mortality Risk in Chronic Kidney Disease: An Updated Systematic Review and Dose-Response Meta-Analysis"*.

## Authors & Contact

- **Authors:** Negin Sane (`N.sane78@yahoo.com`), Maziar Afshar (`maziar.afshar@yahoo.com`), Yousef Moradi, PhD (`yousefmoradi211@yahoo.com`)
- **Affiliation:** Health Metrics and Evaluation Research Center, Research Institute for Health Development, Kurdistan University of Medical Sciences, Sanandaj, Iran
- **Code Author:** Maziar Afshar (`maziar.afshar@yahoo.com`)
- **Corresponding Author:** Yousef Moradi, PhD (`yousefmoradi211@yahoo.com`)

## Repository Structure

```text
.
├── code/
│   ├── 01_run_all_analyses.R                   # Main R pipeline (pairwise, dose-response, moderators, GRADE)
│   ├── 02_run_stata_high_low.do                # Stata 19 high-vs-low REML models, LOO, Egger test, and plots
│   └── 03_liem_ckd_reconstruction_reference.R  # CKD-only pooling and KM IPD reconstruction check (Liem 2018)
└── data/
    ├── master_study_audit.csv                  # Study-level characteristics and covariates (24 studies, N = 15,876)
    ├── verified_high_low.csv                   # High-vs-low categorical hazard ratios (36 rows)
    ├── verified_dose_response.csv              # Category-level dose-response dataset (105 rows)
    ├── liem_ckd_fig3c_pooled.csv               # CKD stratum hazard ratios digitized from Liem 2018 Fig. 3C
    ├── liem_ckd_ipd_results.csv                # Stratified 4-tier Cox results from reconstructed IPD (N = 868)
    └── stata_hl/
        ├── hl_all_t.csv                        # cTnT all-cause mortality primary input
        ├── hl_cv_t.csv                         # cTnT cardiovascular mortality primary input
        ├── hl_all_i.csv                        # cTnI all-cause mortality primary input
        └── hl_cv_i.csv                         # cTnI cardiovascular mortality primary input
```

## Software Requirements

- **R** (`>= 4.3`, tested on R `4.6.2`) with packages: `dplyr`, `metafor`, `meta`, `dosresmeta`, `rms`, `mixmeta`
- **Stata** (`Stata 19` / `StataNow 19`) using built-in `meta` commands (`meta set`, `meta summarize`, `meta bias`, `meta funnelplot`, `meta forestplot`)

## Reproducing the Analyses

Run all commands from the root directory of this repository. Scripts create `outputs/` and `outputs/stata_plots/` automatically.

### 1. R Dose-Response, Subgroup, Meta-Regression, and GRADE Pipeline

```bash
Rscript code/03_liem_ckd_reconstruction_reference.R
Rscript code/01_run_all_analyses.R
```

### 2. Stata High-vs-Low REML Meta-Analyses, Leave-One-Out, and Publication Bias

From the repository root in Stata (batch or interactive):

```stata
do code/02_run_stata_high_low.do
```

## Generated Outputs

Running the scripts writes the following tables, logs, and figures to `outputs/`:

- `outputs/pairwise_primary_and_sensitivity.csv` — Primary REML pooled HRs, 95% CIs, 95% prediction intervals, heterogeneity, Egger tests, and leave-one-out bounds
- `outputs/pairwise_subgroups.csv` and `outputs/pairwise_metaregression.csv` — Categorical subgroup and meta-regression results
- `outputs/dose_response_model_fit_ML_REML.csv` and `outputs/dose_response_predictions.csv` — Linear, quadratic, and 3-knot restricted cubic spline model fits (`ML` and `REML`) and predicted hazard ratios
- `outputs/dose_response_sensitivities.csv` — Reference-concentration, adjusted-only, covariance, knot-placement, and upper-reference-limit (`URL`) normalized sensitivity analyses
- `outputs/dose_response_2stage_moderators.csv` and `outputs/metareg_influence_check.txt` — Two-stage moderator analyses with Benjamini-Hochberg FDR adjustment and influence checks
- `outputs/dual_biomarker_head_to_head.csv` — Direct head-to-head cTnT vs. cTnI comparison across matched cohorts
- `outputs/grade_summary.csv` — Prognostic GRADE certainty assessment summary
- `outputs/stata_high_low_log.txt` and `outputs/stata_plots/*.png` — Complete Stata REML log, forest plots, leave-one-out plots, and funnel plot
