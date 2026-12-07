# Grouped-likelihood finite mixtures for heaped age at cancer diagnosis

R code accompanying the paper

> Riyas M, Joby K Jose, Aswathy, Saina Sunilkumar, Satheesan B. *Finite mixtures of lognormal, gamma and Weibull distributions for heaped age at cancer diagnosis: a grouped-likelihood EM approach with application to a population-based cancer registry in India.* (submitted)

The code fits finite mixtures of lognormal (L), gamma (G) and Weibull (W) components to age at diagnosis recorded in completed years and heaped on ages ending in 0 and 5. The likelihood uses bins centred on the heaped ages, and it is maximised by an EM algorithm for grouped data followed by a quasi-Newton step. The repository reproduces every analysis, table and figure in the paper.

## Data

`age_counts.csv` gives the number of cases at each recorded age (columns `age`, `n`; age 98 means 98 years and above) for 17,548 cancer cases diagnosed in 2015–2018 among residents of Kannur district, Kerala, India, registered by the Malabar Population-Based Cancer Registry. The grouped likelihood depends on the data only through bin counts, so these counts are sufficient to reproduce all results. Individual-level registry records are not included. Requests for them may be directed to the Department of Cancer Registry and Epidemiology, Malabar Cancer Centre (PGIOSR), Thalassery, India.

## Files

| File | Purpose | Reproduces |
|---|---|---|
| `grouped_EM.R` | EM algorithm, model search over all 34 L/G/W mixtures with up to four components, standard errors (observed information and delta method), admissibility checks, shifted-bin stability, residuals, parametric bootstrap | Tables 2–3; Supporting Information Tables S6–S14 |
| `simulation_study.R` | Simulation study (ADEMP): density likelihood, one-year bins and grouped bins under three heaping levels and three sample sizes, 500 replications each | Table 4; Tables S17–S21 |
| `supplementary_analyses.R` | Whipple's index and digit preference; divergence of the density likelihood; alternative families for the main component; sensitivity of model selection to the admissibility thresholds | Section 2 heaping summaries; Section 4.1; Tables S5, S15, S16 |
| `figures.R` | Figures 1–3 (base R graphics) | Figures 1–3 |
| `age_counts.csv` | Single-year age counts (input) | Table S1 |

## How to run

Requirements: R (tested with R 4.5.3). Only base R and the base package `parallel` are needed; the package `readxl` is required only if `grouped_EM.R` is pointed to an Excel file of individual ages.

Run the scripts from this folder, in this order:

```r
# 1. Model search and inference; run three times, changing the setting at the top
#    of the script: BIN_SCHEME <- "mixed" (main analysis), "shifted", "single".
source("grouped_EM.R")          # writes EM_results_<scheme>/

# 2. Simulation study (uses all available cores but one)
source("simulation_study.R")    # writes simulation_results/

# 3. Remaining analyses (step 4 of this script needs EM_results_mixed/)
source("supplementary_analyses.R")   # writes supplementary_results/

# 4. Figures (need EM_results_mixed/ and simulation_results/)
source("figures.R")             # writes figures/
```

Useful settings at the top of `grouped_EM.R`: `MODELS` (for example `c("GW", "WW")` to fit selected models only; `NULL` fits all 34), `N_STARTS` (random starts per model; 20 in the paper, 50 for the stability check of G+W), `N_BOOT` (bootstrap replicates; 500 in the paper, `0` to skip).

Approximate running times on a standard laptop: a single two-component model takes seconds; the full model search with 500 bootstrap replicates takes tens of minutes per bin scheme. The simulation study takes about 9 seconds per replicate on one core (4,500 replicates in all), roughly 1.5–2 hours with 8 cores.

## Output files

`grouped_EM.R` writes, for each bin scheme:

- `model_search.csv`: all models, with log-likelihood, AIC, BIC, the number of starts reaching the maximum, the smallest weight and standard deviation, Hessian check, shifted-bin stability and admissibility;
- `estimates_<model>.csv`: estimates with information-based and bootstrap 95% intervals for the selected model, and for the lowest-BIC model if it differs;
- `residuals_<model>.csv`: observed and expected counts and Pearson residuals by bin.

## Notes

- Model labels list the component families, ordered L, G, W; for example, `GW` is a gamma + Weibull mixture.
- The figures in the paper were drawn with matplotlib; `figures.R` draws the same content with base R graphics, so the styling differs slightly.
- Bootstrap intervals and simulation results depend on random numbers. Seeds are set in the scripts, but results may differ in the last digits across R versions.

## Citation

If you use this code, please cite the paper above. \[Add the DOI after publication.\]

## Licence

MIT; see `LICENSE`.
