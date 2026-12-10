# R21/Matrix-M malaria vaccine in Ghana: cost-effectiveness and budget impact model

This repository contains the R code, model inputs and results for:

> Nyame MM, Banahene D, Sweeney S, Dye-Braumuller KC, Yunusa I. Cost-effectiveness and budget impact of adding the R21/Matrix-M malaria vaccine to current malaria prevention for young children in Ghana: a modeling study. Manuscript submitted for publication.

The code is archived on Zenodo: [https://doi.org/10.5281/zenodo.25019243](https://doi.org/10.5281/zenodo.25019243) (version 1.0.0).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25019243.svg)](https://doi.org/10.5281/zenodo.25019243)

## Overview

The model is a monthly cohort state-transition model with a decision tree for each clinical malaria episode. It follows 100 000 children from 5 to 60 months of age and compares three strategies, nationally and in Ghana's seasonal (north) and perennial transmission zones:

- current malaria prevention;
- current prevention plus R21/Matrix-M (doses at 6, 7, 9 and 18 months);
- current prevention plus RTS,S/AS01 (same schedule).

Outcomes are disability-adjusted life years (DALYs) averted and incremental cost-effectiveness ratios from the health system perspective, in 2025 US dollars and discounted at 3% per year. National results are the population-weighted sum of the two zones. The code also runs one-way and probabilistic sensitivity analyses (10 000 draws), scenario analyses, a vaccine price threshold and a 2026–2030 budget impact analysis for the Government of Ghana.

## Repository structure

```
.
├── code
│   ├── 01_model_functions.R                         # inputs, cohort model and helper functions
│   ├── 02_run_analysis.R                            # base case, scenarios, DSA, PSA, price threshold, budget impact
│   ├── 03_mortality_upper_bound_and_league_table.R  # mortality scenario calibrated to the MVIP trial; league table
│   ├── 04_vaccine_waning_check.R                    # model-implied efficacy against trial estimates
│   ├── 05_decision_tree_branch_outcomes.R           # expected children at each branch of the tree
│   └── 06_figures.R                                 # Figures 1-5 of the article
├── data
│   └── model_inputs.csv      # every input: base value, range, distribution, unit, price year and source
├── output                    # results as reported in the article (CSV) and figures
├── run_all.R                 # runs the scripts in order
├── CITATION.cff
└── LICENSE
```

## How to run

1. Install R (version 4.3 or later) and the `ggplot2` package. Everything else uses base R.
2. Set the working directory to the repository folder.
3. Run `Rscript run_all.R` (about 15 minutes on a laptop; most of the time is the probabilistic analysis).

The probabilistic analysis uses a fixed seed (`set.seed(20261206)`), so the results reproduce exactly. `run_all.R` writes the R session information to `output/sessionInfo.txt`.

## Inputs

All inputs come from published sources or official statistics, listed with their values and references in `data/model_inputs.csv` and in Table 1 of the article. The model uses no individual-level data. A few inputs are analyst assumptions; these are labelled `assumption` in the `status` column and are varied in the sensitivity analyses.

## Main outputs

| File | Contents |
|---|---|
| `base_case_strategies.csv`, `base_case_pairwise.csv`, `base_case_frontier.csv` | Base-case costs, outcomes and ICERs by zone |
| `scenarios.csv` | Scenario analyses |
| `dsa_tornado.csv` | One-way sensitivity analysis |
| `psa_draws.csv`, `psa_summary.csv`, `psa_ceac.csv`, `psa_prob_cost_effective.csv` | Probabilistic sensitivity analysis |
| `price_threshold.csv` | Maximum vaccine price per dose at each threshold |
| `budget_impact.csv` | Budget impact by year, 2026–2030 |
| `mvip_scenario.csv`, `league_table.csv` | Mortality upper-bound scenario and comparison with other prevention options |
| `figures/` | Figures 1–5 (TIFF, PDF and PNG) |

## Licence

The code is released under the MIT licence (see `LICENSE`). The inputs are taken from the published sources cited in `data/model_inputs.csv`.

## Contact

Ismaeel Yunusa (corresponding author), College of Pharmacy, University of South Carolina: iyunusa@mailbox.sc.edu
