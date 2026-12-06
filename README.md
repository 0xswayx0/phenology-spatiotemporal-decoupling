# Restoring Phenological Curves Along Latitudinal and Meteorological Gradients from Seasonally Gapped Monitoring Data

Companion R workflow and data repository for the *Methods in Ecology and Evolution* (*Workflow article*) submission:

> **Restoring phenological curves along latitudinal and meteorological gradients from seasonally gapped monitoring data**

---

## Overview

Ecological monitoring networks frequently suspend sampling during winter or outside core field seasons, creating multi-month observation gaps that can destabilize cyclic spline estimation and bias comparisons of phenology across space and climate. This repository provides a reproducible four-module workflow in R (`mgcv`) alongside a factorial Monte Carlo simulation benchmark:

1. **Module 1 — Pre-processing and gap diagnostics:** Enforces minimum annual catch thresholds ($N_{l,y} \ge N_{\min}$), clamps leap-year day-of-year coordinates to a 365-day cycle, and separates species-level systematic seasonal gaps ($\mathcal{D}_{\text{gap}}^{\text{spec}}$, $<5\%$ active network coverage) from local residual gaps.
2. **Module 2 — Two-stage seasonal gap regularization:** Estimates a 365-day baseline activity template from continuous year-round reference series (Stage 2a) and regularizes unmonitored seasonal windows in focal site-years using down-weighted ($w_j = 0.5$) continuous Tweedie expected priors scaled via closed-form Poisson quasi-MLE and $M_{\text{imp}} = 50$ log-link Gaussian posterior draws (Stage 2b).
3. **Module 3 — Station-grid meteorological standardization:** Standardizes candidate daily thermal predictors (`T_roll30`, `GDD5_roll60`, and `GDD5_YTD`) within each calendar day across a balanced weather-station $\times$ year grid to decouple dynamic meteorological anomalies from cyclic day of year.
4. **Module 4 — Spatiotemporal GAMM decomposition and empirical calibration:** Fits cyclic Tweedie functional ANOVA Generalized Additive Mixed Models (`mgcv::bam`), calibrates dispersion ($\hat{\phi}_{\text{emp}}$), effective degrees of freedom ($\text{EDF}_{\text{emp}}$), and $\text{AIC}_{\text{emp}}$ strictly on empirical observations ($w_j = 1.0$), and extracts normalized 365-day phenological probability density curves within the 2D joint empirical covariate hull.

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `01_Simulation_Benchmark.R` | Unified Monte Carlo simulation benchmark and plotting script ($3 \times 3 \times 3 \times 4$ factorial design across unimodal, bimodal, and winter-active curve types; 60 d, 140 d, and 180 d winter gaps; three single-reference positions; and four GAMM strategies). Exports `Table_S2_Simulation_Summary.csv` and `Figure_2_Simulation_Benchmark.png` / `.pdf`. |
| `02_Empirical_Case_Study.R` | End-to-end empirical workflow for three UK Environmental Change Network (ECN) carabid beetle species (*Pterostichus madidus*, *Notiophilus biguttatus*, and *Calathus micropterus*), including sensitivity analyses ($N_{\min} \in \{3, 5, 10\}$, $\gamma = 1.0$ vs. $1.4$, $\text{AR}(1)$ correlation, and nested `Site + SubSite` random intercepts) and May–October sampling-window exposure estimates. |
| `Simulation_Benchmark_Data.RData` | Pre-computed Monte Carlo benchmark outputs ($R = 30$ network realizations per factorial cell) for rapid reproduction of Table S2 and Figure 2. |
| `Phenology_Pipeline_Data.RData` | Compiled empirical pitfall-trap records (UK ECN and Biological Station Wijster year-round reference runs) and standardized daily meteorological predictors for the three case-study species. |
| `.gitignore` | Excludes temporary R session artifacts (`.Rhistory`, `Rplots.pdf`, `.Rproj.user/`). |

---

## Requirements

- **R** $\ge$ 4.2.0 (tested under R 4.6.2)
- CRAN packages:

```r
install.packages(c(
  "dplyr",
  "tidyr",
  "lubridate",
  "ggplot2",
  "mgcv",
  "patchwork",
  "DHARMa"
))
```

---

## Reproducing the Analyses

Both scripts resolve their file directory automatically when called via `Rscript` or `source()`, so no manual working-directory edits are needed.

### 1. Monte Carlo Simulation Benchmark (Section 3, Table S2, Figure 2)

```bash
Rscript 01_Simulation_Benchmark.R
```

- By default, `RUN_SIMULATION <- FALSE` loads `Simulation_Benchmark_Data.RData` and generates `Table_S2_Simulation_Summary.csv` and `Figure_2_Simulation_Benchmark.png` / `.pdf` within seconds.
- Set `RUN_SIMULATION <- TRUE` inside `01_Simulation_Benchmark.R` to re-run all $R = 30$ Monte Carlo network realizations across the full factorial design from scratch.

### 2. UK ECN Carabid Case Study (Section 4, Figures 3–5 & S3, Tables S3–S4)

```bash
Rscript 02_Empirical_Case_Study.R
```

Running `02_Empirical_Case_Study.R` produces:
- **Main and supplementary figures:** `Figure_3_Pterostichus_madidus_Pipeline.png`/`.pdf`, `Figure_4_Notiophilus_biguttatus_Transfer.png`/`.pdf`, `Figure_5_Combined_Plasticity.png`/`.pdf`, `Figure_S3_Covariate_Hull.png`/`.pdf`, and `Diagnostics_<Species>.png`.
- **Summary tables:** `Table_S3_Model_Selection_Summary.csv`, `Table_S4_Model_Validation_Diagnostics.csv`, and `Table_Seasonal_Window_Exposure.csv`.
- **Model objects:** `Champion_GAMM_<Species>.rds` and `Empirical_Plasticity_Curves.RData`.

---

## Data Sources

- **UK Environmental Change Network (ECN) ground beetle data (1992–2015):** Rennie, S., Adamson, J., Anderson, R., Andrews, C., Bater, J., Bayfield, N. et al. (2017). *UK Environmental Change Network (ECN) carabid beetle data: 1992–2015*. NERC Environmental Information Data Centre. https://doi.org/10.5285/8385f864-dd41-410f-b248-028f923cb281
- **Biological Station Wijster continuous year-round reference baseline (*Notiophilus biguttatus*):** Gerrits, G. M., Vermeulen, R., & van Klink, R. (2025). Sample event data on ground beetles (Coleoptera, Carabidae) collected by Biological Station Wijster (BSW) in the years 1959, 1961, 1963, 1965 and 1966. *Biodiversity Data Journal*, 13, e171473. https://doi.org/10.3897/BDJ.13.e171473
- **Meteorological station records:** Met Office, UK (Crown Copyright, provided by the National Meteorological Library and Archive).

---

## AI Statement

During the preparation of this repository, Claude Sonnet 5.5 and Gemini were used to assist with R code optimization and documentation formatting. All statistical logic, code implementations, and analytical outputs were reviewed, validated, and verified by the authors, who take full responsibility for the final repository contents.
