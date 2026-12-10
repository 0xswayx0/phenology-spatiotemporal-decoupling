# Reconstructing Phenological Curves Along Spatial and Meteorological Gradients from Patchy Seasonal Sampling Data

Companion R workflow and data repository for the *Methods in Ecology and Evolution* (*Workflow article*) submission:

> **Reconstructing phenological curves along spatial and meteorological gradients from patchy seasonal sampling data**

---

## Overview

Seasonal ecological sampling programs, including aquatic plankton surveys, botanical flowering records, bird transects, bioacoustic or eDNA series, and invertebrate sampling, often suspend fieldwork during adverse seasons, creating multi-month observation gaps that can destabilize cyclic spline estimation and bias comparisons of phenology across space and climate. This repository provides a reproducible four-module workflow in R (`mgcv`) applicable to discrete counts or continuous non-negative responses ($Y_j \ge 0$), alongside a factorial Monte Carlo simulation benchmark:

1. **Module 1: Pre-processing and gap diagnostics (Section 2.1):** Clamps leap-year day-of-year coordinates to a uniform 365-day cycle, enforces scale-aware sample-sufficiency thresholds ($Y_{l,a} \ge Y_{\min}$ for counts or $n_{\text{pos},l,a} \ge k_{\min}$ positive sampling events for continuous metrics), includes sampling effort directly as a logarithmic offset $\ln(\text{Effort}_j)$, and separates observation-series systematic seasonal gaps ($\mathcal{D}_{\text{gap}}^{\text{obs}}$, $< \tau_{\text{cov}}$ active coverage) from local residual gaps ($G_{\text{res},l,a}$).
2. **Module 2: Two-stage seasonal gap regularization (Section 2.2):** Estimates a 365-day baseline simplex template $p_{\text{base},d}$ from continuous year-round reference series with optional continuous soft-thresholding at a customizable zero-threshold $\tau_{0} \ge 0$ (Stage 2a), and regularizes unsampled seasonal intervals inside $\mathcal{D}_{\text{gap}}^{\text{obs}}$ for each focal location-year $(l, a)$ (omitting any intervals where empirical observations already exist) using down-weighted ($w_j = 0.5$) continuous Tweedie priors scaled via the closed-form mean-matching / quasi-likelihood ratio ($\hat{\kappa}_{l,a}$) across $M_{\text{imp}} = 50$ log-link Gaussian posterior draws (Stage 2b).
3. **Module 3: Station-grid meteorological standardization (Section 2.3):** Standardizes causally aligned trailing meteorological predictors (`T_roll30`, `GDD5_roll60`, and `GDD5_YTD`) per calendar day across a balanced weather-station $\times$ year grid with seasonal dispersion floor $\sigma_{\min}$ to remove seasonal day-of-year concurvity while preserving physical spatial isotherms ($W_d^* = 0$).
4. **Module 4: Spatiotemporal GAMM decomposition and empirical calibration (Sections 2.4–2.5):** Fits cyclic Tweedie functional ANOVA Generalized Additive Mixed Models (`mgcv::bam`), calibrates dispersion ($\hat{\phi}_{\text{emp}}$), effective degrees of freedom ($\text{EDF}_{\text{emp}}$), and $\text{AIC}_{\text{emp}}$ strictly on empirical observations ($w_j = 1.0$), and projects calibrated posterior draws ($\hat{\mathbf{V}}_c^{\text{cal}}$) onto the 365-day unit simplex inside the 2D joint empirical convex hull $H_{2D}(\text{Space}, W^*)$.

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `01_Simulation_Benchmark.R` | Unified Monte Carlo simulation benchmark and plotting script (Section 3.1; $3 \times 3 \times 3 \times 4$ factorial design across unimodal, bimodal, and winter-active curve types; 60 d, 140 d, and 180 d winter gaps; three single-reference positions; and four GAMM strategies). Exports `Table_S2_Simulation_Summary.csv` and `Figure_2_Simulation_Benchmark.png` / `.pdf`. |
| `02_Empirical_Case_Study.R` | End-to-end worked empirical illustration across three contrasting data-availability regimes (Section 3.2 & Appendix S5: Regime 1 internal year-round reference, *Pterostichus madidus*; Regime 2 external baseline transfer, *Notiophilus biguttatus*; Regime 3 single-tensor spatial simplification, *Calathus micropterus*), including sensitivity checks ($Y_{\min} \in \{3, 5, 10\}$, $\gamma = 1.0$ vs. $1.4$, $\text{AR}(1)$ correlation, and nested `Site + SubSite` random intercepts) and May–October fixed-window sampling exposure estimates. |
| `Simulation_Benchmark_Data.RData` | Pre-computed Monte Carlo benchmark outputs ($R = 30$ network realizations per factorial cell) for rapid reproduction of Table S2 and Figure 2. |
| `Phenology_Pipeline_Data.RData` | Compiled empirical seasonal sampling records (UK ECN and Biological Station Wijster year-round reference series) and standardized daily meteorological predictors for the three worked data regimes. |
| `LICENSE` | MIT License for the R workflow scripts, together with third-party licensing and attribution notes for the bundled empirical datasets. |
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

### 1. Monte Carlo Simulation Benchmark (Section 3.1, Table S2, Figure 2)

```bash
Rscript 01_Simulation_Benchmark.R
```

- By default, `RUN_SIMULATION <- FALSE` loads `Simulation_Benchmark_Data.RData` and generates `Table_S2_Simulation_Summary.csv` and `Figure_2_Simulation_Benchmark.png` / `.pdf` within seconds.
- Set `RUN_SIMULATION <- TRUE` inside `01_Simulation_Benchmark.R` to re-run all $R = 30$ Monte Carlo network realizations across the full factorial design from scratch.

### 2. Worked Empirical Illustration Across Contrasting Data Regimes (Section 3.2, Figures 3–4, Appendices S1–S5)

```bash
Rscript 02_Empirical_Case_Study.R
```

Running `02_Empirical_Case_Study.R` produces:
- **Main and supplementary figures:** `Figure_3_Pterostichus_madidus_Regularization.png`/`.pdf` (Figure 3), `Figure_4_Combined_Plasticity.png`/`.pdf` (Figure 4), `Figure_S3_Covariate_Hull.png`/`.pdf` (Figure S3), `Figure_S4_Notiophilus_biguttatus_Transfer.png`/`.pdf` (Figure S4), and `Diagnostics_<Species>.png`.
- **Summary tables:** `Table_S3_Model_Selection_Summary.csv`, `Table_S4_Model_Validation_Diagnostics.csv`, and `Table_Seasonal_Window_Exposure.csv`.
- **Model objects:** `Champion_GAMM_<Species>.rds` and `Empirical_Plasticity_Curves.RData`.

To customize the Stage 2a zero-threshold $\tau_{0}$ for other taxa or data types in `run_phenology_workflow()`, set `tau_mode` to `"quantile"` (e.g., `tau_val = 0.02` for the 2nd response-weighted percentile used in Appendix S5), `"fixed"` (e.g., `tau_val = 2e-5` for a fixed unit-effort rate cutoff), or `"none"` ($\tau_{0} = 0$, retaining un-truncated positive predictions across all 365 days).

---

## Data Sources

- **UK Environmental Change Network (ECN) seasonal sampling series (1992–2015):** Rennie, S., Adamson, J., Anderson, R., Andrews, C., Bater, J., Bayfield, N. et al. (2017). *UK Environmental Change Network (ECN) carabid beetle data: 1992–2015*. NERC Environmental Information Data Centre. https://doi.org/10.5285/8385f864-dd41-410f-b248-028f923cb281
- **Biological Station Wijster continuous year-round reference baseline (Regime 2, *Notiophilus biguttatus*):** Gerrits, G. M., Vermeulen, R., & van Klink, R. (2025). Sample event data on ground beetles (Coleoptera, Carabidae) collected by Biological Station Wijster (BSW) in the years 1959, 1961, 1963, 1965 and 1966. *Biodiversity Data Journal*, 13, e171473. https://doi.org/10.3897/BDJ.13.e171473
- **Meteorological station records:** Met Office, UK (Crown Copyright, provided by the National Meteorological Library and Archive).

---

## AI Statement

During the preparation of this repository, Claude Sonnet 5.5 and Gemini 4 were used to assist with R code optimization and documentation formatting. All statistical logic, code implementations, and analytical outputs were reviewed, validated, and verified by the authors, who take full responsibility for the final repository contents.
