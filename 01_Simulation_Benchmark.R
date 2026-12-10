# ==============================================================================
# 01_Simulation_Benchmark.R
# MONTE CARLO SIMULATION BENCHMARK: STANDARD GAMMs VS. TWO-STAGE REGULARIZATION
# ==============================================================================
# Target Journal: Methods in Ecology and Evolution (Workflow article; Section 3.1)
#
# Purpose:
#   1. Simulates multi-location, multi-year bi-weekly seasonal sampling networks
#      (L = 25 locations, A = 6 years, M = 150 location-years) across a
#      3 x 3 x 3 x 4 factorial design:
#        - 3 Phenological Curve Types: Unimodal, Bimodal, and Winter-Active
#        - 3 Single Reference Location-Year Positions: north-cold, mean, south-warm
#        - 3 Unsampled Winter Gap Durations: 60 d, 140 d, and 180 d
#        - 4 Candidate GAMM Strategies: Unanchored, Single-Stage (1 Ref),
#          Two-Stage Regularized (w = 0.5), and Hard Zero-Padding
#   2. Exports the tabular benchmark summary ("Table_S2_Simulation_Summary.csv")
#      and renders the 9-panel publication figure ("Figure_2_Simulation_Benchmark.png"
#      and "Figure_2_Simulation_Benchmark.pdf").
#   3. Toggle RUN_SIMULATION <- FALSE (default) to reproduce Table S2 and Figure 2
#      instantaneously from "Simulation_Benchmark_Data.RData", or set TRUE to
#      re-run all R = 30 Monte Carlo network realizations from scratch.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(mgcv)
  library(grid)
  library(patchwork)
})

# Resolve repository directory automatically without hardcoded local paths
resolve_repo_dir <- function(target_file = "Simulation_Benchmark_Data.RData") {
  if (file.exists(target_file)) return(invisible(getwd()))
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    cand <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE))
    if (dir.exists(cand)) {
      setwd(cand)
      return(invisible(cand))
    }
  }
  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile)) {
      cand <- dirname(normalizePath(ofile, mustWork = FALSE))
      if (dir.exists(cand)) {
        setwd(cand)
        return(invisible(cand))
      }
    }
  }
  invisible(getwd())
}
resolve_repo_dir()

# Toggle TRUE to re-run all Monte Carlo GAMM simulations from scratch;
# Toggle FALSE to load existing Simulation_Benchmark_Data.RData (and automatically
# backfill any missing factorial combinations if needed) before plotting.
RUN_SIMULATION <- FALSE
N_REPS         <- 30

# ------------------------------------------------------------------------------
# 1. PHENOLOGY ARCHETYPE DEFINITIONS & DATA-GENERATING PROCESS
# ------------------------------------------------------------------------------
# lat_u in [0, 1]: 0 = Max Lat (North, 57N), 1 = Min Lat (South, 51N)
# w_star: standardized daily thermal anomaly
eval_archetype <- function(doy, lat_u, w_star = 0, archetype = "Arch1_Unimodal") {
  if (archetype == "Arch1_Unimodal") {
    # Archetype 1: Strictly unimodal late-summer breeder matching P. madidus
    mu_peak  <- 216 + 6 * lat_u - 10 * w_star
    sd_left  <- 34 + 3 * lat_u
    sd_right <- 38 + 6 * lat_u - 6 * w_star
    sd_use   <- ifelse(doy <= mu_peak, sd_left, pmax(22, sd_right))
    base_curve <- exp(-0.5 * ((doy - mu_peak) / sd_use)^2) *
                  exp(-0.65 * pmax(0, w_star) * exp(-0.5 * ((doy - 270) / 22)^2) +
                       0.30 * pmax(0, -w_star) * exp(-0.5 * ((doy - 270) / 25)^2))
    gate_s <- ifelse(doy <= 60, 0, ifelse(doy < 80, 0.5 * (1 - cos(pi * (doy - 60) / 20)), 1))
    gate_a <- ifelse(doy >= 325, 0, ifelse(doy > 302, 0.5 * (1 - cos(pi * (325 - doy) / 23)), 1))
    val <- base_curve * gate_s * gate_a

  } else if (archetype == "Arch2_Bimodal") {
    # Archetype 2: Facultatively bimodal spring-autumn breeder matching N. biguttatus
    g <- lat_u
    mu1 <- 120 - 12 * g - 8 * w_star
    mu2 <- 260 + 12 * g + 7 * w_star
    sd1 <- 24 + 2 * g
    sd2 <- 24 + 2 * g
    w_aut <- 0.35 + 0.35 * g * plogis(1.1 * (w_star + 0.2))
    p_space <- (1 - w_aut) * dnorm(doy, mean = mu1, sd = sd1) +
               w_aut       * dnorm(doy, mean = mu2, sd = sd2)
    eta_w <-  0.55 * w_star * exp(-0.5 * ((doy - 95) / 22)^2) -
              0.85 * pmax(0, w_star) * exp(-0.5 * ((doy - 190) / 20)^2) +
              0.60 * w_star * exp(-0.5 * ((doy - 275) / 22)^2)
    gate_s <- ifelse(doy <= 58, 0, ifelse(doy < 74, 0.5 * (1 - cos(pi * (doy - 58) / 16)), 1))
    gate_a <- ifelse(doy >= 310, 0, ifelse(doy > 292, 0.5 * (1 - cos(pi * (310 - doy) / 18)), 1))
    val <- p_space * exp(eta_w) * gate_s * gate_a

  } else if (archetype == "Arch3_WinterActive") {
    # Archetype 3: Winter-persistent species (~20% of annual activity inside winter)
    mu_main <- 165 - 14 * lat_u - 10 * w_star
    main_peak <- 0.76 * dnorm(doy, mean = mu_main, sd = 28)
    dist_win <- pmin(abs(doy - 15), 365 - abs(doy - 15))
    win_comp <- 0.24 * dnorm(dist_win, mean = 0, sd = 55)
    val <- main_peak + win_comp
  }
  pmax(0, val)
}

get_true_simplex <- function(lat_u, w_star = 0, archetype = "Arch1_Unimodal") {
  raw <- eval_archetype(1:365, lat_u = lat_u, w_star = w_star, archetype = archetype)
  raw / sum(raw)
}

calc_noa_pct <- function(p_hat, p_true) {
  50 * sum(abs(p_hat - p_true))
}

simulate_network <- function(seed_id, archetype, n_sites = 25, n_years = 6, nb_theta = 8.0) {
  set.seed(2000 + seed_id)

  lat_u   <- seq(0, 1, length.out = n_sites)
  lat_deg <- 57.0 - 6.0 * lat_u

  raw_W <- array(0, dim = c(n_sites, n_years, 365))
  yr_Effects <- seq(-1.3, 1.3, length.out = n_years) + rnorm(n_years, 0, 0.12)
  for (y in 1:n_years) {
    reg_wave <- as.numeric(arima.sim(model = list(ar = 0.96), n = 365, sd = 0.08))
    for (l in 1:n_sites) {
      loc_wave <- as.numeric(arima.sim(model = list(ar = 0.95), n = 365, sd = 0.06))
      seas_cyc <- 10 - 8 * cos(2 * pi * ((1:365) - 25) / 365)
      raw_W[l, y, ] <- seas_cyc + 1.1 * (lat_u[l] - 0.5) + yr_Effects[y] + reg_wave + loc_wave
    }
  }

  W_star <- array(0, dim = c(n_sites, n_years, 365))
  for (d in 1:365) {
    vals <- as.vector(raw_W[, , d])
    W_star[, , d] <- (raw_W[, , d] - mean(vals)) / sd(vals)
  }

  b_loc    <- rnorm(n_sites, 0, 0.45)
  b_yr     <- rnorm(n_years, 0, 0.35)
  b_loc_yr <- matrix(rnorm(n_sites * n_years, 0, 0.75), nrow = n_sites, ncol = n_years)

  mean_W_sy <- apply(W_star, c(1, 2), mean)
  l_mid   <- ceiling(n_sites / 2)
  y_mid   <- which.min(abs(mean_W_sy[l_mid, ]))
  l_north <- 1
  y_cold  <- which.min(mean_W_sy[l_north, ])
  l_south <- n_sites
  y_warm  <- which.max(mean_W_sy[l_south, ])

  # Reference site-year has higher local catch density (mimicking reference station selection)
  b_loc_yr[l_mid, y_mid]    <- +1.35
  b_loc_yr[l_north, y_cold] <- +1.35
  b_loc_yr[l_south, y_warm] <- +1.35

  starts <- seq(1, 351, by = 14)
  ends   <- pmin(365, starts + 13)
  mids   <- floor((starts + ends) / 2)
  durs   <- ends - starts + 1

  rows <- list()
  for (l in 1:n_sites) {
    for (y in 1:n_years) {
      abund_mult <- 260 * exp(b_loc[l] + b_yr[y] + b_loc_yr[l, y])
      p_yr <- eval_archetype(1:365, lat_u[l], W_star[l, y, ], archetype)
      p_yr <- p_yr / sum(p_yr)
      mu_vec <- sapply(seq_along(starts), function(k) {
        d_seq <- starts[k]:ends[k]
        sum(p_yr[d_seq]) * abund_mult
      })
      n_catch <- rnbinom(length(starts), size = nb_theta, mu = pmax(1e-8, mu_vec))
      rows[[length(rows) + 1]] <- data.frame(
        SiteIdx   = l,
        SubSite   = sprintf("Site_%02d", l),
        Year      = y,
        DOY       = mids,
        Effort    = durs,
        LogEffort = log(durs),
        N         = n_catch,
        Lat_u     = lat_u[l],
        Latitude  = lat_deg[l],
        W_star    = W_star[l, y, mids],
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    df_full   = bind_rows(rows),
    archetype = archetype,
    ref_sy    = list(
      Mean_Lat_Mean_W = c(SiteIdx = l_mid,   Year = y_mid),
      Max_Lat_Min_W   = c(SiteIdx = l_north, Year = y_cold),
      Min_Lat_Max_W   = c(SiteIdx = l_south, Year = y_warm)
    )
  )
}

# ------------------------------------------------------------------------------
# 2. SCENARIO EVALUATION & CURVE EXTRACTION FUNCTIONS
# ------------------------------------------------------------------------------
eval_one_scenario <- function(sim_obj, gap_width_days = 140, ref_pos = "Mean_Lat_Mean_W",
                              methods_to_run = c("Unanchored", "SingleRef_1SY", "Proposed_2Stage", "ZeroPad")) {
  half_1    <- floor(gap_width_days / 2)
  half_2    <- gap_width_days - half_1
  is_in_gap <- function(d) (d <= half_1) | (d >= (365 - half_2 + 1))

  ref_l <- sim_obj$ref_sy[[ref_pos]][["SiteIdx"]]
  ref_y <- sim_obj$ref_sy[[ref_pos]][["Year"]]

  df_sim <- sim_obj$df_full %>%
    mutate(InGap   = is_in_gap(DOY),
           IsRefSY = (SiteIdx == ref_l & Year == ref_y),
           Weight  = 1.0,
           CPUE    = N / Effort)

  valid_sy <- df_sim %>%
    filter(!InGap | IsRefSY) %>%
    group_by(SubSite, Year) %>%
    summarize(MonN = sum(N), .groups = "drop") %>%
    filter(MonN >= 10)

  df_mon_all     <- df_sim %>% filter(!InGap) %>% inner_join(valid_sy[, c("SubSite", "Year")], by = c("SubSite", "Year"))
  df_gap_all     <- df_sim %>% filter(InGap)  %>% inner_join(valid_sy[, c("SubSite", "Year")], by = c("SubSite", "Year"))
  df_ref_1sy     <- df_sim %>% filter(IsRefSY)
  df_1ref_pooled <- bind_rows(df_mon_all, df_gap_all %>% filter(IsRefSY))

  # Stage 2a: Baseline cyclic GAM on the single reference site-year
  base_gam <- gam(N ~ s(DOY, bs = "cc", k = 12) + offset(LogEffort),
                  data = df_ref_1sy, family = tw(), method = "REML",
                  gamma = 1.4, knots = list(DOY = c(0.5, 365.5)))
  p_fit <- as.numeric(exp(predict(base_gam, newdata = data.frame(DOY = 1:365, LogEffort = 0))))
  tau   <- if (any(df_ref_1sy$N > 0)) min(p_fit[unique(df_ref_1sy$DOY[df_ref_1sy$N > 0])]) else 1e-6
  p_fit[p_fit < tau] <- 0
  p_base <- if (sum(p_fit) > 0) p_fit / sum(p_fit) else rep(1/365, 365)

  # Stage 2b: Origin-OLS scaling per site-year
  kappa_df <- df_mon_all %>%
    mutate(p_d = p_base[DOY]) %>%
    group_by(SubSite, Year) %>%
    summarize(denom = sum(p_d^2),
              kappa = ifelse(denom > 1e-12, sum(CPUE * p_d) / denom, sum(N) / sum(Effort)),
              .groups = "drop")

  df_syn_prop <- df_gap_all %>%
    filter(!IsRefSY) %>%
    left_join(kappa_df, by = c("SubSite", "Year")) %>%
    mutate(N = kappa * p_base[DOY] * Effort, Weight = 0.5) %>%
    dplyr::select(names(df_mon_all))

  df_proposed <- bind_rows(df_1ref_pooled, df_syn_prop)
  df_zeropad  <- bind_rows(df_mon_all, df_gap_all %>% mutate(N = 0, Weight = 1.0))

  prep_factors <- function(d) d %>% mutate(SubSite_fac = as.factor(SubSite), Year_fac = as.factor(Year))

  datasets <- list(
    "Unanchored"      = prep_factors(df_mon_all),
    "SingleRef_1SY"   = prep_factors(df_1ref_pooled),
    "Proposed_2Stage" = prep_factors(df_proposed),
    "ZeroPad"         = prep_factors(df_zeropad)
  )
  datasets <- datasets[intersect(names(datasets), methods_to_run)]

  out_list <- list()
  for (m_name in names(datasets)) {
    df_fit  <- datasets[[m_name]]
    n_u_doy <- length(unique(df_fit$DOY))
    k_main  <- max(6, min(15, n_u_doy - 1))
    k_ti_d  <- max(4, min(12, n_u_doy - 2))

    form <- as.formula(sprintf(
      "N ~ s(DOY, bs = 'cc', k = %d) + s(Latitude, bs = 'cr', k = 3) + s(W_star, bs = 'cr', k = 4) +
           ti(DOY, Latitude, bs = c('cc', 'cr'), k = c(%d, 3)) +
           ti(DOY, W_star,   bs = c('cc', 'cr'), k = c(%d, 4)) +
           s(SubSite_fac, bs = 're') + s(Year_fac, bs = 're') + offset(LogEffort)",
      k_main, k_ti_d, k_ti_d
    ))

    mod <- suppressWarnings(tryCatch(
      bam(form, data = df_fit, weights = Weight, family = tw(),
          method = "fREML", discrete = TRUE, gamma = 1.4, knots = list(DOY = c(0.5, 365.5))),
      error = function(e) NULL
    ))
    if (is.null(mod)) next

    pred_curve <- function(lat_u_val, w_val) {
      nd <- data.frame(
        DOY = 1:365, LogEffort = 0,
        Latitude = 57.0 - 6.0 * lat_u_val,
        W_star = w_val,
        SubSite_fac = df_fit$SubSite_fac[1],
        Year_fac = df_fit$Year_fac[1]
      )
      X <- predict(mod, newdata = nd, type = "lpmatrix")
      rc <- grep("s\\(Year_fac\\)|s\\(SubSite_fac\\)", colnames(X))
      if (length(rc) > 0) X[, rc] <- 0
      eta <- pmin(50, as.numeric(X %*% coef(mod)))
      mu  <- exp(eta - max(eta))
      mu / sum(mu)
    }

    noa_iso   <- c()
    noa_extr  <- c()
    therm_err <- c()

    for (lu in c(0.05, 0.50, 0.95)) {
      p_hat_0  <- pred_curve(lu, 0.0)
      p_true_0 <- get_true_simplex(lu, 0.0, sim_obj$archetype)
      noa_iso  <- c(noa_iso, calc_noa_pct(p_hat_0, p_true_0))

      p_hat_c  <- pred_curve(lu, -1.5)
      p_true_c <- get_true_simplex(lu, -1.5, sim_obj$archetype)
      p_hat_w  <- pred_curve(lu, +1.5)
      p_true_w <- get_true_simplex(lu, +1.5, sim_obj$archetype)

      noa_extr  <- c(noa_extr, calc_noa_pct(p_hat_c, p_true_c), calc_noa_pct(p_hat_w, p_true_w))
      therm_err <- c(therm_err, 50 * sum(abs((p_hat_w - p_hat_c) - (p_true_w - p_true_c))))
    }

    out_list[[m_name]] <- data.frame(
      Archetype       = sim_obj$archetype,
      GapDays         = gap_width_days,
      RefPos          = ref_pos,
      Method          = m_name,
      NOA_Iso_Mean    = mean(noa_iso),
      NOA_ExtrW_Mean  = mean(noa_extr),
      NOA_All_Mean    = mean(c(noa_iso, noa_extr)),
      ThermalShiftErr = mean(therm_err),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(out_list)
}

extract_example_curves <- function(sim_obj, gap_width_days = 140, ref_pos = "Max_Lat_Min_W",
                                   eval_lat_u = 0.50, eval_w = +1.5) {
  half_1    <- floor(gap_width_days / 2)
  half_2    <- gap_width_days - half_1
  is_in_gap <- function(d) (d <= half_1) | (d >= (365 - half_2 + 1))

  ref_l <- sim_obj$ref_sy[[ref_pos]][["SiteIdx"]]
  ref_y <- sim_obj$ref_sy[[ref_pos]][["Year"]]

  df_sim <- sim_obj$df_full %>%
    mutate(InGap   = is_in_gap(DOY),
           IsRefSY = (SiteIdx == ref_l & Year == ref_y),
           Weight  = 1.0,
           CPUE    = N / Effort)

  valid_sy <- df_sim %>%
    filter(!InGap | IsRefSY) %>%
    group_by(SubSite, Year) %>%
    summarize(MonN = sum(N), .groups = "drop") %>%
    filter(MonN >= 10)

  df_mon_all     <- df_sim %>% filter(!InGap) %>% inner_join(valid_sy[, c("SubSite", "Year")], by = c("SubSite", "Year"))
  df_gap_all     <- df_sim %>% filter(InGap)  %>% inner_join(valid_sy[, c("SubSite", "Year")], by = c("SubSite", "Year"))
  df_ref_1sy     <- df_sim %>% filter(IsRefSY)
  df_1ref_pooled <- bind_rows(df_mon_all, df_gap_all %>% filter(IsRefSY))

  base_gam <- gam(N ~ s(DOY, bs = "cc", k = 12) + offset(LogEffort),
                  data = df_ref_1sy, family = tw(), method = "REML",
                  gamma = 1.4, knots = list(DOY = c(0.5, 365.5)))
  p_fit <- as.numeric(exp(predict(base_gam, newdata = data.frame(DOY = 1:365, LogEffort = 0))))
  tau   <- if (any(df_ref_1sy$N > 0)) min(p_fit[unique(df_ref_1sy$DOY[df_ref_1sy$N > 0])]) else 1e-6
  p_fit[p_fit < tau] <- 0
  p_base <- if (sum(p_fit) > 0) p_fit / sum(p_fit) else rep(1/365, 365)

  kappa_df <- df_mon_all %>%
    mutate(p_d = p_base[DOY]) %>%
    group_by(SubSite, Year) %>%
    summarize(denom = sum(p_d^2),
              kappa = ifelse(denom > 1e-12, sum(CPUE * p_d) / denom, sum(N) / sum(Effort)),
              .groups = "drop")

  df_syn_prop <- df_gap_all %>%
    filter(!IsRefSY) %>%
    left_join(kappa_df, by = c("SubSite", "Year")) %>%
    mutate(N = kappa * p_base[DOY] * Effort, Weight = 0.5) %>%
    dplyr::select(names(df_mon_all))

  df_proposed <- bind_rows(df_1ref_pooled, df_syn_prop)
  df_zeropad  <- bind_rows(df_mon_all, df_gap_all %>% mutate(N = 0, Weight = 1.0))

  prep_factors <- function(d) d %>% mutate(SubSite_fac = as.factor(SubSite), Year_fac = as.factor(Year))

  datasets <- list(
    "Unanchored"      = prep_factors(df_mon_all),
    "SingleRef_1SY"   = prep_factors(df_1ref_pooled),
    "Proposed_2Stage" = prep_factors(df_proposed),
    "ZeroPad"         = prep_factors(df_zeropad)
  )

  curve_rows <- list()
  curve_rows[[1]] <- data.frame(
    DOY = 1:365,
    Density = get_true_simplex(eval_lat_u, eval_w, sim_obj$archetype),
    Method = "Ground Truth",
    Archetype = sim_obj$archetype,
    stringsAsFactors = FALSE
  )

  for (m_name in names(datasets)) {
    df_fit  <- datasets[[m_name]]
    n_u_doy <- length(unique(df_fit$DOY))
    k_main  <- max(6, min(15, n_u_doy - 1))
    k_ti_d  <- max(4, min(12, n_u_doy - 2))

    form <- as.formula(sprintf(
      "N ~ s(DOY, bs = 'cc', k = %d) + s(Latitude, bs = 'cr', k = 3) + s(W_star, bs = 'cr', k = 4) +
           ti(DOY, Latitude, bs = c('cc', 'cr'), k = c(%d, 3)) +
           ti(DOY, W_star,   bs = c('cc', 'cr'), k = c(%d, 4)) +
           s(SubSite_fac, bs = 're') + s(Year_fac, bs = 're') + offset(LogEffort)",
      k_main, k_ti_d, k_ti_d
    ))

    mod <- suppressWarnings(bam(form, data = df_fit, weights = Weight, family = tw(),
                                method = "fREML", discrete = TRUE, gamma = 1.4, knots = list(DOY = c(0.5, 365.5))))
    nd <- data.frame(
      DOY = 1:365, LogEffort = 0,
      Latitude = 57.0 - 6.0 * eval_lat_u,
      W_star = eval_w,
      SubSite_fac = df_fit$SubSite_fac[1],
      Year_fac = df_fit$Year_fac[1]
    )
    X <- predict(mod, newdata = nd, type = "lpmatrix")
    rc <- grep("s\\(Year_fac\\)|s\\(SubSite_fac\\)", colnames(X))
    if (length(rc) > 0) X[, rc] <- 0
    eta <- pmin(50, as.numeric(X %*% coef(mod)))
    mu  <- exp(eta - max(eta))
    p_hat <- mu / sum(mu)

    curve_rows[[length(curve_rows) + 1]] <- data.frame(
      DOY = 1:365,
      Density = p_hat,
      Method = m_name,
      Archetype = sim_obj$archetype,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(curve_rows)
}

# ------------------------------------------------------------------------------
# 3. EXECUTE FULL 3 x 3 x 3 MONTE CARLO SIMULATION OR BACKFILL SAVED R-OBJECTS
# ------------------------------------------------------------------------------
rdata_file <- "Simulation_Benchmark_Data.RData"
archetypes    <- c("Arch1_Unimodal", "Arch2_Bimodal", "Arch3_WinterActive")
ref_positions <- c("Max_Lat_Min_W", "Mean_Lat_Mean_W", "Min_Lat_Max_W")
gap_widths    <- c(60, 140, 180)

if (RUN_SIMULATION || !file.exists(rdata_file)) {
  cat("Running full 3 x 3 x 3 Monte Carlo simulation benchmark...\n")
  res_all   <- list()
  curves_ex <- list()

  for (arch in archetypes) {
    cat("  Simulating Archetype:", arch, "\n")
    for (rep_i in 1:N_REPS) {
      sim_obj <- simulate_network(seed_id = rep_i * 10, archetype = arch)

      if (rep_i == 1) {
        rp_use <- if (arch == "Arch1_Unimodal") "Min_Lat_Max_W" else "Max_Lat_Min_W"
        c_cold <- extract_example_curves(sim_obj, gap_width_days = 140, ref_pos = rp_use,
                                         eval_lat_u = 0.05, eval_w = -1.5) %>%
          mutate(Scenario = "Cold North")
        c_warm <- extract_example_curves(sim_obj, gap_width_days = 140, ref_pos = rp_use,
                                         eval_lat_u = 0.95, eval_w = +1.5) %>%
          mutate(Scenario = "Warm South")
        curves_ex[[arch]] <- bind_rows(c_cold, c_warm)
      }

      for (gw in gap_widths) {
        # Fit reference-independent methods (Unanchored, ZeroPad) once per gap width
        res_base <- eval_one_scenario(sim_obj, gap_width_days = gw, ref_pos = ref_positions[1],
                                      methods_to_run = c("Unanchored", "SingleRef_1SY", "Proposed_2Stage", "ZeroPad")) %>%
          mutate(Rep = rep_i)
        res_all[[length(res_all) + 1]] <- res_base

        invar_rows <- res_base %>% filter(Method %in% c("Unanchored", "ZeroPad"))

        for (rp in ref_positions[-1]) {
          res_rp_dep <- eval_one_scenario(sim_obj, gap_width_days = gw, ref_pos = rp,
                                          methods_to_run = c("SingleRef_1SY", "Proposed_2Stage")) %>%
            mutate(Rep = rep_i)
          res_rp_inv <- invar_rows %>% mutate(RefPos = rp)
          res_all[[length(res_all) + 1]] <- bind_rows(res_rp_inv, res_rp_dep)
        }
      }
    }
  }

  df_curves <- bind_rows(curves_ex)
  df_gaps   <- bind_rows(res_all)
  df_refpos <- df_gaps %>% filter(GapDays == 140)

  summary_refpos <- df_refpos %>%
    group_by(Archetype, GapDays, RefPos, Method) %>%
    summarize(
      N_Reps    = n(),
      NOA_Mean  = mean(NOA_All_Mean),
      NOA_SE    = sd(NOA_All_Mean) / sqrt(n()),
      NOA_Iso   = mean(NOA_Iso_Mean),
      NOA_ExtrW = mean(NOA_ExtrW_Mean),
      ThermErr  = mean(ThermalShiftErr),
      .groups   = "drop"
    )

  summary_gaps <- df_gaps %>%
    group_by(Archetype, GapDays, RefPos, Method) %>%
    summarize(
      N_Reps    = n(),
      NOA_Mean  = mean(NOA_All_Mean),
      NOA_SE    = sd(NOA_All_Mean) / sqrt(n()),
      NOA_Iso   = mean(NOA_Iso_Mean),
      NOA_ExtrW = mean(NOA_ExtrW_Mean),
      ThermErr  = mean(ThermalShiftErr),
      .groups   = "drop"
    )

  save(
    df_curves,
    df_refpos,
    df_gaps,
    summary_refpos,
    summary_gaps,
    archetypes,
    ref_positions,
    gap_widths,
    file = rdata_file
  )
  cat("Saved simulation R objects to:", rdata_file, "\n")

} else {
  cat("Loading pre-computed simulation R objects from:", rdata_file, "\n")
  load(rdata_file)

  # Check whether the full 3 x 3 x 3 factorial (all 3 ref_positions at 60d, 140d, 180d) is present
  df_combined <- bind_rows(df_refpos, df_gaps) %>%
    distinct(Archetype, GapDays, RefPos, Method, Rep, .keep_all = TRUE)

  expected_n <- length(archetypes) * length(gap_widths) * length(ref_positions) * 4 * N_REPS
  if (nrow(df_combined) < expected_n) {
    cat(sprintf("Backfilling missing factorial scenarios (%d / %d rows currently present)...\n",
                nrow(df_combined), expected_n))
    new_rows <- list()

    for (arch in archetypes) {
      cat("  Backfilling Archetype:", arch, "\n")
      for (rep_i in 1:N_REPS) {
        sim_obj <- NULL

        # Ensure Arch3_WinterActive curve in Row 1 also uses Max_Lat_Min_W consistently
        if (rep_i == 1 && arch == "Arch3_WinterActive") {
          sim_obj <- simulate_network(seed_id = rep_i * 10, archetype = arch)
          c_arch3 <- extract_example_curves(sim_obj, gap_width_days = 140, ref_pos = "Max_Lat_Min_W",
                                            eval_lat_u = 0.50, eval_w = 0.0)
          df_curves <- df_curves %>% filter(Archetype != "Arch3_WinterActive") %>% bind_rows(c_arch3)
        }

        for (gw in gap_widths) {
          sub_exist <- df_combined %>% filter(Archetype == arch, GapDays == gw, Rep == rep_i)
          invar_exist <- sub_exist %>%
            filter(Method %in% c("Unanchored", "ZeroPad")) %>%
            distinct(Method, .keep_all = TRUE)

          for (rp in ref_positions) {
            rp_exist <- sub_exist %>% filter(RefPos == rp)
            if (nrow(rp_exist) == 4) next

            if (is.null(sim_obj)) {
              sim_obj <- simulate_network(seed_id = rep_i * 10, archetype = arch)
            }

            if (nrow(invar_exist) == 2) {
              res_dep <- eval_one_scenario(sim_obj, gap_width_days = gw, ref_pos = rp,
                                           methods_to_run = c("SingleRef_1SY", "Proposed_2Stage")) %>%
                mutate(Rep = rep_i)
              res_inv <- invar_exist %>% mutate(RefPos = rp)
              new_rows[[length(new_rows) + 1]] <- bind_rows(res_inv, res_dep)
            } else {
              res_full <- eval_one_scenario(sim_obj, gap_width_days = gw, ref_pos = rp) %>%
                mutate(Rep = rep_i)
              new_rows[[length(new_rows) + 1]] <- res_full
              invar_exist <- res_full %>% filter(Method %in% c("Unanchored", "ZeroPad"))
            }
          }
        }
      }
    }

    df_gaps <- bind_rows(df_combined, bind_rows(new_rows)) %>%
      distinct(Archetype, GapDays, RefPos, Method, Rep, .keep_all = TRUE) %>%
      arrange(Archetype, GapDays, RefPos, Rep, Method)
    df_refpos <- df_gaps %>% filter(GapDays == 140)

    summary_refpos <- df_refpos %>%
      group_by(Archetype, GapDays, RefPos, Method) %>%
      summarize(
        N_Reps    = n(),
        NOA_Mean  = mean(NOA_All_Mean),
        NOA_SE    = sd(NOA_All_Mean) / sqrt(n()),
        NOA_Iso   = mean(NOA_Iso_Mean),
        NOA_ExtrW = mean(NOA_ExtrW_Mean),
        ThermErr  = mean(ThermalShiftErr),
        .groups   = "drop"
      )

    summary_gaps <- df_gaps %>%
      group_by(Archetype, GapDays, RefPos, Method) %>%
      summarize(
        N_Reps    = n(),
        NOA_Mean  = mean(NOA_All_Mean),
        NOA_SE    = sd(NOA_All_Mean) / sqrt(n()),
        NOA_Iso   = mean(NOA_Iso_Mean),
        NOA_ExtrW = mean(NOA_ExtrW_Mean),
        ThermErr  = mean(ThermalShiftErr),
        .groups   = "drop"
      )

    save(
      df_curves,
      df_refpos,
      df_gaps,
      summary_refpos,
      summary_gaps,
      archetypes,
      ref_positions,
      gap_widths,
      file = rdata_file
    )
    cat("Updated Simulation_Benchmark_Data.RData with full 3 x 3 x 3 factorial results.\n")
  }

  # Ensure df_curves contains both Cold North and Warm South scenarios for Row 1 (Panels a-c)
  if (!("Scenario" %in% names(df_curves))) {
    cat("Updating df_curves with Cold North and Warm South transition scenarios...\n")
    curves_ex <- list()
    for (arch in archetypes) {
      sim_obj <- simulate_network(seed_id = 10, archetype = arch)
      rp_use  <- if (arch == "Arch1_Unimodal") "Min_Lat_Max_W" else "Max_Lat_Min_W"
      c_cold  <- extract_example_curves(sim_obj, gap_width_days = 140, ref_pos = rp_use,
                                        eval_lat_u = 0.05, eval_w = -1.5) %>%
        mutate(Scenario = "Cold North")
      c_warm  <- extract_example_curves(sim_obj, gap_width_days = 140, ref_pos = rp_use,
                                        eval_lat_u = 0.95, eval_w = +1.5) %>%
        mutate(Scenario = "Warm South")
      curves_ex[[arch]] <- bind_rows(c_cold, c_warm)
    }
    df_curves <- bind_rows(curves_ex)
    save(
      df_curves,
      df_refpos,
      df_gaps,
      summary_refpos,
      summary_gaps,
      archetypes,
      ref_positions,
      gap_widths,
      file = rdata_file
    )
    cat("Saved updated df_curves to:", rdata_file, "\n")
  }
}

# ==============================================================================
# 4. EXPORT TABLE S2 CSV & RENDER 9-PANEL PUBLICATION FIGURE (FIGURE 2)
# ==============================================================================
write.csv(summary_gaps, "Table_S2_Simulation_Summary.csv", row.names = FALSE)
cat("Exported: 'Table_S2_Simulation_Summary.csv'\n")

# Helper to extract a legend grob from a ggplot object
extract_legend_grob <- function(p) {
  gt  <- ggplotGrob(p)
  idx <- which(sapply(gt$grobs, function(x) x$name) == "guide-box")
  gt$grobs[[idx[1]]]
}

# ------------------------------------------------------------------------------
# 1. LEGEND LABELS, PALETTE (RED FOR TWO-STAGE REGULARIZED), AND SHAPES/LINETYPES
# ------------------------------------------------------------------------------
method_map <- c(
  "Ground Truth"    = "Ground Truth",
  "Proposed_2Stage" = "Two-Stage Regularized",
  "SingleRef_1SY"   = "Single-Stage (1 Ref)",
  "Unanchored"      = "Unanchored",
  "ZeroPad"         = "Hard Zero-Padding"
)

# High-contrast colorblind-accessible palette with Red for Two-Stage Regularized
cols_curves <- c(
  "Ground Truth"          = "#000000",
  "Two-Stage Regularized" = "#CC3311",
  "Single-Stage (1 Ref)"  = "#0072B2",
  "Unanchored"          = "#E69F00",
  "Hard Zero-Padding"     = "#009E73"
)

ltys_curves <- c(
  "Ground Truth"          = "solid",
  "Two-Stage Regularized" = "solid",
  "Single-Stage (1 Ref)"  = "dashed",
  "Unanchored"          = "dotdash",
  "Hard Zero-Padding"     = "dotted"
)

lwds_curves <- c(
  "Ground Truth"          = 0.90,
  "Two-Stage Regularized" = 0.85,
  "Single-Stage (1 Ref)"  = 0.72,
  "Unanchored"          = 0.72,
  "Hard Zero-Padding"     = 0.75
)

cols_methods <- cols_curves[-1]

shapes_curves <- c(
  "Ground Truth"          = NA,
  "Two-Stage Regularized" = 16,
  "Single-Stage (1 Ref)"  = 17,
  "Unanchored"          = 15,
  "Hard Zero-Padding"     = 18
)

ref_labels <- c(
  "Max_Lat_Min_W"   = "north-cold",
  "Mean_Lat_Mean_W" = "mean",
  "Min_Lat_Max_W"   = "south-warm"
)

cols_2methods <- c(
  "Two-Stage Regularized" = "#CC3311",
  "Single-Stage (1 Ref)"  = "#0072B2"
)

shapes_refpos <- c(
  "north-cold" = 17,
  "mean"       = 16,
  "south-warm" = 15
)

ltys_refpos <- c(
  "north-cold" = "dashed",
  "mean"       = "solid",
  "south-warm" = "dotdash"
)

# ------------------------------------------------------------------------------
# 2. PUBLICATION THEME (NO GRIDLINES, NO TITLES/SUBTITLES)
# ------------------------------------------------------------------------------
clean_theme <- theme_classic(base_size = 9.5) +
  theme(
    panel.grid.major  = element_blank(),
    panel.grid.minor  = element_blank(),
    plot.title        = element_blank(),
    plot.subtitle     = element_blank(),
    plot.tag          = element_text(size = 10, face = "bold", color = "black"),
    plot.tag.position = "topleft",
    legend.title      = element_blank(),
    legend.text       = element_text(size = 8.0),
    legend.key.width  = unit(0.58, "cm"),
    axis.text         = element_text(color = "black", size = 8.5),
    axis.title        = element_text(color = "black", size = 9.5),
    plot.margin       = margin(4, 10, 4, 8)
  )

# ------------------------------------------------------------------------------
# 3. ROW 1: 365-DAY PROBABILITY DENSITY CURVES (PANELS a-c)
#    Upper baseline: "north-cold"
#    Lower baseline: "south-warm"
#    Differently dashed curves; no y-axis ticks or values.
# ------------------------------------------------------------------------------
row1_tags <- c("a)", "b)", "c)")

row1_plots <- lapply(seq_along(archetypes), function(i) {
  arch <- archetypes[i]
  sub_c <- df_curves %>%
    filter(Archetype == arch) %>%
    mutate(MethodLab = factor(method_map[Method], levels = names(cols_curves)))

  sub_c <- sub_c %>%
    group_by(Scenario) %>%
    mutate(
      MaxD       = max(Density),
      NormDens   = (Density / MaxD) * 0.84,
      BaseOffset = ifelse(Scenario == "Cold North", 1.02, 0.0),
      Y_Plot     = BaseOffset + NormDens,
      GroupTrack = interaction(MethodLab, Scenario)
    ) %>%
    ungroup()

  ymax_i <- 2.02

  p <- ggplot(sub_c, aes(x = DOY, y = Y_Plot, color = MethodLab, linetype = MethodLab, linewidth = MethodLab, group = GroupTrack)) +
    annotate("rect", xmin = 1, xmax = 70, ymin = 0, ymax = ymax_i, fill = "grey92", alpha = 0.7) +
    annotate("rect", xmin = 296, xmax = 365, ymin = 0, ymax = ymax_i, fill = "grey92", alpha = 0.7) +
    geom_hline(yintercept = 1.02, color = "grey70", linewidth = 0.35) +
    geom_line() +
    scale_color_manual(values = cols_curves, drop = FALSE) +
    scale_linetype_manual(values = ltys_curves, drop = FALSE) +
    scale_linewidth_manual(values = lwds_curves, drop = FALSE) +
    scale_x_continuous(breaks = c(1, 100, 200, 300, 365), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, ymax_i), expand = c(0, 0)) +
    labs(tag = row1_tags[i], x = "Day of year", y = if (i == 1) "Probability density" else NULL) +
    clean_theme +
    theme(
      axis.text.y     = element_blank(),
      axis.ticks.y    = element_blank(),
      legend.position = "none"
    )

  if (i == 1) {
    p <- p +
      annotate("text", x = 8, y = 1.96, label = "north-cold", hjust = 0, vjust = 1, size = 2.8, color = "black") +
      annotate("text", x = 8, y = 0.94, label = "south-warm", hjust = 0, vjust = 1, size = 2.8, color = "black")
  }
  p
})

# ------------------------------------------------------------------------------
# 4. ROW 2: SENSITIVITY TO REFERENCE SITE-YEAR POSITION (PANELS d-f)
#    Unconnected points with distinct pch shapes + error bars on shared log10 y-axis.
# ------------------------------------------------------------------------------
ylim_row2 <- c(3.0, 21.0)
row2_tags <- c("d)", "e)", "f)")

row2_plots <- lapply(seq_along(archetypes), function(i) {
  arch <- archetypes[i]
  sub_r <- df_refpos %>%
    filter(Archetype == arch) %>%
    mutate(
      MethodLab = factor(method_map[Method], levels = names(cols_curves)),
      RefLab    = factor(ref_labels[RefPos], levels = ref_labels)
    ) %>%
    group_by(RefLab, MethodLab) %>%
    summarize(
      m  = mean(NOA_All_Mean),
      se = sd(NOA_All_Mean) / sqrt(n()),
      .groups = "drop"
    )

  dummy_gt <- data.frame(
    RefLab    = factor("mean", levels = ref_labels),
    MethodLab = factor("Ground Truth", levels = names(cols_curves)),
    m         = NA_real_,
    se        = NA_real_
  )
  plot_r <- bind_rows(sub_r, dummy_gt)

  pd <- position_dodge(width = 0.44)
  ggplot(plot_r, aes(x = RefLab, y = m, color = MethodLab, shape = MethodLab, linetype = MethodLab, group = MethodLab)) +
    geom_line(position = pd, linewidth = 0.65, na.rm = TRUE, alpha = 0) +
    geom_errorbar(aes(ymin = pmax(3.0, m - se), ymax = m + se), position = pd, width = 0.20, linewidth = 0.55, linetype = "solid", na.rm = TRUE) +
    geom_point(position = pd, size = 2.4, na.rm = TRUE) +
    scale_color_manual(values = cols_curves, breaks = names(cols_curves), drop = FALSE) +
    scale_shape_manual(values = shapes_curves, breaks = names(cols_curves), drop = FALSE) +
    scale_linetype_manual(values = ltys_curves, breaks = names(cols_curves), drop = FALSE) +
    scale_y_log10(
      limits = ylim_row2,
      breaks = c(3, 5, 10, 15, 20),
      labels = c("3", "5", "10", "15", "20"),
      expand = c(0.02, 0)
    ) +
    guides(
      color    = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 2.3, linewidth = 0.75, shape = c(NA, 16, 17, 15, 18), linetype = unname(ltys_curves))),
      shape    = "none",
      linetype = "none"
    ) +
    labs(tag = row2_tags[i], x = "Reference site-year position", y = if (i == 1) "Non-overlap area (%, log scale)" else NULL) +
    clean_theme +
    theme(legend.position = "none")
})

# Extract Legend 1 (for Panels a-f) as a standalone grob
p_leg1_source <- row2_plots[[2]] +
  theme(
    legend.position = "bottom",
    legend.margin   = margin(0, 0, 0, 0)
  )
leg1_panel <- wrap_elements(full = extract_legend_grob(p_leg1_source))

# ------------------------------------------------------------------------------
# 5. ROW 3: SENSITIVITY TO WINTER GAP DURATION ACROSS ALL 3 REF POSITIONS (PANELS g-i)
#    Shared linear y-axis scale; connecting lines with dashes for RefPos.
# ------------------------------------------------------------------------------
ylim_row3 <- c(2.5, 17.0)
row3_tags <- c("g)", "h)", "i)")

row3_plots <- lapply(seq_along(archetypes), function(i) {
  arch <- archetypes[i]
  sub_g <- df_gaps %>%
    filter(
      Archetype == arch,
      Method %in% c("Proposed_2Stage", "SingleRef_1SY")
    ) %>%
    mutate(
      MethodLab = factor(method_map[Method], levels = names(cols_2methods)),
      RefLab    = factor(ref_labels[RefPos], levels = ref_labels),
      GapFac    = factor(paste0(GapDays, " d"), levels = c("60 d", "140 d", "180 d")),
      GroupKey  = interaction(MethodLab, RefLab, sep = " | ")
    ) %>%
    group_by(GapFac, MethodLab, RefLab, GroupKey) %>%
    summarize(
      m  = mean(NOA_All_Mean),
      se = sd(NOA_All_Mean) / sqrt(n()),
      .groups = "drop"
    )

  pd <- position_dodge(width = 0.42)
  ggplot(sub_g, aes(x = GapFac, y = m, color = MethodLab, shape = RefLab, linetype = RefLab, group = GroupKey)) +
    geom_line(position = pd, linewidth = 0.68) +
    geom_errorbar(aes(ymin = pmax(2.5, m - se), ymax = m + se), position = pd, width = 0.18, linewidth = 0.50, linetype = "solid") +
    geom_point(position = pd, size = 2.3) +
    scale_color_manual(values = cols_2methods, breaks = names(cols_2methods), drop = FALSE) +
    scale_shape_manual(values = shapes_refpos, breaks = names(shapes_refpos), drop = FALSE) +
    scale_linetype_manual(values = ltys_refpos, breaks = names(ltys_refpos), drop = FALSE) +
    scale_y_continuous(
      limits = ylim_row3,
      breaks = c(4, 8, 12, 16),
      expand = c(0.02, 0)
    ) +
    guides(
      color    = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16, linetype = "solid", size = 2.4, linewidth = 0.85)),
      shape    = guide_legend(order = 2, nrow = 1, override.aes = list(color = "grey20", size = 2.3, linewidth = 0.68)),
      linetype = guide_legend(order = 2, nrow = 1)
    ) +
    labs(tag = row3_tags[i], x = "Unmonitored winter gap duration", y = if (i == 1) "Non-overlap area (%)" else NULL) +
    clean_theme +
    theme(legend.position = "none")
})

# Extract Legend 2 (for Panels g-i) as a standalone grob
p_leg2_source <- row3_plots[[2]] +
  theme(
    legend.position  = "bottom",
    legend.box       = "horizontal",
    legend.spacing.x = unit(8, "pt"),
    legend.margin    = margin(0, 0, 0, 0)
  )
leg2_panel <- wrap_elements(full = extract_legend_grob(p_leg2_source))

# ------------------------------------------------------------------------------
# 6. ASSEMBLE ON A SINGLE UNIFIED PATCHWORK GRID & EXPORT FIGURE (PNG + PDF)
# ------------------------------------------------------------------------------
design_layout <- "
ABC
DEF
GGG
HIJ
KKK
"

fig_all <- row1_plots[[1]] + row1_plots[[2]] + row1_plots[[3]] +
           row2_plots[[1]] + row2_plots[[2]] + row2_plots[[3]] +
           leg1_panel +
           row3_plots[[1]] + row3_plots[[2]] + row3_plots[[3]] +
           leg2_panel +
           plot_layout(
             design  = design_layout,
             heights = c(1.05, 0.95, 0.14, 0.95, 0.14)
           )

ggsave("Figure_2_Simulation_Benchmark.png", fig_all, width = 18.5, height = 19.0, units = "cm", dpi = 300)
ggsave("Figure_2_Simulation_Benchmark.pdf", fig_all, width = 18.5, height = 19.0, units = "cm")
cat("Saved Figure_2_Simulation_Benchmark.png and Figure_2_Simulation_Benchmark.pdf in:\n ", getwd(), "\n")
