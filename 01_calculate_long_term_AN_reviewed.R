
# ============================================================
# 01 Calculate long-term AN

# Date: 2026-07-01
# ============================================================

# Input and Output Data Folders
if (Sys.info()[4] == "isgws2023rocky" | Sys.info()[4] == "balboa.isglobal.lan" |
    Sys.info()[4] == "isgws07" | Sys.info()[4] == "isgws07.isglobal.lan" |
    Sys.info()[4] == "isgws08" | Sys.info()[4] == "isgws08.isglobal.lan" |
    Sys.info()[4] == "isgws09" | Sys.info()[4] == "isgws09.isglobal.lan" |
    Sys.info()[4] == "isgws10" | Sys.info()[4] == "isgws10.isglobal.lan" |
    Sys.info()[4] == "isgws11" | Sys.info()[4] == "isgws11.isglobal.lan") {
  FOLD_DATA <- "/PROJECTES/ADAPTATION/"
} else {
  FOLD_DATA <- "Z:/"
}

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(lubridate)
  library(tidyr)
  library(zoo)
  library(data.table)
})

# -----------------------------
# 0. Input / output paths
# -----------------------------
# Keep one clear path for each input. Edit here if your latest filenames differ.
ANNUAL_MORT_POP_RDS <- paste0(
  FOLD_DATA,
  "proj/zchen/P20251016policy_trend/dataout/annual_mort_pop_2003_2035_EUROPOP2025_hybrid_671region.Rdata"
)

DATALIST_PRED1_RDS <- paste0(
  FOLD_DATA,
  "proj/zchen/P20230906_ZC_population_weighted_AP/dataout/",
  "AP_Mort_DATA_ALLCAUSE_ALLAGE_week2daily_2003_2035_EUROPOP2025_randomdonor_mac_fillmort_fillap_671regions_261001.Rdata"
)

TEST_ROOT <- file.path(sub("/+$", "", FOLD_DATA), "temp", "zchen", "testcode","output")
OUTDIR <- file.path(TEST_ROOT, "01_long_term_AN")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

OUT_RDATA <- file.path(OUTDIR, "QML_annual_conc_long_term_AN_revised_20260814.Rdata")
# OUT_QC_CSV <- file.path(OUTDIR, "QML_annual_conc_long_term_AN_revised_20260701_QC.csv")
OUT_LIST_CSV <- file.path(OUTDIR, "QML_annual_conc_long_term_AN_revised_20260814_OUTPUT_LIST.csv")

required_inputs <- c(ANNUAL_MORT_POP_RDS, DATALIST_PRED1_RDS)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
  stop("Missing required input file(s): ", paste(missing_inputs, collapse = ", "))
}

annual_mort_pop_raw <- readRDS(ANNUAL_MORT_POP_RDS)
DATALIST_PRED1 <- readRDS(DATALIST_PRED1_RDS)

# they are standardized, just run it
annual_mort_pop <- annual_mort_pop_raw
# no need to run following commented script
# Standardize labels before joining. Without this step, equivalent labels such as
# Total/allsex or total/allage can create duplicate demographic rows and inflate AN.
# required_mort_cols <- c(
#   "REG", "year", "sex", "age", "cause", "country", "deg_urb",
#   "pop", "mort_rate", "mort"
# )
# missing_mort_cols <- setdiff(required_mort_cols, names(annual_mort_pop_raw))
# if (length(missing_mort_cols) > 0L) {
#   stop("Missing required mortality column(s): ", paste(missing_mort_cols, collapse = ", "))
# }
# 
# if (!"sex_raw" %in% names(annual_mort_pop_raw)) annual_mort_pop_raw$sex_raw <- annual_mort_pop_raw$sex
# if (!"age_raw" %in% names(annual_mort_pop_raw)) annual_mort_pop_raw$age_raw <- annual_mort_pop_raw$age
# 
# first_finite <- function(x) {
#   x <- x[is.finite(x)]
#   if (length(x) == 0L) return(NA_real_)
#   x[1L]
# }
# 
# annual_mort_pop_standardized <- annual_mort_pop_raw %>%
#   dplyr::mutate(
#     sex = dplyr::case_when(
#       sex %in% c("Total", "allsex") ~ "allsex",
#       sex %in% c("Females", "women") ~ "women",
#       sex %in% c("Males", "men") ~ "men",
#       TRUE ~ as.character(sex)
#     ),
#     age = dplyr::case_when(
#       age %in% c("total", "allage") ~ "allage",
#       # Confirmed coding: age65u denotes ages 0–64.
#       age %in% c("age65u", "age000064") ~ "age000064",
#       age %in% c("age65_74", "age065074") ~ "age065074",
#       age %in% c("age75_84", "age075084") ~ "age075084",
#       age %in% c("age85p", "age085ppp") ~ "age085ppp",
#       TRUE ~ as.character(age)
#     )
#   )
# 
# mortality_duplicate_qc <- annual_mort_pop_standardized %>%
#   dplyr::group_by(REG, year, sex, age, cause, country, deg_urb) %>%
#   dplyr::summarise(
#     n_source_rows = dplyr::n(),
#     n_distinct_pop = dplyr::n_distinct(pop[is.finite(pop)]),
#     n_distinct_mort_rate = dplyr::n_distinct(mort_rate[is.finite(mort_rate)]),
#     n_distinct_mort = dplyr::n_distinct(mort[is.finite(mort)]),
#     source_sex_labels = paste(sort(unique(sex_raw)), collapse = ";"),
#     source_age_labels = paste(sort(unique(age_raw)), collapse = ";"),
#     .groups = "drop"
#   ) %>%
#   dplyr::filter(
#     n_source_rows > 1L |
#       n_distinct_pop > 1L |
#       n_distinct_mort_rate > 1L |
#       n_distinct_mort > 1L
#   )
# 
# if (nrow(mortality_duplicate_qc) > 0L) {
#   warning(
#     nrow(mortality_duplicate_qc),
#     " standardized mortality key(s) had duplicate or conflicting source rows; see QC output."
#   )
# }
# 
# annual_mort_pop <- annual_mort_pop_standardized %>%
#   dplyr::group_by(REG, year, sex, age, cause, country, deg_urb) %>%
#   dplyr::summarise(
#     pop = first_finite(pop),
#     mort_rate = first_finite(mort_rate),
#     mort = first_finite(mort),
#     sex_raw = paste(sort(unique(sex_raw)), collapse = ";"),
#     age_raw = paste(sort(unique(age_raw)), collapse = ";"),
#     .groups = "drop"
#   )

# -----------------------------
# 1. Helper functions
# -----------------------------
fit_line <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2L || length(unique(x)) < 2L) {
    return(list(slope = 0, intercept = ifelse(length(y) == 0L, NA_real_, mean(y, na.rm = TRUE))))
  }
  mx <- mean(x)
  my <- mean(y)
  slope <- sum((x - mx) * (y - my)) / sum((x - mx)^2)
  intercept <- my - slope * mx
  list(slope = slope, intercept = intercept)
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_sum <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  sum(x, na.rm = TRUE)
}

# Linear interpolation/extrapolation for concentrations.
lin_interp_extrap_positive <- function(z, x, min_value = 1e-6) {
  stopifnot(length(z) == length(x))
  z[!is.finite(z) | z <= 0] <- NA_real_

  z1 <- zoo::na.approx(z, x = x, na.rm = FALSE)
  idx <- which(is.finite(z1) & z1 > 0)

  if (length(idx) == 0L) return(rep(NA_real_, length(z)))
  if (length(idx) == 1L) return(rep(max(z1[idx], min_value), length(z)))

  fi <- idx[1L]
  if (fi > 1L) {
    n_left <- length(idx)
    left_idx <- idx[seq_len(n_left)]
    fit <- fit_line(x[left_idx], z1[left_idx])
    z1[seq_len(fi - 1L)] <- fit$intercept + fit$slope * x[seq_len(fi - 1L)]
  }

  la <- idx[length(idx)]
  n <- length(z1)
  # Right-side extrapolation
  if (la < n) {
    fit <- fit_line(x[idx], z1[idx])
    right_ids <- (la + 1L):n
    
    z1[right_ids] <- fit$intercept + fit$slope * x[right_ids]
    
    # Move forward from the last valid point.
    # Once extrapolation reaches zero, repeat the last positive
    # extrapolated value for all subsequent points.
    last_positive <- z1[la]
    
    for (ii in right_ids) {
      if (is.finite(z1[ii]) && z1[ii] > 0) {
        last_positive <- z1[ii]
      } else {
        z1[ii] <- last_positive
      }
    }
  }
  pmax(z1, min_value)
}

# Log-linear option kept for sensitivity, but default below is linear.
lin_interp_extrap_log_positive <- function(z, x, use_log1p = TRUE, min_value = 1e-6) {
  stopifnot(length(z) == length(x))
  z[!is.finite(z) | z <= 0] <- NA_real_
  fwd <- if (use_log1p) log1p else log
  inv <- if (use_log1p) expm1 else exp
  lz <- suppressWarnings(fwd(z))
  lz_hat <- lin_interp_extrap_positive(lz, x, min_value = min(fwd(min_value), 1e-8))
  out <- inv(lz_hat)
  out[!is.finite(out) | out <= 0] <- NA_real_
  lin_interp_extrap_positive(out, x, min_value = min_value)
}

# -----------------------------
# 2. Process pollutant data
# -----------------------------
pollutants <- c("o3_8hpred", "no2pred", "pm10v0", "pm25v0")
future_years <- 2026:2035
OBS_POLLUTANT_YEARS <- 2003:2025
fun1 <- "lin"
N_MC <- as.integer(Sys.getenv("N_MC", "1000"))  # here Set N_MC=100 for a quick test run. 1000 as final

annual_means_by_year <- function(df_clean) {
  # Add missing pollutant columns as NA, so one bad/missing column does not stop the run.
  for (p in pollutants) {
    if (!p %in% names(df_clean)) df_clean[[p]] <- NA_real_
  }

  df_clean %>%
    dplyr::mutate(month = lubridate::month(date)) %>%
    dplyr::group_by(year) %>%
    dplyr::summarise(
      # Confirmed long-term ozone metric: Peak season mean.
      o3_8hpred = safe_mean(o3_8hpred[month %in% peakseason]),
      no2pred   = safe_mean(no2pred),
      pm10v0    = safe_mean(pm10v0),
      pm25v0    = safe_mean(pm25v0),
      .groups   = "drop"
    ) %>%
    dplyr::arrange(year)
}

interp_extrap_annual_means <- function(am_df, end_year = 2035, fun = "lin", var = pollutants) {
  if (nrow(am_df) == 0L || all(!is.finite(am_df$year))) {
    return(tidyr::expand_grid(year = 2003:end_year, pollutant = var) %>%
             dplyr::mutate(annual_mean = NA_real_))
  }

  y_min <- min(am_df$year, na.rm = TRUE)
  full_years <- seq(y_min, end_year)

  dplyr::bind_rows(lapply(var, function(p) {
    z <- rep(NA_real_, length(full_years))
    idx <- match(am_df$year, full_years)
    if (p %in% names(am_df)) z[idx] <- am_df[[p]]

    if (fun == "lin") {
      z_hat <- lin_interp_extrap_positive(z, x = full_years)
    } else if (fun == "log") {
      z_hat <- lin_interp_extrap_log_positive(z, x = full_years, use_log1p = TRUE)
    } else {
      stop("Unknown interpolation function: ", fun)
    }

    tibble::tibble(year = full_years, pollutant = p, annual_mean = as.numeric(z_hat))
  }))
}

vREGs <- names(DATALIST_PRED1)
if (is.null(vREGs) || any(!nzchar(vREGs))) vREGs <- as.character(seq_along(DATALIST_PRED1))

regional_annual_means_log <- purrr::map_dfr(seq_along(DATALIST_PRED1), function(i) {
  reg_code <- vREGs[i]
  cat("Long-term annual pollutant means:", i, "/", length(DATALIST_PRED1), reg_code, "\n")

  df <- as.data.frame(DATALIST_PRED1[[i]]) %>%
    dplyr::mutate(
      date = as.Date(date),
      year = lubridate::year(date)
    ) %>%
    dplyr::filter(year %in% OBS_POLLUTANT_YEARS)

  am_df <- annual_means_by_year(df)

  annual_hat <- interp_extrap_annual_means(am_df, end_year = 2035, fun = fun1) %>%
    tidyr::pivot_wider(names_from = pollutant, values_from = annual_mean) %>%
    dplyr::mutate(reg = reg_code)

  annual_hat
})

# Enforce the PM hierarchy after interpolation/extrapolation.
regional_annual_means_log <- regional_annual_means_log %>%
  dplyr::mutate(
    pm10v0 = ifelse(
      is.finite(pm25v0) & is.finite(pm10v0),
      pmax(pm10v0, pm25v0),
      pm10v0
    )
  )

# annual_pollutant_qc <- regional_annual_means_log %>%
#   tidyr::pivot_longer(cols = dplyr::all_of(pollutants), names_to = "pollutant", values_to = "annual_mean") %>%
#   dplyr::mutate(issue = dplyr::case_when(
#     is.na(annual_mean) ~ "annual_mean_missing_after_fill",
#     !is.finite(annual_mean) ~ "annual_mean_nonfinite_after_fill",
#     annual_mean <= 0 ~ "annual_mean_nonpositive_after_fill",
#     TRUE ~ NA_character_
#   )) %>%
#   dplyr::filter(!is.na(issue))

# -----------------------------
# 3. Prepare long-term dataframe and join mortality
# -----------------------------
long_term_df <- regional_annual_means_log %>%
  dplyr::rename(
    pm25  = pm25v0,
    pm10  = pm10v0,
    no2   = no2pred,
    o3_8h = o3_8hpred
  ) %>%
  dplyr::left_join(
    annual_mort_pop %>% dplyr::filter(REG %in% vREGs),
    by = c("reg" = "REG", "year")
  ) %>%
  tidyr::pivot_longer(
    cols = c(pm25, pm10, no2, o3_8h),
    names_to = "pollutant",
    values_to = "conc"
  )

# -----------------------------
# 4. Risk table
# -----------------------------
risk_table <- tibble::tribble(
  ~cause,     ~pollutant, ~type,        ~RR,      ~RR_LCL,   ~RR_UCL,   ~unit,
  "allcause", "pm25",     "long",      1.08,     1.06,      1.09,      10,
  "allcause", "pm10",     "long",      1.04,     1.03,      1.06,      10,
  "allcause", "no2",      "long",      1.02,     1.01,      1.04,      10, 
  "allcause", "o3_8h",    "long",      1.0071,   1.0046,    1.0096,    10, 
  "cardio",   "pm25",     "long",      1.11,     1.09,      1.14,      10,
  "cardio",   "pm10",     "long",      1.07,     1.01,      1.13,      10,
  "cardio",   "no2",      "long",      1.05,     1.03,      1.10,      10,
  "cardio",   "o3_8h",    "long",      1.0096,   1.0020,    1.0177,    10,
  "respir",   "pm25",     "long",      1.10,     1.03,      1.18,      10,
  "respir",   "pm10",     "long",      1.12,     1.06,      1.19,      10,
  "respir",   "no2",      "long",      1.03,     1.01,      1.05,      10,
  "respir",   "o3_8h",    "long",      1.0127,   1.0051,    1.0202,    10
)

# risk_table_duplicate_qc <- risk_table %>%
#   dplyr::count(cause, pollutant, name = "n") %>%
#   dplyr::filter(n > 1L)
# 
# if (nrow(risk_table_duplicate_qc) > 0L) {
#   stop("Duplicate cause-pollutant rows found in risk_table.")
# }

mort_with_rr <- long_term_df %>%
  dplyr::left_join(risk_table, by = c("cause", "pollutant"))

# missing_rr_qc <- mort_with_rr %>%
#   dplyr::filter(is.na(RR)) %>%
#   dplyr::count(cause, pollutant, name = "n_rows")

# -----------------------------
# 5. Calculate AF and AN
# -----------------------------
mort_with_rr <- mort_with_rr %>%
  dplyr::mutate(
    C0 = dplyr::if_else(pollutant == "o3_8h", 60, 0),
    dC = pmax(conc - C0, 0),

    beta     = log(RR)     / unit,
    beta_LCL = log(RR_LCL) / unit,
    beta_UCL = log(RR_UCL) / unit,

    AF      = 1 - exp(-beta     * dC),
    AF_LCL  = 1 - exp(-beta_LCL * dC),
    AF_UCL  = 1 - exp(-beta_UCL * dC),

    AN      = AF     * mort,
    AN_LCL  = AF_LCL * mort,
    AN_UCL  = AF_UCL * mort,

    # WHO 2021 annual/seasonal guideline thresholds.
    C_WHO = dplyr::case_when(
      pollutant == "pm25"  ~ 5,
      pollutant == "pm10"  ~ 15,
      pollutant == "no2"   ~ 10,
      pollutant == "o3_8h" ~ 60,
      TRUE ~ NA_real_
    ),
    dC_WHO = pmax(conc - C_WHO, 0),
    AF_WHO     = 1 - exp(-beta     * dC_WHO),
    AF_WHO_LCL = 1 - exp(-beta_LCL * dC_WHO),
    AF_WHO_UCL = 1 - exp(-beta_UCL * dC_WHO),
    AN_WHO     = AF_WHO     * mort,
    AN_WHO_LCL = AF_WHO_LCL * mort,
    AN_WHO_UCL = AF_WHO_UCL * mort,

    # EU 2030 annual thresholds. O3 is not assessed here because metric differs.
    C_EU2030 = dplyr::case_when(
      pollutant == "pm25"  ~ 10,
      pollutant == "pm10"  ~ 20,
      pollutant == "no2"   ~ 20,
      pollutant == "o3_8h" ~ NA_real_,
      TRUE ~ NA_real_
    ),
    dC_EU2030 = pmax(conc - C_EU2030, 0),
    AF_EU2030     = 1 - exp(-beta     * dC_EU2030),
    AF_EU2030_LCL = 1 - exp(-beta_LCL * dC_EU2030),
    AF_EU2030_UCL = 1 - exp(-beta_UCL * dC_EU2030),
    AN_EU2030     = AF_EU2030     * mort,
    AN_EU2030_LCL = AF_EU2030_LCL * mort,
    AN_EU2030_UCL = AF_EU2030_UCL * mort,

    C_EUold = dplyr::case_when(
      pollutant == "pm25"  ~ 25,
      pollutant == "pm10"  ~ 40,
      pollutant == "no2"   ~ 40,
      pollutant == "o3_8h" ~ NA_real_,
      TRUE ~ NA_real_
    ),
    dC_EUold = pmax(conc - C_EUold, 0),
    AF_EUold     = 1 - exp(-beta     * dC_EUold),
    AF_EUold_LCL = 1 - exp(-beta_LCL * dC_EUold),
    AF_EUold_UCL = 1 - exp(-beta_UCL * dC_EUold),
    AN_EUold     = AF_EUold     * mort,
    AN_EUold_LCL = AF_EUold_LCL * mort,
    AN_EUold_UCL = AF_EUold_UCL * mort
  )

# -----------------------------
# 6. Aggregate
# -----------------------------
region_obtain_site <- function(country) {
  region <- country
  region[country %in% c("LI", "BE", "AT", "CH", "CZ", "DE", "FR", "GB", "UK", "IE", "LU", "NL")] <- "Western Europe"
  region[country %in% c("BA", "BG", "HR", "RO", "SI", "SK", "HU", "TR", "AL", "RS", "ME", "MK", "PL")] <- "Eastern Europe"
  region[country %in% c("CY", "EL", "ES", "GI", "IT", "MT", "PT", "GR")] <- "Southern Europe"
  region[country %in% c("FI", "DK", "IS", "NO", "SE", "EE", "LT", "LV")] <- "Northern Europe"
  region
}

mort_with_rr <- mort_with_rr %>%
  dplyr::mutate(geozone = region_obtain_site(country))



###MCMC version
mc_AN_aggregate_all_thresholds <- function(data,
                                           group_vars = c("year", "pollutant", "sex", "cause", "age"),
                                           nsim = 1000,
                                           seed = 12345,
                                           allow_negative_beta = TRUE) {
  
  safe_sum_local <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    sum(x, na.rm = TRUE)
  }
  
  safe_quantile <- function(x, prob) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) return(NA_real_)
    as.numeric(stats::quantile(x, prob, na.rm = TRUE))
  }
  
  set.seed(seed)
  
  data2 <- data %>%
    dplyr::mutate(
      beta_mean = log(RR) / unit,
      beta_se = abs(log(RR_UCL) - log(RR_LCL)) / (2 * 1.96 * unit),
      
      dC_attr   = pmax(conc - C0, 0),
      dC_WHO    = pmax(conc - C_WHO, 0),
      dC_EU2030 = pmax(conc - C_EU2030, 0),
      dC_EUold  = pmax(conc - C_EUold, 0),
      
      AN_direct        = mort * (1 - exp(-beta_mean * dC_attr)),
      AN_WHO_direct    = mort * (1 - exp(-beta_mean * dC_WHO)),
      AN_EU2030_direct = mort * (1 - exp(-beta_mean * dC_EU2030)),
      AN_EUold_direct  = mort * (1 - exp(-beta_mean * dC_EUold))
    ) %>%
    dplyr::filter(
      is.finite(beta_mean),
      is.finite(beta_se),
      is.finite(mort)
    )
  
  if (nrow(data2) == 0L) {
    return(
      data %>%
        dplyr::distinct(dplyr::across(dplyr::all_of(group_vars))) %>%
        dplyr::mutate(
          AN_mean = NA_real_, AN_LCL = NA_real_, AN_UCL = NA_real_,
          AN_WHO_mean = NA_real_, AN_WHO_LCL = NA_real_, AN_WHO_UCL = NA_real_,
          AN_EU2030_mean = NA_real_, AN_EU2030_LCL = NA_real_, AN_EU2030_UCL = NA_real_,
          AN_EUold_mean = NA_real_, AN_EUold_LCL = NA_real_, AN_EUold_UCL = NA_real_
        )
    )
  }
  
  ## 1. Deterministic central estimates from beta_mean
  direct_agg <- data2 %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(
      mort_total = safe_sum_local(.data[["mort"]]),
      pop_total = safe_sum_local(pop),
      AN_mean        = safe_sum_local(AN_direct),
      AN_WHO_mean    = safe_sum_local(AN_WHO_direct),
      AN_EU2030_mean = safe_sum_local(AN_EU2030_direct),
      AN_EUold_mean  = safe_sum_local(AN_EUold_direct),
      .groups = "drop"
    )
  
  ## 2. One shared beta draw for each pollutant × cause × RR
  beta_key <- data2 %>%
    dplyr::distinct(
      pollutant, cause, RR, RR_LCL, RR_UCL, unit,
      beta_mean, beta_se
    ) %>%
    dplyr::mutate(beta_id = dplyr::row_number())
  
  data2 <- data2 %>%
    dplyr::left_join(
      beta_key %>%
        dplyr::select(
          pollutant, cause, RR, RR_LCL, RR_UCL, unit, beta_id
        ),
      by = c("pollutant", "cause", "RR", "RR_LCL", "RR_UCL", "unit")
    )
  
  ## 3. MC simulations
  sim_list <- lapply(seq_len(nsim), function(s) {
    
    beta_draws <- beta_key %>%
      dplyr::mutate(
        sim = s,
        beta_sim = stats::rnorm(
          n = dplyr::n(),
          mean = beta_mean,
          sd = beta_se
        ),
        beta_sim = if (allow_negative_beta) beta_sim else pmax(beta_sim, 0)
      ) %>%
      dplyr::select(beta_id, sim, beta_sim)
    
    data2 %>%
      dplyr::select(
        dplyr::all_of(group_vars),
        beta_id,
        mort,
        dC_attr,
        dC_WHO,
        dC_EU2030,
        dC_EUold
      ) %>%
      dplyr::left_join(beta_draws, by = "beta_id") %>%
      dplyr::mutate(
        AN_sim        = mort * (1 - exp(-beta_sim * dC_attr)),
        AN_WHO_sim    = mort * (1 - exp(-beta_sim * dC_WHO)),
        AN_EU2030_sim = mort * (1 - exp(-beta_sim * dC_EU2030)),
        AN_EUold_sim  = mort * (1 - exp(-beta_sim * dC_EUold))
      ) %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(group_vars)), sim) %>%
      dplyr::summarise(
        AN_sim        = safe_sum_local(AN_sim),
        AN_WHO_sim    = safe_sum_local(AN_WHO_sim),
        AN_EU2030_sim = safe_sum_local(AN_EU2030_sim),
        AN_EUold_sim  = safe_sum_local(AN_EUold_sim),
        .groups = "drop"
      )
  })
  
  sim_df <- dplyr::bind_rows(sim_list)
  
  ## 4. CI from simulation quantiles
  ci_agg <- sim_df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(
      AN_LCL        = safe_quantile(AN_sim, 0.025),
      AN_UCL        = safe_quantile(AN_sim, 0.975),
      
      AN_WHO_LCL    = safe_quantile(AN_WHO_sim, 0.025),
      AN_WHO_UCL    = safe_quantile(AN_WHO_sim, 0.975),
      
      AN_EU2030_LCL = safe_quantile(AN_EU2030_sim, 0.025),
      AN_EU2030_UCL = safe_quantile(AN_EU2030_sim, 0.975),
      
      AN_EUold_LCL  = safe_quantile(AN_EUold_sim, 0.025),
      AN_EUold_UCL  = safe_quantile(AN_EUold_sim, 0.975),
      .groups = "drop"
    )
  
  direct_agg %>%
    dplyr::left_join(ci_agg, by = group_vars)
}
eu_QML <- mc_AN_aggregate_all_thresholds(
  mort_with_rr,
  group_vars = c("year", "pollutant", "sex", "cause", "age"),
  nsim = N_MC
)

geozone_QML <- mc_AN_aggregate_all_thresholds(
  mort_with_rr,
  group_vars = c("year", "pollutant", "sex", "cause", "age", "geozone"),
  nsim = N_MC
)

cou_QML <- mc_AN_aggregate_all_thresholds(
  mort_with_rr,
  group_vars = c("year", "pollutant", "sex", "cause", "age", "country"),
  nsim = N_MC
)

urban_type_QML <- mc_AN_aggregate_all_thresholds(
  mort_with_rr,
  group_vars = c("year", "pollutant", "sex", "cause", "age", "deg_urb"),
  nsim = N_MC
)
nuts_AN_QML <- mort_with_rr

# exposure_coverage_qc <- mort_with_rr %>%
#   dplyr::group_by(year, pollutant, sex, age, cause) %>%
#   dplyr::summarise(
#     n_rows = dplyr::n(),
#     n_missing_conc = sum(!is.finite(conc)),
#     mort_total = safe_sum(mort),
#     mort_with_missing_conc = sum(mort[!is.finite(conc)], na.rm = TRUE),
#     pop_total = safe_sum(pop),
#     pop_with_missing_conc = sum(pop[!is.finite(conc)], na.rm = TRUE),
#     .groups = "drop"
#   )

# long_term_qc <- list(
#   risk_table_duplicate_qc = risk_table_duplicate_qc,
#   annual_pollutant_qc = annual_pollutant_qc,
#   missing_rr_qc = missing_rr_qc,
#   mortality_duplicate_qc = mortality_duplicate_qc,
#   exposure_coverage_qc = exposure_coverage_qc
# )

# Save output
save(
  nuts_AN_QML,
  cou_QML,
  geozone_QML,
  urban_type_QML,
  eu_QML,
  regional_annual_means_log,
  long_term_df,
  risk_table,
  # risk_table_duplicate_qc,
  mort_with_rr,
  # annual_pollutant_qc,
  # missing_rr_qc,
  # mortality_duplicate_qc,
  # exposure_coverage_qc,
  # long_term_qc,
  file = OUT_RDATA
)

# data.table::fwrite(
#   dplyr::bind_rows(
#     risk_table_duplicate_qc %>% dplyr::mutate(qc_type = "risk_table_duplicate_qc"),
#     annual_pollutant_qc %>% dplyr::mutate(qc_type = "annual_pollutant_qc"),
#     missing_rr_qc %>% dplyr::mutate(qc_type = "missing_rr_qc"),
#     mortality_duplicate_qc %>% dplyr::mutate(qc_type = "mortality_duplicate_qc"),
#     exposure_coverage_qc %>% dplyr::mutate(qc_type = "exposure_coverage_qc")
#   ),
#   OUT_QC_CSV
# )

OUTPUT_LIST <- data.table::data.table(
  output_type = c("long_term_AN_RData",  "output_list"),
  file = c(OUT_RDATA,OUT_LIST_CSV),
  exists = file.exists(c(OUT_RDATA,  OUT_LIST_CSV))
)
data.table::fwrite(OUTPUT_LIST, OUT_LIST_CSV)
OUTPUT_LIST[, exists := file.exists(file)]
# Rewrite after the list file itself has been created, so its status is correct.
data.table::fwrite(OUTPUT_LIST, OUT_LIST_CSV)
print(OUTPUT_LIST)

