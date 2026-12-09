# ============================================================
# 04 - SHORT-TERM POLICY SCENARIOS
# CONSISTENT REGION -> COUNTRY -> EUROPE AGGREGATION
# ============================================================

# ============================================================
# 0. INPUT / OUTPUT
# ============================================================

if (Sys.info()[4] %in% c(
  "isgws2023rocky", "balboa.isglobal.lan",
  "isgws07", "isgws07.isglobal.lan",
  "isgws08", "isgws08.isglobal.lan",
  "isgws09", "isgws09.isglobal.lan",
  "isgws10", "isgws10.isglobal.lan",
  "isgws11", "isgws11.isglobal.lan"
)) {
  FOLD_DATA <- "/PROJECTES/ADAPTATION/"
} else {
  FOLD_DATA <- "Z:/"
}


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(giscoR)
  library(sf)
  library(ggplot2)
  library(scales)
  library(stringr)
  library(grid)
  library(gridExtra)
  library(tmap)
  library(conflicted)
  library(data.table)
})


TEST_ROOT <- file.path(
  sub("/+$", "", FOLD_DATA),
  "temp",
  "zchen",
  "testcode",
  "output"
)

OUTDIR <- file.path(
  TEST_ROOT,
  "04_short_term_policy"
)

outdir <- paste0(
  OUTDIR,
  "/"
)

CODE_DIR <- file.path(
  FOLD_DATA,
  "proj",
  "zchen",
  "P20251016policy_trend",
  "codes"
)


SHORT_INPUT <- file.path(
  FOLD_DATA,
  "proj",
  "zchen",
  "P20230906_ZC_population_weighted_AP",
  "dataout",
  "stage2",
  "blup",
  "table1",
  "policysave",
  "attr_all_df_list_cou_reg_eu_nuts3_20260908.RDS"
)


for (d in c(
  OUTDIR,
  file.path(
    OUTDIR,
    "explore_figures",
    "short_term_AN_"
  ),
  file.path(
    OUTDIR,
    "explore_figures",
    "short_term_cumulative_AN_"
  ),
  file.path(
    OUTDIR,
    "explore_table"
  )
)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


if (!file.exists(SHORT_INPUT)) {
  stop(
    "Missing short-term input: ",
    SHORT_INPUT
  )
}


source(
  file.path(
    CODE_DIR,
    "map_generator_tmap4.R"
  )
)


DATA <- readRDS(
  SHORT_INPUT
)

attr_cou_df_list  <- DATA[[1]]
attr_reg_df_list  <- DATA[[2]]
attr_eu_df_list   <- DATA[[3]]
attr_nuts_df_list <- DATA[[4]]


# ============================================================
# 1. MAP GEOMETRIES
# ============================================================

SFO_NUTS_EUROPE_NEW <- sf::st_read(
  file.path(
    FOLD_DATA,
    "core",
    "indata",
    "shapefiles",
    "europe_allnuts_gadm_2003_2021_nuts3_shap_complemented_low_v5.geojson"
  ),
  quiet = TRUE
)


SFO_COU_EUROPE_NEW <- subset(
  SFO_NUTS_EUROPE_NEW,
  LEVL_CODE == 0
)


SFO_COU_EUROPE <- sf::st_simplify(
  SFO_COU_EUROPE_NEW,
  dTolerance = 5000
)


SFO_NUTS_EUROPE <- sf::st_simplify(
  SFO_NUTS_EUROPE_NEW,
  dTolerance = 1000
)


SFO_COU_WORLD_NEW <- sf::st_read(
  file.path(
    FOLD_DATA,
    "core",
    "indata",
    "shapefiles",
    "gadm_v41_gadm0_low_shap_merg.gpkg"
  ),
  quiet = TRUE
) %>%
  sf::st_transform(3035) %>%
  sf::st_set_precision(100) %>%
  sf::st_make_valid()


SFO_COU_WORLD <- sf::st_simplify(
  SFO_COU_WORLD_NEW,
  dTolerance = 15000
)


# ============================================================
# 2. GENERAL SETTINGS
# ============================================================

ANALYSIS_YEARS <- 2026:2035

# Simulation files contain paired RR draws. For a given pollutant,
# the same `sim` ID corresponds to the same RR draw across all
# regions and years.
SIM_BASE_DIR <- file.path(
  FOLD_DATA,
  "proj", "zchen", "P20230906_ZC_population_weighted_AP",
  "dataout", "stage2", "blup", "table1", "policysave"
)

pollutant_order <- c(
  "pm25v0",
  "pm10v0",
  "no2pred",
  "o3_8hpred"
)

# File suffix and AP value used in simres.
# These match the pollutant names used in the short-term input.
SIM_FILE_MAP <- c(
  PM25 = "pm2.5",
  PM10 = "pm10",
  NO2  = "no2",
  O3   = "o3"
)

SIM_AP_MAP <- c(
  PM25 = "pm25v0",
  PM10 = "pm10v0",
  NO2  = "no2pred",
  O3   = "o3_8hpred"
)


scenario_levels <- c(
  "Immediate Attainment (2026)",
  "Attainment by 2030",
  "Attainment by 2035",
  "Historical trend",
  "Constant 2025 until 2030",
  "Constant 2025"
)


policy_ref <- "Attainment by 2030"

trend_ref <- "Historical trend"


# ============================================================
# 3. HELPER FUNCTIONS
# ============================================================

nice_breaks <- function(
    x,
    n = 6,
    q_low = 0.05,
    q_high = 0.95
) {
  
  x <- x[
    is.finite(x)
  ]
  
  if (
    length(x) == 0L
  ) {
    return(
      c(
        -Inf,
        Inf
      )
    )
  }
  
  
  xmin <- stats::quantile(
    x,
    q_low,
    na.rm = TRUE
  )
  
  xmax <- stats::quantile(
    x,
    q_high,
    na.rm = TRUE
  )
  
  
  value_range <- xmax - xmin
  
  
  if (
    !is.finite(value_range) ||
    value_range <= 0
  ) {
    
    xmin <- min(
      x,
      na.rm = TRUE
    )
    
    xmax <- max(
      x,
      na.rm = TRUE
    )
    
    value_range <- xmax - xmin
  }
  
  
  if (
    !is.finite(value_range) ||
    value_range <= 0
  ) {
    
    return(
      c(
        -Inf,
        xmax,
        Inf
      )
    )
  }
  
  
  raw_step <- value_range / n
  
  base <- 10^floor(
    log10(
      raw_step
    )
  )
  
  
  candidates <- c(
    0.05,
    0.1,
    0.2,
    0.5,
    1,
    2,
    5,
    10
  ) * base
  
  
  step <- candidates[
    which.min(
      abs(
        candidates -
          raw_step
      )
    )
  ]
  
  
  xmin_nice <- max(
    floor(
      xmin / step
    ) * step,
    0
  ) + step
  
  
  xmax_nice <- ceiling(
    xmax / step
  ) * step
  
  
  breaks <- seq(
    xmin_nice,
    xmax_nice,
    by = step
  )
  
  
  if (
    length(breaks) < 4L
  ) {
    
    step <- step / 2
    
    breaks <- seq(
      floor(
        xmin / step
      ) * step,
      ceiling(
        xmax / step
      ) * step,
      by = step
    )
  }
  
  
  c(
    -Inf,
    breaks,
    Inf
  )
}



plot_policy_map <- function(
    data,
    pvar,
    var0 = "AR_diff",
    title_text,
    bi_col = FALSE,
    palette_rev = TRUE,
    zero_show = TRUE,
    zero_col = "#1a9850",
    zero_label = "Attained"
) {
  
  if (bi_col) {
    
    base_cols <- c(
      "#08306b",
      "#08519c",
      "#2171b5",
      "#4292c6",
      "#6baed6",
      "#9ecae1",
      "#c6dbef",
      "#deebf7",
      "#f7fbff",
      "#fff5f0",
      "#fee0d2",
      "#fcbba1",
      "#fc9272",
      "#fb6a4a",
      "#ef3b2c",
      "#cb181d",
      "#a50f15",
      "#67000d"
    )
    
    
    palettes <- if (
      palette_rev
    ) {
      
      colorRampPalette(
        rev(
          base_cols
        )
      )(39)
      
    } else {
      
      colorRampPalette(
        base_cols
      )(39)
    }
    
    
    mid <- 0
    
  } else {
    
    palettes <- if (
      palette_rev
    ) {
      
      colorRampPalette(
        c(
          "#deebf7",
          "#9ecae1",
          "#6baed6",
          "#3182bd",
          "#08519c",
          "#08306b"
        )
      )(30)
      
    } else {
      
      colorRampPalette(
        c(
          "#ffffcc",
          "#ffeda0",
          "#fed976",
          "#feb24c",
          "#fd8d3c",
          "#f03b20",
          "#bd0026"
        )
      )(30)
    }
    
    
    mid <- NA
  }
  
  
  CASE_DATA <- data %>%
    dplyr::rename(
      NUTS_ID = reg,
      var = !!sym(
        var0
      )
    )
  
  
  SFO_NUTS_EUROPE0 <-
    SFO_NUTS_EUROPE[
      SFO_NUTS_EUROPE$NUTS_ID %in%
        CASE_DATA$NUTS_ID,
    ]
  
  
  SFO_NUTS_CASE <- merge(
    SFO_NUTS_EUROPE0,
    CASE_DATA,
    by = "NUTS_ID"
  )
  
  
  breaks <- nice_breaks(
    CASE_DATA$var
  )
  
  
  countries_europe <- st_crop(
    SFO_COU_WORLD,
    st_bbox(
      SFO_NUTS_CASE
    )
  )
  
  
  sTITLE <- paste(
    title_text
  )
  
  
  map_generator(
    case_plot = "AR_DIFF",
    case_reso = "DATA_REG",
    sex = "allsex",
    age = "allage",
    cause = "allcause",
    title = sTITLE,
    countries = countries_europe,
    nuts0 = SFO_COU_EUROPE,
    nuts.var = SFO_NUTS_CASE,
    breaks = breaks,
    palette = palettes,
    mid = mid,
    zero_show = zero_show,
    zero_col = zero_col,
    zero_label = zero_label
  )$europe
}



fmt_n <- function(
    x
) {
  
  format(
    round(
      x
    ),
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}



fmt_ci <- function(
    mean,
    low,
    high
) {
  
  paste0(
    fmt_n(
      mean
    ),
    " (95% CI: ",
    fmt_n(
      low
    ),
    " to ",
    fmt_n(
      high
    ),
    ")"
  )
}



fmt_pct <- function(
    x
) {
  
  paste0(
    round(
      x
    ),
    "%"
  )
}



# ============================================================
# 4. SIMULATION HELPERS
# ============================================================

first_existing_name <- function(x, candidates, label = "column") {
  hit <- candidates[candidates %in% names(x)]
  if (length(hit) == 0L) {
    stop(
      "Could not find ", label, ". Tried: ",
      paste(candidates, collapse = ", ")
    )
  }
  hit[1]
}


load_short_term_simres <- function(pvar_file, expected_ap, central_nuts) {

  file_in <- file.path(
    SIM_BASE_DIR,
    "allsex_allage_allcause_SEN_QML",
    "update",
    paste0(
      "Stage2_blupattrl_Eachyear_2003_2035_loc_cou_reg_eu_prev_diflagmort_",
      pvar_file,
      ".Rdata"
    )
  )

  if (!file.exists(file_in)) {
    stop("Missing simulation file: ", file_in)
  }

  env <- new.env()
  load(file_in, envir = env)

  if (!exists("simres", envir = env, inherits = FALSE)) {
    stop("Object 'simres' was not found in: ", file_in)
  }

  dt <- data.table::as.data.table(env$simres)

  reg_col <- first_existing_name(
    dt,
    c("REG", "reg", "location", "loc"),
    "NUTS-region column in simres"
  )

  required_cols <- c("year", "sim", "type", "an_total")
  missing_cols <- setdiff(required_cols, names(dt))

  if (length(missing_cols) > 0L) {
    stop(
      "simres is missing required column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }

  dt <- dt[
    year %in% 2025:2035 &
      type == "EU standard 2024"
  ]

  if ("AP" %in% names(dt)) {
    dt <- dt[AP == expected_ap]
  }
  if ("sex" %in% names(dt)) {
    dt <- dt[sex == "allsex"]
  }
  if ("age" %in% names(dt)) {
    dt <- dt[age == "allage"]
  }
  if ("cause" %in% names(dt)) {
    dt <- dt[cause == "allcause"]
  }

  dt[, reg := as.character(get(reg_col))]

  if (nrow(dt) == 0L) {
    stop(
      "No matching EU-standard simulation rows were found for ",
      pvar_file
    )
  }

  # Some simres objects contain mortality directly. Otherwise attach
  # deterministic annual mortality from the matching NUTS summary.
  if (!"mort" %in% names(dt)) {

    mortality_lookup <- central_nuts %>%
      dplyr::select(reg, year, mort) %>%
      distinct(reg, year, .keep_all = TRUE)

    dt <- merge(
      dt,
      data.table::as.data.table(mortality_lookup),
      by = c("reg", "year"),
      all.x = TRUE,
      sort = FALSE
    )
  }

  duplicate_qc <- dt[
    ,
    .(
      n_rows = .N,
      n_mort_values = data.table::uniqueN(mort[is.finite(mort)])
    ),
    by = .(reg, year, sim)
  ][
    n_rows > 1L |
      n_mort_values != 1L
  ]

  if (nrow(duplicate_qc) > 0L) {
    write.csv(
      duplicate_qc,
      file.path(
        OUTDIR,
        paste0(
          "simres_duplicate_or_mortality_QC_",
          pvar_file,
          ".csv"
        )
      ),
      row.names = FALSE
    )
  }

  # AN is additive. Mortality must be unique within region-year-draw.
  dt <- dt[
    ,
    .(
      an_hist = sum(an_total, na.rm = FALSE),
      mort = {
        valid_mort <- unique(mort[is.finite(mort)])
        if (length(valid_mort) == 1L) {
          valid_mort
        } else {
          NA_real_
        }
      }
    ),
    by = .(reg, year, sim)
  ]

  if (any(!is.finite(dt$mort)) || any(dt$mort < 0)) {
    stop(
      "Missing, conflicting or negative mortality values remain in simres."
    )
  }

  if (any(!is.finite(dt$an_hist))) {
    stop(
      "Missing or non-finite attributable-death draws remain in simres."
    )
  }

  # Reconstruct the simulated AF corresponding to the SAME RR draw.
  dt[
    ,
    af_hist := data.table::fifelse(
      mort > 0,
      pmax(100 * an_hist / mort, 0),
      0
    )
  ]

  trajectory_qc <- dt[
    ,
    .(
      n_years = data.table::uniqueN(year),
      min_year = min(year),
      max_year = max(year)
    ),
    by = .(reg, sim)
  ][
    n_years != 11L |
      min_year != 2025L |
      max_year != 2035L
  ]

  if (nrow(trajectory_qc) > 0L) {

    write.csv(
      trajectory_qc,
      file.path(
        OUTDIR,
        paste0(
          "simres_incomplete_trajectory_QC_",
          pvar_file,
          ".csv"
        )
      ),
      row.names = FALSE
    )

    stop(
      "Some NUTS × simulation trajectories do not contain all years 2025-2035."
    )
  }

  dt[]
}


# ------------------------------------------------------------
# Apply exactly the same policy-scenario rules to every
# NUTS × simulation trajectory.
#
# IMPORTANT:
# - The same `sim` is retained across all regions/years.
# - Scenario contrasts are therefore paired within the same RR draw.
# - This avoids the very wide/negative CIs produced by treating
#   scenario uncertainties as independent.
# ------------------------------------------------------------

prepare_short_term_simulations <- function(
  sim_dt,
  reg_country_lookup
) {

  dt <- data.table::copy(sim_dt)

  lookup_dt <- data.table::as.data.table(
    reg_country_lookup %>%
      dplyr::select(reg, country) %>%
      distinct()
  )

  bad_lookup <- lookup_dt[
    ,
    .(n_country = data.table::uniqueN(country)),
    by = reg
  ][n_country != 1L]

  if (nrow(bad_lookup) > 0L) {
    stop(
      "At least one region maps to more than one country."
    )
  }

  dt <- merge(
    dt,
    lookup_dt,
    by = "reg",
    all.x = TRUE,
    sort = FALSE
  )

  if (any(is.na(dt$country))) {
    missing_regs <- unique(dt[is.na(country), reg])
    stop(
      "Country mapping missing for ",
      length(missing_regs),
      " simulated region(s): ",
      paste(head(missing_regs, 20), collapse = ", ")
    )
  }

  data.table::setorder(
    dt,
    reg,
    sim,
    year
  )

  # Anchors are draw-specific and region-specific.
  dt[
    ,
    `:=`(
      af2025 = af_hist[year == 2025][1],
      af2030 = af_hist[year == 2030][1]
    ),
    by = .(reg, sim)
  ]

  # ----------------------------------------------------------
  # Scenario AFs, including a common 2025 anchor.
  # ----------------------------------------------------------

  # Historical trend
  dt[, af_S2 := af_hist]

  # Immediate attainment:
  # 2025 anchor is historical; 2026 onward is zero.
  dt[
    ,
    af_S0 := data.table::fifelse(
      year == 2025,
      af_hist,
      0
    )
  ]

  # Attainment by 2030:
  # linear decline from the draw-specific 2025 AF,
  # clipped so it never exceeds the draw-specific historical AF.
  dt[
    ,
    af_S1 := data.table::fifelse(
      year == 2025,
      af_hist,
      data.table::fifelse(
        year < 2030,
        af2025 * (2030 - year) / (2030 - 2025),
        0
      )
    )
  ]

  dt[
    ,
    af_S1 := pmax(
      0,
      pmin(
        af_S1,
        af_S2
      )
    )
  ]

  
  # Attainment by 2035:
  # Historical trend through 2030, followed by a linear
  # decline from the draw-specific 2030 AF to zero in 2035.
  # The prescribed trajectory cannot exceed Historical trend.

  dt[
    ,
    af_S3 := data.table::fifelse(
      year <= 2030,
      af_hist,
      af2030 * pmax(2035 - year, 0) / (2035 - 2030)
    )
  ]

  dt[
    ,
    af_S3 := pmax(
      0,
      pmin(af_S3, af_S2)
    )
  ]


  # Constant 2025 until 2030, then decline to zero by 2035.
  dt[
    ,
    af_S4 := data.table::fifelse(
      year <= 2030,
      af2025,
      af2025 * (2035 - year) / (2035 - 2030)
    )
  ]

  dt[
    ,
    af_S4 := pmax(
      0,
      af_S4
    )
  ]

  # Constant 2025
  dt[, af_S5 := af2025]

  # ----------------------------------------------------------
  # Convert all simulated AFs to attributable deaths.
  # ----------------------------------------------------------

  dt[
    ,
    `:=`(
      an_S0 = af_S0 / 100 * mort,
      an_S1 = af_S1 / 100 * mort,
      an_S2 = af_S2 / 100 * mort,
      an_S3 = af_S3 / 100 * mort,
      an_S4 = af_S4 / 100 * mort,
      an_S5 = af_S5 / 100 * mort
    )
  ]

  # ----------------------------------------------------------
  # Europe annual totals per simulation draw.
  # Includes 2025 because it is needed as the plot anchor.
  # ----------------------------------------------------------

  annual_eu_wide <- dt[
    ,
    .(
      S0 = sum(an_S0),
      S1 = sum(an_S1),
      S2 = sum(an_S2),
      S3 = sum(an_S3),
      S4 = sum(an_S4),
      S5 = sum(an_S5)
    ),
    by = .(sim, year)
  ]

  annual_eu <- data.table::melt(
    annual_eu_wide,
    id.vars = c("sim", "year"),
    measure.vars = paste0("S", 0:5),
    variable.name = "scenario_key",
    value.name = "total_an_sim",
    variable.factor = FALSE
  )

  scenario_key_map <- c(
    S0 = "Immediate Attainment (2026)",
    S1 = "Attainment by 2030",
    S2 = "Historical trend",
    S3 = "Attainment by 2035",
    S4 = "Constant 2025 until 2030",
    S5 = "Constant 2025"
  )

  annual_eu[
    ,
    scenario := unname(
      scenario_key_map[
        scenario_key
      ]
    )
  ]

  annual_eu[
    ,
    scenario_key := NULL
  ]

  # ----------------------------------------------------------
  # Cumulative 2026-2035 total for each region × simulation.
  # ----------------------------------------------------------

  cum_reg_wide <- dt[
    year %in% ANALYSIS_YEARS,
    .(
      S0 = sum(an_S0),
      S1 = sum(an_S1),
      S2 = sum(an_S2),
      S3 = sum(an_S3),
      S4 = sum(an_S4),
      S5 = sum(an_S5)
    ),
    by = .(reg, country, sim)
  ]

  cumulative_region <- data.table::melt(
    cum_reg_wide,
    id.vars = c("reg", "country", "sim"),
    measure.vars = paste0("S", 0:5),
    variable.name = "scenario_key",
    value.name = "total_an_sim",
    variable.factor = FALSE
  )

  cumulative_region[
    ,
    scenario := unname(
      scenario_key_map[
        scenario_key
      ]
    )
  ]

  cumulative_region[
    ,
    scenario_key := NULL
  ]

  list(
    annual_eu = annual_eu[],
    cumulative_region = cumulative_region[]
  )
}


q025 <- function(x) {
  as.numeric(
    stats::quantile(
      x,
      0.025,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


q975 <- function(x) {
  as.numeric(
    stats::quantile(
      x,
      0.975,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


summarise_short_term_simulations <- function(
  sim_results,
  policy_ref = "Attainment by 2030",
  trend_ref = "Historical trend"
) {

  region_sim <- data.table::copy(
    sim_results$cumulative_region
  )

  # ----------------------------------------------------------
  # Region-level paired contrasts
  # ----------------------------------------------------------

  region_sim[
    ,
    policy_sim := total_an_sim[
      scenario == policy_ref
    ][1],
    by = .(reg, sim)
  ]

  region_sim[
    ,
    trend_sim := total_an_sim[
      scenario == trend_ref
    ][1],
    by = .(reg, sim)
  ]

  region_sim[
    ,
    `:=`(
      diff_policy_sim =
        total_an_sim - policy_sim,
      avoided_trend_sim =
        trend_sim - total_an_sim
    )
  ]

  region_ci <- region_sim[
    ,
    .(
      total_an_low = q025(total_an_sim),
      total_an_high = q975(total_an_sim),
      diff_policy_low = q025(diff_policy_sim),
      diff_policy_high = q975(diff_policy_sim),
      avoided_trend_low = q025(avoided_trend_sim),
      avoided_trend_high = q975(avoided_trend_sim)
    ),
    by = .(reg, country, scenario)
  ]

  # ----------------------------------------------------------
  # Country-level simulation totals and paired contrasts
  # ----------------------------------------------------------

  country_sim <- region_sim[
    ,
    .(
      total_an_sim = sum(total_an_sim)
    ),
    by = .(country, sim, scenario)
  ]

  country_sim[
    ,
    policy_sim := total_an_sim[
      scenario == policy_ref
    ][1],
    by = .(country, sim)
  ]

  country_sim[
    ,
    trend_sim := total_an_sim[
      scenario == trend_ref
    ][1],
    by = .(country, sim)
  ]

  country_sim[
    ,
    `:=`(
      diff_policy_sim =
        total_an_sim - policy_sim,
      avoided_trend_sim =
        trend_sim - total_an_sim
    )
  ]

  country_ci <- country_sim[
    ,
    .(
      total_an_low = q025(total_an_sim),
      total_an_high = q975(total_an_sim),
      diff_policy_low = q025(diff_policy_sim),
      diff_policy_high = q975(diff_policy_sim),
      avoided_trend_low = q025(avoided_trend_sim),
      avoided_trend_high = q975(avoided_trend_sim)
    ),
    by = .(country, scenario)
  ]

  # ----------------------------------------------------------
  # Europe-level simulation totals and paired contrasts
  # ----------------------------------------------------------

  eu_sim <- region_sim[
    ,
    .(
      total_an_sim = sum(total_an_sim)
    ),
    by = .(sim, scenario)
  ]

  eu_sim[
    ,
    policy_sim := total_an_sim[
      scenario == policy_ref
    ][1],
    by = sim
  ]

  eu_sim[
    ,
    trend_sim := total_an_sim[
      scenario == trend_ref
    ][1],
    by = sim
  ]

  eu_sim[
    ,
    `:=`(
      diff_policy_sim =
        total_an_sim - policy_sim,
      avoided_trend_sim =
        trend_sim - total_an_sim
    )
  ]

  eu_ci <- eu_sim[
    ,
    .(
      total_an_low = q025(total_an_sim),
      total_an_high = q975(total_an_sim),
      diff_policy_low = q025(diff_policy_sim),
      diff_policy_high = q975(diff_policy_sim),
      avoided_trend_low = q025(avoided_trend_sim),
      avoided_trend_high = q975(avoided_trend_sim)
    ),
    by = scenario
  ]

  # ----------------------------------------------------------
  # Annual Europe CI for line plots
  # ----------------------------------------------------------

  annual_eu <- data.table::copy(
    sim_results$annual_eu
  )

  annual_ci <- annual_eu[
    ,
    .(
      an_low = q025(total_an_sim),
      an_high = q975(total_an_sim)
    ),
    by = .(year, scenario)
  ]

  # ----------------------------------------------------------
  # Cumulative-by-year Europe CI for cumulative line plots.
  # IMPORTANT: quantiles are taken AFTER cumsum within each draw.
  # ----------------------------------------------------------

  annual_cum <- annual_eu[
    year %in% ANALYSIS_YEARS
  ]

  data.table::setorder(
    annual_cum,
    sim,
    scenario,
    year
  )

  annual_cum[
    ,
    cum_an_sim := cumsum(total_an_sim),
    by = .(sim, scenario)
  ]

  cumulative_eu_ci <- annual_cum[
    ,
    .(
      cum_an_low = q025(cum_an_sim),
      cum_an_high = q975(cum_an_sim)
    ),
    by = .(year, scenario)
  ]

  list(
    region_ci = region_ci[],
    country_ci = country_ci[],
    eu_ci = eu_ci[],
    annual_ci = annual_ci[],
    cumulative_eu_ci = cumulative_eu_ci[],
    region_sim = region_sim[],
    country_sim = country_sim[],
    eu_sim = eu_sim[]
  )
}


# ============================================================
# 5. REGIONAL SCENARIO FUNCTION
# ============================================================


make_scenario_nuts_short <- function(
    df
) {
  
  required_years <- 2025:2035
  
  
  counts <- table(
    df$year[
      df$year %in%
        required_years
    ]
  )
  
  
  if (
    !all(
      as.character(
        required_years
      ) %in%
      names(
        counts
      )
    ) ||
    any(
      counts[
        as.character(
          required_years
        )
      ] != 1L
    )
  ) {
    
    stop(
      "Each regional scenario group must contain exactly one row for every year 2025-2035."
    )
  }
  
  
  years <- 2026:2035
  
  years_full <- c(
    2025,
    years
  )
  
  
  # ----------------------------------------------------------
  # Mortality
  # ----------------------------------------------------------
  
  mort_vec <- df %>%
    filter(
      year %in%
        years
    ) %>%
    arrange(
      year
    ) %>%
    pull(
      mort
    )
  
  
  mort0 <- df$mort[
    df$year ==
      2025
  ]
  
  
  mort_full <- c(
    mort0,
    mort_vec
  )
  
  
  # ----------------------------------------------------------
  # AF anchors
  # ----------------------------------------------------------
  
  af2025 <- df$fraction_total_value[
    df$year ==
      2025
  ]
  
  
  af2030 <- df$fraction_total_value[
    df$year ==
      2030
  ]
  
  
  af2025_low <- df$fraction_total_low[
    df$year ==
      2025
  ]
  
  
  af2030_low <- df$fraction_total_low[
    df$year ==
      2030
  ]
  
  
  af2025_high <- df$fraction_total_high[
    df$year ==
      2025
  ]
  
  
  af2030_high <- df$fraction_total_high[
    df$year ==
      2030
  ]
  
  
  # ----------------------------------------------------------
  # Historical trend
  # ----------------------------------------------------------
  
  af_full <- df %>%
    filter(
      year %in%
        years
    ) %>%
    arrange(
      year
    )
  
  
  af_full_mean <-
    af_full$fraction_total_value
  
  af_full_low <-
    af_full$fraction_total_low
  
  af_full_high <-
    af_full$fraction_total_high
  
  
  # ----------------------------------------------------------
  # S0: Immediate attainment
  # ----------------------------------------------------------
  
  af_S0 <- rep(
    0,
    length(
      years
    )
  )
  
  af_S0_low <- rep(
    0,
    length(
      years
    )
  )
  
  af_S0_high <- rep(
    0,
    length(
      years
    )
  )
  
  
  # ----------------------------------------------------------
  # S1: Attainment by 2030
  # ----------------------------------------------------------
  
  af_S1 <- ifelse(
    years < 2030,
    af2025 *
      (
        2030 -
          years
      ) /
      (
        2030 -
          2025
      ),
    0
  )
  
  
  af_S1_low <- ifelse(
    years < 2030,
    af2025_low *
      (
        2030 -
          years
      ) /
      (
        2030 -
          2025
      ),
    0
  )
  
  
  af_S1_high <- ifelse(
    years < 2030,
    af2025_high *
      (
        2030 -
          years
      ) /
      (
        2030 -
          2025
      ),
    0
  )
  
  
  # ----------------------------------------------------------
  # S2: Historical trend
  # ----------------------------------------------------------
  
  af_S2 <- af_full_mean
  
  af_S2_low <- af_full_low
  
  af_S2_high <- af_full_high
  
  
  # IMPORTANT:
  # policy scenario cannot have MORE excess burden
  # than the historical-trend projection
  
  af_S1 <- pmax(
    0,
    pmin(
      af_S1,
      af_S2
    )
  )
  
  
  af_S1_low <- pmax(
    0,
    pmin(
      af_S1_low,
      af_S2_low
    )
  )
  
  
  af_S1_high <- pmax(
    0,
    pmin(
      af_S1_high,
      af_S2_high
    )
  )
  
  
    
  # ----------------------------------------------------------
  # S3: Attainment by 2035
  # ----------------------------------------------------------

  af_S3 <- af_full_mean
  af_S3_low <- af_full_low
  af_S3_high <- af_full_high

  # Historical trend through 2030.
  # Linear decline from the 2030 AF to zero by 2035.

  idx <- years > 2030

  af_S3[idx] <- af2030 *
    (2035 - years[idx]) / (2035 - 2030)

  af_S3_low[idx] <- af2030_low *
    (2035 - years[idx]) / (2035 - 2030)

  af_S3_high[idx] <- af2030_high *
    (2035 - years[idx]) / (2035 - 2030)

  # Retain the lower of the prescribed attainment trajectory
  # and the corresponding Historical trend AF.

  af_S3 <- pmax(0, pmin(af_S3, af_S2))

  af_S3_low <- pmax(0, pmin(af_S3_low, af_S2_low))

  af_S3_high <- pmax(0, pmin(af_S3_high, af_S2_high))

  
  # ----------------------------------------------------------
  # S4: Constant 2025 until 2030, then decline
  # ----------------------------------------------------------
  
  af_S4 <- rep(
    af2025,
    length(
      years
    )
  )
  
  
  af_S4_low <- rep(
    af2025_low,
    length(
      years
    )
  )
  
  
  af_S4_high <- rep(
    af2025_high,
    length(
      years
    )
  )
  
  
  idx <- years > 2030
  
  
  af_S4[
    idx
  ] <-
    af2025 *
    (
      2035 -
        years[
          idx
        ]
    ) /
    (
      2035 -
        2030
    )
  
  
  af_S4_low[
    idx
  ] <-
    af2025_low *
    (
      2035 -
        years[
          idx
        ]
    ) /
    (
      2035 -
        2030
    )
  
  
  af_S4_high[
    idx
  ] <-
    af2025_high *
    (
      2035 -
        years[
          idx
        ]
    ) /
    (
      2035 -
        2030
    )
  
  
  # ----------------------------------------------------------
  # S5: Constant 2025
  # ----------------------------------------------------------
  
  af_S5 <- rep(
    af2025,
    length(
      years
    )
  )
  
  
  af_S5_low <- rep(
    af2025_low,
    length(
      years
    )
  )
  
  
  af_S5_high <- rep(
    af2025_high,
    length(
      years
    )
  )
  
  
  # ----------------------------------------------------------
  # Add 2025 anchor
  # ----------------------------------------------------------
  
  prepend_2025 <- function(
    x,
    x2025
  ) {
    
    c(
      x2025,
      x
    )
  }
  
  
  af_S0 <- prepend_2025(
    af_S0,
    af2025
  )
  
  af_S0_low <- prepend_2025(
    af_S0_low,
    af2025_low
  )
  
  af_S0_high <- prepend_2025(
    af_S0_high,
    af2025_high
  )
  
  
  af_S1 <- prepend_2025(
    af_S1,
    af2025
  )
  
  af_S1_low <- prepend_2025(
    af_S1_low,
    af2025_low
  )
  
  af_S1_high <- prepend_2025(
    af_S1_high,
    af2025_high
  )
  
  
  af_S2 <- prepend_2025(
    af_S2,
    af2025
  )
  
  af_S2_low <- prepend_2025(
    af_S2_low,
    af2025_low
  )
  
  af_S2_high <- prepend_2025(
    af_S2_high,
    af2025_high
  )
  
  
  af_S3 <- prepend_2025(
    af_S3,
    af2025
  )
  
  af_S3_low <- prepend_2025(
    af_S3_low,
    af2025_low
  )
  
  af_S3_high <- prepend_2025(
    af_S3_high,
    af2025_high
  )
  
  
  af_S4 <- prepend_2025(
    af_S4,
    af2025
  )
  
  af_S4_low <- prepend_2025(
    af_S4_low,
    af2025_low
  )
  
  af_S4_high <- prepend_2025(
    af_S4_high,
    af2025_high
  )
  
  
  af_S5 <- prepend_2025(
    af_S5,
    af2025
  )
  
  af_S5_low <- prepend_2025(
    af_S5_low,
    af2025_low
  )
  
  af_S5_high <- prepend_2025(
    af_S5_high,
    af2025_high
  )
  
  
  # ----------------------------------------------------------
  # Assemble
  # ----------------------------------------------------------
  
  bind_rows(
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Immediate Attainment (2026)",
      af = af_S0,
      af_low = af_S0_low,
      af_high = af_S0_high
    ),
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Attainment by 2030",
      af = af_S1,
      af_low = af_S1_low,
      af_high = af_S1_high
    ),
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Historical trend",
      af = af_S2,
      af_low = af_S2_low,
      af_high = af_S2_high
    ),
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Attainment by 2035",
      af = af_S3,
      af_low = af_S3_low,
      af_high = af_S3_high
    ),
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Constant 2025 until 2030",
      af = af_S4,
      af_low = af_S4_low,
      af_high = af_S4_high
    ),
    
    tibble(
      year = years_full,
      mort = mort_full,
      scenario =
        "Constant 2025",
      af = af_S5,
      af_low = af_S5_low,
      af_high = af_S5_high
    )
    
  ) %>%
    mutate(
      
      an =
        af /
        100 *
        mort,
      
      an_low =
        af_low /
        100 *
        mort,
      
      an_high =
        af_high /
        100 *
        mort
    )
}


# ============================================================
# 6. STORAGE OBJECTS
# ============================================================

lines_plot <- list()

avoid_maps_plot <- list()

current_maps_plot <- list()

delay_maps_plot <- list()

cumu_plot <- list()


manuscript_short_eu <- list()

manuscript_short_country <- list()

manuscript_short_region <- list()


# ============================================================
# 7. MAIN LOOP
# ============================================================

for (
  pvar in c(
    "PM25",
    "PM10",
    "NO2",
    "O3"
  )
) {
  
  message(
    "\n========================================"
  )
  
  message(
    "Processing: ",
    pvar
  )
  
  message(
    "========================================"
  )
  
  
  # ==========================================================
  # 6.1 REGIONAL INPUT
  # ==========================================================
  
  df_nuts <- bind_rows(
    attr_nuts_df_list
  ) %>%
    mutate(
      
      pollutant = factor(
        AP,
        levels =
          pollutant_order,
        labels = c(
          "PM25",
          "PM10",
          "NO2",
          "O3"
        )
      )
    ) %>%
    filter(
      sex == "allsex",
      age == "allage",
      type ==
        "EU standard 2024",
      pollutant ==
        pvar
    ) %>%
    dplyr::rename(
      reg = REG
    )
  
  
  # ----------------------------------------------------------
  # Standardise AF names
  # ----------------------------------------------------------
  
  if (
    !(
      "fraction_total_value" %in%
      names(
        df_nuts
      )
    )
  ) {
    
    df_nuts <- df_nuts %>%
      rename(
        
        fraction_total_value =
          fraction_an_total_value,
        
        fraction_total_low =
          fraction_an_total_low,
        
        fraction_total_high =
          fraction_an_total_high
      )
  }
  
  
  # ==========================================================
  # 6.2 COUNTRY CODE
  # ==========================================================
  #
  # Your old country table uses two-letter country codes
  # such as AL, AT, BA, IT, PL, etc.
  #
  # For standard NUTS-style regional codes,
  # the first two characters correspond to country.
  #
  # We first use an existing country variable if available.
  # Otherwise we use substr(reg, 1, 2).
  # ==========================================================
  
  if (
    "cou" %in%
    names(
      df_nuts
    )
  ) {
    
    df_nuts <- df_nuts %>%
      mutate(
        country =
          as.character(
            cou
          )
      )
    
  } else if (
    "country" %in%
    names(
      df_nuts
    )
  ) {
    
    df_nuts <- df_nuts %>%
      mutate(
        country =
          as.character(
            country
          )
      )
    
  } else if (
    "CNTR_CODE" %in%
    names(
      df_nuts
    )
  ) {
    
    df_nuts <- df_nuts %>%
      mutate(
        country =
          as.character(
            CNTR_CODE
          )
      )
    
  } else {
    
    df_nuts <- df_nuts %>%
      mutate(
        country =
          substr(
            as.character(
              reg
            ),
            1,
            2
          )
      )
  }
  
  
  # ----------------------------------------------------------
  # Check mapping
  # ----------------------------------------------------------
  
  message(
    "Number of regions: ",
    n_distinct(
      df_nuts$reg
    )
  )
  
  
  message(
    "Number of countries: ",
    n_distinct(
      df_nuts$country
    )
  )
  
  
  print(
    sort(
      unique(
        df_nuts$country
      )
    )
  )
  
  
  # ==========================================================
  # SIMULATION DRAWS FOR PAIRED CONFIDENCE INTERVALS
  # ==========================================================

  pvar_file <- unname(
    SIM_FILE_MAP[
      pvar
    ]
  )

  expected_ap <- unname(
    SIM_AP_MAP[
      pvar
    ]
  )

  if (
    length(pvar_file) != 1L ||
    is.na(pvar_file) ||
    length(expected_ap) != 1L ||
    is.na(expected_ap)
  ) {
    stop(
      "Simulation mapping is missing for pollutant: ",
      pvar
    )
  }

  reg_country_lookup <- df_nuts %>%
    dplyr::select(
      reg,
      country
    ) %>%
    distinct()

  sim_dt <- load_short_term_simres(
    pvar_file = pvar_file,
    expected_ap = expected_ap,
    central_nuts = df_nuts
  )

  message(
    "Simulation draws loaded for ",
    pvar,
    ": ",
    data.table::uniqueN(sim_dt$sim),
    " draws"
  )

  sim_scenarios <- prepare_short_term_simulations(
    sim_dt = sim_dt,
    reg_country_lookup = reg_country_lookup
  )

  sim_summary <- summarise_short_term_simulations(
    sim_results = sim_scenarios,
    policy_ref = policy_ref,
    trend_ref = trend_ref
  )

  message(
    "Paired simulation CIs prepared for ",
    pvar
  )


  # ==========================================================
  # 6.3 GENERATE SCENARIOS AT REGIONAL LEVEL ONLY
  # ==========================================================
  
  nuts_scenario_df <- df_nuts %>%
    group_by(
      reg
    ) %>%
    group_split() %>%
    map_dfr(
      function(
    x
      ) {
        
        res <-
          make_scenario_nuts_short(
            x
          )
        
        
        res$reg <-
          unique(
            x$reg
          )
        
        
        res$country <-
          unique(
            x$country
          )
        
        
        res
      }
    )
  
  
  nuts_scenario_df <- nuts_scenario_df %>%
    mutate(
      
      scenario = factor(
        scenario,
        levels =
          scenario_levels
      )
    )
  
  
  # ==========================================================
  # 6.4 REGIONAL CUMULATIVE TABLE
  # ==========================================================

  region_table_raw <- nuts_scenario_df %>%
    filter(
      year %in%
        ANALYSIS_YEARS
    ) %>%
    group_by(
      reg,
      country,
      scenario
    ) %>%
    summarise(

      total_mort =
        sum(
          mort,
          na.rm = TRUE
        ),

      total_an =
        sum(
          an,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    ) %>%
    left_join(
      as.data.frame(
        sim_summary$region_ci
      ),
      by = c(
        "reg",
        "country",
        "scenario"
      )
    )


  if (
    any(
      is.na(
        region_table_raw$total_an_low
      )
    ) ||
    any(
      is.na(
        region_table_raw$total_an_high
      )
    )
  ) {
    stop(
      "Missing simulation-based regional confidence intervals for ",
      pvar
    )
  }


  region_reference <-
    region_table_raw %>%
    filter(
      scenario ==
        policy_ref
    ) %>%
    select(
      reg,
      baseline_total =
        total_an
    )


  region_table <-
    region_table_raw %>%
    left_join(
      region_reference,
      by = "reg"
    ) %>%
    mutate(

      diff_vs_policy =
        total_an -
        baseline_total,

      pct_vs_policy =
        ifelse(
          baseline_total >
            0,
          100 *
            diff_vs_policy /
            baseline_total,
          NA_real_
        )
    )


  manuscript_short_region[[
    pvar
  ]] <- region_table %>%
    mutate(
      pollutant =
        pvar,
      scenario =
        as.character(
          scenario
        )
    )


  # ==========================================================
  # 6.5 COUNTRY AGGREGATION
  # ==========================================================
  #
  # Point estimates are sums of regional point estimates.
  # Confidence intervals are quantiles of paired simulation
  # totals after summing all regions within each country.
  # ==========================================================

  country_table_raw <-
    region_table_raw %>%
    group_by(
      country,
      scenario
    ) %>%
    summarise(

      total_mort =
        sum(
          total_mort,
          na.rm = TRUE
        ),

      total_an =
        sum(
          total_an,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    ) %>%
    left_join(
      as.data.frame(
        sim_summary$country_ci
      ),
      by = c(
        "country",
        "scenario"
      )
    )


  if (
    any(
      is.na(
        country_table_raw$total_an_low
      )
    ) ||
    any(
      is.na(
        country_table_raw$total_an_high
      )
    )
  ) {
    stop(
      "Missing simulation-based country confidence intervals for ",
      pvar
    )
  }


  country_reference <-
    country_table_raw %>%
    filter(
      scenario ==
        policy_ref
    ) %>%
    select(
      country,
      baseline_total =
        total_an
    )


  country_table <-
    country_table_raw %>%
    left_join(
      country_reference,
      by = "country"
    ) %>%
    mutate(

      diff_vs_policy =
        total_an -
        baseline_total,

      pct_vs_policy =
        ifelse(
          baseline_total >
            0,
          100 *
            diff_vs_policy /
            baseline_total,
          NA_real_
        )
    )


  manuscript_short_country[[
    pvar
  ]] <-
    country_table %>%
    mutate(

      pollutant =
        pvar,

      scenario =
        as.character(
          scenario
        )
    )


  # ==========================================================
  # 6.6 EUROPE AGGREGATION
  # ==========================================================
  #
  # CENTRAL ESTIMATES:
  #   sum regional point estimates
  #
  # CONFIDENCE INTERVALS:
  #   for each sim, sum all regions first;
  #   then calculate paired scenario contrasts within sim;
  #   finally take 2.5th and 97.5th percentiles.
  #
  # This preserves the shared RR draw across regions, years,
  # and policy scenarios.
  # ==========================================================

  eu_table_raw <-
    region_table_raw %>%
    group_by(
      scenario
    ) %>%
    summarise(

      total_mort =
        sum(
          total_mort,
          na.rm = TRUE
        ),

      total_an =
        sum(
          total_an,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    ) %>%
    left_join(
      as.data.frame(
        sim_summary$eu_ci
      ),
      by = "scenario"
    )


  required_eu_ci <- c(
    "total_an_low",
    "total_an_high",
    "diff_policy_low",
    "diff_policy_high",
    "avoided_trend_low",
    "avoided_trend_high"
  )


  if (
    !all(
      required_eu_ci %in%
        names(
          eu_table_raw
        )
    )
  ) {
    stop(
      "Required simulation CI columns are missing for ",
      pvar
    )
  }


  if (
    any(
      is.na(
        eu_table_raw$total_an_low
      )
    ) ||
    any(
      is.na(
        eu_table_raw$total_an_high
      )
    )
  ) {
    stop(
      "Missing simulation-based Europe confidence intervals for ",
      pvar
    )
  }


  policy_baseline <-
    eu_table_raw %>%
    filter(
      scenario ==
        policy_ref
    )


  trend_baseline <-
    eu_table_raw %>%
    filter(
      scenario ==
        trend_ref
    )


  if (
    nrow(
      policy_baseline
    ) != 1L
  ) {
    stop(
      "Attainment by 2030 baseline is missing or duplicated for ",
      pvar
    )
  }


  if (
    nrow(
      trend_baseline
    ) != 1L
  ) {
    stop(
      "Historical trend baseline is missing or duplicated for ",
      pvar
    )
  }


  eu_table <-
    eu_table_raw %>%
    mutate(

      # Scenario minus Attainment by 2030
      diff_vs_policy =
        total_an -
        policy_baseline$total_an,

      pct_vs_policy =
        100 *
        diff_vs_policy /
        policy_baseline$total_an,

      # Historical trend minus scenario
      avoided_vs_trend =
        trend_baseline$total_an -
        total_an,

      pct_avoided_vs_trend =
        100 *
        avoided_vs_trend /
        trend_baseline$total_an
    )


  # ----------------------------------------------------------
  # Simulation CI QC:
  # Because Attainment by 2030 is clipped to never exceed
  # Historical trend within each draw, its avoided burden
  # should never have a negative lower CI.
  # ----------------------------------------------------------

  qc_2030 <- eu_table %>%
    filter(
      scenario ==
        policy_ref
    )

  if (
    nrow(qc_2030) == 1L &&
    is.finite(
      qc_2030$avoided_trend_low
    ) &&
    qc_2030$avoided_trend_low <
      -1e-8
  ) {
    warning(
      "Attainment by 2030 has a negative avoided_trend_low for ",
      pvar,
      ". Check the simulation trajectory construction."
    )
  }


  manuscript_short_eu[[
    pvar
  ]] <-
    eu_table %>%
    mutate(

      pollutant =
        pvar,

      scenario =
        as.character(
          scenario
        )
    )


  # ==========================================================
  # 6.7 EXACT ADDITIVITY CHECK
  # ==========================================================
  
  country_sum_check <-
    country_table_raw %>%
    group_by(
      scenario
    ) %>%
    summarise(
      
      country_sum =
        sum(
          total_an,
          na.rm = TRUE
        ),
      
      .groups =
        "drop"
    )
  
  
  additivity_check <-
    eu_table_raw %>%
    left_join(
      country_sum_check,
      by = "scenario"
    ) %>%
    mutate(
      
      difference =
        total_an -
        country_sum
    )
  
  
  message(
    "\nEU = sum(country) check:"
  )
  
  
  print(
    additivity_check %>%
      select(
        scenario,
        EU =
          total_an,
        country_sum,
        difference
      )
  )
  
  
  if (
    any(
      abs(
        additivity_check$difference
      ) >
      1e-6,
      na.rm = TRUE
    )
  ) {
    
    stop(
      "ERROR: Europe total does not equal sum of countries for ",
      pvar
    )
  }
  
  
  # ==========================================================
  # 6.8 DELAYED-ATTAINMENT CHECK
  # ==========================================================
  
  eu_delay <-
    eu_table %>%
    filter(
      scenario ==
        "Attainment by 2035"
    ) %>%
    pull(
      diff_vs_policy
    )
  
  
  country_delay_sum <-
    country_table %>%
    filter(
      scenario ==
        "Attainment by 2035"
    ) %>%
    summarise(
      
      value =
        sum(
          diff_vs_policy,
          na.rm = TRUE
        )
    ) %>%
    pull(
      value
    )
  
  
  message(
    "\nDelayed-attainment difference:"
  )
  
  
  print(
    tibble(
      
      pollutant =
        pvar,
      
      EU_delay =
        eu_delay,
      
      sum_country_delay =
        country_delay_sum,
      
      difference =
        eu_delay -
        country_delay_sum
    )
  )
  
  
  # ==========================================================
  # 6.9 TOP FIVE COUNTRIES
  # ==========================================================
  
  top_country_delayed_shortterm <-
    country_table %>%
    filter(
      scenario ==
        "Attainment by 2035"
    ) %>%
    arrange(
      desc(
        diff_vs_policy
      )
    ) %>%
    slice_head(
      n = 5
    ) %>%
    mutate(
      
      diff_fmt =
        fmt_n(
          diff_vs_policy
        )
    ) %>%
    select(
      country,
      diff_vs_policy,
      diff_fmt,
      pct_vs_policy
    )
  
  
  message(
    "\nTop five countries for delayed attainment:"
  )
  
  
  print(
    top_country_delayed_shortterm
  )
  
  
  top5_sum <-
    sum(
      top_country_delayed_shortterm$
        diff_vs_policy,
      na.rm = TRUE
    )
  
  
  message(
    "Top 5 sum: ",
    fmt_n(
      top5_sum
    )
  )
  
  
  message(
    "Europe total additional burden: ",
    fmt_n(
      eu_delay
    )
  )
  
  
  # ==========================================================
  # 6.10 CHECK NEGATIVE COUNTRY DIFFERENCES
  # ==========================================================
  
  negative_country <-
    country_table %>%
    filter(
      scenario ==
        "Attainment by 2035",
      diff_vs_policy <
        0
    ) %>%
    arrange(
      diff_vs_policy
    )
  
  
  message(
    "\nCountries with negative delayed-attainment difference:"
  )
  
  
  print(
    negative_country %>%
      select(
        country,
        diff_vs_policy
      )
  )
  
  
  # ==========================================================
  # 6.11 EUROPE ANNUAL DATA FOR LINE PLOTS
  # ==========================================================
  #
  # Point estimates are summed from regions.
  # Annual confidence intervals are simulation quantiles after
  # summing all regions within each paired RR draw.
  # ==========================================================

  scenario_df <-
    nuts_scenario_df %>%
    group_by(
      year,
      scenario
    ) %>%
    summarise(

      mort =
        sum(
          mort,
          na.rm = TRUE
        ),

      an =
        sum(
          an,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    ) %>%
    left_join(
      as.data.frame(
        sim_summary$annual_ci
      ),
      by = c(
        "year",
        "scenario"
      )
    ) %>%
    mutate(

      scenario =
        factor(
          scenario,
          levels =
            scenario_levels
        )
    )


  # ==========================================================
  # 6.12 HISTORICAL EUROPE LINE
  #
  # Keep the historical part based on original regional
  # attributable deaths, aggregated to Europe.
  # ==========================================================
  
  hist_df <-
    df_nuts %>%
    filter(
      year <=
        2025,
      year >=
        2017
    ) %>%
    group_by(
      year
    ) %>%
    summarise(
      
      an =
        sum(
          an_total_value,
          na.rm = TRUE
        ),
      
      an_low =
        sum(
          an_total_low,
          na.rm = TRUE
        ),
      
      an_high =
        sum(
          an_total_high,
          na.rm = TRUE
        ),
      
      .groups =
        "drop"
    )
  
  
  # ==========================================================
  # 6.13 ANNUAL LINE PLOT
  # ==========================================================
  
  plot_df <-
    scenario_df %>%
    filter(
      scenario %in%
        c(
          "Immediate Attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
    )
  
  
  lines_plot[[
    pvar
  ]] <-
    ggplot() +
    
    geom_line(
      data =
        hist_df,
      aes(
        x =
          year,
        y =
          an
      ),
      color =
        "black",
      linewidth =
        1.2,
      show.legend =
        FALSE
    ) +
    
    geom_ribbon(
      data =
        hist_df,
      aes(
        x =
          year,
        ymin =
          an_low,
        ymax =
          an_high
      ),
      alpha =
        0.1,
      fill =
        "black",
      show.legend =
        FALSE
    ) +
    
    geom_ribbon(
      data =
        plot_df,
      aes(
        x =
          year,
        ymin =
          an_low,
        ymax =
          an_high,
        fill =
          scenario
      ),
      alpha =
        0.1,
      color =
        NA,
      show.legend =
        FALSE
    ) +
    
    geom_line(
      data =
        plot_df,
      aes(
        x =
          year,
        y =
          an,
        color =
          scenario
      ),
      linewidth =
        1.2
    ) +
    
    geom_vline(
      xintercept =
        2030,
      linetype =
        "dashed",
      color =
        "red"
    ) +
    
    labs(
      x =
        "Year",
      y =
        paste(
          pvar,
          "attributable deaths\nabove EU 2030 standard"
        ),
      color =
        "Policy pathway",
      fill =
        "Policy pathway"
    ) +
    
    theme_minimal(
      base_size =
        14
    ) +
    
    theme(
      plot.title =
        element_text(
          face =
            "bold",
          size =
            16,
          hjust =
            0
        ),
      axis.title.x =
        element_text(
          margin =
            margin(
              t =
                8
            )
        ),
      axis.title.y =
        element_text(
          margin =
            margin(
              r =
                8
            )
        ),
      legend.title =
        element_text(
          face =
            "bold"
        ),
      legend.position =
        "bottom",
      legend.byrow =
        TRUE,
      panel.grid.minor =
        element_blank(),
      panel.grid.major.x =
        element_line(
          color =
            "grey85"
        ),
      panel.grid.major.y =
        element_line(
          color =
            "grey90"
        )
    ) +
    
    scale_color_manual(
      values =
        c(
          "Immediate Attainment (2026)" =
            "#228833",
          "Attainment by 2030" =
            "#4477AA",
          "Historical trend" =
            "black",
          "Attainment by 2035" =
            "#EEAA33",
          "Constant 2025 until 2030" =
            "#CC6677",
          "Constant 2025" =
            "#AA4499"
        )
    ) +
    
    scale_fill_manual(
      values =
        c(
          "Immediate Attainment (2026)" =
            "#228833",
          "Attainment by 2030" =
            "#4477AA",
          "Historical trend" =
            "black",
          "Attainment by 2035" =
            "#EEAA33",
          "Constant 2025 until 2030" =
            "#CC6677",
          "Constant 2025" =
            "#AA4499"
        )
    )
  
  
  fig_dir <-
    paste0(
      outdir,
      "explore_figures/short_term_AN_"
    )
  
  
  ggsave(
    filename =
      paste0(
        fig_dir,
        "lines_",
        pvar,
        ".pdf"
      ),
    plot =
      lines_plot[[
        pvar
      ]],
    width =
      8,
    height =
      5
  )
  
  
  # ==========================================================
  # 6.14 CUMULATIVE LINE PLOT
  # ==========================================================
  #
  # IMPORTANT:
  # cumulative CI = quantile of cumulative burden within each
  # simulation draw, NOT cumsum of annual CI limits.
  # ==========================================================

  plot_df_cum <-
    scenario_df %>%
    filter(
      year %in%
        ANALYSIS_YEARS
    ) %>%
    filter(
      scenario %in%
        c(
          "Immediate Attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
    ) %>%
    arrange(
      scenario,
      year
    ) %>%
    group_by(
      scenario
    ) %>%
    mutate(
      cum_an =
        cumsum(
          an
        )
    ) %>%
    ungroup() %>%
    select(
      -an_low,
      -an_high
    ) %>%
    left_join(
      as.data.frame(
        sim_summary$cumulative_eu_ci
      ),
      by = c(
        "year",
        "scenario"
      )
    )


  anchor_2025 <-
    scenario_df %>%
    filter(
      year ==
        2025,
      scenario %in%
        c(
          "Immediate Attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
    ) %>%
    mutate(
      cum_an =
        0,
      cum_an_low =
        0,
      cum_an_high =
        0
    )


  plot_df_cum <-
    bind_rows(
      anchor_2025,
      plot_df_cum
    ) %>%
    arrange(
      scenario,
      year
    )


  cumu_plot[[
    pvar
  ]] <-
    ggplot(
      plot_df_cum,
      aes(
        x =
          year,
        y =
          cum_an,
        color =
          scenario,
        fill =
          scenario
      )
    ) +
    
    geom_ribbon(
      aes(
        ymin =
          cum_an_low,
        ymax =
          cum_an_high
      ),
      alpha =
        0.12,
      colour =
        NA
    ) +
    
    geom_line(
      linewidth =
        1.2
    ) +
    
    geom_vline(
      xintercept =
        2030,
      linetype =
        "dashed",
      linewidth =
        0.6,
      colour =
        "#D55E00"
    ) +
    
    scale_x_continuous(
      breaks =
        2025:2035,
      expand =
        expansion(
          mult =
            c(
              0.01,
              0.02
            )
        )
    ) +
    
    scale_y_continuous(
      labels =
        label_comma(),
      expand =
        expansion(
          mult =
            c(
              0,
              0.05
            )
        )
    ) +
    
    scale_color_manual(
      values =
        c(
          "Immediate Attainment (2026)" =
            "#228833",
          "Attainment by 2030" =
            "#4477AA",
          "Historical trend" =
            "black",
          "Attainment by 2035" =
            "#EEAA33",
          "Constant 2025" =
            "#AA4499"
        )
    ) +
    
    scale_fill_manual(
      values =
        c(
          "Immediate Attainment (2026)" =
            "#228833",
          "Attainment by 2030" =
            "#4477AA",
          "Historical trend" =
            "black",
          "Attainment by 2035" =
            "#EEAA33",
          "Constant 2025" =
            "#AA4499"
        )
    ) +
    
    labs(
      title =
        paste0(
          "Cumulative ",
          pvar,
          " mortality burden, 2026–2035"
        ),
      subtitle =
        "Projected attributable deaths above the EU 2030 standard under alternative policy pathways",
      x =
        "Year",
      y =
        paste0(
          "Cumulative ",
          pvar,
          " attributable deaths"
        ),
      color =
        NULL,
      fill =
        NULL,
      caption =
        "Shaded areas indicate 95% confidence intervals. Vertical dashed line marks 2030."
    ) +
    
    coord_cartesian(
      clip =
        "off"
    ) +
    
    theme_classic(
      base_size =
        12
    ) +
    
    theme(
      plot.title =
        element_text(
          face =
            "bold",
          size =
            15,
          hjust =
            0
        ),
      plot.subtitle =
        element_text(
          size =
            11,
          hjust =
            0,
          margin =
            margin(
              b =
                10
            )
        ),
      axis.title.x =
        element_text(
          size =
            12,
          margin =
            margin(
              t =
                8
            )
        ),
      axis.title.y =
        element_text(
          size =
            12,
          margin =
            margin(
              r =
                10
            )
        ),
      axis.text =
        element_text(
          size =
            10,
          colour =
            "black"
        ),
      plot.caption =
        element_text(
          size =
            9,
          colour =
            "grey35",
          hjust =
            0
        ),
      panel.grid =
        element_blank(),
      legend.position =
        "bottom",
      legend.direction =
        "horizontal",
      legend.box =
        "horizontal",
      legend.text =
        element_text(
          size =
            10
        ),
      legend.key.width =
        unit(
          1.5,
          "cm"
        )
    ) +
    
    guides(
      color =
        guide_legend(
          nrow =
            2,
          byrow =
            TRUE,
          override.aes =
            list(
              linewidth =
                1.5
            )
        ),
      fill =
        "none"
    )
  
  
  fig_dir <-
    paste0(
      outdir,
      "explore_figures/short_term_cumulative_AN_"
    )
  
  
  ggsave(
    filename =
      paste0(
        fig_dir,
        "cumu_",
        pvar,
        ".pdf"
      ),
    plot =
      cumu_plot[[
        pvar
      ]],
    width =
      8,
    height =
      5
  )
  
  
  # ==========================================================
  # 6.15 REGIONAL MAP DATA
  # ==========================================================
  
  accum_AR_reg <-
    nuts_scenario_df %>%
    filter(
      year %in%
        ANALYSIS_YEARS
    ) %>%
    left_join(
      
      df_nuts %>%
        select(
          reg,
          year,
          pop
        ) %>%
        distinct(
          reg,
          year,
          .keep_all =
            TRUE
        ),
      
      by =
        c(
          "reg",
          "year"
        )
    ) %>%
    group_by(
      reg,
      scenario
    ) %>%
    summarise(
      
      AR =
        sum(
          an /
            pop *
            1e6,
          na.rm =
            TRUE
        ),
      
      .groups =
        "drop"
    )
  
  
  AR_current_df <-
    accum_AR_reg %>%
    filter(
      scenario ==
        "Historical trend"
    )
  
  
  AR_diff_reg_df <-
    accum_AR_reg %>%
    filter(
      scenario %in%
        c(
          "Historical trend",
          "Attainment by 2030"
        )
    ) %>%
    select(
      reg,
      scenario,
      AR
    ) %>%
    pivot_wider(
      names_from =
        scenario,
      values_from =
        AR
    ) %>%
    mutate(
      
      AR_diff =
        `Historical trend` -
        `Attainment by 2030`
    ) %>%
    select(
      reg,
      AR_diff
    )
  
  
  AR_diff_reg_df_delay <-
    accum_AR_reg %>%
    filter(
      scenario %in%
        c(
          "Attainment by 2035",
          "Attainment by 2030"
        )
    ) %>%
    select(
      reg,
      scenario,
      AR
    ) %>%
    pivot_wider(
      names_from =
        scenario,
      values_from =
        AR
    ) %>%
    mutate(
      
      AR_diff =
        `Attainment by 2035` -
        `Attainment by 2030`
    ) %>%
    select(
      reg,
      AR_diff
    )
  
  
  # ==========================================================
  # 6.16 MAPS
  # ==========================================================
  
  if (
    max(
      AR_diff_reg_df$AR_diff,
      na.rm =
      TRUE
    ) >
    1
  ) {
    
    avoid_maps_plot[[
      pvar
    ]] <-
      plot_policy_map(
        data =
          AR_diff_reg_df,
        pvar =
          pvar,
        title_text =
          paste(
            "Preventable deaths per million from",
            pvar,
            "\nunder Attainment by 2030"
          ),
        palette_rev =
          TRUE,
        zero_col =
          "palegreen3"
      )
    
    
    tmap_save(
      avoid_maps_plot[[
        pvar
      ]],
      filename =
        paste0(
          fig_dir,
          "map_avoid_",
          pvar,
          ".pdf"
        ),
      width =
        6,
      height =
        5
    )
  }
  
  
  if (
    max(
      AR_diff_reg_df_delay$AR_diff,
      na.rm =
      TRUE
    ) >
    1
  ) {
    
    delay_maps_plot[[
      pvar
    ]] <-
      plot_policy_map(
        data =
          AR_diff_reg_df_delay,
        pvar =
          pvar,
        title_text =
          paste(
            "Extra deaths per million from",
            pvar,
            "\nunder delayed Attainment"
          ),
        palette_rev =
          FALSE,
        zero_col =
          "palegreen3",
        zero_label =
          "No added burden"
      )
    
    
    tmap_save(
      delay_maps_plot[[
        pvar
      ]],
      filename =
        paste0(
          fig_dir,
          "map_delay_",
          pvar,
          ".pdf"
        ),
      width =
        6,
      height =
        5
    )
  }
  
  
  if (
    max(
      AR_current_df$AR,
      na.rm =
      TRUE
    ) >
    1
  ) {
    
    current_maps_plot[[
      pvar
    ]] <-
      plot_policy_map(
        data =
          AR_current_df,
        pvar =
          pvar,
        var0 =
          "AR",
        title_text =
          paste(
            "Excess deaths per million from",
            pvar,
            "\nabove EU 2030 under historical trend"
          ),
        palette_rev =
          FALSE,
        zero_col =
          "palegreen3"
      )
    
    
    tmap_save(
      current_maps_plot[[
        pvar
      ]],
      filename =
        paste0(
          fig_dir,
          "map_current_",
          pvar,
          ".pdf"
        ),
      width =
        6,
      height =
        5
    )
  }
  
  
  # ==========================================================
  # 6.17 EUROPE PAPER TABLE
  # ==========================================================

  paragraph_check_shortterm <-
    eu_table %>%
    mutate(

      cumulative_deaths =
        fmt_ci(
          total_an,
          total_an_low,
          total_an_high
        ),

      additional_vs_gradual =
        ifelse(
          scenario ==
            policy_ref,
          "Reference",
          paste0(
            fmt_ci(
              diff_vs_policy,
              diff_policy_low,
              diff_policy_high
            ),
            "; ",
            ifelse(
              diff_vs_policy >=
                0,
              "+",
              ""
            ),
            round(
              pct_vs_policy
            ),
            "%"
          )
        ),

      avoided_vs_current_trend =
        ifelse(
          scenario ==
            trend_ref,
          "Reference",
          paste0(
            fmt_ci(
              avoided_vs_trend,
              avoided_trend_low,
              avoided_trend_high
            ),
            "; ",
            round(
              pct_avoided_vs_trend
            ),
            "%"
          )
        )
    ) %>%
    filter(
      scenario !=
        "Immediate Attainment (2026)"
    ) %>%
    select(
      scenario,
      cumulative_deaths,
      additional_vs_gradual,
      avoided_vs_current_trend
    )


  write.csv(
    paragraph_check_shortterm,
    paste0(
      outdir,
      "explore_table/fig6_short_term_an_policy_",
      pvar,
      "2026_2035_EU.csv"
    ),
    row.names =
      FALSE
  )


  # ----------------------------------------------------------
  # Explicit paired-CI output for manuscript checking
  # ----------------------------------------------------------

  write.csv(
    eu_table %>%
      select(
        scenario,
        total_an,
        total_an_low,
        total_an_high,
        diff_vs_policy,
        diff_policy_low,
        diff_policy_high,
        pct_vs_policy,
        avoided_vs_trend,
        avoided_trend_low,
        avoided_trend_high,
        pct_avoided_vs_trend
      ),
    paste0(
      outdir,
      "explore_table/fig6_short_term_an_policy_",
      pvar,
      "2026_2035_EU_numeric_with_paired_CI.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 6.18 COUNTRY PAPER TABLE
  # ==========================================================

  att_table_country <-
    country_table %>%
    mutate(

      cumulative_deaths =
        sprintf(
          "%s (%s, %s)",
          fmt_n(
            total_an
          ),
          fmt_n(
            total_an_low
          ),
          fmt_n(
            total_an_high
          )
        ),

      additional_vs_gradual =
        ifelse(
          scenario ==
            policy_ref,
          "Reference",
          sprintf(
            "%s (%s, %s)",
            fmt_n(
              diff_vs_policy
            ),
            fmt_n(
              diff_policy_low
            ),
            fmt_n(
              diff_policy_high
            )
          )
        ),

      pct_vs_gradual =
        ifelse(
          scenario ==
            policy_ref,
          "Reference",
          paste0(
            round(
              pct_vs_policy,
              1
            ),
            "%"
          )
        )
    ) %>%
    arrange(
      country,
      scenario
    ) %>%
    filter(
      scenario !=
        "Immediate Attainment (2026)"
    ) %>%
    select(
      country,
      scenario,
      cumulative_deaths,
      additional_vs_gradual,
      pct_vs_gradual
    )


  write.csv(
    att_table_country,
    paste0(
      outdir,
      "explore_table/fig6_short_term_an_policy_",
      pvar,
      "2026_2035_country.csv"
    ),
    row.names =
      FALSE
  )


  # ==========================================================
  # 6.19 REGIONAL TABLE
  # ==========================================================
  
  write.csv(
    region_table,
    paste0(
      outdir,
      "explore_table/fig6_short_term_an_policy_",
      pvar,
      "2026_2035_region.csv"
    ),
    row.names =
      FALSE
  )
  
  
  # ==========================================================
  # 6.20 BAR PLOT OF EUROPE SCENARIOS
  # ==========================================================
  
  plot_bar_df <-
    eu_table %>%
    filter(
      scenario !=
        "Immediate Attainment (2026)"
    ) %>%
    mutate(
      
      scenario =
        factor(
          scenario,
          levels =
            c(
              "Historical trend",
              "Attainment by 2030",
              "Attainment by 2035",
              "Constant 2025 until 2030",
              "Constant 2025"
            )
        ),
      
      diff_label =
        case_when(
          
          scenario ==
            "Attainment by 2030" ~
            "Reference",
          
          diff_vs_policy >
            0 ~
            paste0(
              "+",
              fmt_n(
                diff_vs_policy
              )
            ),
          
          diff_vs_policy <
            0 ~
            fmt_n(
              diff_vs_policy
            ),
          
          TRUE ~
            "0"
        )
    )
  
  
  p_bar <-
    ggplot(
      plot_bar_df,
      aes(
        x =
          scenario,
        y =
          total_an,
        fill =
          scenario
      )
    ) +
    
    geom_col(
      width =
        0.65
    ) +
    
    geom_errorbar(
      aes(
        ymin =
          total_an_low,
        ymax =
          total_an_high
      ),
      width =
        0.18,
      linewidth =
        0.4
    ) +
    
    geom_text(
      aes(
        label =
          fmt_n(
            total_an
          )
      ),
      vjust =
        -1.1,
      size =
        3
    ) +
    
    geom_text(
      aes(
        label =
          diff_label
      ),
      vjust =
        1.5,
      size =
        3,
      color =
        "white",
      fontface =
        "bold"
    ) +
    
    scale_fill_manual(
      values =
        c(
          "Historical trend" =
            "grey25",
          "Attainment by 2030" =
            "#4477AA",
          "Attainment by 2035" =
            "#EEAA33",
          "Constant 2025 until 2030" =
            "#CC6677",
          "Constant 2025" =
            "purple"
        ),
      guide =
        "none"
    ) +
    
    scale_y_continuous(
      labels =
        scales::comma,
      expand =
        expansion(
          mult =
            c(
              0,
              0.12
            )
        )
    ) +
    
    labs(
      y =
        "Cumulative attributable deaths, 2026–2035",
      x =
        NULL
    ) +
    
    theme_classic(
      base_size =
        10
    ) +
    
    theme(
      axis.text.x =
        element_text(
          angle =
            25,
          hjust =
            1
        ),
      axis.line.x =
        element_blank(),
      axis.ticks.x =
        element_blank()
    )
  
  
  ggsave(
    filename =
      paste0(
        fig_dir,
        "bar_total_",
        pvar,
        ".pdf"
      ),
    plot =
      p_bar,
    width =
      7,
    height =
      5
  )
}


# ============================================================
# 7. COMBINE MANUSCRIPT TABLES
# ============================================================

manuscript_short_eu <-
  bind_rows(
    manuscript_short_eu
  )


manuscript_short_country <-
  bind_rows(
    manuscript_short_country
  )


manuscript_short_region <-
  bind_rows(
    manuscript_short_region
  )


# ============================================================
# 8. SAVE PLOT OBJECTS
# ============================================================

saveRDS(
  list(
    lines_plot,
    avoid_maps_plot,
    current_maps_plot,
    delay_maps_plot,
    cumu_plot
  ),
  file =
    paste0(
      outdir,
      "/explore_figures/short_term_AN_plot.Rdata"
    )
)


# ============================================================
# 9. SAVE MANUSCRIPT RESULTS
# ============================================================

saveRDS(
  list(
    
    eu =
      manuscript_short_eu,
    
    country =
      manuscript_short_country,
    
    region =
      manuscript_short_region
    
  ),
  file.path(
    outdir,
    "manuscript_short_term_results.rds"
  )
)


# ============================================================
# 10. FINAL ADDITIVITY CHECK FOR ALL POLLUTANTS
# ============================================================

final_country_check <-
  manuscript_short_country %>%
  group_by(
    pollutant,
    scenario
  ) %>%
  summarise(
    
    country_sum =
      sum(
        total_an,
        na.rm =
          TRUE
      ),
    
    .groups =
      "drop"
  )


final_check <-
  manuscript_short_eu %>%
  select(
    pollutant,
    scenario,
    EU_total =
      total_an
  ) %>%
  left_join(
    final_country_check,
    by =
      c(
        "pollutant",
        "scenario"
      )
  ) %>%
  mutate(
    
    difference =
      EU_total -
      country_sum
  )


print(
  final_check
)


if (
  any(
    abs(
      final_check$difference
    ) >
    1e-6,
    na.rm =
    TRUE
  )
) {
  
  stop(
    "FINAL CHECK FAILED: EU totals are not equal to the sum of country totals."
  )
  
} else {
  
  message(
    "\n=============================================="
  )
  
  message(
    "FINAL CHECK PASSED"
  )
  
  message(
    "EU = sum(country) for all pollutants/scenarios."
  )
  
  message(
    "=============================================="
  )
}


# ============================================================
# 11. SPECIAL CHECK:
# TOP 5 VS TOTAL FOR DELAYED ATTAINMENT
# ============================================================

delayed_check <-
  manuscript_short_country %>%
  filter(
    scenario ==
      "Attainment by 2035"
  ) %>%
  group_by(
    pollutant
  ) %>%
  arrange(
    pollutant,
    desc(
      diff_vs_policy
    )
  ) %>%
  summarise(
    
    top5 =
      sum(
        head(
          diff_vs_policy,
          5
        ),
        na.rm =
          TRUE
      ),
    
    all_country =
      sum(
        diff_vs_policy,
        na.rm =
          TRUE
      ),
    
    minimum_country =
      min(
        diff_vs_policy,
        na.rm =
          TRUE
      ),
    
    number_negative =
      sum(
        diff_vs_policy <
          0,
        na.rm =
          TRUE
      ),
    
    .groups =
      "drop"
  )


delayed_check <-
  delayed_check %>%
  left_join(
    
    manuscript_short_eu %>%
      filter(
        scenario ==
          "Attainment by 2035"
      ) %>%
      select(
        pollutant,
        EU_delay =
          diff_vs_policy
      ),
    
    by =
      "pollutant"
  )


print(
  delayed_check
)


# ============================================================
# 12. BUILD COMBINED FIGURE 2
# ============================================================

SHORT_PLOT_RDS <- file.path(
  OUTDIR,
  "explore_figures",
  "short_term_AN_plot.Rdata"
)


LONG_PLOT_RDS <- file.path(
  TEST_ROOT,
  "03_long_term_policy",
  "explore_figures",
  "long_term_AN_plot.Rdata"
)


missing_plot_inputs <-
  c(
    SHORT_PLOT_RDS,
    LONG_PLOT_RDS
  )[
    !file.exists(
      c(
        SHORT_PLOT_RDS,
        LONG_PLOT_RDS
      )
    )
  ]


if (
  length(
    missing_plot_inputs
  ) >
  0L
) {
  
  stop(
    "Missing Figure 2 plot object(s): ",
    paste(
      missing_plot_inputs,
      collapse =
        ", "
    )
  )
}


short_plot <- readRDS(
  SHORT_PLOT_RDS
)


long_plot <- readRDS(
  LONG_PLOT_RDS
)


names(
  short_plot
) <- c(
  "lines_plot",
  "avoid_maps_plot",
  "current_maps_plot",
  "delay_maps_plot",
  "cumu_plot"
)


names(
  long_plot
) <-
  names(
    short_plot
  )


tmap_mode(
  "plot"
)


# ============================================================
# Figure 2 - long-term cumulative PM2.5
# ============================================================

line_grob_long <-
  ggplotGrob(
    
    long_plot[[
      "cumu_plot"
    ]][[
      "PM25"
    ]] +
      
      labs(
        title =
          NULL,
        subtitle =
          NULL,
        x =
          "Year",
        y =
          expression(
            "Cumulative PM"[
              2.5
            ] *
              " attributable deaths"
          ),
        caption =
          NULL
      ) +
      
      guides(
        colour =
          guide_legend(
            ncol =
              2,
            byrow =
              TRUE
          ),
        fill =
          guide_legend(
            ncol =
              2,
            byrow =
              TRUE
          )
      ) +
      
      theme_classic(
        base_size =
          12
      ) +
      
      theme(
        plot.title =
          element_blank(),
        plot.subtitle =
          element_blank(),
        plot.caption =
          element_blank(),
        axis.title =
          element_text(
            size =
              13
          ),
        axis.text =
          element_text(
            size =
              11
          ),
        legend.position =
          "bottom",
        legend.title =
          element_blank()
      )
  )


# ============================================================
# Figure 2 - short-term cumulative PM2.5
# ============================================================

line_grob_short <-
  ggplotGrob(
    
    short_plot[[
      "cumu_plot"
    ]][[
      "PM25"
    ]] +
      
      labs(
        title =
          NULL,
        subtitle =
          NULL,
        x =
          "Year",
        y =
          expression(
            "Cumulative PM"[
              2.5
            ] *
              " attributable deaths"
          ),
        caption =
          NULL
      ) +
      
      guides(
        colour =
          guide_legend(
            ncol =
              2,
            byrow =
              TRUE
          ),
        fill =
          guide_legend(
            ncol =
              2,
            byrow =
              TRUE
          )
      ) +
      
      theme_classic(
        base_size =
          12
      ) +
      
      theme(
        plot.title =
          element_blank(),
        plot.subtitle =
          element_blank(),
        plot.caption =
          element_blank(),
        axis.title =
          element_text(
            size =
              13
          ),
        axis.text =
          element_text(
            size =
              11
          ),
        legend.position =
          "bottom",
        legend.title =
          element_blank()
      )
  )


# ============================================================
# Figure 2 maps
# ============================================================

map_long <-
  long_plot[[
    "delay_maps_plot"
  ]][[
    "PM25"
  ]]


map_short <-
  short_plot[[
    "delay_maps_plot"
  ]][[
    "PM25"
  ]]


# ============================================================
# Save individual components
# ============================================================

fig2_dir <- file.path(
  OUTDIR,
  "explore_figures"
)


dir.create(
  fig2_dir,
  recursive =
    TRUE,
  showWarnings =
    FALSE
)


pdf(
  file.path(
    fig2_dir,
    "Figure2_longterm_line.pdf"
  ),
  width =
    8,
  height =
    6
)

grid.newpage()

grid.draw(
  line_grob_long
)

dev.off()


pdf(
  file.path(
    fig2_dir,
    "Figure2_shortterm_line.pdf"
  ),
  width =
    8,
  height =
    6
)

grid.newpage()

grid.draw(
  line_grob_short
)

dev.off()


if (
  !is.null(
    map_long
  )
) {
  
  tmap_save(
    map_long,
    filename =
      file.path(
        fig2_dir,
        "Figure2_longterm_map.pdf"
      ),
    width =
      7,
    height =
      6
  )
}


if (
  !is.null(
    map_short
  )
) {
  
  tmap_save(
    map_short,
    filename =
      file.path(
        fig2_dir,
        "Figure2_shortterm_map.pdf"
      ),
    width =
      7,
    height =
      6
  )
}


# ============================================================
# END
# ============================================================

message(
  "\nShort-term policy analysis completed successfully."
)

message(
  "Output directory: ",
  OUTDIR
)




SHORT_PLOT_RDS <- file.path(OUTDIR, "explore_figures", "short_term_AN_plot.Rdata")
LONG_PLOT_RDS <- file.path(TEST_ROOT, "03_long_term_policy", "explore_figures", "long_term_AN_plot.Rdata")
missing_plot_inputs <- c(SHORT_PLOT_RDS, LONG_PLOT_RDS)[!file.exists(c(SHORT_PLOT_RDS, LONG_PLOT_RDS))]
if (length(missing_plot_inputs) > 0L) {
  stop("Missing Figure 2 plot object(s): ", paste(missing_plot_inputs, collapse = ", "))
}
short_plot <- readRDS(SHORT_PLOT_RDS)
long_plot <- readRDS(LONG_PLOT_RDS)
names(short_plot) <- c("lines_plot",
                       "avoid_maps_plot",
                       "current_maps_plot",
                       "delay_maps_plot",
                       "cumu_plot")
names(long_plot) <- names(short_plot)
tmap_mode("plot")

line_grob_long <- ggplotGrob(long_plot[["cumu_plot"]][["PM25"]]+
                               labs(
                                 title = NULL,
                                 subtitle = NULL,
                                 x = "Year",
                                 y = expression("Cumulative PM"[2.5]*" attributable deaths"),
                                 caption = NULL
                               ) +
                               guides(
                                 colour = guide_legend(ncol = 2, byrow = TRUE),
                                 fill   = guide_legend(ncol = 2, byrow = TRUE)
                               ) +
                               theme_classic(base_size = 12) +
                               theme(
                                 plot.title = element_blank(),
                                 plot.subtitle = element_blank(),
                                 plot.caption = element_blank(),
                                 axis.title = element_text(size = 13),
                                 axis.text = element_text(size = 11),
                                 legend.position = "bottom",
                                 legend.title = element_blank(),
                                 legend.text = element_text(size = 10.5),
                                 legend.key.width = unit(1.0, "cm"),
                                 legend.box = "vertical",
                                 plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                               ))

# tmap map plot
map_grob_long <- grid.grabExpr({
  print(long_plot[["delay_maps_plot"]][["PM25"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})
# ggplot line plot
line_grob_short <- ggplotGrob(short_plot[["cumu_plot"]][["PM25"]]+
                                labs(
                                  title = NULL,
                                  subtitle = NULL,
                                  x = "Year",
                                  y = expression("Cumulative PM"[2.5]*" attributable deaths"),
                                  caption = NULL
                                ) +
                                guides(
                                  colour = guide_legend(ncol = 2, byrow = TRUE),
                                  fill   = guide_legend(ncol = 2, byrow = TRUE)
                                ) +
                                theme_classic(base_size = 12) +
                                theme(
                                  plot.title = element_blank(),
                                  plot.subtitle = element_blank(),
                                  plot.caption = element_blank(),
                                  axis.title = element_text(size = 13),
                                  axis.text = element_text(size = 11),
                                  legend.position = "bottom",
                                  legend.title = element_blank(),
                                  legend.text = element_text(size = 10.5),
                                  legend.key.width = unit(1.0, "cm"),
                                  legend.box = "vertical",
                                  plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                                ))

# tmap map plot
map_grob_short <- grid.grabExpr({
  print(short_plot[["delay_maps_plot"]][["PM25"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})

# Optional: add panel labels
line_grob_long <- grobTree(
  line_grob_long,
  textGrob(
    "a)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_long <- grobTree(
  map_grob_long,
  textGrob(
    "b)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)
line_grob_short <- grobTree(
  line_grob_short,
  textGrob(
    "c)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_short <- grobTree(
  map_grob_short,
  textGrob(
    "d)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

# Combine side by side
fig2_pm25 <- arrangeGrob(
  line_grob_long,
  map_grob_long,
  line_grob_short,
  map_grob_short,
  ncol = 2,
  widths = c(1.3, 1)
)

# Save PDF
pdf(
  file = paste0(outdir, "Fig2_PM25_cumulative_burden_delay_map.pdf"),
  width = 12,
  height = 10,
  useDingbats = FALSE
)

grid.draw(fig2_pm25)

dev.off()

####plot pm10
tmap_mode("plot")

line_grob_long <- ggplotGrob(long_plot[["cumu_plot"]][["PM10"]]+
                               labs(
                                 title = NULL,
                                 subtitle = NULL,
                                 x = "Year",
                                 y = expression("Cumulative PM"[10]*" attributable deaths"),
                                 caption = NULL
                               ) +
                               guides(
                                 colour = guide_legend(ncol = 2, byrow = TRUE),
                                 fill   = guide_legend(ncol = 2, byrow = TRUE)
                               ) +
                               theme_classic(base_size = 12) +
                               theme(
                                 plot.title = element_blank(),
                                 plot.subtitle = element_blank(),
                                 plot.caption = element_blank(),
                                 axis.title = element_text(size = 13),
                                 axis.text = element_text(size = 11),
                                 legend.position = "bottom",
                                 legend.title = element_blank(),
                                 legend.text = element_text(size = 10.5),
                                 legend.key.width = unit(1.0, "cm"),
                                 legend.box = "vertical",
                                 plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                               ))

# tmap map plot
map_grob_long <- grid.grabExpr({
  print(long_plot[["delay_maps_plot"]][["PM10"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})
# ggplot line plot
line_grob_short <- ggplotGrob(short_plot[["cumu_plot"]][["PM10"]]+
                                labs(
                                  title = NULL,
                                  subtitle = NULL,
                                  x = "Year",
                                  y = expression("Cumulative PM"[10]*" attributable deaths"),
                                  caption = NULL
                                ) +
                                guides(
                                  colour = guide_legend(ncol = 2, byrow = TRUE),
                                  fill   = guide_legend(ncol = 2, byrow = TRUE)
                                ) +
                                theme_classic(base_size = 12) +
                                theme(
                                  plot.title = element_blank(),
                                  plot.subtitle = element_blank(),
                                  plot.caption = element_blank(),
                                  axis.title = element_text(size = 13),
                                  axis.text = element_text(size = 11),
                                  legend.position = "bottom",
                                  legend.title = element_blank(),
                                  legend.text = element_text(size = 10.5),
                                  legend.key.width = unit(1.0, "cm"),
                                  legend.box = "vertical",
                                  plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                                ))

# tmap map plot
map_grob_short <- grid.grabExpr({
  print(short_plot[["delay_maps_plot"]][["PM10"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})

# Optional: add panel labels
line_grob_long <- grobTree(
  line_grob_long,
  textGrob(
    "a)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_long <- grobTree(
  map_grob_long,
  textGrob(
    "b)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)
line_grob_short <- grobTree(
  line_grob_short,
  textGrob(
    "c)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_short <- grobTree(
  map_grob_short,
  textGrob(
    "d)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

# Combine side by side
fig2_PM10 <- arrangeGrob(
  line_grob_long,
  map_grob_long,
  line_grob_short,
  map_grob_short,
  ncol = 2,
  widths = c(1.4, 1)
)

# Save PDF
pdf(
  file = paste0(outdir, "Fig2_PM10_cumulative_burden_delay_map.pdf"),
  width = 12,
  height = 10,
  useDingbats = FALSE
)

grid.draw(fig2_PM10)

dev.off()

####plot NO2
tmap_mode("plot")

line_grob_long <- ggplotGrob(long_plot[["cumu_plot"]][["NO2"]]+
                               labs(
                                 title = NULL,
                                 subtitle = NULL,
                                 x = "Year",
                                 y = expression("Cumulative NO"[2]*" attributable deaths"),
                                 caption = NULL
                               ) +
                               guides(
                                 colour = guide_legend(ncol = 2, byrow = TRUE),
                                 fill   = guide_legend(ncol = 2, byrow = TRUE)
                               ) +
                               theme_classic(base_size = 12) +
                               theme(
                                 plot.title = element_blank(),
                                 plot.subtitle = element_blank(),
                                 plot.caption = element_blank(),
                                 axis.title = element_text(size = 13),
                                 axis.text = element_text(size = 11),
                                 legend.position = "bottom",
                                 legend.title = element_blank(),
                                 legend.text = element_text(size = 10.5),
                                 legend.key.width = unit(1.0, "cm"),
                                 legend.box = "vertical",
                                 plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                               ))

# tmap map plot
map_grob_long <- grid.grabExpr({
  print(long_plot[["delay_maps_plot"]][["NO2"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})
# ggplot line plot
line_grob_short <- ggplotGrob(short_plot[["cumu_plot"]][["NO2"]]+
                                labs(
                                  title = NULL,
                                  subtitle = NULL,
                                  x = "Year",
                                  y = expression("Cumulative NO"[2]*" attributable deaths"),
                                  caption = NULL
                                ) +
                                guides(
                                  colour = guide_legend(ncol = 2, byrow = TRUE),
                                  fill   = guide_legend(ncol = 2, byrow = TRUE)
                                ) +
                                theme_classic(base_size = 12) +
                                theme(
                                  plot.title = element_blank(),
                                  plot.subtitle = element_blank(),
                                  plot.caption = element_blank(),
                                  axis.title = element_text(size = 13),
                                  axis.text = element_text(size = 11),
                                  legend.position = "bottom",
                                  legend.title = element_blank(),
                                  legend.text = element_text(size = 10.5),
                                  legend.key.width = unit(1.0, "cm"),
                                  legend.box = "vertical",
                                  plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
                                ))

# tmap map plot
map_grob_short <- grid.grabExpr({
  print(short_plot[["delay_maps_plot"]][["NO2"]]+
          tm_layout(
            main.title = "",
            legend.text.size = 0.95,
            legend.title.size = 1.0,
            inner.margins = c(0.04, 0.03, 0.05, 0.03)
          ))
})

# Optional: add panel labels
line_grob_long <- grobTree(
  line_grob_long,
  textGrob(
    "a)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_long <- grobTree(
  map_grob_long,
  textGrob(
    "b)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)
line_grob_short <- grobTree(
  line_grob_short,
  textGrob(
    "c)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_short <- grobTree(
  map_grob_short,
  textGrob(
    "d)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

# Combine side by side
fig2_NO2 <- arrangeGrob(
  line_grob_long,
  map_grob_long,
  line_grob_short,
  map_grob_short,
  ncol = 2,
  widths = c(1.4, 1)
)

# Save PDF
pdf(
  file = paste0(outdir, "Fig2_NO2_cumulative_burden_delay_map.pdf"),
  width = 12,
  height = 10,
  useDingbats = FALSE
)

grid.draw(fig2_NO2)

dev.off()

pollutant_key <- "O3"   

# ggplot line plot: short-term O3
line_grob_short <- ggplotGrob(
  short_plot[["cumu_plot"]][[pollutant_key]] +
    labs(
      title = NULL,
      subtitle = NULL,
      x = "Year",
      y = expression("Cumulative O"[3]*" attributable deaths"),
      caption = NULL
    ) +
    guides(
      colour = guide_legend(ncol = 2, byrow = TRUE),
      fill   = guide_legend(ncol = 2, byrow = TRUE)
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 10.5),
      legend.key.width = unit(1.0, "cm"),
      legend.box = "vertical",
      plot.margin = margin(t = 18, r = 14, b = 10, l = 12)
    )
)

# tmap map plot: short-term O3
map_grob_short <- grid.grabExpr({
  print(
    short_plot[["delay_maps_plot"]][[pollutant_key]] +
      tm_layout(
        main.title = "",
        legend.text.size = 0.95,
        legend.title.size = 1.0,
        inner.margins = c(0.04, 0.03, 0.05, 0.03)
      )
  )
})

# Add panel labels
line_grob_short <- grobTree(
  line_grob_short,
  textGrob(
    "a)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

map_grob_short <- grobTree(
  map_grob_short,
  textGrob(
    "b)",
    x = unit(0.01, "npc"),
    y = unit(0.98, "npc"),
    just = c("left", "top"),
    gp = gpar(fontface = "bold", fontsize = 16)
  )
)

# Combine side by side
fig2_O3 <- arrangeGrob(
  line_grob_short,
  map_grob_short,
  ncol = 2,
  widths = c(1.4, 1)
)

# Save PDF
pdf(
  file = paste0(outdir, "Fig2_O3_short_term_cumulative_burden_delay_map.pdf"),
  width = 12,
  height = 5.2,
  useDingbats = FALSE
)

grid.draw(fig2_O3)

dev.off()




# 
# # ============================================================
# # Manuscript Results paragraph: Figure 2
# # UPDATED FOR REGION -> COUNTRY -> EUROPE SHORT-TERM RESULTS
# # ============================================================
# 
# library(dplyr)
# library(stringr)
# 
# # ------------------------------------------------------------
# # Paths
# # ------------------------------------------------------------
# 
# TEST_ROOT <- file.path(
#   sub("/+$", "", FOLD_DATA),
#   "temp",
#   "zchen",
#   "testcode",
#   "output"
# )
# 
# LONG_DIR  <- file.path(TEST_ROOT, "03_long_term_policy")
# SHORT_DIR <- file.path(TEST_ROOT, "04_short_term_policy")
# 
# 
# # ------------------------------------------------------------
# # Load manuscript result objects
# # ------------------------------------------------------------
# 
# LONG <- readRDS(
#   file.path(
#     LONG_DIR,
#     "manuscript_long_term_results.rds"
#   )
# )
# 
# SHORT <- readRDS(
#   file.path(
#     SHORT_DIR,
#     "manuscript_short_term_results.rds"
#   )
# )
# 
# 
# long_eu      <- LONG$eu
# long_country <- LONG$country
# 
# short_eu      <- SHORT$eu
# short_country <- SHORT$country
# 
# 
# # ============================================================
# # Helpers
# # ============================================================
# 
# fmt_n <- function(x) {
# 
#   if (
#     length(x) == 0 ||
#     is.na(x)
#   ) {
#     return(NA_character_)
#   }
# 
#   format(
#     round(x),
#     big.mark = ",",
#     scientific = FALSE,
#     trim = TRUE
#   )
# }
# 
# 
# fmt_ci <- function(
#     x,
#     low,
#     high
# ) {
# 
#   if (
#     length(x) == 0 ||
#     is.na(x)
#   ) {
#     return(NA_character_)
#   }
# 
#   if (
#     length(low) == 0 ||
#     length(high) == 0 ||
#     is.na(low) ||
#     is.na(high)
#   ) {
# 
#     return(
#       fmt_n(x)
#     )
#   }
# 
#   paste0(
#     fmt_n(x),
#     " (95% CI: ",
#     fmt_n(low),
#     " to ",
#     fmt_n(high),
#     ")"
#   )
# }
# 
# 
# # ------------------------------------------------------------
# # Safe helper:
# # use CI columns if they exist;
# # otherwise return point estimate only.
# # ------------------------------------------------------------
# 
# fmt_from_df <- function(
#     df,
#     estimate_col,
#     low_col = NULL,
#     high_col = NULL
# ) {
# 
#   stopifnot(
#     nrow(df) == 1
#   )
# 
#   est <- df[[estimate_col]][1]
# 
#   if (
#     is.null(low_col) ||
#     is.null(high_col) ||
#     !(low_col %in% names(df)) ||
#     !(high_col %in% names(df))
#   ) {
# 
#     return(
#       fmt_n(est)
#     )
#   }
# 
# 
#   low  <- df[[low_col]][1]
#   high <- df[[high_col]][1]
# 
# 
#   fmt_ci(
#     est,
#     low,
#     high
#   )
# }
# 
# 
# # ------------------------------------------------------------
# # Make sure each requested result is exactly one row
# # ------------------------------------------------------------
# 
# get_one <- function(
#     dat,
#     pollutant_name,
#     scenario_name
# ) {
# 
#   out <- dat %>%
#     filter(
#       pollutant == pollutant_name,
#       scenario == scenario_name
#     )
# 
#   if (
#     nrow(out) != 1
#   ) {
# 
#     stop(
#       "Expected exactly one row for ",
#       pollutant_name,
#       " / ",
#       scenario_name,
#       ", but found ",
#       nrow(out),
#       "."
#     )
#   }
# 
#   out
# }
# 
# 
# # ============================================================
# # Country names
# # ============================================================
# 
# country_names <- c(
#   AL = "Albania",
#   AT = "Austria",
#   BA = "Bosnia and Herzegovina",
#   BE = "Belgium",
#   BG = "Bulgaria",
#   CH = "Switzerland",
#   CY = "Cyprus",
#   CZ = "Czechia",
#   DE = "Germany",
#   DK = "Denmark",
#   EE = "Estonia",
#   EL = "Greece",
#   GR = "Greece",
#   ES = "Spain",
#   FI = "Finland",
#   FR = "France",
#   HR = "Croatia",
#   HU = "Hungary",
#   IE = "Ireland",
#   IS = "Iceland",
#   IT = "Italy",
#   LI = "Liechtenstein",
#   LT = "Lithuania",
#   LU = "Luxembourg",
#   LV = "Latvia",
#   ME = "Montenegro",
#   MK = "North Macedonia",
#   MT = "Malta",
#   NL = "Netherlands",
#   NO = "Norway",
#   PL = "Poland",
#   PT = "Portugal",
#   RO = "Romania",
#   RS = "Serbia",
#   SE = "Sweden",
#   SI = "Slovenia",
#   SK = "Slovakia",
#   UK = "United Kingdom",
#   GB = "United Kingdom"
# )
# 
# 
# get_country_name <- function(x) {
# 
#   out <- unname(
#     country_names[
#       as.character(x)
#     ]
#   )
# 
#   ifelse(
#     is.na(out),
#     as.character(x),
#     out
#   )
# }
# 
# 
# # ============================================================
# # 0. BASIC CONSISTENCY CHECKS
# # ============================================================
# 
# cat("\n")
# cat("============================================================\n")
# cat("CHECKING SHORT-TERM REGION-AGGREGATED RESULTS\n")
# cat("============================================================\n\n")
# 
# 
# # ------------------------------------------------------------
# # Europe should equal sum of countries for every scenario
# # ------------------------------------------------------------
# 
# short_country_sum <- short_country %>%
#   group_by(
#     pollutant,
#     scenario
#   ) %>%
#   summarise(
#     country_total = sum(
#       total_an,
#       na.rm = TRUE
#     ),
#     .groups = "drop"
#   )
# 
# 
# short_additivity_check <- short_eu %>%
#   select(
#     pollutant,
#     scenario,
#     eu_total = total_an
#   ) %>%
#   left_join(
#     short_country_sum,
#     by = c(
#       "pollutant",
#       "scenario"
#     )
#   ) %>%
#   mutate(
#     difference =
#       eu_total -
#       country_total
#   )
# 
# 
# print(
#   short_additivity_check
# )
# 
# 
# if (
#   any(
#     abs(
#       short_additivity_check$difference
#     ) > 1e-6,
#     na.rm = TRUE
#   )
# ) {
# 
#   stop(
#     "SHORT-TERM ADDITIVITY CHECK FAILED: ",
#     "EU totals do not equal the sum of country totals."
#   )
# }
# 
# 
# cat(
#   "\nShort-term additivity check PASSED: ",
#   "EU = sum(country).\n\n",
#   sep = ""
# )
# 
# 
# # ============================================================
# # 1. PM2.5 HISTORICAL TREND
# # ============================================================
# 
# pm25_hist_long <- get_one(
#   long_eu,
#   "PM25",
#   "Historical trend"
# )
# 
# pm25_hist_short <- get_one(
#   short_eu,
#   "PM25",
#   "Historical trend"
# )
# 
# 
# # ============================================================
# # 2. PM2.5 ATTAINMENT BY 2030
# # ============================================================
# 
# pm25_2030_long <- get_one(
#   long_eu,
#   "PM25",
#   "Attainment by 2030"
# )
# 
# pm25_2030_short <- get_one(
#   short_eu,
#   "PM25",
#   "Attainment by 2030"
# )
# 
# 
# # ============================================================
# # 3. PM2.5 ATTAINMENT BY 2035
# # ============================================================
# 
# pm25_2035_long <- get_one(
#   long_eu,
#   "PM25",
#   "Attainment by 2035"
# )
# 
# pm25_2035_short <- get_one(
#   short_eu,
#   "PM25",
#   "Attainment by 2035"
# )
# 
# 
# # ============================================================
# # 4. PM2.5 CONSTANT 2025
# # ============================================================
# 
# pm25_constant_long <- get_one(
#   long_eu,
#   "PM25",
#   "Constant 2025"
# )
# 
# pm25_constant_short <- get_one(
#   short_eu,
#   "PM25",
#   "Constant 2025"
# )
# 
# 
# # ============================================================
# # 5. TOP 5 PM2.5 COUNTRIES — DELAYED ATTAINMENT
# # ============================================================
# 
# top5_long <- long_country %>%
#   filter(
#     pollutant == "PM25",
#     scenario == "Attainment by 2035"
#   ) %>%
#   arrange(
#     desc(diff_vs_policy)
#   ) %>%
#   slice_head(
#     n = 5
#   ) %>%
#   mutate(
#     country_name =
#       get_country_name(country)
#   )
# 
# 
# top5_short <- short_country %>%
#   filter(
#     pollutant == "PM25",
#     scenario == "Attainment by 2035"
#   ) %>%
#   arrange(
#     desc(diff_vs_policy)
#   ) %>%
#   slice_head(
#     n = 5
#   ) %>%
#   mutate(
#     country_name =
#       get_country_name(country)
#   )
# 
# 
# # ------------------------------------------------------------
# # Explicitly check top-5 short-term against Europe total
# # ------------------------------------------------------------
# 
# top5_short_sum <- sum(
#   top5_short$diff_vs_policy,
#   na.rm = TRUE
# )
# 
# all_country_short_sum <- short_country %>%
#   filter(
#     pollutant == "PM25",
#     scenario == "Attainment by 2035"
#   ) %>%
#   summarise(
#     x = sum(
#       diff_vs_policy,
#       na.rm = TRUE
#     )
#   ) %>%
#   pull(x)
# 
# 
# eu_short_delay <- pm25_2035_short$diff_vs_policy
# 
# 
# cat(
#   "PM2.5 short-term delayed burden check:\n"
# )
# 
# cat(
#   "  Europe total: ",
#   fmt_n(eu_short_delay),
#   "\n",
#   sep = ""
# )
# 
# cat(
#   "  Sum of all countries: ",
#   fmt_n(all_country_short_sum),
#   "\n",
#   sep = ""
# )
# 
# cat(
#   "  Sum of top 5 countries: ",
#   fmt_n(top5_short_sum),
#   "\n\n",
#   sep = ""
# )
# 
# 
# if (
#   abs(
#     eu_short_delay -
#     all_country_short_sum
#   ) > 1e-6
# ) {
# 
#   stop(
#     "PM2.5 delayed short-term burden does not equal ",
#     "the sum of country-level differences."
#   )
# }
# 
# 
# # ============================================================
# # 6. PM10 / NO2 DELAYED ATTAINMENT
# # ============================================================
# 
# pm10_2035_long <- get_one(
#   long_eu,
#   "PM10",
#   "Attainment by 2035"
# )
# 
# pm10_2035_short <- get_one(
#   short_eu,
#   "PM10",
#   "Attainment by 2035"
# )
# 
# 
# no2_2035_long <- get_one(
#   long_eu,
#   "NO2",
#   "Attainment by 2035"
# )
# 
# 
# # If you later want NO2 short-term as well:
# #
# # no2_2035_short <- get_one(
# #   short_eu,
# #   "NO2",
# #   "Attainment by 2035"
# # )
# 
# 
# # ============================================================
# # 7. O3 SHORT-TERM CONTRASTS
# # ============================================================
# 
# o3_hist <- get_one(
#   short_eu,
#   "O3",
#   "Historical trend"
# )
# 
# o3_constant <- get_one(
#   short_eu,
#   "O3",
#   "Constant 2025"
# )
# 
# o3_2035 <- get_one(
#   short_eu,
#   "O3",
#   "Attainment by 2035"
# )
# 
# 
# # ============================================================
# # PRINT MANUSCRIPT-READY RESULTS
# # ============================================================
# 
# cat("\n")
# cat("============================================================\n")
# cat("FIGURE 2 — UPDATED MANUSCRIPT NUMBERS\n")
# cat("============================================================\n\n")
# 
# 
# # ============================================================
# # Paragraph 1
# # ============================================================
# 
# cat(
#   "PM2.5 — HISTORICAL TREND\n\n"
# )
# 
# 
# cat(
#   "Long-term cumulative deaths: ",
#   fmt_from_df(
#     pm25_hist_long,
#     "total_an",
#     "total_an_low",
#     "total_an_high"
#   ),
#   "\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Short-term cumulative deaths: ",
#   fmt_from_df(
#     pm25_hist_short,
#     "total_an",
#     "total_an_low",
#     "total_an_high"
#   ),
#   "\n\n",
#   sep = ""
# )
# 
# 
# # ------------------------------------------------------------
# # Attainment by 2030 vs Historical trend
# # ------------------------------------------------------------
# 
# cat(
#   "ATTAINMENT BY 2030 vs HISTORICAL TREND\n\n"
# )
# 
# 
# cat(
#   "Long-term fewer deaths: ",
#   fmt_from_df(
#     pm25_2030_long,
#     "avoided_vs_trend",
#     "avoided_trend_low",
#     "avoided_trend_high"
#   ),
#   "; reduction = ",
#   round(
#     pm25_2030_long$pct_avoided_vs_trend
#   ),
#   "%\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Short-term fewer deaths: ",
#   fmt_from_df(
#     pm25_2030_short,
#     "avoided_vs_trend",
#     "avoided_trend_low",
#     "avoided_trend_high"
#   ),
#   "; reduction = ",
#   round(
#     pm25_2030_short$pct_avoided_vs_trend
#   ),
#   "%\n\n",
#   sep = ""
# )
# 
# 
# # ============================================================
# # Paragraph 2
# # ============================================================
# 
# cat(
#   "ATTAINMENT BY 2035 vs ATTAINMENT BY 2030\n\n"
# )
# 
# 
# cat(
#   "PM2.5 long-term additional deaths: ",
#   fmt_from_df(
#     pm25_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "; +",
#   round(
#     pm25_2035_long$pct_vs_policy
#   ),
#   "%\n",
#   sep = ""
# )
# 
# 
# cat(
#   "PM2.5 short-term additional deaths: ",
#   fmt_from_df(
#     pm25_2035_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "; +",
#   round(
#     pm25_2035_short$pct_vs_policy
#   ),
#   "%\n\n",
#   sep = ""
# )
# 
# 
# # ============================================================
# # Top countries
# # ============================================================
# 
# cat(
#   "Top five countries — LONG TERM:\n"
# )
# 
# 
# for (
#   i in seq_len(
#     nrow(top5_long)
#   )
# ) {
# 
#   cat(
#     i,
#     ". ",
#     top5_long$country_name[i],
#     ": ",
#     fmt_n(
#       top5_long$diff_vs_policy[i]
#     ),
#     "\n",
#     sep = ""
#   )
# }
# 
# 
# cat(
#   "\nTop five countries — SHORT TERM:\n"
# )
# 
# 
# for (
#   i in seq_len(
#     nrow(top5_short)
#   )
# ) {
# 
#   cat(
#     i,
#     ". ",
#     top5_short$country_name[i],
#     ": ",
#     fmt_n(
#       top5_short$diff_vs_policy[i]
#     ),
#     "\n",
#     sep = ""
#   )
# }
# 
# 
# # ============================================================
# # Constant 2025
# # ============================================================
# 
# cat(
#   "\nCONSTANT 2025 vs ATTAINMENT BY 2030\n\n"
# )
# 
# 
# cat(
#   "Long-term additional deaths: ",
#   fmt_from_df(
#     pm25_constant_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "; +",
#   round(
#     pm25_constant_long$pct_vs_policy
#   ),
#   "%\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Short-term additional deaths: ",
#   fmt_from_df(
#     pm25_constant_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "; +",
#   round(
#     pm25_constant_short$pct_vs_policy
#   ),
#   "%\n\n",
#   sep = ""
# )
# 
# 
# # ============================================================
# # Other pollutants
# # ============================================================
# 
# cat(
#   "OTHER POLLUTANTS — ATTAINMENT 2035 vs 2030\n\n"
# )
# 
# 
# cat(
#   "PM10 long-term additional deaths: ",
#   fmt_from_df(
#     pm10_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "\n",
#   sep = ""
# )
# 
# 
# cat(
#   "PM10 short-term additional deaths: ",
#   fmt_from_df(
#     pm10_2035_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "\n",
#   sep = ""
# )
# 
# 
# cat(
#   "NO2 long-term additional deaths: ",
#   fmt_from_df(
#     no2_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   "\n\n",
#   sep = ""
# )
# 
# 
# # ============================================================
# # Ozone
# # ============================================================
# 
# cat(
#   "O3 SHORT-TERM — vs ATTAINMENT BY 2030\n\n"
# )
# 
# 
# cat(
#   "Historical trend: ",
#   fmt_from_df(
#     o3_hist,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional deaths\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Constant 2025: ",
#   fmt_from_df(
#     o3_constant,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional deaths\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Attainment by 2035: ",
#   fmt_from_df(
#     o3_2035,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional deaths\n",
#   sep = ""
# )
# 
# 
# cat(
#   "\n============================================================\n"
# )
# 
# 
# # ============================================================
# # PRINT A MANUSCRIPT-STYLE PARAGRAPH AUTOMATICALLY
# # ============================================================
# 
# cat("\n\n")
# cat("============================================================\n")
# cat("MANUSCRIPT-STYLE TEXT\n")
# cat("============================================================\n\n")
# 
# 
# cat(
#   "Under Historical trend continuation, cumulative PM2.5-attributable mortality ",
#   "above the EU2030 standard would reach ",
#   fmt_from_df(
#     pm25_hist_long,
#     "total_an",
#     "total_an_low",
#     "total_an_high"
#   ),
#   " long-term and ",
#   fmt_from_df(
#     pm25_hist_short,
#     "total_an",
#     "total_an_low",
#     "total_an_high"
#   ),
#   " short-term deaths. ",
#   sep = ""
# )
# 
# 
# cat(
#   "Attainment by 2030 would reduce these burdens by ",
#   round(
#     pm25_2030_long$pct_avoided_vs_trend
#   ),
#   "% and ",
#   round(
#     pm25_2030_short$pct_avoided_vs_trend
#   ),
#   "%, corresponding to ",
#   fmt_from_df(
#     pm25_2030_long,
#     "avoided_vs_trend",
#     "avoided_trend_low",
#     "avoided_trend_high"
#   ),
#   " and ",
#   fmt_from_df(
#     pm25_2030_short,
#     "avoided_vs_trend",
#     "avoided_trend_low",
#     "avoided_trend_high"
#   ),
#   " fewer deaths, respectively.\n\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Relative to Attainment by 2030, Attainment by 2035 would result in ",
#   fmt_from_df(
#     pm25_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional long-term deaths (+",
#   round(
#     pm25_2035_long$pct_vs_policy
#   ),
#   "%) and ",
#   fmt_from_df(
#     pm25_2035_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional short-term deaths (+",
#   round(
#     pm25_2035_short$pct_vs_policy
#   ),
#   "%). ",
#   sep = ""
# )
# 
# 
# cat(
#   "The largest additional long-term burdens occurred in ",
#   paste0(
#     top5_long$country_name,
#     " (",
#     sapply(
#       top5_long$diff_vs_policy,
#       fmt_n
#     ),
#     ")",
#     collapse = ", "
#   ),
#   ", while the largest additional short-term burdens occurred in ",
#   paste0(
#     top5_short$country_name,
#     " (",
#     sapply(
#       top5_short$diff_vs_policy,
#       fmt_n
#     ),
#     ")",
#     collapse = ", "
#   ),
#   ".\n\n",
#   sep = ""
# )
# 
# 
# cat(
#   "Relative to Attainment by 2030, Constant 2025 would result in ",
#   fmt_from_df(
#     pm25_constant_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional long-term deaths (+",
#   round(
#     pm25_constant_long$pct_vs_policy
#   ),
#   "%) and ",
#   fmt_from_df(
#     pm25_constant_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional short-term deaths (+",
#   round(
#     pm25_constant_short$pct_vs_policy
#   ),
#   "%).\n\n",
#   sep = ""
# )
# 
# 
# cat(
#   "For PM10, Attainment by 2035 would be associated with ",
#   fmt_from_df(
#     pm10_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional long-term and ",
#   fmt_from_df(
#     pm10_2035_short,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " additional short-term deaths relative to Attainment by 2030. ",
#   "For NO2, the corresponding additional long-term burden would be ",
#   fmt_from_df(
#     no2_2035_long,
#     "diff_vs_policy",
#     "diff_policy_low",
#     "diff_policy_high"
#   ),
#   " deaths.\n",
#   sep = ""
# )
