# ============================================================
# REVIEWED COPY: Part 5.1 - long-term policy scenarios
# Outputs are redirected to Z:/temp/zchen/testcode 
# ============================================================

# Input and output roots
if (Sys.info()[4] %in% c(
  "isgws2023rocky", "balboa.isglobal.lan", "isgws07", "isgws07.isglobal.lan",
  "isgws08", "isgws08.isglobal.lan", "isgws09", "isgws09.isglobal.lan",
  "isgws10", "isgws10.isglobal.lan", "isgws11", "isgws11.isglobal.lan"
)) {
  FOLD_DATA <- "/PROJECTES/ADAPTATION/"
} else {
  FOLD_DATA <- "Z:/"
}

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(giscoR)
  library(sf); library(ggplot2); library(scales); library(stringr)
  library(tmap); library(grid); library(gridExtra);library(conflicted)
})

TEST_ROOT <- file.path(sub("/+$", "", FOLD_DATA), "temp", "zchen", "testcode","output")
OUTDIR <- file.path(TEST_ROOT, "03_long_term_policy")
outdir <- paste0(OUTDIR, "/")  # Kept for compatibility with existing paste0() calls.
CODE_DIR <- file.path(FOLD_DATA, "proj", "zchen", "P20251016policy_trend", "codes")
PART3_RDATA <- file.path(TEST_ROOT, "01_long_term_AN", "QML_annual_conc_long_term_AN_revised_20260814.Rdata")  

for (d in c(
  OUTDIR,
  file.path(OUTDIR, "explore_figures", "long_term_AN_"),
  file.path(OUTDIR, "explore_figures", "long_term_cumulative_AN_"),
  file.path(OUTDIR, "explore_table")
)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(PART3_RDATA)) stop("Run Part 3 first. Missing: ", PART3_RDATA)
load(PART3_RDATA)
source(file.path(CODE_DIR, "map_generator_tmap4.R"))

ANALYSIS_YEARS <- 2026:2035
DIFF_RHO <- 0  # Conservative default; can be changed to 0.5 for sensitivity analysis.

# Uploading newly created shapefile containing 654 regions of EARLY-ADAPT, NUTS2 - SK, NUTS1 - HU, NUTS0 - Europe
SFO_NUTS_EUROPE_NEW = sf::st_read( paste0(paste0(FOLD_DATA,"core/indata/shapefiles//europe_allnuts_gadm_2003_2021_nuts3_shap_complemented_low_v5.geojson")))
# Filtering countries to be able to draw country borders
SFO_COU_EUROPE_NEW <- subset(SFO_NUTS_EUROPE_NEW, LEVL_CODE == 0)
# Decreasing resolution for better manipulation and to adjust size of final maps
SFO_COU_EUROPE <- st_simplify(SFO_COU_EUROPE_NEW , dTolerance = 5000)
# Decreasing resolution for better manipulation and to adjust size of final maps
SFO_NUTS_EUROPE <- st_simplify(SFO_NUTS_EUROPE_NEW , dTolerance = 1000)

# Uploading newly created shapefile containing all the countries of the world
SFO_COU_WORLD_NEW = sf::st_read( paste0(paste0(FOLD_DATA,"core/indata/shapefiles/gadm_v41_gadm0_low_shap_merg.gpkg")))
# Changing CRS to be compatible with the previous shapefile 
SFO_COU_WORLD_NEW <- st_transform(SFO_COU_WORLD_NEW, 3035)
# Round coordinates to avoid losing some regions.
# The st_simplify can have issues in small polygons because it can take two points as the same and remove these polygons (it seems like it receives rounded coordinates), so the st_set_precision helps differentiate points
SFO_COU_WORLD_NEW <- st_set_precision(SFO_COU_WORLD_NEW, 100) |> st_make_valid()
# Decreasing resolution for better manipulation and to adjust size of final maps 
SFO_COU_WORLD <- st_simplify(SFO_COU_WORLD_NEW, dTolerance = 15000)

nice_breaks <- function(x, n = 6, q_low = 0.05, q_high = 0.95) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(c(-Inf, Inf))

  xmin <- stats::quantile(x, q_low, na.rm = TRUE)
  xmax <- stats::quantile(x, q_high, na.rm = TRUE)
  value_range <- xmax - xmin
  if (!is.finite(value_range) || value_range <= 0) {
    xmin <- min(x, na.rm = TRUE)
    xmax <- max(x, na.rm = TRUE)
    value_range <- xmax - xmin
  }
  if (!is.finite(value_range) || value_range <= 0) return(c(-Inf, xmax, Inf))

  raw_step <- value_range / n
  base <- 10^floor(log10(raw_step))
  candidates <- c(0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10) * base
  step <- candidates[which.min(abs(candidates - raw_step))]
  xmin_nice <- max(floor(xmin / step) * step, 0) + step
  xmax_nice <- ceiling(xmax / step) * step
  breaks <- seq(xmin_nice, xmax_nice, by = step)
  if (length(breaks) < 4L) {
    step <- step / 2
    breaks <- seq(floor(xmin / step) * step, ceiling(xmax / step) * step, by = step)
  }
  c(-Inf, breaks, Inf)
}
plot_policy_map <- function(data,
                            pvar,
                            var0 = "AR_diff",
                            title_text,
                            bi_col = FALSE,
                            palette_rev = TRUE,
                            zero_show = TRUE,
                            zero_col = "#1a9850",
                            breaks_override = NULL,
                            zero_label = "Attained"){
  
  if(bi_col){
    # Palette
    base_cols <- c("#08306b","#08519c","#2171b5","#4292c6","#6baed6","#9ecae1",
                   "#c6dbef","#deebf7","#f7fbff","#fff5f0","#fee0d2","#fcbba1",
                   "#fc9272","#fb6a4a","#ef3b2c","#cb181d","#a50f15","#67000d")
    
    
    palettes <- if(palette_rev){
      colorRampPalette(rev(base_cols))(39)
    } else {
      colorRampPalette(base_cols)(39)
    }
    mid = 0
  }else{
    palettes <- if(palette_rev){
      colorRampPalette(         
        c(
          "#deebf7",  # light blue
          "#9ecae1",
          "#6baed6",
          "#3182bd",
          "#08519c",
          "#08306b"   # deep blue
        ) )(30)   
    } else {
      colorRampPalette( 
        c(
          "#ffffcc",  # pale yellow
          "#ffeda0",
          "#fed976",
          "#feb24c",
          "#fd8d3c",
          "#f03b20",
          "#bd0026"   # deep red
        ) )(30)
    } 
    mid = NA  
  }
  
  
  # Prepare data
  CASE_DATA <- data %>%
    rename(NUTS_ID = reg,
           var = !!sym(var0))
  
  # Join to NUTS geometry
  SFO_NUTS_EUROPE0 <- SFO_NUTS_EUROPE[
    SFO_NUTS_EUROPE$NUTS_ID %in% CASE_DATA$NUTS_ID, ]
  
  SFO_NUTS_CASE <- merge(SFO_NUTS_EUROPE0, CASE_DATA, by = "NUTS_ID")
  
  breaks <- if(!is.null(breaks_override)){
    breaks_override
  } else {
    nice_breaks(CASE_DATA$var)
  }
  
  # Crop countries
  countries_europe <- st_crop(SFO_COU_WORLD, st_bbox(SFO_NUTS_CASE))
  
  # Title
  sTITLE <- paste(title_text)
  
  # Plot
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

# ------------------------------------------------------------
# Scenario generator function
# ------------------------------------------------------------
region_obtain_site <- function(country) {
  
  region <- country
  
  region[country %in% c(
    "LI", "BE", "AT", "CH", "CZ", "DE", "FR",
    "GB", "UK", "IE", "LU", "NL"
  )] <- "Western Europe"
  
  region[country %in% c(
    "BA", "BG", "HR", "RO", "SI", "SK", "HU",
    "TR", "AL", "RS", "ME", "MK", "PL"
  )] <- "Eastern Europe"
  
  region[country %in% c(
    "CY", "EL", "ES", "GI", "IT", "MT", "PT", "GR"
  )] <- "Southern Europe"
  
  region[country %in% c(
    "FI", "DK", "IS", "NO", "SE", "EE", "LT", "LV"
  )] <- "Northern Europe"
  
  return(region)
}
make_scenario_nuts <- function(df) {
  required_years <- 2025:2035
  counts <- table(df$year[df$year %in% required_years])
  if (!all(as.character(required_years) %in% names(counts)) || any(counts[as.character(required_years)] != 1L)) {
    stop("Each region/pollutant group must contain exactly one row for every year 2025-2035.")
  }
  
  # ----------------------------
  # Years
  # ----------------------------
  years <- 2026:2035
  years_full <- c(2025, years)
  
  # ----------------------------
  # Mortality (robust extraction)
  # ----------------------------
  mort_vec <- df %>%
    filter(year %in% years) %>%
    arrange(year) %>%
    pull(mort)
  
  mort0 <- df$mort[df$year == 2025]
  mort_full <- c(mort0, mort_vec)
  
  # ----------------------------
  # Anchor AF values
  # ----------------------------
  af2025 <- df$AF_EU2030[df$year == 2025]
  af2030 <- df$AF_EU2030[df$year == 2030]
  
  af2025_low  <- df$AF_EU2030_LCL[df$year == 2025]
  af2030_low  <- df$AF_EU2030_LCL[df$year == 2030]
  
  af2025_high <- df$AF_EU2030_UCL[df$year == 2025]
  af2030_high <- df$AF_EU2030_UCL[df$year == 2030]
  
  # ----------------------------
  # Full trend (2026–2035)
  # ----------------------------
  af_full <- df %>%
    filter(year %in% years) %>%
    arrange(year)
  
  af_full_mean  <- af_full$AF_EU2030
  af_full_low   <- af_full$AF_EU2030_LCL
  af_full_high  <- af_full$AF_EU2030_UCL
  # ----------------------------
  # S0 Immediate attainment
  # ----------------------------
  af_S0      <- rep(0, length(years))
  af_S0_low  <- rep(0, length(years))
  af_S0_high <- rep(0, length(years))
  
  # ----------------------------
  # S1 Gradual attainment to 2030
  # ----------------------------
  af_S1      <- ifelse(years < 2030, af2025 * (2030 - years) / (2030 - 2025), 0)
  af_S1_low  <- ifelse(years < 2030, af2025_low * (2030 - years) / (2030 - 2025), 0)
  af_S1_high <- ifelse(years < 2030, af2025_high * (2030 - years) / (2030 - 2025), 0)
  
  # ----------------------------
  # S2 Current trend
  # ----------------------------
  af_S2      <- af_full_mean
  af_S2_low  <- af_full_low
  af_S2_high <- af_full_high
  
  # Gradual attainment represents additional policy action on top of expected trends,
  # so follows whichever pathway gives the lower excess attributable fraction: the linear policy pathway or
  # the projected trend 
  af_S1      <- pmax(0, pmin(af_S1,      af_S2))
  af_S1_low  <- pmax(0, pmin(af_S1_low,  af_S2_low))
  af_S1_high <- pmax(0, pmin(af_S1_high, af_S2_high))
  # ----------------------------
  # S3 Attainment by 2035
  # ----------------------------
  af_S3      <- af_full_mean
  af_S3_low  <- af_full_low
  af_S3_high <- af_full_high
  
  idx <- years >= 2030
  
  af_S3[idx]      <- af2030 * (2035 - years[idx]) / (2035 - 2030)
  af_S3_low[idx]  <- af2030_low * (2035 - years[idx]) / (2035 - 2030) 
  af_S3_high[idx] <- af2030_high * (2035 - years[idx]) / (2035 - 2030) 
  ### same as Gradual attainment
  af_S3 <- pmax(0, pmin(af_S3, af_S2))

  af_S3_low <- pmax(
    0, pmin(af_S3_low, af_S2_low)
  )

  af_S3_high <- pmax(
    0, pmin(af_S3_high, af_S2_high)
  )
  # ----------------------------
  # S4 No action (2025 level until 2030, then decline)
  # ----------------------------
  af_S4      <- rep(af2025, length(years))
  af_S4_low  <- rep(af2025_low, length(years))
  af_S4_high <- rep(af2025_high, length(years))
  
  idx <- years > 2030
  
  af_S4[idx]      <- af2025 * (2035 - years[idx]) / (2035 - 2030)
  af_S4_low[idx]  <- af2025_low * (2035 - years[idx]) / (2035 - 2030) 
  af_S4_high[idx] <- af2025_high * (2035 - years[idx]) / (2035 - 2030) 
  
  # ----------------------------
  # S5 Constant 2025
  # ----------------------------
  af_S5      <- rep(af2025, length(years))
  af_S5_low  <- rep(af2025_low, length(years))
  af_S5_high <- rep(af2025_high, length(years))
  
  # ----------------------------
  # ADD 2025 anchor (for plotting continuity)
  # ----------------------------
  prepend_2025 <- function(x, x2025) c(x2025, x)
  
  af_S0      <- prepend_2025(af_S0, af2025)
  af_S0_low  <- prepend_2025(af_S0_low, af2025_low)
  af_S0_high <- prepend_2025(af_S0_high, af2025_high)
  
  af_S1      <- prepend_2025(af_S1, af2025)
  af_S1_low  <- prepend_2025(af_S1_low, af2025_low)
  af_S1_high <- prepend_2025(af_S1_high, af2025_high)
  
  af_S2      <- prepend_2025(af_S2, af2025)
  af_S2_low  <- prepend_2025(af_S2_low, af2025_low)
  af_S2_high <- prepend_2025(af_S2_high, af2025_high)
  
  af_S3      <- prepend_2025(af_S3, af2025)
  af_S3_low  <- prepend_2025(af_S3_low, af2025_low)
  af_S3_high <- prepend_2025(af_S3_high, af2025_high)
  
  af_S4      <- prepend_2025(af_S4, af2025)
  af_S4_low  <- prepend_2025(af_S4_low, af2025_low)
  af_S4_high <- prepend_2025(af_S4_high, af2025_high)
  
  af_S5      <- prepend_2025(af_S5, af2025)
  af_S5_low  <- prepend_2025(af_S5_low, af2025_low)
  af_S5_high <- prepend_2025(af_S5_high, af2025_high)
  
  # ----------------------------
  # Assemble dataset
  # ----------------------------
  
  out <- bind_rows(
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Immediate attainment (2026)",
           af = af_S0, af_low = af_S0_low, af_high = af_S0_high),
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Attainment by 2030",
           af = af_S1, af_low = af_S1_low, af_high = af_S1_high),
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Historical trend",
           af = af_S2, af_low = af_S2_low, af_high = af_S2_high),
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Attainment by 2035",
           af = af_S3, af_low = af_S3_low, af_high = af_S3_high),
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Constant 2025 until 2030",
           af = af_S4, af_low = af_S4_low, af_high = af_S4_high),
    
    tibble(year = years_full, mort = mort_full,
           scenario = "Constant 2025",
           af = af_S5, af_low = af_S5_low, af_high = af_S5_high)
    
  ) %>%
    mutate(
      an      = af* mort,
      an_low  = af_low * mort,
      an_high = af_high * mort
    )
  
  return(out)
}

lines_plot <- list()
cumu_plot <- list()
avoid_maps_plot <-list()
current_maps_plot <-list()
delay_maps_plot <-list()
# ============================================================
# Collect manuscript numbers across pollutants
# ============================================================
manuscript_long_eu <- list()
manuscript_long_country <- list()
pollutant_order <- c("pm25", "pm10", "no2", "o3_8h")
### ozone is not included because EU 2030 does not have its guidances
for(pvar in c( "PM25", "PM10",  "NO2")){##,"O3"
  # ------------------------------------------------------------
  # prepare for historical data
  # ------------------------------------------------------------  
  df_eu <- eu_QML %>%
    mutate(
      pollutant = factor(pollutant, levels = pollutant_order, labels = c( "PM25", "PM10",  "NO2",    "O3"))) %>%
    filter(sex == "allsex" & age =="allage" & cause=="allcause" & pollutant == pvar) %>%
    mutate(AF_EU2030_mean=AN_EU2030_mean/mort_total*100,
           AF_EU2030_LCL=AN_EU2030_LCL/mort_total*100,
           AF_EU2030_UCL=AN_EU2030_UCL/mort_total*100)
  # ------------------------------------------------------------
  # NUTS scenarios
  # ------------------------------------------------------------  
  
  df_nuts <- nuts_AN_QML %>%
    mutate(
      pollutant = factor(
        pollutant,
        levels = pollutant_order,
        labels = c("PM25", "PM10", "NO2", "O3")
      )
    ) %>%
    filter(
      sex == "allsex",
      age == "allage",
      cause == "allcause",
      pollutant == pvar
    ) 
  ### get the scenarios for nuts
  nuts_scenario_df <- df_nuts %>%
    group_by(reg) %>%
    group_split() %>%
    map_dfr(~{
      
      res <- make_scenario_nuts(.x)
      
      res$reg <- unique(.x$reg)
      
      res
      
    })
  # ------------------------------------------------------------
  # EU scenarios
  # ------------------------------------------------------------
  ### accumulative death rate
  scenario_df <- nuts_scenario_df %>%
    filter(year >= 2025, year <= 2035) %>%
    group_by(year, scenario) %>%
    dplyr::summarise(
      an = sum(an,na.rm=TRUE),
      an_low = sum(an_low,na.rm=TRUE),
      an_high = sum(an_high,na.rm=TRUE),
      mort = sum(mort,na.rm=TRUE),
      .groups="drop"
    )
  
  
  plot_df <- scenario_df %>%
    filter( scenario %in% c("Immediate attainment (2026)","Attainment by 2030","Historical trend","Attainment by 2035", "Constant 2025"))%>%
    mutate(
      scenario = factor(
        scenario,
        levels = c(
          "Immediate attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
      )
    )
  
  # Historical data: only current trend (reference) before 2025
  hist_df <- df_eu %>%
    filter(year <= 2025 & year>=2017) %>%
    rename(an = AN_EU2030_mean,
           an_low = AN_EU2030_LCL,
           an_high = AN_EU2030_UCL  )
  
  # ------------------------------------------------------------
  # Plot with CI
  # ------------------------------------------------------------
  
  lines_plot[[pvar]] <- ggplot() +
    
    # Historical observations
    geom_line(
      data = hist_df,
      aes(x = year, y = an),
      color = "black",
      linewidth = 1.2,
      show.legend = FALSE
    ) +
    
    # Scenario uncertainty ribbons
    geom_ribbon(
      data = hist_df,
      aes(x = year, ymin = an_low, ymax = an_high),
      alpha = 0.1,
      fill = "black",
      show.legend = FALSE
    ) +
    
    # Scenario uncertainty ribbons
    geom_ribbon(
      data = plot_df,
      aes(x = year, ymin = an_low, ymax = an_high, fill = scenario),
      alpha = 0.1,
      color = NA,
      show.legend = FALSE
    ) +
    
    # Scenario lines
    geom_line(
      data = plot_df,
      aes(x = year, y = an, color = scenario),
      linewidth = 1.2
    ) +
    # geom_point(
    #   data = plot_df,
    #   aes(x = year, y = an, color = scenario),
    #   size = 2
    # ) +
    
    geom_vline(
      xintercept = 2030,
      linetype = "dashed",
      color = "red"
    ) +
    
    labs(
      x = "Year",
      y = paste(pvar, "attributable deaths\n above EU 2030 standard"),
      color = "Policy pathway",
      fill = "Policy pathway",
      title = paste("Projected", pvar,
                    "mortality under alternative policy pathways")
    ) +
    
    
    theme_minimal(base_size = 14) +
    theme(
      plot.title    = element_text(face = "bold", size = 16, hjust = 0),
      axis.title.x  = element_text(margin = margin(t = 8)),
      axis.title.y  = element_text(margin = margin(r = 8)),
      legend.title  = element_text(face = "bold"),
      legend.position = "bottom",
      legend.byrow  = TRUE,
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "grey85"),
      panel.grid.major.y = element_line(color = "grey90")
    ) +
    
    
    scale_color_manual(
      values = c(
        "Immediate attainment (2026)" = "#228833",
        "Attainment by 2030" = "#4477AA",
        "Historical trend" = "black",
        "Attainment by 2035" = "#EEAA33",
        "Constant 2025 until 2030" = "#CC6677",
        "Constant 2025" = "#AA4499"
      ),
      guide = guide_legend(nrow = 3, byrow = TRUE)
    ) +
    
    scale_fill_manual(
      values = c(
        "Immediate attainment (2026)" = "#228833",
        "Attainment by 2030" = "#4477AA",
        "Historical trend" = "black",
        "Attainment by 2035" = "#EEAA33",
        "Constant 2025 until 2030" = "#CC6677",
        "Constant 2025" = "#AA4499"
      ),
      guide = guide_legend(nrow = 3, byrow = TRUE)
    )
  
  fig_dir <- paste0(outdir, "explore_figures/long_term_AN_")
  
  # save Line plot
  ggsave(
    filename = paste0(fig_dir, "lines_", pvar, ".pdf"),
    plot = lines_plot[[pvar]],
    width = 8,
    height = 5
  )
  # ------------------------------------------------------------
  # Convert annual burden to cumulative burden (2026–2035)
  # ------------------------------------------------------------
  
  plot_df <- scenario_df  %>%
    filter(year <= 2035 & year>=2026) %>%
    filter(
      scenario %in% c(
        "Immediate attainment (2026)",
        "Attainment by 2030",
        "Historical trend",
        "Attainment by 2035",
        "Constant 2025"
      )
    ) %>%
    mutate(
      scenario = factor(
        scenario,
        levels = c(
          "Immediate attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
      )
    ) %>%
    arrange(scenario, year) %>%
    group_by(scenario) %>%
    mutate(
      cum_an      = cumsum(an),
      cum_an_low  = cumsum(an_low),
      cum_an_high = cumsum(an_high)
    ) %>%
    ungroup()%>%
    bind_rows(
      scenario_df %>%
        filter(year == 2025) %>%
        filter(scenario %in% c(
          "Immediate attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )) %>%
        mutate(
          cum_an = 0,
          cum_an_low = 0,
          cum_an_high = 0
        )
    ) %>%
    mutate(
      scenario = factor(
        scenario,
        levels = c(
          "Immediate attainment (2026)",
          "Attainment by 2030",
          "Historical trend",
          "Attainment by 2035",
          "Constant 2025"
        )
      )
    ) %>%
    arrange(scenario, year)
  
  # ------------------------------------------------------------
  # Plot cumulative burden with 95% CI
  # ------------------------------------------------------------
  
  cumu_plot[[pvar]] <- ggplot(
    plot_df,
    aes(x = year, y = cum_an, color = scenario, fill = scenario)
  ) +
    
    # 95% CI ribbons
    geom_ribbon(
      aes(ymin = cum_an_low, ymax = cum_an_high),
      alpha = 0.12,
      colour = NA
    ) +
    
    # central estimate
    geom_line(linewidth = 1.2) +
    
    # reference line for 2030
    geom_vline(
      xintercept = 2030,
      linetype = "dashed",
      linewidth = 0.6,
      colour = "#D55E00"
    ) +
    
    scale_x_continuous(
      breaks = 2025:2035,
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    
    scale_y_continuous(
      labels = label_comma(),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_color_manual(
      values = c(
        "Immediate attainment (2026)"        = "#228833",
        "Attainment by 2030"         = "#4477AA",
        "Historical trend"                 = "black",
        "Attainment by 2035"      = "#EEAA33",
        "Constant 2025"    = "#AA4499"
      ),
      guide = guide_legend(nrow = 3, byrow = TRUE)
    ) +
    
    scale_fill_manual(
      values = c(
        "Immediate attainment (2026)"        = "#228833",
        "Attainment by 2030"         = "#4477AA",
        "Historical trend"                 = "black",
        "Attainment by 2035"      = "#EEAA33",
        "Constant 2025"    = "#AA4499"
      ),
      guide = guide_legend(nrow = 3, byrow = TRUE)
    )+
    labs(
      title = paste0("Cumulative ", pvar, " mortality burden, 2026–2035"),
      subtitle = "Projected attributable deaths above the EU 2030 standard under alternative policy pathways",
      x = "Year",
      y = paste0("Cumulative ", pvar, " attributable deaths"),
      color = NULL,
      fill = NULL,
      caption = "Shaded areas indicate 95% confidence intervals. Vertical dashed line marks 2030."
    ) +
    
    coord_cartesian(clip = "off") +
    
    theme_classic(base_size = 12) +
    theme(
      # text
      plot.title = element_text(face = "bold", size = 15, hjust = 0),
      plot.subtitle = element_text(size = 11, hjust = 0, margin = margin(b = 10)),
      axis.title.x = element_text(size = 12, margin = margin(t = 8)),
      axis.title.y = element_text(size = 12, margin = margin(r = 10)),
      axis.text = element_text(size = 10, colour = "black"),
      plot.caption = element_text(size = 9, colour = "grey35", hjust = 0),
      
      # axes
      axis.line = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks = element_line(linewidth = 0.4, colour = "black"),
      axis.ticks.length = unit(2.5, "mm"),
      
      # remove extra clutter
      panel.grid = element_blank(),
      
      # legend
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.text = element_text(size = 10),
      legend.key.width = unit(1.5, "cm"),
      legend.spacing.x = unit(0.4, "cm"),
      
      # margins
      plot.margin = margin(12, 16, 12, 12)
    ) +
    guides(
      color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = 1.5)),
      fill = "none"
    )
  
  
  fig_dir <- paste0(outdir, "explore_figures/long_term_cumulative_AN_")
  # save Line plot
  ggsave(
    filename = paste0(fig_dir, "cumu_", pvar, ".pdf"),
    plot = cumu_plot[[pvar]],
    width = 8,
    height = 5
  )
  ###prepare for the cumulative AR 2026-2035 maps
  
  ### accumulative death rate
  accum_AR_reg <- nuts_scenario_df %>%
    filter(year >= 2026, year <= 2035) %>%
    left_join(dplyr::select(df_nuts, reg, year, pop) %>%
                distinct(reg, year, .keep_all = TRUE), by=c("reg","year")) %>%
    group_by(reg, scenario) %>%
    summarise(
      an_total = sum(an),
      pop_mean = mean(pop),
      AR = an_total / pop_mean * 1e6,
      .groups="drop"
    )
  
  AR_current_df <- accum_AR_reg %>%
    filter(scenario %in% c(
      "Historical trend"
    )) 
  AR_diff_reg_df <- accum_AR_reg %>%
    filter(scenario %in% c(
      "Historical trend",
      "Attainment by 2030"
    )) %>%
    dplyr::select(reg, scenario, AR) %>%
    group_by(reg) %>%
    summarise(
      AR_diff = (AR[scenario == "Historical trend"] -
                   AR[scenario == "Attainment by 2030"]),
      .groups = "drop"
    )
  AR_diff_reg_df_delay <- accum_AR_reg %>%
    filter(scenario %in% c(
      "Attainment by 2035",
      "Attainment by 2030"
    )) %>%
    dplyr::select(reg, scenario, AR) %>%
    group_by(reg) %>%
    summarise(
      AR_diff = AR[scenario == "Attainment by 2035"] -
        AR[scenario == "Attainment by 2030"],
      .groups = "drop"
    )
  # SUPPLEMENTARY MAP: preventable-burden map.
  # Reviewers checking only the main Figure 2 may skip this map.
  avoid_maps_plot[[pvar]]<-plot_policy_map(
    data = AR_diff_reg_df,
    pvar = pvar,
    title_text = paste("Preventable deaths per million from", pvar,"\n under attainment by 2030"),
    palette_rev = TRUE
  )
  # #  Avoidable deaths map
  tmap_save(
    avoid_maps_plot[[pvar]],
    filename = paste0(fig_dir, "map_avoid_", pvar, ".pdf"),
    width = 6,
    height = 5
  )
  no2_breaks <- c(
    -Inf,
    10, 20, 50, 100, 150, 200,
    Inf
  )
  is_no2 <- tolower(pvar) == "no2"
  # MAIN-RESULT MAP: delayed-attainment burden used in Figure 2.
  delay_maps_plot[[pvar]]<-plot_policy_map(
    data = AR_diff_reg_df_delay,
    pvar = pvar,
    title_text = paste("Extra deaths per million from", pvar,"\n under delayed attainment"),
    palette_rev = FALSE,
    breaks_override = if(is_no2) no2_breaks else NULL,
    zero_col = "palegreen3",
    zero_label = "No added burden"
  )
  # #  Delay map
  tmap_save(
    delay_maps_plot[[pvar]],
    filename = paste0(fig_dir, "map_delay_", pvar, ".pdf"),
    width = 6,
    height = 5
  )
  # SUPPLEMENTARY MAP: current-trend excess burden.
  # Reviewers checking only the main Figure 2 may skip this map.
  current_maps_plot[[pvar]]<-plot_policy_map(
    data =  AR_current_df,
    pvar = pvar,
    var0 = "AR",
    title_text = paste("Excessive deaths per million from", pvar,"\n above EU 2030 under current trend"),
    palette_rev = FALSE
  )
  # # Current trend map
  tmap_save(
    current_maps_plot[[pvar]],
    filename = paste0(fig_dir, "map_current_", pvar, ".pdf"),
    width = 6,
    height = 5
  )
  
  
  ###prepare the table
  
  # ------------------------------------------------------------
  # Monte Carlo function: difference in attributable deaths
  # based on cumulative AF on the logit scale
  # ------------------------------------------------------------
  mc_diff_af_logit <- function(af1, l1, h1,
                               af0, l0, h0,
                               M,
                               rho = DIFF_RHO,
                               n = 10000,
                               seed = 123) {
    
    set.seed(seed)
    
    eps <- 1e-10
    
    clamp <- function(x) pmin(pmax(x, eps), 1 - eps)
    logit <- function(x) log(x / (1 - x))
    inv_logit <- function(x) 1 / (1 + exp(-x))
    
    af1 <- clamp(af1)
    l1  <- clamp(l1)
    h1  <- clamp(h1)
    af0 <- clamp(af0)
    l0  <- clamp(l0)
    h0  <- clamp(h0)
    
    mu1 <- logit(af1)
    sd1 <- abs(logit(h1) - logit(l1)) / 3.92
    
    mu0 <- logit(af0)
    sd0 <- abs(logit(h0) - logit(l0)) / 3.92
    
    z1 <- rnorm(n)
    z2 <- rnorm(n)
    
    theta1 <- mu1 + sd1 * z1
    theta0 <- mu0 + sd0 * (rho * z1 + sqrt(1 - rho^2) * z2)
    
    af1_sim <- inv_logit(theta1)
    af0_sim <- inv_logit(theta0)
    
    diff_an <- M * (af1_sim - af0_sim)
    
    tibble(
      mean  = M * (af1 - af0),
      lower = as.numeric(quantile(diff_an, 0.025, na.rm = TRUE)),
      upper = as.numeric(quantile(diff_an, 0.975, na.rm = TRUE))
    )
  }
  
  add_mc_ci_vs_reference <- function(df, ref_scenario, prefix) {
    
    ref <- df %>% filter(scenario == ref_scenario)
    
    ci_df <- map_dfr(seq_len(nrow(df)), function(i) {
      
      this_scenario <- as.character(df$scenario[i])
      
      if (this_scenario == ref_scenario) {
        return(tibble(
          "{prefix}_low" := NA_real_,
          "{prefix}_high" := NA_real_
        ))
      }
      
      if (df$cumulative_af[i] < 1e-10 && ref$cumulative_af < 1e-10) {
        return(tibble(
          "{prefix}_low" := 0,
          "{prefix}_high" := 0
        ))
      }
      
      ci <- mc_diff_af_logit(
        af1 = df$cumulative_af[i],
        l1  = df$cumulative_af_low[i],
        h1  = df$cumulative_af_high[i],
        af0 = ref$cumulative_af,
        l0  = ref$cumulative_af_low,
        h0  = ref$cumulative_af_high,
        M   = ref$total_mort,
        rho = DIFF_RHO,
        n = 10000
      )
      
      tibble(
        "{prefix}_low" := ci$lower,
        "{prefix}_high" := ci$upper
      )
    })
    
    bind_cols(df, ci_df)
  }
  
  # ------------------------------------------------------------
  # Formatting functions
  # ------------------------------------------------------------
  fmt_n <- function(x) {
    format(round(x), big.mark = ",", scientific = FALSE)
  }
  
  fmt_ci <- function(mean, low, high) {
    paste0(fmt_n(mean), " (95% CI: ", fmt_n(low), " to ", fmt_n(high), ")")
  }
  
  fmt_pct <- function(x) {
    paste0(round(x), "%")
  }
  ##Define scenario order and references
  scenario_levels <- c(
    "Immediate attainment (2026)",
    "Attainment by 2030",
    "Attainment by 2035",
    "Historical trend",
    "Constant 2025 until 2030",
    "Constant 2025"
  )
  
  policy_ref <- "Attainment by 2030"
  trend_ref  <- "Historical trend"
  
  # 1. Summarise scenarios
  att_table_eu_raw <- scenario_df %>%
    filter(year >= 2026, year <= 2035) %>%
    group_by(scenario) %>%
    summarise(
      total_mort = sum(mort, na.rm = TRUE),
      total_an = sum(an, na.rm = TRUE),
      total_an_low = sum(an_low, na.rm = TRUE),
      total_an_high = sum(an_high, na.rm = TRUE),
      
      cumulative_af = total_an / total_mort,
      cumulative_af_low = total_an_low / total_mort,
      cumulative_af_high = total_an_high / total_mort,
      
      annual_mean_an = mean(an, na.rm = TRUE),
      annual_mean_low = mean(an_low, na.rm = TRUE),
      annual_mean_high = mean(an_high, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      scenario = factor(scenario, levels = scenario_levels)
    ) %>%
    arrange(scenario)
  
  # 2. Baseline
  policy_baseline <- att_table_eu_raw %>%
    filter(scenario == policy_ref)
  
  trend_baseline <- att_table_eu_raw %>%
    filter(scenario == trend_ref)
  # 3. Differences vs baseline
  # current trend → gradual attainment: “could reduce this burden by…”
  # delayed/no action → gradual attainment: “additional deaths relative to gradual attainment”
  att_table_eu_check <- att_table_eu_raw %>%
    mutate(
      # Difference relative to Attainment by 2030
      diff_vs_policy = total_an - policy_baseline$total_an,
      pct_vs_policy = 100 * diff_vs_policy / policy_baseline$total_an,
      
      # Difference relative to current trend
      diff_vs_trend = total_an - trend_baseline$total_an,
      pct_vs_trend = 100 * diff_vs_trend / trend_baseline$total_an,
      
      # Deaths avoided compared with current trend
      avoided_vs_trend = trend_baseline$total_an - total_an,
      pct_avoided_vs_trend = 100 * avoided_vs_trend / trend_baseline$total_an
    )
  # 3. Differences vs baseline
  # att_table_eu <- att_table_eu %>%
  #   mutate(
  #     diff_total = total_an - baseline$total_an,
  #     pct_diff   = 100 * diff_total / baseline$total_an ### how much prop deaths can be removed if general attainment
  #   )
  # 4. calculate the ci, rho set as 0 assume independent across scenarios, which CI is most conservative
  att_table_eu_check <- att_table_eu_check %>%
    add_mc_ci_vs_reference(policy_ref, "diff_policy") %>%
    add_mc_ci_vs_reference(trend_ref, "diff_trend")
  ##For “avoided versus trend,” the sign is reversed:
  att_table_eu_check <- att_table_eu_check %>%
    mutate(
      avoided_trend_low = -diff_trend_high,
      avoided_trend_high = -diff_trend_low
    )
  
  # Save EU-level long-term results for manuscript
  manuscript_long_eu[[pvar]] <- att_table_eu_check %>%
    mutate(
      pollutant = pvar,
      scenario = as.character(scenario)
    ) %>%
    select(
      pollutant,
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
    )
  #5 format it for paper
  paragraph_check_longterm <- att_table_eu_check %>%
    mutate(
      cumulative_deaths = fmt_ci(total_an, total_an_low, total_an_high),
      
      additional_vs_gradual = ifelse(
        scenario == policy_ref,
        "Reference",
        paste0(
          fmt_n(diff_vs_policy),
          " (",
          fmt_n(diff_policy_low),
          " to ",
          fmt_n(diff_policy_high),
          "); ",
          ifelse(diff_vs_policy >= 0, "+", ""),
          round(pct_vs_policy),
          "%"
        )
      ),
      
      avoided_vs_current_trend = ifelse(
        scenario == trend_ref,
        "Reference",
        paste0(
          fmt_n(avoided_vs_trend),
          " (",
          fmt_n(avoided_trend_low),
          " to ",
          fmt_n(avoided_trend_high),
          "); ",
          round(pct_avoided_vs_trend),
          "%"
        )
      )
    ) %>%
    dplyr::select(
      scenario,
      cumulative_deaths,
      additional_vs_gradual,
      avoided_vs_current_trend
    )
  
  ## 5.1 Bar plot: cumulative attributable deaths by scenario
  
  plot_df <- att_table_eu_check %>%
    filter(scenario != "Immediate attainment (2026)") %>%
    mutate(
      scenario = factor(
        scenario,
        levels = c(
          "Historical trend",
          "Attainment by 2030",
          "Attainment by 2035",
          "Constant 2025 until 2030",
          "Constant 2025"
        )
      ),
      diff_label = case_when(
        scenario == "Attainment by 2030" ~ "Reference",
        diff_vs_policy > 0 ~ paste0("+", format(round(diff_vs_policy), big.mark = ",")),
        diff_vs_policy < 0 ~ format(round(diff_vs_policy), big.mark = ","),
        TRUE ~ "0"
      )
    )
  
  p_bar <- ggplot(plot_df, aes(x = scenario, y = total_an, fill = scenario)) +
    geom_col(width = 0.65) +
    geom_errorbar(
      aes(ymin = total_an_low, ymax = total_an_high),
      width = 0.18,
      linewidth = 0.4
    ) +
    geom_text(
      aes(label = format(round(total_an), big.mark = ",")),
      vjust = -1.1,
      size = 3
    ) +
    geom_text(
      aes(label = diff_label),
      vjust = 1.5,
      size = 3,
      color = "white",
      fontface = "bold"
    ) +
    scale_fill_manual(
      values = c(
        "Historical trend" = "grey25",
        "Attainment by 2030" = "#4477AA",
        "Attainment by 2035" = "#EEAA33",
        "Constant 2025 until 2030" = "#CC6677",
        "Constant 2025" = "purple"
      ),
      guide = "none"
    ) +
    scale_y_continuous(
      labels = scales::comma,
      expand = expansion(mult = c(0, 0.12))
    ) +
    labs(
      y = "Cumulative attributable deaths, 2026–2035",
      x = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 25, hjust = 1),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  # 5. Bar plot
  ggsave(
    filename = paste0(fig_dir, "bar_total_", pvar, ".pdf"),
    plot = p_bar,
    width = 7,
    height = 5
  )
  

  write.csv(paragraph_check_longterm, paste0(outdir, "explore_table/fig6_long_term_an_policy_",pvar,"2026_2035_EU.csv"),row.names = FALSE)

  # ========================================================================
  # SUPPLEMENTARY / APPENDIX OUTPUTS BEGIN
  # The main-result review may stop here. The remaining geozone/country
  # tables and additional scenario outputs are supplementary and can be
  # skipped unless the reviewer is checking appendix analyses.
  # ========================================================================

  # -------------------------------------------------------------------------
  # Regional / Geozone summary table for appendix
  # Cumulative attributable mortality: 2026–2035
  # -------------------------------------------------------------------------
  
  scenario_all_geozone <- nuts_scenario_df %>%
    mutate(
      country = substr(reg, 1, 2),
      geozone = region_obtain_site(country)
    ) %>%
    group_by(geozone, year, scenario) %>%
    summarise(
      an       = sum(an, na.rm = TRUE),
      an_low   = sum(an_low, na.rm = TRUE),
      an_high  = sum(an_high, na.rm = TRUE),
      mort     = sum(mort, na.rm = TRUE),
      .groups  = "drop"
    )
  
  # -------------------------------------------------------------------------
  # Regional cumulative burden table
  # -------------------------------------------------------------------------
  
  att_table_geozone_raw <- scenario_all_geozone %>%
    filter(year >= 2026, year <= 2035) %>%
    group_by(geozone, scenario) %>%
    summarise(
      total_mort = sum(mort, na.rm = TRUE),
      
      total_an      = sum(an, na.rm = TRUE),
      total_an_low  = sum(an_low, na.rm = TRUE),
      total_an_high = sum(an_high, na.rm = TRUE),
      
      cumulative_af      = total_an / total_mort,
      cumulative_af_low  = total_an_low / total_mort,
      cumulative_af_high = total_an_high / total_mort,
      
      annual_mean_an      = mean(an, na.rm = TRUE),
      annual_mean_low     = mean(an_low, na.rm = TRUE),
      annual_mean_high    = mean(an_high, na.rm = TRUE),
      
      .groups = "drop"
    ) %>%
    mutate(
      scenario = factor(
        scenario,
        levels = scenario_levels
      )
    )
  
  # -------------------------------------------------------------------------
  # Policy reference: Attainment by 2030
  # -------------------------------------------------------------------------
  
  baseline_geozone <- att_table_geozone_raw %>%
    filter(scenario == policy_ref) %>%
    dplyr::select(
      geozone,
      
      baseline_total = total_an,
      baseline_low   = total_an_low,
      baseline_high  = total_an_high,
      
      baseline_af      = cumulative_af,
      baseline_af_low  = cumulative_af_low,
      baseline_af_high = cumulative_af_high,
      
      baseline_mort = total_mort
    )
  
  # -------------------------------------------------------------------------
  # Add differences vs policy reference
  # -------------------------------------------------------------------------
  
  att_table_geozone <- att_table_geozone_raw %>%
    left_join(baseline_geozone, by = "geozone") %>%
    mutate(
      diff_vs_policy = total_an - baseline_total,
      pct_vs_policy  = 100 * diff_vs_policy / baseline_total
    )
  
  # -------------------------------------------------------------------------
  # Monte Carlo confidence intervals
  # -------------------------------------------------------------------------
  
  ci_geozone <- pmap_dfr(
    att_table_geozone,
    function(
    geozone,
    scenario,
    
    total_mort,
    total_an,
    total_an_low,
    total_an_high,
    
    cumulative_af,
    cumulative_af_low,
    cumulative_af_high,
    
    annual_mean_an,
    annual_mean_low,
    annual_mean_high,
    
    baseline_total,
    baseline_low,
    baseline_high,
    
    baseline_af,
    baseline_af_low,
    baseline_af_high,
    
    baseline_mort,
    
    diff_vs_policy,
    pct_vs_policy,
    ...
    ) {
      
      # Skip reference scenario
      if (scenario %in% c(
        "Immediate attainment (2026)",
        "Attainment by 2030"
      )) {
        return(
          tibble(
            diff_low = NA_real_,
            diff_high = NA_real_
          )
        )
      }
      
      # Handle near-zero AF
      if (cumulative_af < 1e-10 &&
          baseline_af < 1e-10) {
        return(
          tibble(
            diff_low = 0,
            diff_high = 0
          )
        )
      }
      
      ci <- mc_diff_af_logit(
        af1 = cumulative_af,
        l1  = cumulative_af_low,
        h1  = cumulative_af_high,
        
        af0 = baseline_af,
        l0  = baseline_af_low,
        h0  = baseline_af_high,
        
        M   = baseline_mort,
        rho = DIFF_RHO,
        n   = 10000
      )
      
      tibble(
        diff_low  = ci$lower,
        diff_high = ci$upper
      )
    }
  )
  
  att_table_geozone <- bind_cols(
    att_table_geozone,
    ci_geozone
  )
  
  # -------------------------------------------------------------------------
  # Percentage confidence intervals
  # -------------------------------------------------------------------------
  
  att_table_geozone <- att_table_geozone %>%
    mutate(
      pct_low  = 100 * diff_low / baseline_total,
      pct_high = 100 * diff_high / baseline_total
    )
  
  # -------------------------------------------------------------------------
  #  formatting
  # -------------------------------------------------------------------------
  
  att_table_geozone <- att_table_geozone %>%
    mutate(
      
      cumulative_deaths = sprintf(
        "%s (%s, %s)",
        format(round(total_an), big.mark = ","),
        format(round(total_an_low), big.mark = ","),
        format(round(total_an_high), big.mark = ",")
      ),
      
      annual_mean_deaths = sprintf(
        "%s (%s, %s)",
        format(round(annual_mean_an), big.mark = ","),
        format(round(annual_mean_low), big.mark = ","),
        format(round(annual_mean_high), big.mark = ",")
      ),
      
      additional_vs_gradual = ifelse(
        is.na(diff_low),
        "Reference",
        sprintf(
          "%s (%s, %s)",
          format(round(diff_vs_policy), big.mark = ","),
          format(round(diff_low), big.mark = ","),
          format(round(diff_high), big.mark = ",")
        )
      ),
      
      pct_vs_gradual = ifelse(
        is.na(pct_low),
        "Reference",
        sprintf(
          "%.1f%% (%.1f%%, %.1f%%)",
          pct_vs_policy,
          pct_low,
          pct_high
        )
      )
    ) %>%
    arrange(
      geozone,
      scenario
    ) %>%
    filter(
      scenario != "Immediate attainment (2026)"
    ) %>%
    dplyr::select(
      geozone,
      scenario,
      cumulative_deaths,
      annual_mean_deaths,
      additional_vs_gradual,
      pct_vs_gradual
    )
  
  # -------------------------------------------------------------------------
  # Export table
  # -------------------------------------------------------------------------
  
  write.csv(att_table_geozone, paste0(outdir, "explore_table/fig6_long_term_an_policy_",pvar,"2026_2035_geozone.csv"),row.names = FALSE)
  
  # ------------------------------------------------------------
  # Prepare country-level data
  # ------------------------------------------------------------
  scenario_all_country <- nuts_scenario_df %>%
    mutate(country = substr(reg, 1, 2)) %>%
    group_by(country, year, scenario) %>%
    summarise(
      an = sum(an, na.rm = TRUE),
      an_low = sum(an_low, na.rm = TRUE),
      an_high = sum(an_high, na.rm = TRUE),
      mort = sum(mort, na.rm = TRUE),
      .groups = "drop"
    )
  
  att_table_country_raw <- scenario_all_country %>%
    filter(year >= 2026, year <= 2035) %>%
    group_by(country, scenario) %>%
    summarise(
      total_mort = sum(mort, na.rm = TRUE),
      total_an = sum(an, na.rm = TRUE),
      total_an_low = sum(an_low, na.rm = TRUE),
      total_an_high = sum(an_high, na.rm = TRUE),
      
      cumulative_af = total_an / total_mort,
      cumulative_af_low = total_an_low / total_mort,
      cumulative_af_high = total_an_high / total_mort,
      
      annual_mean_an = mean(an, na.rm = TRUE),
      annual_mean_low = mean(an_low, na.rm = TRUE),
      annual_mean_high = mean(an_high, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      scenario = factor(scenario, levels = scenario_levels)
    )
  
  baseline_country <- att_table_country_raw %>%
    filter(scenario == policy_ref) %>%
    dplyr::select(
      country,
      baseline_total = total_an,
      baseline_af = cumulative_af,
      baseline_af_low = cumulative_af_low,
      baseline_af_high = cumulative_af_high,
      baseline_mort = total_mort
    )
  
  att_table_country_check <- att_table_country_raw %>%
    left_join(baseline_country, by = "country") %>%
    mutate(
      diff_vs_policy = total_an - baseline_total,
      pct_vs_policy = 100 * diff_vs_policy / baseline_total
    )
  # Save country-level long-term results
  manuscript_long_country[[pvar]] <- att_table_country_check %>%
    mutate(
      pollutant = pvar,
      scenario = as.character(scenario)
    ) %>%
    select(
      pollutant,
      country,
      scenario,
      total_an,
      diff_vs_policy,
      pct_vs_policy
    )
  
  print(pvar)
  top_country_delayed_longterm <- att_table_country_check %>%
    filter(scenario == "Attainment by 2035") %>%
    arrange(desc(diff_vs_policy)) %>%
    slice_head(n = 5) %>%
    mutate(
      diff_fmt = fmt_n(diff_vs_policy)
    ) %>%
    dplyr::select(country, diff_vs_policy, diff_fmt, pct_vs_policy)
  print("Top five countries for delayed attainment:")
  print(top_country_delayed_longterm)
  
  top_country_noaction_longterm <- att_table_country_check %>%
    filter(scenario == "Constant 2025") %>%
    arrange(desc(diff_vs_policy)) %>%
    slice_head(n = 5) %>%
    mutate(
      diff_fmt = fmt_n(diff_vs_policy)
    ) %>%
    dplyr::select(country, diff_vs_policy, diff_fmt, pct_vs_policy)
  print("Top five countries if no action:")
  print(top_country_noaction_longterm)
 
  ###output the same format as EU
  ci_country <- pmap_dfr(
    att_table_country_check,
    function(country, scenario,
             total_mort, total_an, total_an_low, total_an_high,
             cumulative_af, cumulative_af_low, cumulative_af_high,
             annual_mean_an, annual_mean_low, annual_mean_high,
             baseline_total, baseline_af, baseline_af_low,
             baseline_af_high, baseline_mort,
             diff_vs_policy, pct_vs_policy, ...) {
      
      if (scenario %in% c("Immediate attainment (2026)", policy_ref)) {
        return(tibble(diff_low = NA_real_, diff_high = NA_real_))
      }
      
      if (cumulative_af < 1e-10 && baseline_af < 1e-10) {
        return(tibble(diff_low = 0, diff_high = 0))
      }
      
      ci <- mc_diff_af_logit(
        af1 = cumulative_af,
        l1  = cumulative_af_low,
        h1  = cumulative_af_high,
        af0 = baseline_af,
        l0  = baseline_af_low,
        h0  = baseline_af_high,
        M   = baseline_mort,
        rho = DIFF_RHO,
        n   = 10000
      )
      
      tibble(
        diff_low = ci$lower,
        diff_high = ci$upper
      )
    }
  )
  
  att_table_country <- bind_cols( att_table_country_check, ci_country) %>%
    mutate(
      pct_low = 100 * diff_low / baseline_total,
      pct_high = 100 * diff_high / baseline_total
    )
  
  att_table_country <- att_table_country %>%
    mutate(
      cumulative_deaths = sprintf(
        "%s (%s, %s)",
        format(round(total_an), big.mark = ","),
        format(round(total_an_low), big.mark = ","),
        format(round(total_an_high), big.mark = ",")
      ),
      annual_mean_deaths = sprintf(
        "%s (%s, %s)",
        format(round(annual_mean_an), big.mark = ","),
        format(round(annual_mean_low), big.mark = ","),
        format(round(annual_mean_high), big.mark = ",")
      ),
      additional_vs_gradual = ifelse(
        is.na(diff_low),
        "Reference",
        sprintf(
          "%s (%s, %s)",
          format(round(diff_vs_policy), big.mark = ","),
          format(round(diff_low), big.mark = ","),
          format(round(diff_high), big.mark = ",")
        )
      ),
      pct_vs_gradual = ifelse(
        is.na(pct_low),
        "Reference",
        sprintf(
          "%.1f%% (%.1f%%, %.1f%%)",
          pct_vs_policy,
          pct_low,
          pct_high
        )
      )
    ) %>%
    arrange(country, scenario) %>%
    filter(scenario != "Immediate attainment (2026)") %>%
    dplyr::select(
      country,
      scenario,
      cumulative_deaths,
      annual_mean_deaths,
      additional_vs_gradual,
      pct_vs_gradual
    )
  # ------------------------------------------------------------
  # Save
  # ------------------------------------------------------------
  write.csv(
    att_table_country,
    paste0(outdir, "explore_table/fig6_long_term_an_policy_", pvar, "2026_2035_country.csv"),
    row.names = FALSE
  )
  
}
saveRDS(list(lines_plot,
             avoid_maps_plot,
             current_maps_plot,
             delay_maps_plot,
             cumu_plot), file = paste0(outdir, "/explore_figures/long_term_AN_plot.Rdata"))

manuscript_long_eu <- bind_rows(manuscript_long_eu)
manuscript_long_country <- bind_rows(manuscript_long_country)

saveRDS(
  list(
    eu = manuscript_long_eu,
    country = manuscript_long_country
  ),
  file.path(outdir, "manuscript_long_term_results.rds")
)