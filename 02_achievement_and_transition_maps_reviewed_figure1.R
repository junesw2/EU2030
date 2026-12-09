
# ============================================================
# 02: attained year and maps for long-term concentrations
# Date: 2026-07-01
# ============================================================

# Input and Output Data Folders
if (!exists("FOLD_DATA")) {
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
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(sf)
  library(tmap)
  library(ggplot2)
  library(forcats)
  library(stringr)
  library(tidytext)
  library(grid)
  library(gridExtra)
  library(readr)
})

# -----------------------------
# 0. Load part3 output if long_term_df is not already in memory
# -----------------------------
TEST_ROOT <- file.path(sub("/+$", "", FOLD_DATA), "temp", "zchen", "testcode","output")
PART3_DIR <- file.path(TEST_ROOT, "01_long_term_AN")
FOLD_DATA_OUT <- file.path(TEST_ROOT, "02_attainment")
FIG4_DIR <- file.path(TEST_ROOT, "figure4")
outdir <- FIG4_DIR
dir.create(FOLD_DATA_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG4_DIR, recursive = TRUE, showWarnings = FALSE)

LONG_TERM_AN_RDATA <- file.path(
  PART3_DIR,
  "QML_annual_conc_long_term_AN_revised_20260814.Rdata" ###"QML_annual_conc_long_term_AN_revised_20260701.Rdata"
)
if (!file.exists(LONG_TERM_AN_RDATA)) {
  stop("Run 01_calculate_long_term_AN_reviewed.R first. Missing: ", LONG_TERM_AN_RDATA)
}
if (!exists("long_term_df")) load(LONG_TERM_AN_RDATA)

# -----------------------------
# 1. Load shapefiles
# -----------------------------
SFO_NUTS_EUROPE_NEW <- sf::st_read(
  paste0(FOLD_DATA, "core/indata/shapefiles/europe_allnuts_gadm_2003_2021_nuts3_shap_complemented_low_v5.geojson"),
  quiet = TRUE
)
SFO_COU_EUROPE_NEW <- subset(SFO_NUTS_EUROPE_NEW, LEVL_CODE == 0)
SFO_COU_EUROPE <- sf::st_simplify(SFO_COU_EUROPE_NEW, dTolerance = 5000)
SFO_NUTS_EUROPE <- sf::st_simplify(SFO_NUTS_EUROPE_NEW, dTolerance = 1000)

SFO_COU_WORLD_NEW <- sf::st_read(
  paste0(FOLD_DATA, "core/indata/shapefiles/gadm_v41_gadm0_low_shap_merg.gpkg"),
  quiet = TRUE
)
SFO_COU_WORLD_NEW <- sf::st_transform(SFO_COU_WORLD_NEW, 3035)
SFO_COU_WORLD_NEW <- sf::st_set_precision(SFO_COU_WORLD_NEW, 100) |> sf::st_make_valid()
SFO_COU_WORLD <- sf::st_simplify(SFO_COU_WORLD_NEW, dTolerance = 15000)

# -----------------------------
# 2. Calculate attained year from long_term_df
# -----------------------------
long_term_df <- long_term_df %>%
  dplyr::mutate(
    C_EU2030 = dplyr::case_when(
      pollutant == "pm25"  ~ 10,
      pollutant == "pm10"  ~ 20,
      pollutant == "no2"   ~ 20,
      pollutant == "o3_8h" ~ NA_real_,
      TRUE ~ NA_real_
    ),
    C_WHO = dplyr::case_when(
      pollutant == "pm25"  ~ 5,
      pollutant == "pm10"  ~ 15,
      pollutant == "no2"   ~ 10,
      pollutant == "o3_8h" ~ 60,
      TRUE ~ NA_real_
    )
  )

# attainment is defined as the first year after the final exceedance.
# If no valid concentration/threshold pair exists, return NA rather than falsely
# classifying the region as attained in the first study year.
last_exceed_year <- function(year, concentration, threshold) {
  valid <- is.finite(year) & is.finite(concentration) & is.finite(threshold)
  if (!any(valid)) return(NA_integer_)
  yy <- year[valid & concentration > threshold]
  if (length(yy) == 0L) return(NA_integer_)
  as.integer(max(yy))
}

attainment_year <- function(year, concentration, threshold) {
  valid <- is.finite(year) & is.finite(concentration) & is.finite(threshold)
  if (!any(valid)) return(NA_integer_)
  last_exceed <- last_exceed_year(year, concentration, threshold)
  if (is.na(last_exceed)) as.integer(min(year[valid])) else as.integer(last_exceed + 1L)
}

attained_year <- long_term_df %>%
  dplyr::group_by(reg, pollutant) %>%
  dplyr::summarise(
    first_year = if (any(is.finite(conc))) min(year[is.finite(conc)]) else NA_integer_,
    last_year = if (any(is.finite(conc))) max(year[is.finite(conc)]) else NA_integer_,
    last_year_exceed_EU2030 = last_exceed_year(year, conc, C_EU2030),
    first_year_after_EU2030_not_exceed = attainment_year(year, conc, C_EU2030),
    last_year_exceed_WHO = last_exceed_year(year, conc, C_WHO),
    first_year_after_WHO_not_exceed = attainment_year(year, conc, C_WHO),
    .groups = "drop"
  )

# Keep the former misspelled object name only for backward compatibility.
acheived_year <- attained_year

# -----------------------------
# 3. Maps of EU2030 attained year
# -----------------------------
plot_attain_year_map <- function(data,
                                  pvar,
                                  var0 = "first_year_after_EU2030_not_exceed",
                                  title_text = NULL) {

  CASE_DATA <- data %>%
    dplyr::filter(pollutant == pvar) %>%
    dplyr::transmute(
      NUTS_ID = reg,
      attain_year = .data[[var0]],
      attain_group = dplyr::case_when(
        is.na(attain_year) ~ "Not by 2035",
        attain_year <= 2020 ~ "By 2020",
        attain_year <= 2025 ~ "2021-2025",
        attain_year <= 2030 ~ "2026-2030",
        attain_year <= 2035 ~ "2031-2035",
        TRUE ~ "Not by 2035"
      )
    )

  CASE_DATA$attain_group <- factor(
    CASE_DATA$attain_group,
    levels = c(
      "By 2020",
      "2021-2025",
      "2026-2030",
      "2031-2035",
      "Not by 2035"
    )
  )

  SFO_NUTS_CASE <- SFO_NUTS_EUROPE %>%
    dplyr::filter(NUTS_ID %in% CASE_DATA$NUTS_ID) %>%
    dplyr::left_join(CASE_DATA, by = "NUTS_ID")

  countries_europe <- sf::st_crop(SFO_COU_WORLD, sf::st_bbox(SFO_NUTS_CASE))

  if (is.null(title_text)) {
    title_text <- paste0("Year of achieving EU 2030 threshold:\n", pvar)
  }

  tm_shape(countries_europe) +
    tm_polygons(col = "grey90", border.col = "white", lwd = 0.05) +
    tm_shape(SFO_NUTS_CASE) +
    tm_polygons(
      col = "attain_group",
      palette = c("#1a9850", "#91cf60", "#fee08b", "#fdae61", "#d73027"),
      title = "attainment status",
      border.col = NA,
      lwd = 0
    ) +
    tm_shape(SFO_COU_EUROPE) +
    tm_borders(col = "grey80", lwd = 0.05) +
    tm_layout(
      legend.outside = TRUE,
      frame = FALSE
    )
}

for (pvar in c("pm25", "pm10", "no2")) {
  p_map <- plot_attain_year_map(
    data = attained_year,
    pvar = pvar,
    var0 = "first_year_after_EU2030_not_exceed",
    title_text = paste0("Progress towards EU 2030 air quality target:\n", toupper(pvar))
  )

  pdf(
    file = file.path(FOLD_DATA_OUT, paste0("map_attain_year_EU2030_", pvar, "_revised_20260701.pdf")),
    width = 8,
    height = 7,
    useDingbats = FALSE
  )
  print(p_map)
  dev.off()
}

# -----------------------------
# 4. Tables for attainment and delayed population
# -----------------------------
attainment_df <- long_term_df %>%
  dplyr::distinct(country, reg, pollutant, year, conc, C_EU2030, C_WHO) %>%
  dplyr::group_by(country, reg, pollutant) %>%
  dplyr::summarise(
    first_year = if (any(is.finite(conc))) min(year[is.finite(conc)]) else NA_integer_,
    last_year = if (any(is.finite(conc))) max(year[is.finite(conc)]) else NA_integer_,
    last_year_exceed_EU2030 = last_exceed_year(year, conc, C_EU2030),
    attained_year_EU2030 = attainment_year(year, conc, C_EU2030),
    last_year_exceed_WHO = last_exceed_year(year, conc, C_WHO),
    attained_year_WHO = attainment_year(year, conc, C_WHO),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    EU2030_status = dplyr::case_when(
      is.na(attained_year_EU2030) ~ "After 2030 / not by 2035",
      attained_year_EU2030 <= 2020 ~ "By 2020",
      attained_year_EU2030 <= 2025 ~ "2021-2025",
      attained_year_EU2030 <= 2030 ~ "2026-2030",
      TRUE ~ "After 2030 / not by 2035"
    ),
    EU2030_status = factor(
      EU2030_status,
      levels = c(
        "By 2020",
        "2021-2025",
        "2026-2030",
        "After 2030 / not by 2035"
      )
    ),
    miss_EU2030_by_2030 = is.na(attained_year_EU2030) | attained_year_EU2030 > 2030
  )

region_percentage_table <- attainment_df %>%
  dplyr::filter(pollutant %in% c("pm25", "pm10", "no2")) %>%
  dplyr::count(pollutant, EU2030_status, name = "n_regions") %>%
  dplyr::group_by(pollutant) %>%
  dplyr::mutate(
    total_regions = sum(n_regions),
    percent_regions = 100 * n_regions / total_regions
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(pollutant, EU2030_status, n_regions, total_regions, percent_regions) %>%
  tidyr::pivot_wider(
    names_from = EU2030_status,
    values_from = percent_regions,
    values_fill = 0
  )

print(region_percentage_table)

target_pop_year <- 2030
region_population_2030 <- long_term_df %>%
  dplyr::filter(year == target_pop_year, sex == "allsex", age == "allage", cause == "allcause") %>%
  dplyr::distinct(country, reg, year, sex, age, pop) %>%
  dplyr::group_by(country, reg) %>%
  dplyr::summarise(pop_2030 = sum(pop, na.rm = TRUE), .groups = "drop")

attainment_pop_df <- attainment_df %>%
  dplyr::left_join(region_population_2030, by = c("country", "reg"))

delayed_population_table <- attainment_pop_df %>%
  dplyr::filter(pollutant %in% c("pm25", "pm10", "no2")) %>%
  dplyr::group_by(pollutant) %>%
  dplyr::summarise(
    total_population_million = sum(pop_2030, na.rm = TRUE) / 1e6,
    delayed_population_million = sum(pop_2030[miss_EU2030_by_2030], na.rm = TRUE) / 1e6,
    delayed_population_percent = 100 * delayed_population_million / total_population_million,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    dplyr::across(
      c(total_population_million, delayed_population_million, delayed_population_percent),
      ~ round(.x, 1)
    )
  )

print(delayed_population_table)

country_delayed_ranking <- attainment_pop_df %>%
  dplyr::filter(pollutant %in% c("pm25", "pm10", "no2"), miss_EU2030_by_2030) %>%
  dplyr::group_by(pollutant, country) %>%
  dplyr::summarise(
    delayed_population_million = sum(pop_2030, na.rm = TRUE) / 1e6,
    n_delayed_regions = dplyr::n_distinct(reg),
    .groups = "drop"
  ) %>%
  dplyr::group_by(pollutant) %>%
  dplyr::arrange(desc(delayed_population_million), .by_group = TRUE) %>%
  dplyr::mutate(rank = dplyr::row_number()) %>%
  dplyr::ungroup() %>%
  dplyr::filter(rank <= 10) %>%
  dplyr::mutate(delayed_population_million = round(delayed_population_million, 1))

print(country_delayed_ranking)

# -----------------------------
# 5. Ranking plot and combined figure
# -----------------------------
country_names <- c(
  IT = "Italy", ES = "Spain", EL = "Greece", FR = "France", RS = "Serbia",
  RO = "Romania", BA = "Bosnia and Herz.", AL = "Albania", BG = "Bulgaria",
  MK = "North Macedonia", PL = "Poland", LT = "Lithuania", HR = "Croatia", HU = "Hungary",
  SK = "Slovakia",
  MT = "Malta",
  AT = "Austria"
)

ranking_plot_df <- country_delayed_ranking %>%
  dplyr::mutate(
    country_label = dplyr::recode(country, !!!country_names),
    pollutant = factor(pollutant, levels = c("pm25", "pm10", "no2")),
    country = forcats::fct_reorder(country, delayed_population_million)
  )

pollutant_labs <- c(pm25 = "PM2.5", pm10 = "PM10", no2 = "NO2")

fig1_country_panel <- ranking_plot_df %>%
  dplyr::mutate(rank_order = -rank) %>%
  ggplot2::ggplot(ggplot2::aes(
    x = delayed_population_million,
    y = tidytext::reorder_within(country_label, rank_order, pollutant),
    fill = pollutant
  )) +
  ggplot2::geom_col(width = 0.65) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", delayed_population_million)), hjust = -0.15, size = 3.2) +
  tidytext::scale_y_reordered() +
  ggplot2::facet_wrap(~ pollutant, scales = "free_y", nrow = 1, labeller = ggplot2::labeller(pollutant = pollutant_labs)) +
  ggplot2::scale_fill_manual(values = c(pm25 = "#d73027", pm10 = "violetred", no2 = "orange"), guide = "none") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
  ggplot2::labs(x = "Population in regions above benchmark in 2030, million", y = NULL) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold", size = 14),
    axis.line.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    panel.spacing.x = grid::unit(1.2, "lines")
  )

print(fig1_country_panel)

tmap::tmap_mode("plot")
attain_cols <- c(
  "By 2020" = "#1a9850",
  "2021-2025" = "#91cf60",
  "2026-2030" = "#fee08b",
  "2031-2035" = "#fdae61",
  "Not by 2035" = "#d73027"
)
attain_labs <- names(attain_cols)

map_list <- lapply(c("pm25", "pm10", "no2"), function(pvar) {
  plot_attain_year_map(
    data = attained_year,
    pvar = pvar,
    var0 = "first_year_after_EU2030_not_exceed",
    title_text = dplyr::case_when(
      pvar == "pm25" ~ "PM\u2082.\u2085",
      pvar == "pm10" ~ "PM\u2081\u2080",
      pvar == "no2"  ~ "NO\u2082"
    )
  ) +
    tm_layout(
      legend.show = FALSE,
      main.title.size = 1.3,
      main.title.fontface = "bold",
      main.title.position = "center"
    )
})

names(map_list) <- c("pm25", "pm10", "no2")
map_grobs <- lapply(map_list, function(x) grid::grid.grabExpr(print(x)))

add_panel_label <- function(grob, label) {
  grid::grobTree(
    grob,
    grid::textGrob(label, x = grid::unit(0.015, "npc"), y = grid::unit(0.985, "npc"),
                   just = c("left", "top"), gp = grid::gpar(fontface = "bold", fontsize = 16))
  )
}

map_grobs_labelled <- Map(add_panel_label, map_grobs, c("a", "b", "c"))
legend_grob <- grid::legendGrob(
  labels = attain_labs,
  pch = 15,
  gp = grid::gpar(col = attain_cols, fill = attain_cols, fontsize = 10),
  nrow = 2,
  byrow = TRUE
)

maps_row <- gridExtra::arrangeGrob(grobs = map_grobs_labelled, nrow = 1, widths = c(1, 1, 1))
maps_with_legend <- gridExtra::arrangeGrob(maps_row, legend_grob, ncol = 1, heights = c(1, 0.2))
country_grob <- ggplot2::ggplotGrob(fig1_country_panel)
country_grob_labelled <- grid::grobTree(
  country_grob,
  grid::textGrob("d", x = grid::unit(0.015, "npc"), y = grid::unit(0.985, "npc"),
                 just = c("left", "top"), gp = grid::gpar(fontface = "bold", fontsize = 16))
)
fig1_combined <- gridExtra::arrangeGrob(maps_with_legend, country_grob_labelled, ncol = 1, heights = c(1.05, 1))

pdf(
  file = file.path(FOLD_DATA_OUT, "Fig1_EU2030_attainment_maps_country_ranking_revised_20260701.pdf"),
  width = 8.5,
  height = 6.5,
  useDingbats = FALSE
)
grid::grid.draw(fig1_combined)
dev.off()
# -----------------------------
# 6. Save tables and output list
# -----------------------------
attained_table_file <- paste0(FOLD_DATA_OUT, "/long_term_attainment_tables_revised_20260701.Rdata")
save(
  acheived_year,
  attained_year,
  attainment_df,
  region_percentage_table,
  delayed_population_table,
  country_delayed_ranking,
  file = attained_table_file
)
# -----------------------------
# 7. Figure 4 transition maps: EU2030 versus WHO2021
# -----------------------------
### ============================================================
### Figure 4 a-c: Transition maps beyond EU2030
### Categories:
###   1. Not meeting EU2030
###   2. EU2030 attained, WHO2021 not attained
###   3. WHO2021 attained
###
### This script only creates panels a-c and saves them as RData.
### Panel d will be added in a later script.
### ============================================================

tmap_mode("plot")

### choose the policy assessment year
target_transition_year <- 2030

### pollutants included in Figure 4
pollutants_fig4 <- c("pm25", "pm10", "no2")

pollutant_labs_fig4 <- c(
  pm25 = "PM2.5",
  pm10 = "PM10",
  no2  = "NO2"
)

transition_cols <- c(
  "Not meeting EU2030"              = "#d73027",
  "EU2030 attained, WHO2021 not attained" = "#fdae61",
  "EU2030 and WHO2021 attained"                    = "#1a9850"
)

transition_labs <- names(transition_cols)


### ------------------------------------------------------------
### Prepare transition status data
### ------------------------------------------------------------

transition_map_df <- long_term_df %>%
  filter(
    year == target_transition_year,
    pollutant %in% pollutants_fig4
  ) %>%
  distinct(reg, pollutant, year, conc, C_EU2030, C_WHO) %>%
  mutate(
    transition_status = case_when(
      is.na(conc) | is.na(C_EU2030) | is.na(C_WHO) ~ NA_character_,
      conc > C_EU2030 ~ "Not meeting EU2030",
      conc <= C_EU2030 & conc > C_WHO ~ "EU2030 attained, WHO2021 not attained",
      conc <= C_WHO ~ "EU2030 and WHO2021 attained",
      TRUE ~ NA_character_
    ),
    transition_status = factor(
      transition_status,
      levels = transition_labs
    )
  )


### ------------------------------------------------------------
### Map function
### ------------------------------------------------------------

plot_transition_map <- function(data,
                                pvar,
                                title_text = NULL) {
  
  CASE_DATA <- data %>%
    filter(pollutant == pvar) %>%
    transmute(
      NUTS_ID = reg,
      transition_status = transition_status
    )
  
  SFO_NUTS_CASE <- SFO_NUTS_EUROPE %>%
    filter(NUTS_ID %in% CASE_DATA$NUTS_ID) %>%
    left_join(CASE_DATA, by = "NUTS_ID")
  
  countries_europe <- st_crop(SFO_COU_WORLD, st_bbox(SFO_NUTS_CASE))
  
  if (is.null(title_text)) {
    title_text <- pvar
  }
  
  tm_shape(countries_europe) +
    tm_polygons(
      col = "grey90",
      border.col = "white",
      lwd = 0.05
    ) +
    tm_shape(SFO_NUTS_CASE) +
    tm_polygons(
      col = "transition_status",
      palette = transition_cols,
      title = paste0("Status in ", target_transition_year),
      border.col = NA,
      lwd = 0
    ) +
    tm_shape(SFO_COU_EUROPE) +
    tm_borders(
      col = "grey80",
      lwd = 0.05
    ) +
    tm_layout(
      legend.outside = TRUE,
      frame = FALSE
    )
}


### ------------------------------------------------------------
### Create maps a-c
### ------------------------------------------------------------

map_list_transition <- lapply(pollutants_fig4, function(pvar) {
  
  plot_transition_map(
    data = transition_map_df,
    pvar = pvar,
    title_text = pollutant_labs_fig4[pvar]
  ) +
    tm_layout(
      legend.show = FALSE,
      frame = FALSE
    )
})

names(map_list_transition) <- pollutants_fig4


### convert tmap objects to grobs

map_grobs_transition <- lapply(map_list_transition, function(x) {
  grid.grabExpr(print(x))
})


### add panel labels and pollutant titles

add_panel_label_title <- function(grob, label, title) {
  
  arrangeGrob(
    textGrob(
      title,
      x = unit(0.5, "npc"),
      y = unit(0.5, "npc"),
      gp = gpar(fontface = "bold", fontsize = 14)
    ),
    grobTree(
      grob,
      textGrob(
        label,
        x = unit(0.015, "npc"),
        y = unit(0.985, "npc"),
        just = c("left", "top"),
        gp = gpar(fontface = "bold", fontsize = 16)
      )
    ),
    ncol = 1,
    heights = c(0.08, 1)
  )
}

map_grobs_transition_labelled <- Map(
  add_panel_label_title,
  map_grobs_transition,
  c("a", "b", "c"),
  pollutant_labs_fig4[pollutants_fig4]
)


### shared legend

legend_grob_transition <- legendGrob(
  labels = transition_labs,
  pch = 15,
  gp = gpar(
    col = transition_cols,
    fill = transition_cols,
    fontsize = 10
  ),
  nrow = 1,
  byrow = TRUE
)


### combine panels a-c

maps_row_transition <- arrangeGrob(
  grobs = map_grobs_transition_labelled,
  nrow = 1,
  widths = c(1, 1, 1)
)

fig1_who_combined <- arrangeGrob(
  maps_row_transition,
  legend_grob_transition,
  ncol = 1,
  heights = c(1, 0.12)
)


### ------------------------------------------------------------
### Save map object as RData for later Figure 4 combination
### ------------------------------------------------------------

save(
  fig1_who_combined,
  maps_row_transition,
  legend_grob_transition,
  transition_map_df,
  transition_cols,
  transition_labs,
  pollutant_labs_fig4,
  target_transition_year,
  file = paste0(outdir, "/Fig4_transition_maps_abc_RData.RData")
)


### optional: export preview PDF for checking

pdf(
  file = paste0(outdir, "/Fig4_transition_maps_abc_preview.pdf"),
  width = 8.5,
  height = 3.6,
  useDingbats = FALSE
)

grid.draw(fig1_who_combined)

dev.off()


# Export compact review tables.
readr::write_csv(attainment_df, file.path(FOLD_DATA_OUT, "attainment_by_region.csv"))
readr::write_csv(region_percentage_table, file.path(FOLD_DATA_OUT, "attainment_region_percentages.csv"))

# ============================================================
# 4b. Manuscript numbers:
#     Projected attainment of EU2030 annual standards by 2030
# ============================================================

pollutant_names <- c(
  pm25 = "PM2.5",
  pm10 = "PM10",
  no2  = "NO2"
)

country_names_full <- c(
  AL = "Albania",
  AT = "Austria",
  BA = "Bosnia and Herzegovina",
  BE = "Belgium",
  BG = "Bulgaria",
  CH = "Switzerland",
  CY = "Cyprus",
  CZ = "Czechia",
  DE = "Germany",
  DK = "Denmark",
  EE = "Estonia",
  EL = "Greece",
  ES = "Spain",
  FI = "Finland",
  FR = "France",
  HR = "Croatia",
  HU = "Hungary",
  IE = "Ireland",
  IS = "Iceland",
  IT = "Italy",
  LI = "Liechtenstein",
  LT = "Lithuania",
  LU = "Luxembourg",
  LV = "Latvia",
  ME = "Montenegro",
  MK = "North Macedonia",
  MT = "Malta",
  NL = "Netherlands",
  NO = "Norway",
  PL = "Poland",
  PT = "Portugal",
  RO = "Romania",
  RS = "Serbia",
  SE = "Sweden",
  SI = "Slovenia",
  SK = "Slovakia",
  UK = "United Kingdom"
)


# ------------------------------------------------------------
# A. Region-level attainment by 2030
# ------------------------------------------------------------

attainment_summary_2030 <- attainment_pop_df %>%
  dplyr::filter(pollutant %in% c("pm25", "pm10", "no2")) %>%
  dplyr::group_by(pollutant) %>%
  dplyr::summarise(

    # Regions
    total_regions = dplyr::n_distinct(reg),

    attained_regions_2030 =
      dplyr::n_distinct(reg[
        !is.na(attained_year_EU2030) &
          attained_year_EU2030 <= 2030
      ]),

    attained_region_percent =
      100 * attained_regions_2030 / total_regions,

    # Population
    total_population =
      sum(pop_2030, na.rm = TRUE),

    attained_population =
      sum(
        pop_2030[
          !is.na(attained_year_EU2030) &
            attained_year_EU2030 <= 2030
        ],
        na.rm = TRUE
      ),

    nonattainment_population =
      sum(
        pop_2030[
          is.na(attained_year_EU2030) |
            attained_year_EU2030 > 2030
        ],
        na.rm = TRUE
      ),

    attained_population_percent =
      100 * attained_population / total_population,

    nonattainment_population_percent =
      100 * nonattainment_population / total_population,

    .groups = "drop"
  ) %>%

  dplyr::mutate(
    pollutant_label = pollutant_names[pollutant],

    attained_region_percent =
      round(attained_region_percent, 1),

    attained_population_percent =
      round(attained_population_percent, 1),

    nonattainment_population_percent =
      round(nonattainment_population_percent, 1),

    total_population_million =
      round(total_population / 1e6, 1),

    attained_population_million =
      round(attained_population / 1e6, 1),

    nonattainment_population_million =
      round(nonattainment_population / 1e6, 1)
  ) %>%

  dplyr::select(
    pollutant,
    pollutant_label,
    total_regions,
    attained_regions_2030,
    attained_region_percent,
    total_population_million,
    attained_population_million,
    attained_population_percent,
    nonattainment_population_million,
    nonattainment_population_percent
  )


print(attainment_summary_2030)


# ------------------------------------------------------------
# B. Country ranking of population remaining in non-attainment
# ------------------------------------------------------------

country_nonattainment_2030 <- attainment_pop_df %>%
  dplyr::filter(
    pollutant %in% c("pm25", "pm10", "no2"),
    is.na(attained_year_EU2030) |
      attained_year_EU2030 > 2030
  ) %>%

  dplyr::group_by(pollutant, country) %>%

  dplyr::summarise(
    nonattainment_population =
      sum(pop_2030, na.rm = TRUE),

    n_nonattainment_regions =
      dplyr::n_distinct(reg),

    .groups = "drop"
  ) %>%

  dplyr::mutate(
    nonattainment_population_million =
      nonattainment_population / 1e6,

    country_name =
      dplyr::recode(
        country,
        !!!country_names_full,
        .default = country
      )
  ) %>%

  dplyr::group_by(pollutant) %>%

  dplyr::arrange(
    dplyr::desc(nonattainment_population),
    .by_group = TRUE
  ) %>%

  dplyr::mutate(
    rank = dplyr::row_number()
  ) %>%

  dplyr::ungroup()


# Top 3 countries used in Results
country_top3_2030 <- country_nonattainment_2030 %>%
  dplyr::filter(rank <= 3) %>%
  dplyr::mutate(
    nonattainment_population_million =
      round(nonattainment_population_million, 1)
  ) %>%
  dplyr::select(
    pollutant,
    rank,
    country,
    country_name,
    nonattainment_population_million,
    n_nonattainment_regions
  )


print(country_top3_2030)


# ------------------------------------------------------------
# C. Print manuscript-ready numbers
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("EU2030 attainment by 2030: manuscript numbers\n")
cat("============================================================\n\n")

for (p in c("pm25", "pm10", "no2")) {

  x <- attainment_summary_2030 %>%
    dplyr::filter(pollutant == p)

  y <- country_top3_2030 %>%
    dplyr::filter(pollutant == p) %>%
    dplyr::arrange(rank)

  cat(
    x$pollutant_label,
    ":\n",
    "  Regions attaining by 2030: ",
    x$attained_regions_2030,
    "/",
    x$total_regions,
    " (",
    sprintf("%.1f", x$attained_region_percent),
    "%)\n",
    "  Population attaining by 2030: ",
    sprintf("%.1f", x$attained_population_percent),
    "%\n",
    "  Population remaining in non-attainment: ",
    sprintf("%.1f", x$nonattainment_population_million),
    " million (",
    sprintf("%.1f", x$nonattainment_population_percent),
    "%)\n",
    sep = ""
  )

  cat("  Top countries remaining in non-attainment:\n")

  for (i in seq_len(nrow(y))) {
    cat(
      "    ",
      i,
      ". ",
      y$country_name[i],
      ": ",
      sprintf("%.1f", y$nonattainment_population_million[i]),
      " million\n",
      sep = ""
    )
  }

  cat("\n")
}


# ============================================================
# Figure 4: Orange regions — EU2030 attained, WHO2021 not met
# Population-weighted percentages for the manuscript
# ============================================================

orange_population_df <- long_term_df %>%
  filter(
    year == target_transition_year,
    pollutant %in% pollutants_fig4
  ) %>%
  distinct(
    country, reg, pollutant, conc, C_EU2030, C_WHO
  ) %>%
  mutate(
    orange_region =
      !is.na(conc) &
      !is.na(C_EU2030) &
      !is.na(C_WHO) &
      conc <= C_EU2030 &
      conc > C_WHO
  ) %>%
  left_join(
    region_population_2030 %>%
      select(country, reg, pop_2030),
    by = c("country", "reg")
  )

# Check that each region has only one concentration record
duplicate_check <- orange_population_df %>%
  count(pollutant, reg) %>%
  filter(n > 1)

if (nrow(duplicate_check) > 0) {
  stop(
    "Duplicate region-pollutant records found. ",
    "Check the 2030 concentration data before summarising."
  )
}

# Calculate counts and population shares
orange_summary <- orange_population_df %>%
  group_by(pollutant) %>%
  summarise(
    total_regions = n_distinct(reg),
    
    orange_regions = n_distinct(reg[orange_region]),
    
    total_population = sum(pop_2030, na.rm = TRUE),
    
    orange_population = sum(
      pop_2030[orange_region],
      na.rm = TRUE
    ),
    
    orange_population_percent =
      100 * orange_population / total_population,
    
    .groups = "drop"
  ) %>%
  mutate(
    pollutant = recode(
      pollutant,
      pm25 = "PM2.5",
      pm10 = "PM10",
      no2 = "NO2"
    ),
    orange_population_million =
      orange_population / 1e6,
    total_population_million =
      total_population / 1e6
  ) %>%
  select(
    pollutant,
    orange_regions,
    total_regions,
    orange_population_million,
    total_population_million,
    orange_population_percent
  ) %>%
  arrange(match(pollutant, c("PM2.5", "NO2", "PM10")))

print(orange_summary, n = Inf)

# Export results for manuscript writing
readr::write_csv(
  orange_summary,
  file.path(
    FIG4_DIR,
    "Fig4_orange_regions_EU2030_vs_WHO2021.csv"
  )
)

# Print manuscript-ready statements
for (i in seq_len(nrow(orange_summary))) {
  x <- orange_summary[i, ]
  
  cat(
    sprintf(
      "%s: %d regions, representing %.1f%% of the study population (%.1f million people).\n",
      x$pollutant,
      x$orange_regions,
      x$orange_population_percent,
      x$orange_population_million
    )
  )
}
