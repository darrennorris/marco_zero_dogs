# ==============================================================================
# 01_data_and_spatial.R — Data Loading, Effort Bias Diagnostics, and Spatial Resource Surfaces
# ==============================================================================

source("R/00_helpers.R")


.stage_pre_objs <- ls(all.names = FALSE)

.stage_log <- capture.output({
# --- Chunk: overview-metrics ---
# Lightweight pre-computation of summary scalars for dynamic inline reporting in Overview
suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readxl)
  library(stringr)
  library(tidyr)
})
ov_crs <- 31982
ov_study_poly <- if (file.exists("zonas_bruno.gpkg")) {
  sf::st_read("zonas_bruno.gpkg", layer = "zonas", quiet = TRUE) |>
    sf::st_transform(crs = ov_crs) |>
    sf::st_buffer(5) |>
    sf::st_union() |>
    sf::st_as_sf()
} else {
  NULL
}
ov_study_area_ha <- if (!is.null(ov_study_poly)) as.numeric(sf::st_area(ov_study_poly)) / 10000 else NA_real_

ov_walkway_total_km <- NA_real_
ov_n_quads <- NA_integer_
ov_n_quads_corridor <- NA_integer_
if (!is.null(ov_study_poly)) {
  ov_quads_grid <- sf::st_make_grid(ov_study_poly, cellsize = c(80, 80)) |>
    sf::st_as_sf() |>
    sf::st_set_geometry("geometry") |>
    tibble::rowid_to_column("quad_id") |>
    dplyr::mutate(quad_id = as.character(quad_id))
  ov_quads <- suppressWarnings(sf::st_intersection(ov_quads_grid, ov_study_poly)) |>
    dplyr::mutate(quad_area_ha = as.numeric(sf::st_area(geometry)) / 10000) |>
    dplyr::filter(quad_area_ha > 0.05)
  ov_n_quads <- nrow(ov_quads)

  if (file.exists("marco_zero_dedup_routes_by_zone_31982.gpkg")) {
    ov_fw <- sf::st_read("marco_zero_dedup_routes_by_zone_31982.gpkg", layer = "deduplicated_routes_by_zone", quiet = TRUE) |>
      sf::st_transform(crs = ov_crs) |>
      sf::st_make_valid()
    ov_fw_win <- suppressWarnings(sf::st_intersection(ov_fw, sf::st_geometry(ov_study_poly)))
    ov_fw_lines <- suppressWarnings(sf::st_collection_extract(ov_fw_win, "LINESTRING"))
    if (nrow(ov_fw_lines) == 0) ov_fw_lines <- ov_fw_win
    ov_walkway_total_km <- sum(as.numeric(sf::st_length(sf::st_geometry(ov_fw_lines))), na.rm = TRUE) / 1000
    ov_buf20 <- suppressWarnings(
      sf::st_union(sf::st_buffer(ov_fw_lines, dist = 20)) |>
        sf::st_intersection(sf::st_geometry(ov_study_poly)) |>
        sf::st_as_sf()
    )
    ov_buf_q <- suppressWarnings(sf::st_intersection(sf::st_sf(geometry = sf::st_geometry(ov_buf20)), ov_quads[, "quad_id"]))
    ov_buf_ids <- ov_buf_q |>
      dplyr::mutate(buf_ha = as.numeric(sf::st_area(sf::st_geometry(ov_buf_q))) / 10000) |>
      sf::st_drop_geometry() |>
      dplyr::group_by(quad_id) |>
      dplyr::summarise(walkway_area_ha = sum(buf_ha, na.rm = TRUE), .groups = "drop") |>
      dplyr::filter(walkway_area_ha > 0.05)
    ov_n_quads_corridor <- nrow(ov_buf_ids)
  }
}
ov_n_quads_sex <- if (!is.na(ov_n_quads)) 2L * ov_n_quads else NA_integer_
ov_n_human_outlets <- if (file.exists("Monitoramento_23a26_20261214.xlsx")) {
  readxl::read_excel("Monitoramento_23a26_20261214.xlsx", sheet = "pontos_alimentacao", .name_repair = "universal", progress = FALSE) |>
    dplyr::mutate(
      recurso_clean = stringr::str_trim(as.character(recurso)),
      predio_clean  = stringr::str_trim(as.character(predio))
    ) |>
    dplyr::filter(recurso_clean == "Humano", predio_clean != "Passarela") |>
    nrow()
} else {
  NA_integer_
}

# --- Chunk: load-and-clean ---
parse_excel_date <- function(x) {
  if (inherits(x, c("Date", "POSIXct", "POSIXt"))) return(as.Date(x))
  x_chr <- str_trim(as.character(x))
  x_chr <- str_replace(x_chr, "^(\\d{2}/\\d{2})(\\d{4})$", "\\1/\\2")
  # Normalize 2-digit years (e.g., 27-06-24 -> 27-06-2024) present in CSV exports
  x_chr <- str_replace(x_chr, "^(\\d{2}[-/]\\d{2}[-/])(\\d{2})$", "\\120\\2")
  num_vals <- suppressWarnings(as.numeric(x_chr))
  out <- as.Date(rep(NA_character_, length(x_chr)))
  is_serial <- !is.na(num_vals)
  out[is_serial] <- as.Date(num_vals[is_serial], origin = "1899-12-30")
  is_text <- !is_serial & !is.na(x_chr) & nzchar(x_chr)
  if (any(is_text)) {
    parsed <- suppressWarnings(lubridate::parse_date_time(
      x_chr[is_text],
      orders = c("dmy", "ymd"),
      exact = FALSE
    ))
    out[is_text] <- as.Date(parsed)
  }
  out
}

# Study period cutoff: include records strictly through November 30, 2026 (December 2026 still in collection)
analysis_end_date <- as.Date("2026-11-30")

# Canonical food-mapping window applied uniformly across effort summaries and ALL spatial models
food_win_start <- as.Date("2024-10-15")
food_win_end   <- as.Date("2026-01-23")

# 2.1 Individual catalog (individuos) loaded first to exclude juveniles ("Filhote") symmetrically for BOTH dogs and cats
animais_all <- readxl::read_excel(file_indiv, sheet = "animais", .name_repair = "universal", progress = FALSE) |>
  filter(!is.na(Nome)) |>
  mutate(
    Nome_clean = str_trim(as.character(Nome)),
    gênero = ifelse(as.character(gênero) == "0", NA_character_, str_trim(as.character(gênero))),
    sex_cat = case_when(
      gênero == "macho" ~ "Male",
      gênero == "fêmea" ~ "Female",
      TRUE ~ NA_character_
    ),
    peso_kg = as.numeric(peso_kg),
    estagio_clean = str_trim(as.character(estágio_inicial)),
    is_dog_puppy  = (espécie == "Canis familiaris" & str_to_lower(estagio_clean) == "filhote"),
    is_cat_kitten = (espécie == "Felis catus" & str_to_lower(estagio_clean) == "filhote"),
    is_juvenile   = is_dog_puppy | is_cat_kitten,
    sterilized_known = !is.na(castrado)
  ) |>
  distinct(Nome_clean, espécie, .keep_all = TRUE)

puppy_dog_ids  <- animais_all |> filter(is_dog_puppy)  |> pull(Nome_clean) |> unique()
kitten_cat_ids <- animais_all |> filter(is_cat_kitten) |> pull(Nome_clean) |> unique()

animais <- animais_all |>
  filter(!is_juvenile) |>
  mutate(age_class = droplevels(as.factor(estagio_clean)))

# 2.2 Sightings (Registros) — excluding BOTH dog puppies and cat kittens symmetrically
registros_raw <- readxl::read_excel(file_monit, sheet = "Registros", .name_repair = "universal", progress = FALSE)

registros_all_valid <- registros_raw |>
  filter(!is.na(y_latitude), !is.na(espécie), !is.na(Nome), cont_coords == 1) |>
  mutate(
    y_latitude = as.numeric(y_latitude),
    x_longitude = as.numeric(x_longitude),
    Nome_clean = str_trim(as.character(Nome)),
    gênero = ifelse(as.character(gênero) == "0", NA_character_, str_trim(as.character(gênero))),
    sex = case_when(
      gênero == "macho" ~ "Male",
      gênero == "fêmea" ~ "Female",
      TRUE ~ NA_character_
    ),
    date_clean = parse_excel_date(data),
    season = case_when(
      tolower(str_trim(as.character(periodo))) == "seca" ~ "Dry",
      tolower(str_trim(as.character(periodo))) == "chuva" ~ "Rainy",
      TRUE ~ NA_character_
    )
  ) |>
  filter(y_latitude < 0) |>
  rename(meudata = data, meuhora = hora..hh.mm.)

# Exclude ongoing post-November 2026 sightings (December 2026 still in collection)
excluded_post_nov2026_sightings <- registros_all_valid |>
  filter(!is.na(date_clean), date_clean > analysis_end_date)
registros_all_valid <- registros_all_valid |>
  filter(!is.na(date_clean), date_clean <= analysis_end_date)

cat(sprintf(
  "Date cutoff (<= %s): excluded %d ongoing post-November 2026 validated sightings.\n",
  analysis_end_date, nrow(excluded_post_nov2026_sightings)
))

# Exclude non-standardized ad-hoc observations (retain standardized IC and Mi-Au surveys only)
registros_all_valid <- registros_all_valid |>
  mutate(tipo_clean = tolower(str_trim(as.character(tipo))))
excluded_adhoc_sightings <- registros_all_valid |>
  filter(is.na(tipo_clean) | !(tipo_clean %in% c("ic", "mi-au")))
registros_all_valid <- registros_all_valid |>
  filter(tipo_clean %in% c("ic", "mi-au"))

cat(sprintf(
  "Standardized-survey filter (tipo in IC / Mi-Au): excluded %d ad-hoc/non-standardized sightings (%d dogs, %d cats); retained %d standardized sightings.\n",
  nrow(excluded_adhoc_sightings),
  sum(excluded_adhoc_sightings$espécie == "Canis familiaris", na.rm = TRUE),
  sum(excluded_adhoc_sightings$espécie == "Felis catus", na.rm = TRUE),
  nrow(registros_all_valid)
))

excluded_puppy_sightings  <- registros_all_valid |> filter(espécie == "Canis familiaris", Nome_clean %in% puppy_dog_ids)
excluded_kitten_sightings <- registros_all_valid |> filter(espécie == "Felis catus", Nome_clean %in% kitten_cat_ids)

registros_nonjuv <- registros_all_valid |>
  filter(
    !(espécie == "Canis familiaris" & Nome_clean %in% puppy_dog_ids),
    !(espécie == "Felis catus" & Nome_clean %in% kitten_cat_ids)
  )

# Survey and enforce exact 1:1 matching across BOTH individual catalog (animais) and validated sightings (<= 2026-11-30)
uncat_dogs <- setdiff(unique(registros_nonjuv$Nome_clean[registros_nonjuv$espécie == "Canis familiaris"]),
                      animais$Nome_clean[animais$espécie == "Canis familiaris"])
uncat_cats <- setdiff(unique(registros_nonjuv$Nome_clean[registros_nonjuv$espécie == "Felis catus"]),
                      animais$Nome_clean[animais$espécie == "Felis catus"])
zero_sighting_cat_dogs <- setdiff(
  animais$Nome_clean[animais$espécie == "Canis familiaris"],
  unique(registros_nonjuv$Nome_clean[registros_nonjuv$espécie == "Canis familiaris"])
)
zero_sighting_cat_cats <- setdiff(
  animais$Nome_clean[animais$espécie == "Felis catus"],
  unique(registros_nonjuv$Nome_clean[registros_nonjuv$espécie == "Felis catus"])
)

cat(sprintf(
  "Dog puppy exclusion (<= %s): %d cataloged puppies; excluded %d sightings across %d unique puppies.\n",
  analysis_end_date, length(puppy_dog_ids), nrow(excluded_puppy_sightings), n_distinct(excluded_puppy_sightings$Nome_clean)
))
cat(sprintf(
  "Cat kitten exclusion (<= %s): %d cataloged kittens; excluded %d sightings across %d unique kittens.\n",
  analysis_end_date, length(kitten_cat_ids), nrow(excluded_kitten_sightings), n_distinct(excluded_kitten_sightings$Nome_clean)
))
cat(sprintf(
  "Excluded uncataloged sighting IDs — Dogs: %d (%s) | Cats: %d (%s)\n",
  length(uncat_dogs), ifelse(length(uncat_dogs) == 0, "none", paste(uncat_dogs, collapse = ", ")),
  length(uncat_cats), ifelse(length(uncat_cats) == 0, "none", paste(uncat_cats, collapse = ", "))
))
if (length(uncat_dogs) > 0) {
  cat("Excluded sightings for uncataloged dog ID(s):\n")
  print(registros_nonjuv |> filter(espécie == "Canis familiaris", Nome_clean %in% uncat_dogs) |> count(Nome_clean, sex))
}
if (length(uncat_cats) > 0) {
  cat("Excluded sightings for uncataloged cat ID(s):\n")
  print(registros_nonjuv |> filter(espécie == "Felis catus", Nome_clean %in% uncat_cats) |> count(Nome_clean, sex))
}
cat(sprintf(
  "Excluded cataloged non-juveniles with zero validated sightings (<= %s) — Dogs: %d (%s) | Cats: %d (%s)\n",
  analysis_end_date,
  length(zero_sighting_cat_dogs), ifelse(length(zero_sighting_cat_dogs) == 0, "none", paste(zero_sighting_cat_dogs, collapse = ", ")),
  length(zero_sighting_cat_cats), ifelse(length(zero_sighting_cat_cats) == 0, "none", paste(zero_sighting_cat_cats, collapse = ", "))
))

matched_keys <- inner_join(
  animais |> distinct(Nome_clean, espécie),
  registros_nonjuv |> distinct(Nome_clean, espécie),
  by = c("Nome_clean", "espécie")
)
registros <- semi_join(registros_nonjuv, matched_keys, by = c("Nome_clean", "espécie"))
animais   <- semi_join(animais,          matched_keys, by = c("Nome_clean", "espécie"))

# Harmonize individual sex across ALL downstream analyses by coalescing catalog sex (animais$sex_cat)
n_unsexed_before <- sum(is.na(registros$sex))
registros <- registros |>
  left_join(animais |> dplyr::select(Nome_clean, espécie, sex_cat), by = c("Nome_clean", "espécie")) |>
  mutate(sex = coalesce(sex_cat, sex)) |>
  dplyr::select(-sex_cat)
n_unsexed_after <- sum(is.na(registros$sex))
if (n_unsexed_before != n_unsexed_after) {
  cat(sprintf(
    "Catalog-sex harmonization: unsexed sightings updated from %d to %d across matched individuals.
",
    n_unsexed_before, n_unsexed_after
  ))
} else {
  cat(sprintf(
    "Catalog-sex check: %d unsexed sightings across matched individuals (catalog sex already harmonized).
",
    n_unsexed_after
  ))
}

cat(sprintf(
  "Harmonized matched cohort (in BOTH catalog and sightings <= %s): Dogs = %d | Cats = %d\n",
  analysis_end_date,
  sum(animais$espécie == "Canis familiaris"),
  sum(animais$espécie == "Felis catus")
))
n_dogs_cat <- sum(animais$espécie == "Canis familiaris")
n_dogs_cast_known <- sum(animais$espécie == "Canis familiaris" & animais$sterilized_known, na.rm = TRUE)
cat(sprintf(
  "Catalog castration records among retained non-juvenile dogs: %d of %d with known castration dates (%.1f%%); %d without recorded castration dates\n",
  n_dogs_cast_known, n_dogs_cat, 100 * n_dogs_cast_known / n_dogs_cat, n_dogs_cat - n_dogs_cast_known
))
cat(sprintf(
  "Validated animal sightings date span (Registros, standardized IC/Mi-Au matched non-juvenile cohort <= %s): %s to %s (n = %d sightings)\n",
  analysis_end_date, min(registros$date_clean, na.rm = TRUE), max(registros$date_clean, na.rm = TRUE), nrow(registros)
))
n_std_dates_full  <- n_distinct(registros$date_clean)
n_std_dates_survey <- n_distinct(registros$date_clean[registros$date_clean >= food_win_start & registros$date_clean <= food_win_end])
cat(sprintf(
  "Standardized survey dates (revisit frequency from Registros, IC + Mi-Au): Full period = %d dates | Food-mapping window (2024-10-15 to 2026-01-23) = %d dates\n",
  n_std_dates_full, n_std_dates_survey
))

# 2.3 Anthropogenic resources (pontos_alimentacao)
pontos_raw <- readxl::read_excel(file_monit, sheet = "pontos_alimentacao", .name_repair = "universal", progress = FALSE) |>
  mutate(
    date_clean = parse_excel_date(data),
    frequencia_clean = str_trim(as.character(frequencia)),
    recurso_clean = str_trim(as.character(recurso)),
    predio_clean = str_trim(as.character(predio)),
    lon_key = round(as.numeric(longitude_x), 5),
    lat_key = round(as.numeric(latitude_y), 5),
    days_per_month = case_when(
      frequencia_clean == "Diariamente"  ~ 30.0,
      frequencia_clean == "Semanalmente" ~ 4.3,
      frequencia_clean == "Desativada"   ~ 0.0,
      # Singletons with monthly ('Mensalmente') or unknown ('Desconhecido') frequency are excluded consistently
      TRUE ~ NA_real_
    ),
    freq_level = factor(
      frequencia_clean,
      levels = c("Desativada", "Mensalmente", "Semanalmente", "Diariamente", "Desconhecido"),
      ordered = TRUE
    )
  ) |>
  filter(is.na(date_clean) | date_clean <= analysis_end_date)

res_crosstab <- pontos_raw |>
  count(recurso_clean, freq_level) |>
  pivot_wider(names_from = freq_level, values_from = n, values_fill = 0)
knitr::kable(res_crosstab, caption = "Raw pontos_alimentacao records by resource type and provisioning frequency")

aggregate_resource_stations <- function(df_sub) {
  per_survey <- df_sub |>
    filter(!is.na(days_per_month)) |>
    mutate(survey_date = coalesce(as.character(date_clean), "undated")) |>
    group_by(recurso_clean, lon_key, lat_key, survey_date) |>
    summarise(
      longitude_x = mean(as.numeric(longitude_x), na.rm = TRUE),
      latitude_y  = mean(as.numeric(latitude_y), na.rm = TRUE),
      n_bowls = n(),
      survey_days_per_month = max(days_per_month, na.rm = TRUE),
      survey_active = as.integer(max(days_per_month, na.rm = TRUE) > 0),
      predio = first(na.omit(predio_clean)),
      .groups = "drop"
    )

  per_survey |>
    group_by(recurso_clean, lon_key, lat_key) |>
    summarise(
      longitude_x = mean(longitude_x, na.rm = TRUE),
      latitude_y  = mean(latitude_y, na.rm = TRUE),
      predio = first(na.omit(predio)),
      n_surveys = n(),
      total_records = sum(n_bowls),
      mean_bowls_per_survey = mean(n_bowls),
      mean_days_per_month = mean(survey_days_per_month),
      max_days_per_month  = max(survey_days_per_month),
      min_days_per_month  = min(survey_days_per_month),
      prop_surveys_active  = mean(survey_active),
      provisioning_intensity = mean_bowls_per_survey * mean_days_per_month,
      status_class = case_when(
        max_days_per_month == 0  ~ "Inactive",
        max_days_per_month >= 30 ~ "Daily",
        TRUE ~ "Weekly"
      ),
      .groups = "drop"
    )
}

feeders_stations <- pontos_raw |> filter(recurso_clean == "Alimentação") |> aggregate_resource_stations()
water_stations   <- pontos_raw |> filter(recurso_clean == "Água") |> aggregate_resource_stations()

human_food_stations <- pontos_raw |>
  filter(recurso_clean == "Humano", predio_clean != "Passarela") |>
  transmute(
    recurso_clean = "Humano",
    lon_key, lat_key,
    longitude_x = as.numeric(longitude_x),
    latitude_y  = as.numeric(latitude_y),
    predio = predio_clean,
    n_surveys = 1L,
    total_records = 1L,
    mean_bowls_per_survey = 1.0,
    mean_days_per_month = 30.0,
    max_days_per_month  = 30.0,
    min_days_per_month  = 30.0,
    prop_surveys_active  = 1.0,
    provisioning_intensity = 30.0,
    status_class = "Human_Outlet_Daily"
  )

station_summary <- bind_rows(feeders_stations, water_stations, human_food_stations) |>
  group_by(recurso_clean, status_class) |>
  summarise(
    Unique_Stations = n(),
    Mean_Bowls = round(mean(mean_bowls_per_survey), 2),
    Mean_Days_Mo = round(mean(mean_days_per_month), 1),
    Mean_Prov_Intensity = round(mean(provisioning_intensity), 1),
    .groups = "drop"
  )
knitr::kable(station_summary, caption = "Aggregated unique resource stations with bowl multiplicity and provisioning intensity (bowl-days/month)")

# Concise supplementary table of survey counts and frequency classifications per resource category
survey_coverage_tbl <- bind_rows(feeders_stations, water_stations, human_food_stations) |>
  group_by(recurso_clean, status_class) |>
  summarise(
    Unique_Stations       = n(),
    Single_Survey_n1       = sum(n_surveys == 1),
    Multi_Survey_n2plus    = sum(n_surveys >= 2),
    Median_Surveys         = round(median(n_surveys), 1),
    IQR_Surveys            = sprintf("%.1f-%.1f", quantile(n_surveys, 0.25), quantile(n_surveys, 0.75)),
    Range_Surveys          = sprintf("%d-%d", min(n_surveys), max(n_surveys)),
    Always_Daily_MultiSurvey = sum(n_surveys >= 2 & min_days_per_month >= 30),
    Mean_Days_Mo          = round(mean(mean_days_per_month), 1),
    .groups = "drop"
  )
knitr::kable(
  survey_coverage_tbl,
  caption = "Table S1. Survey-frequency coverage and temporal persistence across mapped campus food and water resource categories"
)

# Transparent survey-frequency and Desconhecido-coordinate summary
desc_food_rows <- pontos_raw |> filter(recurso_clean %in% c("Alimentação", "Humano"), frequencia_clean == "Desconhecido")
cat(sprintf(
  "Resource survey coverage: n_surveys per unique retained community food station (n = %d) median = %.1f (IQR = %.1f-%.1f, range = %d-%d). Excluded unknown-frequency ('Desconhecido') food records: %d rows (%d unique coordinates) plus singleton monthly ('Mensalmente') records (n = 1 food, n = 1 water). Note: status_class = 'Daily' assigns stations with max_days_per_month >= 30 across surveys (explaining Mean_Days_Mo = 27.4 < 30.0 where some daily stations were weekly on other survey dates).
",
  nrow(feeders_stations), median(feeders_stations$n_surveys),
  quantile(feeders_stations$n_surveys, 0.25), quantile(feeders_stations$n_surveys, 0.75),
  min(feeders_stations$n_surveys), max(feeders_stations$n_surveys),
  nrow(desc_food_rows), n_distinct(paste(desc_food_rows$lon_key, desc_food_rows$lat_key))
))

# 2.4 Survey effort (esforco_amostral)
esforco <- readxl::read_excel(file_monit, sheet = "esforco_amostral", .name_repair = "universal", progress = FALSE) |>
  filter(!is.na(data)) |>
  mutate(
    data_clean = parse_excel_date(data),
    tempo_gasto_min = suppressWarnings(as.numeric(tempo_gasto_min)),
    distancia_percorrida_km = suppressWarnings(as.numeric(str_replace(as.character(distancia_percorrida_km), ",", "."))),
    zona = case_when(
      as.character(zona) == "1.0" ~ "1",
      as.character(zona) == "2.0" ~ "2",
      is.na(zona) ~ "Missing",
      TRUE ~ as.character(zona)
    )
  )

# Survey & fix verified year-entry typo in esforco_amostral: two sessions entered as 2023-01-23 sit sequentially
# between 2026-01-22 and 2026-05-25 and match 15 validated sightings on 2026-01-23 (7 + 8 = 15 individuals)
n_date_typo_2023 <- sum(esforco$data_clean == as.Date("2023-01-23"), na.rm = TRUE)
if (n_date_typo_2023 > 0) {
  esforco <- esforco |>
    mutate(data_clean = if_else(data_clean == as.Date("2023-01-23"), food_win_end, data_clean))
  cat(sprintf(
    "Effort date-typo correction: recoded %d esforco_amostral rows from 2023-01-23 to 2026-01-23 (matching 2026-01-23 sightings; effort span now aligns with Registros starting 2023-08-28).
",
    n_date_typo_2023
  ))
}

n_esforco_post_nov2026 <- sum(!is.na(esforco$data_clean) & esforco$data_clean > analysis_end_date)
esforco <- esforco |> filter(!is.na(data_clean), data_clean <= analysis_end_date)
cat(sprintf(
  "Survey effort cutoff (<= %s): excluded %d ongoing post-November 2026 sessions.\n",
  analysis_end_date, n_esforco_post_nov2026
))

zone_effort <- esforco |>
  group_by(zona) |>
  summarise(
    sessions = n(),
    unique_dates = n_distinct(data_clean),
    hours = round(sum(tempo_gasto_min, na.rm = TRUE) / 60, 2),
    n_hours_recorded = sum(!is.na(tempo_gasto_min)),
    km = round(sum(distancia_percorrida_km, na.rm = TRUE), 2),
    n_km_recorded = sum(!is.na(distancia_percorrida_km)),
    .groups = "drop"
  )
knitr::kable(zone_effort, caption = "Survey effort breakdown by campus zone (esforco_amostral)")

esf_spd <- esforco |> filter(!is.na(tempo_gasto_min), tempo_gasto_min > 0, !is.na(distancia_percorrida_km)) |>
  mutate(speed_kmh = distancia_percorrida_km / (tempo_gasto_min / 60))
cat(sprintf(
  "Survey effort span (esforco_amostral): %s to %s | %d sessions across %d unique dates | %.2f h (n=%d) | %.2f km (n=%d) | speed = %.2f +/- %.2f km/h (median %.2f)\n",
  min(esforco$data_clean, na.rm = TRUE), max(esforco$data_clean, na.rm = TRUE),
  nrow(esforco), n_distinct(esforco$data_clean),
  sum(esforco$tempo_gasto_min, na.rm = TRUE) / 60, sum(!is.na(esforco$tempo_gasto_min)),
  sum(esforco$distancia_percorrida_km, na.rm = TRUE), sum(!is.na(esforco$distancia_percorrida_km)),
  mean(esf_spd$speed_kmh, na.rm = TRUE), sd(esf_spd$speed_kmh, na.rm = TRUE), median(esf_spd$speed_kmh, na.rm = TRUE)
))
cat("Note: esforco_amostral distances reflect single-observer tracks and do not include simultaneous multi-observer walkway coverage; standardized per-session team route effort is quantified via campus survey-route length x standardized survey dates.\n")

# Zone-level survey effort summary during the food-mapping window (Oct 15, 2024 - Jan 23, 2026)
esforco_survey_zone <- esforco |>
  filter(data_clean >= food_win_start & data_clean <= food_win_end) |>
  mutate(zona_clean = ifelse(is.na(zona) | str_trim(as.character(zona)) == "", "Missing", str_trim(as.character(zona)))) |>
  group_by(zona_clean) |>
  summarise(
    sessions = n(),
    unique_dates = n_distinct(data_clean),
    hours = round(sum(tempo_gasto_min, na.rm = TRUE) / 60, 2),
    n_hours_recorded = sum(!is.na(tempo_gasto_min)),
    km = round(sum(distancia_percorrida_km, na.rm = TRUE), 2),
    n_km_recorded = sum(!is.na(distancia_percorrida_km)),
    .groups = "drop"
  )
knitr::kable(
  esforco_survey_zone,
  caption = "Table S2. Zone-level survey effort during the food-mapping window (Oct 15, 2024 - Jan 23, 2026)"
)
cat(sprintf(
  "Resource survey date span (pontos_raw): %s to %s (n = %d dated records out of %d total rows; %d undated Humano rows)\n",
  min(pontos_raw$date_clean, na.rm = TRUE), max(pontos_raw$date_clean, na.rm = TRUE),
  sum(!is.na(pontos_raw$date_clean)), nrow(pontos_raw), sum(is.na(pontos_raw$date_clean))
))
cat("Cataloged cat age classes (juveniles excluded):\n")
print(table(animais_all$estagio_clean[animais_all$espécie == "Felis catus"], useNA = "ifany"))

# --- Chunk: effort-bias-observers-time ---
# Parse number of observers directly from esforco_amostral$pessoas_numero
if (!("pessoas_numero" %in% names(esforco))) {
  stop("Column 'pessoas_numero' not found in esforco_amostral. Available columns: ", paste(names(esforco), collapse = ", "))
}

esforco_prep <- esforco |>
  mutate(
    n_obs_row = suppressWarnings(as.numeric(str_replace(as.character(pessoas_numero), ",", ".")))
  )

# Aggregate esforco_amostral by survey date (summing observer counts and duration across same-day zone sessions)
effort_by_date <- esforco_prep |>
  group_by(data_clean) |>
  summarise(
    n_sessions = n(),
    n_observers = if (all(is.na(n_obs_row))) NA_real_ else sum(n_obs_row, na.rm = TRUE),
    total_time_min = if (all(is.na(tempo_gasto_min))) NA_real_ else sum(tempo_gasto_min, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    n_observers = if_else(!is.na(n_observers) & n_observers <= 0, NA_real_, n_observers),
    total_time_min = if_else(!is.na(total_time_min) & total_time_min <= 0, NA_real_, total_time_min)
  )

# Daily total unique non-juvenile dogs recorded (Registros, matched cohort)
dogs_by_date <- registros |>
  filter(espécie == "Canis familiaris") |>
  group_by(date_clean) |>
  summarise(
    n_unique_dogs = n_distinct(Nome_clean),
    n_dog_sightings = n(),
    .groups = "drop"
  )

# Join effort dates with daily dog counts (retaining all esforco_amostral dates; 0 if no dogs recorded that date)
effort_dogs_daily <- effort_by_date |>
  left_join(dogs_by_date, by = c("data_clean" = "date_clean")) |>
  mutate(
    n_unique_dogs = replace_na(n_unique_dogs, 0L),
    n_dog_sightings = replace_na(n_dog_sightings, 0L),
    year = as.integer(format(data_clean, "%Y")),
    in_food_window = data_clean >= food_win_start & data_clean <= food_win_end
  )

# Helper to run correlation + NB GLM diagnostics for a given timeframe
run_effort_bias_tests <- function(df, period_label) {
  # 1. Univariate Spearman & Pearson correlations + NB GLMs
  test_var <- function(var_name, var_label) {
    sub <- df |> filter(!is.na(.data[[var_name]]))
    n_d <- nrow(sub)
    if (n_d < 5 || sd(sub[[var_name]], na.rm = TRUE) == 0) {
      return(tibble(
        Period = period_label, Predictor = var_label, n_dates = n_d,
        Spearman_rho = NA_real_, Spearman_p = NA_real_,
        Pearson_r = NA_real_, Pearson_p = NA_real_,
        NB_IRR_per_unit = NA_character_, NB_p = NA_real_
      ))
    }
    sp <- suppressWarnings(cor.test(sub[[var_name]], sub$n_unique_dogs, method = "spearman", exact = FALSE))
    pe <- suppressWarnings(cor.test(sub[[var_name]], sub$n_unique_dogs, method = "pearson"))
    f_nb <- as.formula(paste("n_unique_dogs ~", var_name))
    m_nb <- tryCatch(
      fit_glmmtmb_safe(f_nb, data = sub, family = glmmTMB::nbinom2()),
      error = function(e) glm(f_nb, data = sub, family = poisson())
    )
    record_glmmtmb_conv(m_nb, sprintf("effort_bias_%s_%s", period_label, var_name), "01_data_and_spatial")
    co <- summary(m_nb)$coefficients$cond
    if (is.null(co)) co <- summary(m_nb)$coefficients
    est <- co[var_name, "Estimate"]
    se  <- co[var_name, "Std. Error"]
    pv  <- co[var_name, ncol(co)]
    irr_str <- sprintf("%.4f [%.4f, %.4f]", exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se))

    tibble(
      Period = period_label,
      Predictor = var_label,
      n_dates = n_d,
      Spearman_rho = round(unname(sp$estimate), 3),
      Spearman_p = signif(sp$p.value, 3),
      Pearson_r = round(unname(pe$estimate), 3),
      Pearson_p = signif(pe$p.value, 3),
      NB_IRR_per_unit = irr_str,
      NB_p = signif(pv, 3)
    )
  }

  uni_tbl <- bind_rows(
    test_var("n_observers", "Number of observers"),
    test_var("total_time_min", "Time taken (min)")
  )

  # 2. Joint multivariable NB GLM: n_unique_dogs ~ scale(n_observers) + scale(total_time_min)
  sub_joint <- df |> filter(!is.na(n_observers), !is.na(total_time_min))
  joint_tbl <- NULL
  if (nrow(sub_joint) >= 8 && sd(sub_joint$n_observers) > 0 && sd(sub_joint$total_time_min) > 0) {
    sub_joint <- sub_joint |>
      mutate(
        obs_z  = as.numeric(scale(n_observers)),
        time_z = as.numeric(scale(total_time_min))
      )
    m_joint <- tryCatch(
      fit_glmmtmb_safe(n_unique_dogs ~ obs_z + time_z, data = sub_joint, family = glmmTMB::nbinom2()),
      error = function(e) glm(n_unique_dogs ~ obs_z + time_z, data = sub_joint, family = poisson())
    )
    record_glmmtmb_conv(m_joint, sprintf("effort_bias_joint_%s", period_label), "01_data_and_spatial")
    co_j <- summary(m_joint)$coefficients$cond
    if (is.null(co_j)) co_j <- summary(m_joint)$coefficients
    joint_tbl <- tibble(
      Period = period_label,
      n_dates = nrow(sub_joint),
      Predictor = c("Number of observers (z)", "Time taken (z)"),
      Estimate = round(co_j[c("obs_z", "time_z"), "Estimate"], 3),
      IRR_95CI = sprintf(
        "%.3f [%.3f, %.3f]",
        exp(co_j[c("obs_z", "time_z"), "Estimate"]),
        exp(co_j[c("obs_z", "time_z"), "Estimate"] - 1.96 * co_j[c("obs_z", "time_z"), "Std. Error"]),
        exp(co_j[c("obs_z", "time_z"), "Estimate"] + 1.96 * co_j[c("obs_z", "time_z"), "Std. Error"])
      ),
      p_value = signif(co_j[c("obs_z", "time_z"), ncol(co_j)], 3)
    )
  }

  list(uni = uni_tbl, joint = joint_tbl, data = df)
}

res_bias_full   <- run_effort_bias_tests(effort_dogs_daily, "Full Period (Aug 2023 - Nov 2026)")
res_bias_window <- run_effort_bias_tests(
  effort_dogs_daily |> filter(in_food_window),
  "Food-Mapping Window (Oct 2024 - Jan 2026)"
)

# Leave-outliers-out sensitivity checks for early-pilot leverage dates (Aug-Sep 2023)
pilot_peak_dates <- as.Date(c("2023-09-04", "2023-09-08"))
pilot_all3_dates <- as.Date(c("2023-08-29", "2023-09-04", "2023-09-08"))

res_bias_no2 <- run_effort_bias_tests(
  effort_dogs_daily |> filter(!(data_clean %in% pilot_peak_dates)),
  "Sensitivity: Full Period excl. 2 pilot peaks (2023-09-04, 2023-09-08)"
)

res_bias_no3 <- run_effort_bias_tests(
  effort_dogs_daily |> filter(!(data_clean %in% pilot_all3_dates)),
  "Sensitivity: Full Period excl. 3 Aug-Sep 2023 pilot outliers"
)

bias_uni_all <- bind_rows(
  res_bias_full$uni,
  res_bias_window$uni,
  res_bias_no2$uni,
  res_bias_no3$uni
)
bias_joint_all <- bind_rows(
  res_bias_full$joint,
  res_bias_window$joint,
  res_bias_no2$joint,
  res_bias_no3$joint
)

print(knitr::kable(
  bias_uni_all,
  caption = "Univariate tests and leave-outliers-out sensitivity checks of daily unique dogs recorded vs. number of observers and survey duration (esforco_amostral)"
))

if (!is.null(bias_joint_all) && nrow(bias_joint_all) > 0) {
  print(knitr::kable(
    bias_joint_all,
    caption = "Joint Negative Binomial models (standardized predictors) of daily unique dogs recorded ~ observers + time taken"
  ))
}

# Summary of the 3 early-pilot leverage dates driving the full-period univariate duration slope
pilot_outlier_tbl <- effort_dogs_daily |>
  filter(data_clean %in% pilot_all3_dates) |>
  transmute(
    Date = as.character(data_clean),
    Sessions = n_sessions,
    Observers = n_observers,
    Duration_min = total_time_min,
    Unique_dogs = n_unique_dogs,
    In_food_window = in_food_window
  )

print(knitr::kable(
  pilot_outlier_tbl,
  caption = "Early-pilot survey dates (August-September 2023) acting as high-leverage outliers in the full-period univariate duration analysis"
))

# Temporal representativeness summary by calendar year
effort_year_summary <- effort_dogs_daily |>
  group_by(Year = as.character(year)) |>
  summarise(
    Effort_dates = n(),
    Dates_with_duration = sum(!is.na(total_time_min)),
    Dates_with_observers = sum(!is.na(n_observers)),
    Food_window_dates = sum(in_food_window),
    Duration_median_IQR = sprintf(
      "%.1f [%.1f-%.1f]",
      median(total_time_min, na.rm = TRUE),
      quantile(total_time_min, 0.25, na.rm = TRUE),
      quantile(total_time_min, 0.75, na.rm = TRUE)
    ),
    Unique_dogs_median_range = sprintf(
      "%.1f [%d-%d]",
      median(n_unique_dogs, na.rm = TRUE),
      min(n_unique_dogs, na.rm = TRUE),
      max(n_unique_dogs, na.rm = TRUE)
    ),
    .groups = "drop"
  )

effort_total_row <- effort_dogs_daily |>
  summarise(
    Year = "Total (2023-2026)",
    Effort_dates = n(),
    Dates_with_duration = sum(!is.na(total_time_min)),
    Dates_with_observers = sum(!is.na(n_observers)),
    Food_window_dates = sum(in_food_window),
    Duration_median_IQR = sprintf(
      "%.1f [%.1f-%.1f]",
      median(total_time_min, na.rm = TRUE),
      quantile(total_time_min, 0.25, na.rm = TRUE),
      quantile(total_time_min, 0.75, na.rm = TRUE)
    ),
    Unique_dogs_median_range = sprintf(
      "%.1f [%d-%d]",
      median(n_unique_dogs, na.rm = TRUE),
      min(n_unique_dogs, na.rm = TRUE),
      max(n_unique_dogs, na.rm = TRUE)
    )
  )

print(knitr::kable(
  bind_rows(effort_year_summary, effort_total_row),
  caption = "Temporal coverage and representativeness of sampling-effort bias diagnostics across the three-year monitoring program (esforco_amostral)"
))

# Diagnostic 2x2 scatter plot (Top: Full Period; Bottom: Food-Mapping Window)
make_bias_scatter <- function(df, x_var, x_lab, title_txt, stats_row, col_pt) {
  sub <- df |> filter(!is.na(.data[[x_var]]))
  if (nrow(sub) < 3) return(ggplot() + theme_void() + labs(title = paste(title_txt, "(insufficient data)")))
  sub_lbl <- sprintf(
    "n = %d dates | Spearman rho = %.3f (p = %s)\nNB GLM p = %s",
    stats_row$n_dates, stats_row$Spearman_rho, stats_row$Spearman_p, stats_row$NB_p
  )
  ggplot(sub, aes(x = .data[[x_var]], y = n_unique_dogs)) +
    geom_point(alpha = 0.7, size = 2.2, color = col_pt) +
    geom_smooth(method = "glm", method.args = list(family = "poisson"), se = TRUE, color = "grey20", fill = col_pt, alpha = 0.18) +
    labs(title = title_txt, subtitle = sub_lbl, x = x_lab, y = "Unique dogs recorded / date") +
    theme_bw(base_size = 10.5) +
    theme(
      plot.title = element_text(face = "bold", size = 10.5),
      plot.subtitle = element_text(size = 8.8, color = "grey30"),
      panel.grid.minor = element_blank()
    )
}

p_b1 <- make_bias_scatter(
  res_bias_full$data, "n_observers", "Number of observers",
  "(A) Full Period: Dogs vs. Observers",
  res_bias_full$uni |> filter(Predictor == "Number of observers"), "#0072B2"
)
p_b2 <- make_bias_scatter(
  res_bias_full$data, "total_time_min", "Survey time taken (min)",
  "(B) Full Period: Dogs vs. Time Taken",
  res_bias_full$uni |> filter(Predictor == "Time taken (min)"), "#0072B2"
)
p_b3 <- make_bias_scatter(
  res_bias_window$data, "n_observers", "Number of observers",
  "(C) Food-Mapping Window: Dogs vs. Observers",
  res_bias_window$uni |> filter(Predictor == "Number of observers"), "#D55E00"
)
p_b4 <- make_bias_scatter(
  res_bias_window$data, "total_time_min", "Survey time taken (min)",
  "(D) Food-Mapping Window: Dogs vs. Time Taken",
  res_bias_window$uni |> filter(Predictor == "Time taken (min)"), "#D55E00"
)

fig_effort_bias <- (p_b1 | p_b2) / (p_b3 | p_b4) +
  plot_annotation(
    title = "Sampling-effort bias diagnostics: daily unique dogs recorded vs. observer count and survey duration",
    theme = theme(plot.title = element_text(face = "bold", size = 12))
  )
print(fig_effort_bias)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
ggsave(
  file.path("figures", "Figure_S0b_effort_bias.png"),
  plot = fig_effort_bias,
  width = 9.5, height = 7.2, dpi = 300, bg = "white"
)

# --- Chunk: effort-bias-inline-scalars ---
n_eff_dates       <- nrow(effort_dogs_daily)
n_eff_fw_dates    <- sum(effort_dogs_daily$in_food_window, na.rm = TRUE)
n_eff_dur_dates   <- sum(!is.na(effort_dogs_daily$total_time_min))
dur_med_min       <- median(effort_dogs_daily$total_time_min, na.rm = TRUE)
dur_q25_min       <- as.numeric(quantile(effort_dogs_daily$total_time_min, 0.25, na.rm = TRUE))
dur_q75_min       <- as.numeric(quantile(effort_dogs_daily$total_time_min, 0.75, na.rm = TRUE))
n_eff_no2_dur     <- sum(!is.na(effort_dogs_daily$total_time_min) & !(effort_dogs_daily$data_clean %in% pilot_peak_dates))
n_eff_no3_dur     <- sum(!is.na(effort_dogs_daily$total_time_min) & !(effort_dogs_daily$data_clean %in% pilot_all3_dates))
eff_date_min_str  <- format(min(effort_dogs_daily$data_clean, na.rm = TRUE), "%B %d, %Y")
eff_date_max_str  <- format(max(effort_dogs_daily$data_clean, na.rm = TRUE), "%B %d, %Y")
fw_start_str      <- format(food_win_start, "%B %d, %Y")
fw_end_str        <- format(food_win_end, "%B %d, %Y")
yr_2023           <- sum(effort_dogs_daily$year == 2023, na.rm = TRUE)
yr_2024           <- sum(effort_dogs_daily$year == 2024, na.rm = TRUE)
yr_2024_dur       <- sum(effort_dogs_daily$year == 2024 & !is.na(effort_dogs_daily$total_time_min), na.rm = TRUE)
yr_2025           <- sum(effort_dogs_daily$year == 2025, na.rm = TRUE)
yr_2026           <- sum(effort_dogs_daily$year == 2026, na.rm = TRUE)
n_std_matched_eff <- sum(unique(registros$date_clean) %in% effort_dogs_daily$data_clean)
pct_std_matched   <- 100 * n_std_matched_eff / n_std_dates_full
pct_pilot_out     <- 100 * length(pilot_all3_dates) / n_eff_dur_dates
pct_non_pilot     <- 100 - pct_pilot_out

# --- Chunk: make-spatial ---
set.seed(123)

sightings_all_utm <- registros |>
  st_as_sf(coords = c("x_longitude", "y_latitude"), crs = 4326, remove = FALSE) |>
  st_transform(crs = target_crs)

to_utm_sf <- function(df) {
  df |>
    st_as_sf(coords = c("longitude_x", "latitude_y"), crs = 4326, remove = FALSE) |>
    st_transform(crs = target_crs)
}

feeders_sf        <- to_utm_sf(feeders_stations)
feeders_active_sf <- feeders_sf |> filter(status_class != "Inactive")
feeders_daily_sf  <- feeders_sf |> filter(status_class == "Daily")
feeders_interm_sf <- feeders_sf |> filter(status_class == "Weekly")
feeders_deact_sf  <- feeders_sf |> filter(status_class == "Inactive")
water_active_sf   <- to_utm_sf(water_stations) |> filter(status_class != "Inactive")
human_sf          <- to_utm_sf(human_food_stations)

daily_food_sf      <- bind_rows(human_sf, feeders_daily_sf)
all_active_food_sf <- bind_rows(human_sf, feeders_active_sf)

# Reproducible GIS setup: no external marco_zero_rasters/*.tif required!
# Study polygon comes from zonas_bruno.gpkg; building distances are computed directly from the building
# polygon layer in marco_zero_2026_31982.gpkg (coding building interiors as 0 m via sf::st_distance()).
has_zonas <- file.exists("zonas_bruno.gpkg")
if (has_zonas) {
  zonas <- st_read("zonas_bruno.gpkg", layer = "zonas", quiet = TRUE) |>
    st_transform(crs = target_crs)
  study_poly <- st_union(st_buffer(zonas, 5)) |> st_as_sf()
} else {
  message("zonas_bruno.gpkg not found; using convex-hull study window.")
  study_poly <- st_union(sightings_all_utm) |> st_convex_hull() |> st_as_sf()
}

buildings_utm <- NULL
if (file.exists(fmz)) {
  fmz_layers_s3 <- sf::st_layers(fmz)$name
  bldg_layer_s3 <- fmz_layers_s3[grepl("build|predio|edif", fmz_layers_s3, ignore.case = TRUE)][1]
  if (!is.na(bldg_layer_s3)) {
    buildings_utm <- sf::st_read(fmz, layer = bldg_layer_s3, quiet = TRUE) |>
      sf::st_zm(drop = TRUE, what = "ZM") |>
      sf::st_make_valid() |>
      sf::st_transform(crs = target_crs)
    cat(sprintf(
      "Loaded %d campus building polygons from %s (layer = '%s'); interiors coded as 0 m via sf::st_distance().
",
      nrow(buildings_utm), fmz, bldg_layer_s3
    ))
  }
}

# Build a reproducible 5 m in-memory building-distance raster directly from buildings_utm (interior = 0 m)
pred_dist_r <- NULL
if (!is.null(buildings_utm) && nrow(buildings_utm) > 0) {
  bldg_bbox <- st_bbox(st_buffer(study_poly, 50))
  pred_tmpl <- terra::rast(
    xmin = bldg_bbox["xmin"], xmax = bldg_bbox["xmax"],
    ymin = bldg_bbox["ymin"], ymax = bldg_bbox["ymax"],
    resolution = 5, crs = paste0("EPSG:", target_crs)
  )
  bldg_vect <- terra::vect(buildings_utm)
  bldg_rast <- terra::rasterize(bldg_vect, pred_tmpl, field = 1, touches = TRUE)
  pred_dist_r <- terra::distance(bldg_rast)
  rm(pred_tmpl, bldg_vect, bldg_rast)
  cat("Computed reproducible 5 m building-distance surface directly from campus building polygons (interior = 0 m).
")
} else if (file.exists("marco_zero_rasters/predio_dist.tif")) {
  pred_dist_r <- terra::rast("marco_zero_rasters/predio_dist.tif")
  cat("Fallback: loaded external marco_zero_rasters/predio_dist.tif.
")
}

use_local_gis <- has_zonas && !is.null(pred_dist_r)
human_food_dist_r <- NULL # Not required; dist_human_food_m uses exact sf::st_distance(cent_sf, human_sf)

study_area_ha <- as.numeric(st_area(study_poly)) / 10000
cat(sprintf("Study window area: %.2f ha\n", study_area_ha))
survey_area_ha <- as.numeric(st_area(study_poly)) / 10000
if (file.exists(fmz)) {
  fmz_lyrs_area <- sf::st_layers(fmz)$name
  campus_lyr_area <- fmz_lyrs_area[grepl("campus|outer|limit|bound", fmz_lyrs_area, ignore.case = TRUE)][1]
  if (!is.na(campus_lyr_area)) {
    campus_poly_utm <- sf::st_read(fmz, layer = campus_lyr_area, quiet = TRUE) |>
      sf::st_transform(target_crs) |>
      sf::st_make_valid() |>
      sf::st_union()
    campus_total_ha <- as.numeric(sf::st_area(campus_poly_utm)) / 10000
    pct_campus_surveyed <- 100 * survey_area_ha / campus_total_ha
    cat(sprintf(
      "Total campus area (%s): %.2f ha | Surveyed area: %.2f ha (%.1f%% of campus)\n",
      campus_lyr_area, campus_total_ha, survey_area_ha, pct_campus_surveyed
    ))
  }
}

# HARMONIZED CAMPUS-WINDOW MASK: exclude closed fenced building-site sightings from ALL downstream analyses
sightings_all_utm <- sightings_all_utm |>
  mutate(in_window = lengths(st_intersects(geometry, study_poly)) > 0)

sightings_campus  <- sightings_all_utm |> filter(in_window)
sightings_outside <- sightings_all_utm |> filter(!in_window)

# Load campus survey routes (marco_zero_dedup_routes_by_zone_31982.gpkg)
has_footways <- file.exists(file_routes)
footways_lines <- NULL
walkway_buf20  <- NULL
if (has_footways) {
  footways <- sf::st_read(file_routes, layer = "deduplicated_routes_by_zone", quiet = TRUE) |>
    st_transform(crs = target_crs) |>
    st_make_valid()
  footways_win <- suppressWarnings(st_intersection(footways, st_geometry(study_poly)))
  footways_lines <- suppressWarnings(st_collection_extract(footways_win, "LINESTRING"))
  if (nrow(footways_lines) == 0) footways_lines <- footways_win

  # 20 m corridor buffer (approximate visual detection swath along surveyed routes, clipped to surveyed window)
  walkway_buf20 <- suppressWarnings(
    st_union(st_buffer(footways_lines, dist = 20)) |>
      st_intersection(st_geometry(study_poly)) |>
      st_as_sf()
  )
  walkway_total_km <- sum(as.numeric(st_length(st_geometry(footways_lines))), na.rm = TRUE) / 1000
  walkway_buf20_ha <- as.numeric(st_area(walkway_buf20)) / 10000
  dogs_in_tmp <- sightings_campus |> filter(espécie == "Canis familiaris")
  dist_dog_fw <- apply(st_distance(dogs_in_tmp, footways_lines), 1, min) |> as.numeric()
  cat(sprintf(
    "Campus survey routes loaded (%s): %.2f km inside %.2f ha window | 20 m survey-strip buffer = %.2f ha (%.1f%% of window)\n",
    file_routes, walkway_total_km, study_area_ha, walkway_buf20_ha, 100 * walkway_buf20_ha / study_area_ha
  ))
  if (all(c("source", "Zonas") %in% names(footways_lines))) {
    route_src_tbl <- footways_lines |>
      mutate(len_km_win = as.numeric(st_length(st_geometry(footways_lines))) / 1000) |>
      st_drop_geometry() |>
      group_by(Zonas, source) |>
      summarise(n_segments = n(), length_km = round(sum(len_km_win, na.rm = TRUE), 3), .groups = "drop")
    cat("Inside-window route length breakdown by zone and source:\n")
    print(route_src_tbl)
  }
  cat(sprintf(
    "Campus dog sightings distance to nearest surveyed route: median = %.1f m (IQR %.1f-%.1f m; %.1f%% <= 20 m, %.1f%% <= 30 m)\n",
    median(dist_dog_fw), quantile(dist_dog_fw, 0.25), quantile(dist_dog_fw, 0.75),
    100 * mean(dist_dog_fw <= 20), 100 * mean(dist_dog_fw <= 30)
  ))
} else {
  message("Survey routes file (marco_zero_dedup_routes_by_zone_31982.gpkg) not found; route/footway covariates omitted.")
}

# 1 m jitter strictly for spatstat point-pattern analyses (applied AFTER window filtering, clipped inside window)
sightings_campus_jit <- sightings_campus |> st_jitter(amount = 1) |> st_filter(study_poly)

# Transparent sample-accounting table reconciling catalog, total, outside-window, and inside-window counts
accounting_tbl <- map_dfr(c("Canis familiaris", "Felis catus"), function(sp) {
  cat_n <- animais |> filter(espécie == sp) |> nrow()
  all_sp <- sightings_all_utm |> filter(espécie == sp)
  in_sp  <- sightings_campus |> filter(espécie == sp)
  out_sp <- sightings_outside |> filter(espécie == sp)
  out_only_ids <- setdiff(unique(out_sp$Nome_clean), unique(in_sp$Nome_clean))

  cent_all <- in_sp |>
    mutate(utm_x = st_coordinates(geometry)[, 1], utm_y = st_coordinates(geometry)[, 2]) |>
    st_drop_geometry() |>
    group_by(Nome_clean) |>
    summarise(utm_x = mean(utm_x), utm_y = mean(utm_y), .groups = "drop") |>
    st_as_sf(coords = c("utm_x", "utm_y"), crs = target_crs)
  cent_in <- st_filter(cent_all, study_poly)

  tibble(
    Species = sp,
    Cataloged_NonJuvenile = cat_n,
    Sightings_Total = nrow(all_sp),
    Indiv_Total = n_distinct(all_sp$Nome_clean),
    Sightings_Outside = nrow(out_sp),
    Indiv_Outside_Only = length(out_only_ids),
    Sightings_In_Window = nrow(in_sp),
    Indiv_In_Window = n_distinct(in_sp$Nome_clean),
    Sexed_Sightings_In_Win = sum(!is.na(in_sp$sex)),
    Female_Sightings_In_Win = sum(in_sp$sex == "Female", na.rm = TRUE),
    Male_Sightings_In_Win = sum(in_sp$sex == "Male", na.rm = TRUE),
    Centroids_In_NonConvex_Win = nrow(cent_in)
  )
})
accounting_long <- accounting_tbl |>
  pivot_longer(-Species, names_to = "Metric", values_to = "Count") |>
  pivot_wider(names_from = Species, values_from = Count)
knitr::kable(accounting_long, caption = sprintf("Harmonized sample accounting (matched catalog-sighting non-juvenile cohort through November 30, 2026, inside vs. outside %.2f ha surveyed campus window)", study_area_ha))

out_dogs <- sightings_outside |> filter(espécie == "Canis familiaris")
cat(sprintf(
  "Excluded fenced-site dog sightings: n = %d sightings across %d unique dogs (%s to %s)\n",
  nrow(out_dogs), n_distinct(out_dogs$Nome_clean),
  min(out_dogs$date_clean, na.rm = TRUE), max(out_dogs$date_clean, na.rm = TRUE)
))

if (use_local_gis) {
  station_ctx <- bind_rows(
    daily_food_sf     |> mutate(Layer = "Combined daily food (6 permanent + 15 daily comm.)"),
    feeders_interm_sf |> mutate(Layer = "Weekly community feeding stations (n = 24)"),
    feeders_deact_sf  |> mutate(Layer = "Inactive stations (control, n = 9)")
  )
  station_ctx$dist_building_m <- terra::extract(pred_dist_r, terra::vect(station_ctx))[, 2]
  if (has_footways) {
    station_ctx$dist_footway_m <- apply(st_distance(station_ctx, footways_lines), 1, min) |> as.numeric()
  }
  ctx_tbl <- station_ctx |>
    st_drop_geometry() |>
    group_by(Layer) |>
    summarise(
      n_stations = n(),
      median_dist_building_m = round(median(dist_building_m, na.rm = TRUE), 1),
      iqr_dist_building_m = sprintf("%.1f-%.1f", quantile(dist_building_m, 0.25, na.rm = TRUE), quantile(dist_building_m, 0.75, na.rm = TRUE)),
      median_dist_footway_m = if (has_footways) round(median(dist_footway_m, na.rm = TRUE), 1) else NA_real_,
      .groups = "drop"
    )
  # Include active water stations in spatial context check (Claim Audit: verify water-station building distances)
  if (exists("water_active_sf") && !is.null(water_active_sf) && nrow(water_active_sf) > 0) {
    water_ctx <- water_active_sf |> mutate(Layer = "Active water stations")
    water_ctx$dist_building_m <- terra::extract(pred_dist_r, terra::vect(water_ctx))[, 2]
    if (has_footways) water_ctx$dist_footway_m <- apply(st_distance(water_ctx, footways_lines), 1, min) |> as.numeric()
    water_row <- water_ctx |>
      st_drop_geometry() |>
      group_by(Layer) |>
      summarise(
        n_stations = n(),
        median_dist_building_m = round(median(dist_building_m, na.rm = TRUE), 1),
        iqr_dist_building_m = sprintf("%.1f-%.1f", quantile(dist_building_m, 0.25, na.rm = TRUE), quantile(dist_building_m, 0.75, na.rm = TRUE)),
        median_dist_footway_m = if (has_footways) round(median(dist_footway_m, na.rm = TRUE), 1) else NA_real_,
        .groups = "drop"
      )
    ctx_tbl <- bind_rows(ctx_tbl, water_row)
  }
  knitr::kable(ctx_tbl, caption = "Spatial context check: distance to campus buildings and footways across active vs. inactive food and water stations (5 m raster distance surface)")

  # Inventory of the 15 daily community feeding stations (verifying B. Física 55.8 and n = 12 single-bowl daily feeders)
  daily_comm_inv <- feeders_daily_sf |>
    st_drop_geometry() |>
    dplyr::select(any_of(c("predio", "n_surveys", "total_records", "mean_bowls_per_survey", "mean_days_per_month", "provisioning_intensity"))) |>
    arrange(desc(provisioning_intensity))
  n_single_all <- sum(abs(daily_comm_inv$mean_bowls_per_survey - 1.0) < 1e-6, na.rm = TRUE)
  n_single_30  <- sum(abs(daily_comm_inv$mean_bowls_per_survey - 1.0) < 1e-6 & abs(daily_comm_inv$provisioning_intensity - 30.0) < 1e-6, na.rm = TRUE)
  cat(sprintf(
    "Daily community feeding stations (n = %d): %d single-bowl stations overall (%d at provisioning_intensity == 30.0, %d with lower active days/month); max provisioning_intensity = %.1f\n",
    nrow(daily_comm_inv),
    n_single_all,
    n_single_30,
    n_single_all - n_single_30,
    max(daily_comm_inv$provisioning_intensity, na.rm = TRUE)
  ))
  knitr::kable(daily_comm_inv, caption = "Table S1B. Station-level inventory of all 15 daily community feeding stations (mean bowls/visit, active days/month, and provisioning intensity)") |> print()

  # --- Exploratory Food-Station Proximity, Spatial Independence & Monthly-Feeder Check ---
  feeders_weekly_sf  <- feeders_sf |> filter(status_class == "Weekly")
  feeders_dw_sf      <- feeders_sf |> filter(status_class %in% c("Daily", "Weekly"))
  monthly_raw_df     <- pontos_raw |>
    filter(recurso_clean == "Alimentação", frequencia_clean == "Mensalmente") |>
    group_by(lon_key, lat_key) |>
    summarise(
      longitude_x = mean(as.numeric(longitude_x), na.rm = TRUE),
      latitude_y  = mean(as.numeric(latitude_y), na.rm = TRUE),
      predio      = first(na.omit(predio_clean)),
      n_surveys   = n_distinct(coalesce(as.character(date_clean), "undated")),
      .groups = "drop"
    )
  feeders_monthly_sf <- if (nrow(monthly_raw_df) > 0) to_utm_sf(monthly_raw_df) else feeders_sf[0, ]

  # Helper: nearest-neighbor distance (m) from sf_a to sf_b (excluding self when identical)
  calc_nn_vec <- function(sf_a, sf_b, same = FALSE) {
    if (is.null(sf_a) || is.null(sf_b) || nrow(sf_a) == 0 || nrow(sf_b) == 0) return(numeric(0))
    if (same && nrow(sf_a) < 2) return(rep(NA_real_, nrow(sf_a)))
    dmat <- as.matrix(sf::st_distance(sf_a, sf_b))
    storage.mode(dmat) <- "numeric"
    if (same) diag(dmat) <- Inf
    apply(dmat, 1, min)
  }

  # Helper: single-linkage spatial cluster count at threshold h (meters)
  count_spatial_clusters <- function(sf_pts, h_m) {
    if (is.null(sf_pts) || nrow(sf_pts) == 0) return(0L)
    if (nrow(sf_pts) == 1) return(1L)
    dmat <- as.matrix(sf::st_distance(sf_pts))
    storage.mode(dmat) <- "numeric"
    hc <- stats::hclust(stats::as.dist(dmat), method = "single")
    length(unique(stats::cutree(hc, h = h_m)))
  }

  # (A) Exact nearest-neighbor diagnostic for Monthly community feeder(s)
  monthly_feeder_nn_tbl <- NULL
  if (nrow(feeders_monthly_sf) > 0) {
    nn_to_info <- function(pt_sf, target_sf) {
      if (is.null(target_sf) || nrow(target_sf) == 0) return(list(dist = rep(NA_real_, nrow(pt_sf)), lbl = rep(NA_character_, nrow(pt_sf))))
      dmat <- as.matrix(units::drop_units(sf::st_distance(pt_sf, target_sf)))
      storage.mode(dmat) <- "numeric"
      idx <- apply(dmat, 1, which.min)
      dmin <- as.numeric(round(dmat[cbind(seq_len(nrow(pt_sf)), idx)], 2))
      lbl <- if ("predio" %in% names(target_sf)) as.character(target_sf$predio[idx]) else rep(NA_character_, nrow(pt_sf))
      list(dist = dmin, lbl = lbl)
    }
    to_wk   <- nn_to_info(feeders_monthly_sf, feeders_weekly_sf)
    to_dy   <- nn_to_info(feeders_monthly_sf, feeders_daily_sf)
    to_dw   <- nn_to_info(feeders_monthly_sf, feeders_dw_sf)
    to_perm <- nn_to_info(feeders_monthly_sf, human_sf)
    to_any  <- nn_to_info(feeders_monthly_sf, bind_rows(human_sf, feeders_dw_sf))

    monthly_feeder_nn_tbl <- tibble(
      Predio             = as.character(feeders_monthly_sf$predio),
      n_surveys          = feeders_monthly_sf$n_surveys,
      Dist_Weekly_m      = to_wk$dist,
      Nearest_Weekly     = to_wk$lbl,
      Dist_Daily_m       = to_dy$dist,
      Nearest_Daily      = to_dy$lbl,
      Dist_DailyWeekly_m = to_dw$dist,
      Dist_PermOutlet_m  = to_perm$dist,
      Dist_AnyActive_m   = to_any$dist
    )
    cat("\n--- Exploratory Monthly Feeder Proximity Check ---\n")
    print(knitr::kable(monthly_feeder_nn_tbl, caption = "Table S1C. Nearest-neighbor distance (m) from the excluded monthly singleton feeder to retained active food groups"))
  }

  # (B) Within-group nearest-neighbor distances, spatial clusters, and unique host buildings
  food_groups_list <- list(
    "Permanent campus outlets (n=6)"           = human_sf,
    "Daily community feeding stations (n=15)"           = feeders_daily_sf,
    "Weekly community feeding stations (n=24)"          = feeders_weekly_sf,
    "Daily + Weekly community feeding stations (n=39)"  = feeders_dw_sf,
    "Combined daily food (n=21)"               = daily_food_sf,
    "Inactive stations (n=9)"                  = feeders_deact_sf
  )

  feeder_nn_within_tbl <- purrr::imap_dfr(food_groups_list, function(sf_g, nm) {
    if (is.null(sf_g) || nrow(sf_g) == 0) return(NULL)
    nn <- calc_nn_vec(sf_g, sf_g, same = TRUE)
    n_bldgs <- if (!is.null(buildings_utm) && nrow(buildings_utm) > 0) {
      length(unique(sf::st_nearest_feature(sf_g, buildings_utm)))
    } else NA_integer_
    tibble(
      Food_Group     = nm,
      n_stations     = nrow(sf_g),
      n_buildings    = n_bldgs,
      Min_NN_m       = round(min(nn, na.rm = TRUE), 1),
      Median_NN_m    = round(median(nn, na.rm = TRUE), 1),
      IQR_NN_m       = sprintf("%.1f-%.1f", quantile(nn, 0.25, na.rm = TRUE), quantile(nn, 0.75, na.rm = TRUE)),
      Max_NN_m       = round(max(nn, na.rm = TRUE), 1),
      Pct_le_10m     = round(100 * mean(nn <= 10, na.rm = TRUE), 1),
      Pct_le_20m     = round(100 * mean(nn <= 20, na.rm = TRUE), 1),
      Clusters_10m   = count_spatial_clusters(sf_g, 10),
      Clusters_20m   = count_spatial_clusters(sf_g, 20)
    )
  })
  cat("\n--- Exploratory Within-Group Inter-Station Proximity & Spatial Independence ---\n")
  print(knitr::kable(feeder_nn_within_tbl, caption = "Table S1D. Within-group nearest-neighbor distances (m), unique host buildings, and single-linkage spatial clusters (10 m and 20 m thresholds)"))

  # (C) Cross-group nearest-neighbor distances (From Group -> Nearest Station in Target Group)
  cross_pairs <- list(
    list("Excluded Monthly (n=1)", feeders_monthly_sf, "Daily/Weekly comm. (n=39)", feeders_dw_sf),
    list("Daily comm. (n=15)",    feeders_daily_sf,   "Weekly comm. (n=24)",       feeders_weekly_sf),
    list("Weekly comm. (n=24)",   feeders_weekly_sf,  "Daily comm. (n=15)",        feeders_daily_sf),
    list("Daily comm. (n=15)",    feeders_daily_sf,   "Permanent outlets (n=6)",   human_sf),
    list("Weekly comm. (n=24)",   feeders_weekly_sf,  "Permanent outlets (n=6)",   human_sf),
    list("Inactive (n=9)",        feeders_deact_sf,   "Combined daily (n=21)",     daily_food_sf),
    list("Inactive (n=9)",        feeders_deact_sf,   "Daily/Weekly comm. (n=39)", feeders_dw_sf)
  )
  feeder_nn_cross_tbl <- purrr::map_dfr(cross_pairs, function(cp) {
    d <- calc_nn_vec(cp[[2]], cp[[4]], same = FALSE)
    if (length(d) == 0) return(NULL)
    tibble(
      From_Group  = cp[[1]],
      To_Group    = cp[[3]],
      n_from      = length(d),
      Min_m       = round(min(d, na.rm = TRUE), 1),
      Median_m    = round(median(d, na.rm = TRUE), 1),
      IQR_m       = sprintf("%.1f-%.1f", quantile(d, 0.25, na.rm = TRUE), quantile(d, 0.75, na.rm = TRUE)),
      Max_m       = round(max(d, na.rm = TRUE), 1),
      Pct_le_10m  = round(100 * mean(d <= 10, na.rm = TRUE), 1),
      Pct_le_20m  = round(100 * mean(d <= 20, na.rm = TRUE), 1)
    )
  })
  cat("\n--- Exploratory Cross-Group Inter-Station Proximity ---\n")
  print(knitr::kable(feeder_nn_cross_tbl, caption = "Table S1E. Cross-group nearest-neighbor distances (m) among food-availability frequency categories"))


  # Seasonal (Dry vs. Rainy) and diurnal (Morning vs. Afternoon) sighting summary for inside-window non-juvenile dogs
  dogs_in_win_tmp <- sightings_campus |>
    st_drop_geometry() |>
    filter(espécie == "Canis familiaris") |>
    mutate(
      hour_num = if (inherits(meuhora, "POSIXt")) {
        as.numeric(lubridate::hour(meuhora))
      } else if (inherits(meuhora, "difftime")) {
        floor(as.numeric(meuhora, units = "hours"))
      } else if (is.numeric(meuhora)) {
        floor((meuhora %% 1) * 24)
      } else {
        suppressWarnings(as.numeric(stringr::str_match(as.character(meuhora), "(?:^|\\s|T)([0-9]{1,2}):[0-9]{2}")[, 2]))
      },
      time_of_day = case_when(
        !is.na(hour_num) & hour_num < 13 ~ "Morning (<13:00)",
        !is.na(hour_num) & hour_num >= 13 ~ "Afternoon (>=13:00)",
        TRUE ~ "Unknown"
      )
    )
  season_tod_tbl <- dogs_in_win_tmp |>
    count(season, time_of_day, name = "Sightings") |>
    mutate(Pct = round(100 * Sightings / sum(Sightings), 1))
  knitr::kable(season_tod_tbl, caption = "Table S2B. Seasonal (Dry vs. Rainy) and diurnal (Morning vs. Afternoon) breakdown of inside-window standardized dog sightings") |> print()
}

# Continuous provisioning-intensity surfaces (50 m Diggle-corrected Gaussian KDE weighted by
# mean_bowls * mean_days_per_month = expected active bowl-days/month per unit area, rather than
# unmeasured caloric richness) plus sensitivity surfaces isolating community feeders and unweighted density
window_owin <- as.owin(study_poly)

build_intensity_im <- function(res_sf, sigma = 50, weighted = TRUE) {
  in_win <- st_filter(res_sf, study_poly)
  ppp_obj <- suppressWarnings(as.ppp(st_coordinates(in_win), W = window_owin))
  if (weighted) {
    spatstat.explore::density.ppp(ppp_obj, weights = in_win$provisioning_intensity, sigma = sigma, edge = TRUE)
  } else {
    spatstat.explore::density.ppp(ppp_obj, sigma = sigma, edge = TRUE)
  }
}

prov_intensity_im      <- build_intensity_im(all_active_food_sf, sigma = 50, weighted = TRUE)
water_intensity_im     <- build_intensity_im(water_active_sf, sigma = 50, weighted = TRUE)
comm_prov_intensity_im <- build_intensity_im(feeders_active_sf, sigma = 50, weighted = TRUE)
active_station_dens_im <- build_intensity_im(all_active_food_sf, sigma = 50, weighted = FALSE)
comm_station_dens_im   <- build_intensity_im(feeders_active_sf, sigma = 50, weighted = FALSE)

# Pixel images inside study window for Section 4 ppm comparisons (daily food, buildings, footways)
daily_food_in_win <- st_filter(daily_food_sf, study_poly)
daily_food_ppp <- suppressWarnings(as.ppp(st_coordinates(daily_food_in_win), W = window_owin))
dist_daily_im <- spatstat.geom::distmap(daily_food_ppp, dimyx = c(128, 128))[window_owin, drop = FALSE]

dist_bldg_im <- NULL
if (use_local_gis) {
  grid_pts <- spatstat.geom::as.data.frame.im(dist_daily_im)
  grid_sf  <- st_as_sf(grid_pts, coords = c("x", "y"), crs = target_crs)
  bldg_vals <- terra::extract(pred_dist_r, terra::vect(grid_sf))[, 2]
  bldg_vals[is.na(bldg_vals)] <- median(bldg_vals, na.rm = TRUE)
  dist_bldg_im <- dist_daily_im
  mat_idx <- spatstat.geom::nearest.raster.point(grid_pts$x, grid_pts$y, dist_bldg_im)
  dist_bldg_im$v[cbind(mat_idx$row, mat_idx$col)] <- bldg_vals
}

dist_fw_im <- NULL
if (has_footways) {
  grid_pts <- spatstat.geom::as.data.frame.im(dist_daily_im)
  grid_sf  <- st_as_sf(grid_pts, coords = c("x", "y"), crs = target_crs)
  fw_vals  <- apply(st_distance(grid_sf, footways_lines), 1, min) |> as.numeric()
  dist_fw_im <- dist_daily_im
  mat_idx <- spatstat.geom::nearest.raster.point(grid_pts$x, grid_pts$y, dist_fw_im)
  dist_fw_im$v[cbind(mat_idx$row, mat_idx$col)] <- fw_vals
}

extract_im_vals <- function(im_obj, pts_sf) {
  xy <- st_coordinates(pts_sf)
  vals <- spatstat.geom::interp.im(im_obj, xy[, 1], xy[, 2])
  ifelse(is.na(vals), 0, vals)
}

# Spatial dependence diagnostics (inside-window non-puppy dogs)
dogs_exact <- sightings_campus |>
  filter(espécie == "Canis familiaris") |>
  mutate(utm_x = st_coordinates(geometry)[, 1], utm_y = st_coordinates(geometry)[, 2]) |>
  st_drop_geometry() |>
  arrange(Nome_clean, date_clean, meuhora)

consec_steps <- dogs_exact |>
  group_by(Nome_clean) |>
  filter(n() >= 2) |>
  mutate(
    dt_days = as.numeric(difftime(date_clean, lag(date_clean), units = "days")),
    step_m = sqrt((utm_x - lag(utm_x))^2 + (utm_y - lag(utm_y))^2)
  ) |>
  filter(!is.na(step_m)) |>
  ungroup()

cat(sprintf(
  "Consecutive campus dog sightings (n = %d pairs across %d dogs): median gap = %.1f days (IQR %.1f-%.1f); median consecutive relocation = %.1f m (IQR %.1f-%.1f; %.1f%% <= 50 m)\n",
  nrow(consec_steps), n_distinct(consec_steps$Nome_clean),
  median(consec_steps$dt_days, na.rm = TRUE),
  quantile(consec_steps$dt_days, 0.25, na.rm = TRUE),
  quantile(consec_steps$dt_days, 0.75, na.rm = TRUE),
  median(consec_steps$step_m, na.rm = TRUE),
  quantile(consec_steps$step_m, 0.25, na.rm = TRUE),
  quantile(consec_steps$step_m, 0.75, na.rm = TRUE),
  100 * mean(consec_steps$step_m <= 50, na.rm = TRUE)
))

dogs_multi <- dogs_exact |>
  group_by(Nome_clean) |>
  filter(n() >= 2) |>
  ungroup() |>
  mutate(utm_x_c = utm_x - mean(utm_x), utm_y_c = utm_y - mean(utm_y))

# Individual-level sex breakdown of all unique inside-window non-juvenile dogs
unique_dog_sex_tbl <- dogs_exact |>
  group_by(Nome_clean) |>
  summarise(
    sex_indiv = {
      sx <- na.omit(unique(as.character(sex)))
      if (length(sx) == 0L) "Unsexed" else sx[1]
    },
    n_obs = n(),
    .groups = "drop"
  ) |>
  count(sex_indiv, name = "n_unique_dogs") |>
  mutate(pct = round(100 * n_unique_dogs / sum(n_unique_dogs), 1))
cat("
Unique inside-window non-juvenile dogs by sex:
")
print(unique_dog_sex_tbl)

m_icc_x <- glmmTMB(utm_x_c ~ 1 + (1 | Nome_clean), data = dogs_multi)
m_icc_y <- glmmTMB(utm_y_c ~ 1 + (1 | Nome_clean), data = dogs_multi)
record_glmmtmb_conv(m_icc_x, "icc_easting_all", "01_data_and_spatial")
record_glmmtmb_conv(m_icc_y, "icc_northing_all", "01_data_and_spatial")
cat("Centered Easting ICC:
"); print(performance::icc(m_icc_x))
cat("Centered Northing ICC:
"); print(performance::icc(m_icc_y))

# Sensitivity ICC: >=7-day thinned sightings & monthly-first sightings
thin_ge_days <- function(df, min_gap_days = 7) {
  df <- df |> arrange(Nome_clean, date_clean)
  keep <- rep(FALSE, nrow(df))
  for (id in unique(df$Nome_clean)) {
    idx <- which(df$Nome_clean == id)
    last_d <- as.Date(NA)
    for (k in idx) {
      cur_d <- df$date_clean[k]
      if (is.na(last_d) || as.numeric(difftime(cur_d, last_d, units = "days")) >= min_gap_days) {
        keep[k] <- TRUE
        last_d <- cur_d
      }
    }
  }
  df[keep, , drop = FALSE]
}

dogs_ge7d <- thin_ge_days(dogs_exact, min_gap_days = 7) |>
  group_by(Nome_clean) |>
  filter(n() >= 2) |>
  ungroup() |>
  mutate(utm_x_c = utm_x - mean(utm_x), utm_y_c = utm_y - mean(utm_y))

dogs_monthly <- dogs_exact |>
  mutate(ym = format(date_clean, "%Y-%m")) |>
  group_by(Nome_clean, ym) |>
  summarise(utm_x = mean(utm_x), utm_y = mean(utm_y), .groups = "drop") |>
  group_by(Nome_clean) |>
  filter(n() >= 2) |>
  ungroup() |>
  mutate(utm_x_c = utm_x - mean(utm_x), utm_y_c = utm_y - mean(utm_y))

m_icc_x_ge7d    <- glmmTMB(utm_x_c ~ 1 + (1 | Nome_clean), data = dogs_ge7d)
m_icc_y_ge7d    <- glmmTMB(utm_y_c ~ 1 + (1 | Nome_clean), data = dogs_ge7d)
m_icc_x_monthly <- glmmTMB(utm_x_c ~ 1 + (1 | Nome_clean), data = dogs_monthly)
m_icc_y_monthly <- glmmTMB(utm_y_c ~ 1 + (1 | Nome_clean), data = dogs_monthly)
record_glmmtmb_conv(m_icc_x_ge7d,    "icc_easting_ge7d",     "01_data_and_spatial")
record_glmmtmb_conv(m_icc_y_ge7d,    "icc_northing_ge7d",    "01_data_and_spatial")
record_glmmtmb_conv(m_icc_x_monthly, "icc_easting_monthly",  "01_data_and_spatial")
record_glmmtmb_conv(m_icc_y_monthly, "icc_northing_monthly", "01_data_and_spatial")

get_icc_val <- function(m) {
  ic <- tryCatch(performance::icc(m), error = function(e) NULL)
  if (is.null(ic)) return(NA_real_)
  as.numeric(ic$ICC_adjusted[1])
}

icc_sens_tbl <- tibble(
  Dataset      = c("All resighted sightings (primary)", "Subsampled >=7-day intervals", "Monthly dog centroids (>=2 months)"),
  n_dogs       = c(n_distinct(dogs_multi$Nome_clean), n_distinct(dogs_ge7d$Nome_clean), n_distinct(dogs_monthly$Nome_clean)),
  n_obs        = c(nrow(dogs_multi), nrow(dogs_ge7d), nrow(dogs_monthly)),
  Easting_ICC  = round(c(get_icc_val(m_icc_x), get_icc_val(m_icc_x_ge7d), get_icc_val(m_icc_x_monthly)), 3),
  Northing_ICC = round(c(get_icc_val(m_icc_y), get_icc_val(m_icc_y_ge7d), get_icc_val(m_icc_y_monthly)), 3)
)
cat("
--- Spatial Repeatability (ICC) Temporal-Autocorrelation Sensitivity ---
")
print(knitr::kable(icc_sens_tbl, caption = "Spatial repeatability (Easting/Northing ICC) across all sightings, >=7-day thinned sightings, and monthly dog centroids"))
# Remove raw ICC glmmTMB objects so save_stage_outputs() does not duplicate the 6 named icc_* entries in Table S1
rm(m_icc_x, m_icc_y, m_icc_x_ge7d, m_icc_y_ge7d, m_icc_x_monthly, m_icc_y_monthly)
}, split = TRUE)

assign("01_data_and_spatial_console_log", .stage_log)


.stage_new_objs <- setdiff(ls(all.names = FALSE), c(.stage_pre_objs, ".stage_pre_objs", ".stage_log"))
save_stage_outputs("01_data_and_spatial", .stage_new_objs)
