# 1. Auto-detect Borah scratch vs. local working directory
on_borah <- dir.exists("/bsuscratch")
base_dir <- if (on_borah) {
  file.path("/bsuscratch", Sys.getenv("USER"), "us-comfort-map")
} else {
  getwd()
}

user_lib <- file.path("/bsuscratch", Sys.getenv("USER"), "R/library")
if (on_borah && dir.exists(user_lib)) {
  .libPaths(c(user_lib, .libPaths()))
}

library(tidyverse)
library(sf)
library(tigris)
library(terra)
library(exactextractr)
library(comf)
library(Matrix)

tigris_dir <- file.path(base_dir, "tigris_cache")
nc_dir     <- file.path(base_dir, "data/gridmet_nc")
yr_dir     <- file.path(base_dir, "data/years")
dir.create(tigris_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(nc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(yr_dir, recursive = TRUE, showWarnings = FALSE)

options(tigris_use_cache = TRUE)
Sys.setenv(TIGRIS_CACHE_DIR = tigris_dir)
options(timeout = 600)

# 2. Load CONUS counties (GridMET covers the contiguous 48 states + DC)
counties_sf <- counties(cb = TRUE, resolution = "20m", year = 2024) |>
  filter(!STATEFP %in% c("02", "15", "60", "66", "69", "72", "78"))

test_state <- Sys.getenv("COMFORT_TEST_STATE", unset = "")
if (nzchar(test_state)) {
  counties_sf <- counties_sf |> filter(STUSPS == test_state)
  message("TEST MODE: Filtering to state = ", test_state, " (", nrow(counties_sf), " counties)")
}

# Reproject polygons once to WGS84 (matching GridMET's EPSG:4326 grid)
counties_wgs84 <- st_transform(counties_sf, 4326) |>
  select(GEOID, NAME, STATE_NAME)

# 3. GridMET yearly NetCDF catalog (2021-2025)
years <- 2021:2025
gridmet_vars <- c(
  "tmmx", # daily max temperature (K)
  "tmmn", # daily min temperature (K)
  "rmax", # daily max relative humidity (%)
  "rmin", # daily min relative humidity (%)
  "vs",   # 10m wind speed (m/s)
  "srad", # downward surface shortwave radiation (W/m^2, 24-hr mean)
  "pr"    # precipitation (mm)
)

# Download helper (skips files already cached on disk)
ensure_gridmet_nc <- function(var_name, yr) {
  fname <- sprintf("%s_%d.nc", var_name, yr)
  dest  <- file.path(nc_dir, fname)
  if (file.exists(dest) && file.size(dest) > 1e6) {
    return(dest)
  }
  
  url <- sprintf("https://www.northwestknowledge.net/metdata/data/%s", fname)
  message("  Downloading ", fname, "...")
  download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
  dest
}

# Build sparse county-by-cell coverage weight matrix once using the first NetCDF
template_nc <- ensure_gridmet_nc("tmmx", years[1])
template_r  <- rast(template_nc)[[1]]

weights_df <- exact_extract(
  template_r,
  counties_wgs84,
  include_cell = TRUE,
  progress = FALSE
) |>
  imap(\(df, idx) {
    df |>
      filter(!is.na(value)) |>
      mutate(
        county_idx = idx,
        weight = coverage_fraction / sum(coverage_fraction)
      ) |>
      select(county_idx, cell, weight)
  }) |>
  list_rbind()

W_county <- sparseMatrix(
  i = weights_df$county_idx,
  j = weights_df$cell,
  x = weights_df$weight,
  dims = c(nrow(counties_wgs84), ncell(template_r))
)
active_cells <- sort(unique(weights_df$cell))
W_sub <- W_county[, active_cells, drop = FALSE]

# Exact area-weighted county extraction for one yearly NetCDF (~2-3 seconds per file)
extract_var_year <- function(nc_path, var_col, polys_sf) {
  r <- rast(nc_path)
  dates <- as.Date(terra::time(r))
  if (all(is.na(dates))) {
    yr <- as.integer(str_extract(basename(nc_path), "\\d{4}"))
    dates <- seq.Date(as.Date(sprintf("%d-01-01", yr)), by = "day", length.out = nlyr(r))
  }
  
  # Read only CONUS land cells once into a [cells x days] matrix (~1.1 GB peak)
  val_mat <- terra::extract(r, active_cells) |> as.matrix()
  county_mat <- as.matrix(W_sub %*% val_mat)
  colnames(county_mat) <- as.character(dates)
  
  as_tibble(county_mat) |>
    mutate(GEOID = polys_sf$GEOID, .before = 1) |>
    pivot_longer(
      cols = -GEOID,
      names_to = "date",
      values_to = var_col
    ) |>
    mutate(date = as.Date(date))
}

# Estimate daytime Mean Radiant Temperature (°C) from air temp (°C) and daytime irradiance (W/m^2)
estimate_tmrt_c <- function(ta_c, sw_wm2) {
  rad_flux <- 0.5 * 0.70 * pmax(sw_wm2, 0, na.rm = TRUE)
  ((ta_c + 273.15)^4 + rad_flux / (0.97 * 5.67e-8))^0.25 - 273.15
}

# Approximate solar daylength (hours) from latitude and day-of-year (Brock / Forsyth model)
calc_daylight_hours <- function(lat_deg, doy) {
  lat_rad <- lat_deg * pi / 180
  decl <- 0.409 * sin(2 * pi * doy / 365 - 1.39)
  cos_ha <- pmin(pmax(-tan(lat_rad) * tan(decl), -1), 1)
  24 * acos(cos_ha) / pi
}

# Approximate Australian Apparent Temperature (°C) from temp, RH, and wind
calc_apparent_c <- function(ta_c, rh_pct, vel_ms) {
  e_hpa <- (rh_pct / 100) * 6.105 * exp((17.27 * ta_c) / (237.7 + ta_c))
  ta_c + 0.33 * e_hpa - 0.70 * vel_ms - 4.00
}

county_lats <- counties_sf |>
  st_transform(5070) |>
  st_geometry() |>
  st_point_on_surface() |>
  st_transform(4326) |>
  st_coordinates() |>
  (\(m) tibble(GEOID = counties_sf$GEOID, lat = m[, 2]))()

# 4. Process one year at a time to keep RAM under ~1.5 GB
year_suffix <- if (nzchar(test_state)) paste0("_", tolower(test_state)) else "_conus"

yearly_tables <- map(years, function(yr) {
  yr_cache <- file.path(yr_dir, sprintf("gridmet_%d%s.rds", yr, year_suffix))
  if (file.exists(yr_cache)) {
    message("[", yr, "] Loading cached county table...")
    return(readRDS(yr_cache))
  }
  
  message("[", yr, "] Fetching & extracting 7 GridMET variables...")
  nc_paths <- map_chr(gridmet_vars, \(v) ensure_gridmet_nc(v, yr))
  names(nc_paths) <- gridmet_vars
  
  yr_df <- imap(nc_paths, \(path, v) extract_var_year(path, v, counties_wgs84)) |>
    reduce(left_join, by = c("GEOID", "date")) |>
    left_join(county_lats, by = "GEOID") |>
    mutate(
      year       = yr,
      doy        = yday(date),
      tmax_c     = tmmx - 273.15,
      tmin_c     = tmmn - 273.15,
      rh_mean    = 0.5 * (rmax + rmin),
      # Daytime RH is typically lower than 24-hr mean; blend toward rmin
      rh_day     = 0.35 * rmax + 0.65 * rmin,
      ta_day_c   = 0.75 * tmax_c + 0.25 * tmin_c,
      day_hrs    = pmax(calc_daylight_hours(lat, doy), 1),
      # Convert 24-hr mean srad (W/m^2) into daytime-only average irradiance
      solar_wm2  = srad * (24 / day_hrs),
      tr_day_c   = estimate_tmrt_c(ta_day_c, solar_wm2),
      vel_day_ms = pmin(pmax(vs, 0.5), 9.99),
      rh_clamped = pmin(pmax(rh_day, 5.0), 99.9),
      app_max_c  = calc_apparent_c(tmax_c, rmin, vs),
      in_utci_domain = !is.na(ta_day_c) & !is.na(tr_day_c) &
        !is.na(vel_day_ms) & !is.na(rh_clamped) &
        ta_day_c > 0 & ta_day_c < 40,
      utci_day_c = ta_day_c
    ) |>
    (\(df) {
      idx <- which(df$in_utci_domain)
      if (length(idx) > 0) {
        df$utci_day_c[idx] <- pmap_dbl(
          list(
            ta  = df$ta_day_c[idx],
            tr  = pmin(pmax(df$tr_day_c[idx], 0.1), 39.9),
            vel = df$vel_day_ms[idx],
            rh  = df$rh_clamped[idx]
          ),
          calcUTCI
        )
      }
      df
    })() |>
    mutate(
      temp_max_f     = tmax_c * 9 / 5 + 32,
      temp_min_f     = tmin_c * 9 / 5 + 32,
      apparent_max_f = app_max_c * 9 / 5 + 32,
      precip_in      = pr / 25.4,
      wind_max_mph   = vs * 2.23694,
      # Estimate bright sunshine hours from clear-sky solar ratio
      solar_ratio    = pmin(pmax(srad / 320, 0), 1),
      sunshine_hours = day_hrs * solar_ratio,
      utci_day_f     = utci_day_c * 9 / 5 + 32
    ) |>
    select(
      GEOID, date, year,
      temp_max_f, temp_min_f, apparent_max_f,
      precip_in, wind_max_mph, sunshine_hours,
      rh_mean_pct = rh_mean, solar_wm2, utci_day_f
    )
  
  saveRDS(yr_df, yr_cache)
  gc()
  yr_df
})

weather_5yr <- list_rbind(yearly_tables)
out_suffix <- if (nzchar(test_state)) paste0("_", tolower(test_state)) else ""
out_file <- file.path(base_dir, "data", paste0("us_county_weather_5yr", out_suffix, ".rds"))

saveRDS(weather_5yr, out_file)
message("Saved ", n_distinct(weather_5yr$GEOID), " counties to: ", out_file)