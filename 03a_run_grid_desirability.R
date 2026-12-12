
source("02a_grid_desirability_seasons.R")

# --- Scenario Runs ---
# 1. Baseline
baseline_grid_res <- run_grid_seasonal_scenario(
  scenario_label = "Holiday Climate Index Preferences"
)

# 2. Joe's Preferences
joes_res <- run_grid_seasonal_scenario(
  scenario_label = "Joe's Preferences",
  desirability_args = list(
    temp_max_bounds  = c(35, 50, 80, 92),
    temp_min_bounds  = c(10, 35, 60, 70),
    dewpoint_bounds  = c(0, 25, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.2, 0.5),
    wind_bounds      = c(-0.1, 0, 10, 25),
    sun_bounds       = c(1, 6, 16, 24),
    seasonal_shift_f = 8,
    weights          = c(high = 30, low = 20, dew = 10, rain = 10, wind = 10, sun = 20)
  )
)

# 3. Michele's Preferences
michele_res <- run_grid_seasonal_scenario(
  scenario_label = "Michele's Preferences",
  desirability_args = list(
    temp_max_bounds = c(35, 70, 92, 98),
    temp_min_bounds = c(20, 40, 70, 90),
    dewpoint_bounds = c(5, 30, 50, 70),
    precip_bounds   = c(-0.01, 0, 0.05, 0.25),
    wind_bounds     = c(-0.1, 0, 10, 25),
    sun_bounds      = c(1, 8, 16, 24),
    weights         = c(high = 25, low = 5, dew = 25, rain = 10, wind = 10, sun = 25)
  )
)