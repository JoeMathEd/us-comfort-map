# 1. Auto-detect Borah scratch vs. local working directory
on_borah <- dir.exists("/bsuscratch")
base_dir <- if (on_borah) {
  file.path("/bsuscratch", Sys.getenv("USER"), "us-comfort-map")
} else {
  getwd()
}

local_cache_root <- if (on_borah) {
  file.path(base_dir, "data")
} else {
  "C:/Users/joechampion/Documents/temp/us-comfort-map-cache"
}

user_lib <- file.path("/bsuscratch", Sys.getenv("USER"), "R_libs")
if (on_borah && dir.exists(user_lib)) {
  .libPaths(c(user_lib, .libPaths()))
}

# Unbuffered timestamped logger for Windows RStudio / PowerShell / Slurm logs
log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
  flush.console()
}

log_msg("Loading packages...")
suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(sf)
  library(tigris)
  library(viridis)
  library(scales)
  library(patchwork)
  library(qs2)
  library(furrr)
  library(ragg)
  library(png)
  library(grid)
  # library(av)
})

# Use fast node-local $TMPDIR on Borah for terra scratch files; match Slurm CPU allocation
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = 4L))
terra_tmp <- if (on_borah && nzchar(Sys.getenv("TMPDIR"))) {
  file.path(Sys.getenv("TMPDIR"), "terra_tmp")
} else {
  file.path(local_cache_root, "terra_tmp")
}
dir.create(terra_tmp, recursive = TRUE, showWarnings = FALSE)
terraOptions(memfrac = 0.6, progress = 0, tempdir = terra_tmp)

tigris_dir <- file.path(base_dir, "tigris_cache")
dir.create(tigris_dir, recursive = TRUE, showWarnings = FALSE)
options(tigris_use_cache = TRUE)
Sys.setenv(TIGRIS_CACHE_DIR = tigris_dir)

nc_dir <- file.path(base_dir, "data/gridmet_nc")
if (!dir.exists(nc_dir)) {
  stop("GridMET NetCDF directory not found at: ", nc_dir, ". Run 01_fetch_weather.R first.")
}

# 2. Load CONUS state geometries (projected to CONUS Albers EPSG:5070)
log_msg("Loading CONUS state boundaries...")
states_conus <- states(cb = TRUE, resolution = "20m", year = 2024) |>
  filter(!STATEFP %in% c("02", "15", "60", "66", "69", "72", "78")) |>
  st_transform(5070)

# 3. Trapezoidal Derringer-Suich desirability helpers (aligned with 03a & 03b)
desirability_trap <- function(x, abs_min, ideal_low, ideal_high, abs_max, power = 1) {
  case_when(
    is.na(x) ~ NA_real_,
    x < abs_min | x > abs_max ~ 0,
    x >= ideal_low & x <= ideal_high ~ 1,
    x < ideal_low ~ ((x - abs_min) / (ideal_low - abs_min))^power,
    x > ideal_high ~ ((abs_max - x) / (abs_max - ideal_high))^power
  )
}

desirability_trap_mat <- function(m, abs_min, ideal_low, ideal_high, abs_max, power = 1) {
  low_part  <- pmin(pmax((m - abs_min) / (ideal_low - abs_min), 0), 1)^power
  high_part <- pmin(pmax((abs_max - m) / (abs_max - ideal_high), 0), 1)^power
  pmin(low_part, high_part)
}

normalize_weights <- function(weights, tol = 0.5) {
  req_keys <- c("high", "low", "dew", "rain", "wind", "sun")
  if (!all(req_keys %in% names(weights))) {
    stop("`weights` must be a named vector with names: ", paste(req_keys, collapse = ", "))
  }
  weights <- weights[req_keys]
  if (any(is.na(weights) | weights < 0) || sum(weights) <= 0) {
    stop("`weights` must contain non-negative numbers with a positive sum.")
  }
  
  tot <- sum(weights)
  if (abs(tot - 100) > tol && abs(tot - 1) > 0.01) {
    warning(sprintf("Weights sum to %.2f (expected 100%%). Rescaling proportionally to 100%%.", tot))
  }
  
  w_prop <- weights / tot
  list(w_prop = w_prop, w_pct = w_prop * 100)
}

resolve_desirability_params <- function(
    temp_max_bounds  = c(50, 68, 78, 92),
    temp_min_bounds  = c(35, 50, 65, 78),
    dewpoint_bounds  = c(25, 42, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.02, 0.25),
    wind_bounds      = c(-0.1, 0, 10, 25),
    sun_bounds       = c(1, 6, 16, 24),
    seasonal_shift_f = 0,
    weights          = c(high = 20, low = 5, dew = 20, rain = 30, wind = 12.5, sun = 12.5),
    powers           = c(high = 1.2, low = 1.0, dew = 1.5, rain = 1.5, wind = 1.2, sun = 0.8)
) {
  if (!is.numeric(seasonal_shift_f) || length(seasonal_shift_f) != 1 || is.na(seasonal_shift_f) || seasonal_shift_f < 0) {
    stop("`seasonal_shift_f` must be a single non-negative number (e.g., 0 or 8).")
  }
  
  w_norm <- normalize_weights(weights)
  
  list(
    temp_max_bounds  = temp_max_bounds,
    temp_min_bounds  = temp_min_bounds,
    dewpoint_bounds  = dewpoint_bounds,
    precip_bounds    = precip_bounds,
    wind_bounds      = wind_bounds,
    sun_bounds       = sun_bounds,
    seasonal_shift_f = seasonal_shift_f,
    weights          = w_norm$w_pct,
    w_prop           = w_norm$w_prop,
    powers           = powers
  )
}

build_param_slug <- function(params) {
  tmp_rds <- tempfile(fileext = ".rds")
  saveRDS(params, tmp_rds)
  short_hash <- substr(tools::md5sum(tmp_rds), 1, 4)
  unlink(tmp_rds)
  
  wt_str <- paste(round(params$weights, 1), collapse = "-")
  shift_str <- if ((params$seasonal_shift_f %||% 0) > 0) {
    sprintf("_sh%g", params$seasonal_shift_f)
  } else {
    ""
  }
  
  sprintf(
    "hi%g-%g_lo%g-%g_dew%g-%g_pr%.2f_w%s%s_%s",
    params$temp_max_bounds[2], params$temp_max_bounds[3],
    params$temp_min_bounds[2], params$temp_min_bounds[3],
    params$dewpoint_bounds[2], params$dewpoint_bounds[3],
    params$precip_bounds[3],
    wt_str,
    shift_str,
    short_hash
  )
}

#' Build 6-Column Trapezoid Parameter Strip (Dew Point + Qualitative Labels + Seasonal Ghosts)
build_parameter_strip <- function(params) {
  w_fmt <- ifelse(
    abs(params$weights - round(params$weights)) < 0.05,
    sprintf("%.0f%%", params$weights),
    sprintf("%.1f%%", params$weights)
  )
  names(w_fmt) <- names(params$weights)
  shift_f <- params$seasonal_shift_f %||% 0
  
  spec_tbl <- tribble(
    ~key,   ~var_label,       ~bounds,                  ~power,                 ~base_min, ~base_max, ~one_sided, ~unit_fmt, ~is_thermal,
    "high", "High Temp (°F)", params$temp_max_bounds,   params$powers["high"],  25,        110,       FALSE,      "%.0f°",   TRUE,
    "low",  "Low Temp (°F)",  params$temp_min_bounds,   params$powers["low"],   15,        90,        FALSE,      "%.0f°",   TRUE,
    "dew",  "Dew Point (°F)", params$dewpoint_bounds,   params$powers["dew"],   15,        80,        FALSE,      "%.0f°",   TRUE,
    "rain", "Precip (in)",    params$precip_bounds,     params$powers["rain"],  0,         0.40,      TRUE,       "%.2f",    FALSE,
    "wind", "Max Wind (mph)", params$wind_bounds,       params$powers["wind"],  0,         35,        TRUE,       "%.0f",    FALSE,
    "sun",  "Sunshine (hr)",  params$sun_bounds,        params$powers["sun"],   0,         16,        FALSE,      "%.0f",    FALSE
  ) |>
    mutate(
      pad_shift = if_else(is_thermal, shift_f, 0),
      ref_min = pmax(0, if_else(one_sided, base_min, pmin(base_min, map_dbl(bounds, 1) - pad_shift - 5))),
      ref_max = if_else(
        key == "sun",
        base_max,
        pmax(base_max, pmap_dbl(list(bounds, one_sided, base_max, pad_shift), \(b, os, bmax, ps) {
          b[4] + ps + if_else(os, 0.05 * bmax, 5)
        }))
      ),
      panel_title = sprintf("%s (%s)", var_label, w_fmt[key]),
      panel_title = factor(panel_title, levels = panel_title)
    )
  
  curve_df <- spec_tbl |>
    pmap(\(key, var_label, bounds, power, base_min, base_max, one_sided, unit_fmt, is_thermal, pad_shift, ref_min, ref_max, panel_title) {
      x_seq <- sort(unique(c(
        seq(ref_min, ref_max, length.out = 250),
        pmin(pmax(bounds, ref_min), ref_max)
      )))
      d_val <- desirability_trap(x_seq, bounds[1], bounds[2], bounds[3], bounds[4], power = power)
      tibble(
        panel_title = panel_title,
        x = x_seq,
        d = d_val,
        in_plateau = x_seq >= max(bounds[2], ref_min) & x_seq <= min(bounds[3], ref_max)
      )
    }) |>
    list_rbind()
  
  ghost_df <- if (shift_f > 0) {
    spec_tbl |>
      filter(is_thermal) |>
      pmap(\(key, var_label, bounds, power, base_min, base_max, one_sided, unit_fmt, is_thermal, pad_shift, ref_min, ref_max, panel_title) {
        map(c(-shift_f, shift_f), \(delta) {
          b_s <- bounds + delta
          x_seq <- sort(unique(c(
            seq(ref_min, ref_max, length.out = 200),
            pmin(pmax(b_s, ref_min), ref_max)
          )))
          tibble(
            panel_title = panel_title,
            shift_dir   = if_else(delta < 0, "Winter", "Summer"),
            x           = x_seq,
            d           = desirability_trap(x_seq, b_s[1], b_s[2], b_s[3], b_s[4], power = power)
          )
        }) |>
          list_rbind()
      }) |>
      list_rbind()
  } else {
    tibble(panel_title = factor(character()), shift_dir = character(), x = numeric(), d = numeric())
  }
  
  label_df <- spec_tbl |>
    pmap(\(key, var_label, bounds, power, base_min, base_max, one_sided, unit_fmt, is_thermal, pad_shift, ref_min, ref_max, panel_title) {
      lo_vis <- max(bounds[2], ref_min)
      hi_vis <- min(bounds[3], ref_max)
      out_hi <- min(bounds[4], ref_max)
      
      if (one_sided) {
        tibble(
          panel_title = panel_title,
          x = c(hi_vis, out_hi),
          y = c(1.16, 0.24),
          lbl = c(sprintf("≤%s", sprintf(unit_fmt, bounds[3])), sprintf(unit_fmt, bounds[4])),
          hjust = c(0.10, 0.5)
        )
      } else {
        hi_hjust <- if (hi_vis >= ref_max - 0.06 * (ref_max - ref_min)) 0.90 else 0.15
        lo_hjust <- if (lo_vis <= ref_min + 0.06 * (ref_max - ref_min)) 0.10 else 0.85
        
        tibble(
          panel_title = panel_title,
          x = c(lo_vis, hi_vis),
          y = c(1.16, 1.16),
          lbl = c(sprintf(unit_fmt, bounds[2]), sprintf(unit_fmt, bounds[3])),
          hjust = c(lo_hjust, hi_hjust)
        )
      }
    }) |>
    list_rbind()
  
  qual_spec <- tribble(
    ~key,   ~x_pos,                ~qual_lbl,
    "high", c(36, 73, 100),        c("Chilly", "Ideal", "Hot"),
    "low",  c(26, 57.5, 83),       c("Cold", "Mild", "Warm"),
    "dew",  c(24, 51, 66),         c("Dry", "Crisp", "Muggy"),
    "rain", c(0.01, 0.14, 0.33),   c("Dry", "Light", "Moderate"),
    "wind", c(5, 17.5, 30),        c("Light", "Breezy", "Strong"),
    "sun",  c(2.5, 11),            c("Cloudy", "Sunny")
  )
  
  qual_df <- spec_tbl |>
    select(key, panel_title, ref_min, ref_max) |>
    inner_join(qual_spec, by = "key") |>
    unnest(c(x_pos, qual_lbl)) |>
    filter(x_pos >= ref_min & x_pos <= ref_max)
  
  ggplot(curve_df, aes(x = x, y = d)) +
    geom_area(fill = "#3b82f6", alpha = 0.22) +
    geom_area(data = curve_df |> filter(in_plateau), fill = "#1d4ed8", alpha = 0.35) +
    {
      if (nrow(ghost_df) > 0) {
        geom_line(
          data = ghost_df,
          aes(x = x, y = d, group = shift_dir),
          color = "#64748b",
          linetype = "dashed",
          linewidth = 0.55,
          inherit.aes = FALSE
        )
      }
    } +
    geom_line(color = "#1e3a8a", linewidth = 0.85) +
    geom_text(
      data = label_df,
      aes(x = x, y = y, label = lbl, hjust = hjust),
      size = 2.65,
      fontface = "bold",
      color = "#1e293b",
      inherit.aes = FALSE
    ) +
    geom_text(
      data = qual_df,
      aes(x = x_pos, y = -0.14, label = qual_lbl),
      size = 2.25,
      fontface = "italic",
      color = "#475569",
      inherit.aes = FALSE
    ) +
    facet_wrap(~panel_title, nrow = 1, scales = "free_x") +
    coord_cartesian(clip = "off") +
    scale_y_continuous(limits = c(-0.24, 1.42), breaks = c(0, 1), labels = c("0", "1")) +
    scale_x_continuous(
      breaks = \(lims) {
        b <- pretty_breaks(n = 4)(c(max(0, lims[1]), lims[2]))
        b[b >= 0]
      },
      expand = expansion(mult = 0.05)
    ) +
    labs(x = NULL, y = "Desirability") +
    theme_minimal(base_size = 9) +
    theme(
      strip.text         = element_text(face = "bold", size = 8.4, color = "#0f172a", margin = margin(b = 2)),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.y = element_line(color = "grey88", linewidth = 0.3),
      axis.text.x        = element_text(size = 7.4, color = "grey30"),
      axis.text.y        = element_text(size = 7.2, color = "grey40"),
      axis.title.y       = element_text(size = 8.5, color = "#0f172a", margin = margin(r = 3)),
      panel.spacing      = unit(0.65, "lines"),
      plot.background    = element_rect(fill = "white", color = NA),
      plot.margin        = margin(t = 2, r = 12, b = 3, l = 4)
    )
}

# 4. Shared Level 1 Daily Land Weather Cache (.qs2) & 3-Block Scorer
read_nc_land <- function(nc_path, land_idx, label = basename(nc_path)) {
  t0 <- proc.time()
  r <- rast(nc_path)
  m_full <- values(r)
  m_land <- m_full[land_idx, , drop = FALSE]
  rm(r, m_full)
  gc(verbose = FALSE)
  log_msg(sprintf("      Read %-16s (%d days) in %.1fs", label, ncol(m_land), (proc.time() - t0)["elapsed"]))
  m_land
}

get_year_land_weather <- function(
    yr,
    nc_dir,
    land_idx,
    sin_lat,
    cos_lat,
    tan_lat,
    raw_cache_dir = file.path(local_cache_root, "grid_daily_land_cache"),
    read_threads = n_threads
) {
  dir.create(raw_cache_dir, recursive = TRUE, showWarnings = FALSE)
  yr_qs <- file.path(raw_cache_dir, sprintf("land_weather_%d.qs2", yr))
  
  if (file.exists(yr_qs)) {
    t0 <- proc.time()
    packed <- qs2::qs_read(yr_qs, nthreads = read_threads)
    nr <- packed$nrow
    nc <- packed$ncol
    unpack <- \(raw_vec, scale) {
      matrix(
        readBin(raw_vec, "integer", n = nr * nc, size = 2L, signed = TRUE) / scale,
        nrow = nr, ncol = nc
      )
    }
    dat <- list(
      dates    = packed$dates,
      tmax_f   = unpack(packed$tmax_f,   100),
      tmin_f   = unpack(packed$tmin_f,   100),
      dew_f    = unpack(packed$dew_f,    100),
      pr_in    = unpack(packed$pr_in,    1000),
      wind_mph = unpack(packed$wind_mph, 100),
      sun_hr   = unpack(packed$sun_hr,   100)
    )
    log_msg(sprintf("    [%d] Loaded compact daily land weather in %.1fs", yr, (proc.time() - t0)["elapsed"]))
    return(dat)
  }
  
  log_msg(sprintf("--- Year %d: reading NetCDF variables (one-time compact cache build) ---", yr))
  f_path <- \(var) file.path(nc_dir, sprintf("%s_%d.nc", var, yr))
  
  tmax_c   <- read_nc_land(f_path("tmmx"), land_idx) - 273.15
  tmin_f   <- (read_nc_land(f_path("tmmn"), land_idx) - 273.15) * 9 / 5 + 32
  rmin_pct <- pmax(read_nc_land(f_path("rmin"), land_idx), 0.1)
  pr_in    <- read_nc_land(f_path("pr"),   land_idx) / 25.4
  wind_mph <- read_nc_land(f_path("vs"),   land_idx) * 2.23694
  srad_wm2 <- read_nc_land(f_path("srad"), land_idx)
  
  n_days <- ncol(tmax_c)
  dates  <- seq.Date(as.Date(sprintf("%d-01-01", yr)), by = "day", length.out = n_days)
  doy    <- yday(dates)
  
  log_msg(sprintf("--- Year %d: deriving dew point & sunshine hours ---", yr))
  tmax_f  <- tmax_c * 9 / 5 + 32
  gamma_m <- log(rmin_pct / 100) + (17.27 * tmax_c) / (237.7 + tmax_c)
  dew_f   <- ((237.7 * gamma_m) / (17.27 - gamma_m)) * 9 / 5 + 32
  rm(tmax_c, rmin_pct, gamma_m)
  
  decl <- 0.409 * sin(2 * pi * doy / 365 - 1.39)
  dr   <- 1 + 0.033 * cos(2 * pi * doy / 365)
  ws_mat <- acos(pmin(pmax(-outer(tan_lat, tan(decl)), -1), 1))
  ra_mat <- (24 * 60 / pi) * 0.0820 * sweep(
    ws_mat * outer(sin_lat, sin(decl)) + outer(cos_lat, cos(decl)) * sin(ws_mat),
    2, dr, "*"
  )
  daylen_mat <- (24 / pi) * ws_mat
  sun_hr <- pmin(pmax(daylen_mat * (((srad_wm2 * 0.0864) / ra_mat) - 0.25) / 0.50, 0), daylen_mat)
  rm(srad_wm2, ws_mat, ra_mat, daylen_mat)
  gc(verbose = FALSE)
  
  pack <- \(m, scale) writeBin(as.integer(round(m * scale)), raw(), size = 2L)
  packed <- list(
    dates    = dates,
    nrow     = nrow(tmax_f),
    ncol     = ncol(tmax_f),
    tmax_f   = pack(tmax_f,   100),
    tmin_f   = pack(tmin_f,   100),
    dew_f    = pack(dew_f,    100),
    pr_in    = pack(pr_in,    1000),
    wind_mph = pack(wind_mph, 100),
    sun_hr   = pack(sun_hr,   100)
  )
  
  t_save <- proc.time()
  qs2::qs_save(packed, yr_qs, compress_level = 3L, nthreads = read_threads)
  log_msg(sprintf("    [%d] Cached compact daily weather to %s in %.1fs", yr, basename(yr_qs), (proc.time() - t_save)["elapsed"]))
  
  list(dates = dates, tmax_f = tmax_f, tmin_f = tmin_f, dew_f = dew_f,
       pr_in = pr_in, wind_mph = wind_mph, sun_hr = sun_hr)
}

score_year_daily_desirability <- function(yw, params) {
  w <- params$w_prop
  p <- params$powers
  shift_f <- params$seasonal_shift_f %||% 0
  
  nr <- nrow(yw$tmax_f)
  nc <- ncol(yw$tmax_f)
  d_year <- matrix(NA_real_, nrow = nr, ncol = nc)
  m_vec <- month(yw$dates)
  
  shift_blocks <- if (shift_f > 0) {
    list(
      list(cols = which(m_vec %in% c(6L, 7L, 8L)),               delta =  shift_f),
      list(cols = which(m_vec %in% c(12L, 1L, 2L)),              delta = -shift_f),
      list(cols = which(m_vec %in% c(3L, 4L, 5L, 9L, 10L, 11L)), delta =  0)
    )
  } else {
    list(list(cols = seq_len(nc), delta = 0))
  }
  
  for (blk in shift_blocks) {
    idx <- blk$cols
    if (length(idx) == 0) next
    
    b_high <- params$temp_max_bounds + blk$delta
    b_low  <- params$temp_min_bounds + blk$delta
    b_dew  <- params$dewpoint_bounds + blk$delta
    
    d_year[, idx] <- (
      desirability_trap_mat(yw$tmax_f[, idx, drop = FALSE],   b_high[1],               b_high[2],               b_high[3],               b_high[4],               p["high"])^w["high"] *
        desirability_trap_mat(yw$tmin_f[, idx, drop = FALSE],   b_low[1],                b_low[2],                b_low[3],                b_low[4],                p["low"])^w["low"] *
        desirability_trap_mat(yw$dew_f[, idx, drop = FALSE],    b_dew[1],                b_dew[2],                b_dew[3],                b_dew[4],                p["dew"])^w["dew"] *
        desirability_trap_mat(yw$pr_in[, idx, drop = FALSE],    params$precip_bounds[1], params$precip_bounds[2], params$precip_bounds[3], params$precip_bounds[4], p["rain"])^w["rain"] *
        desirability_trap_mat(yw$wind_mph[, idx, drop = FALSE], params$wind_bounds[1],   params$wind_bounds[2],   params$wind_bounds[3],   params$wind_bounds[4],   p["wind"])^w["wind"] *
        desirability_trap_mat(yw$sun_hr[, idx, drop = FALSE],   params$sun_bounds[1],    params$sun_bounds[2],    params$sun_bounds[3],    params$sun_bounds[4],    p["sun"])^w["sun"]
    )
  }
  
  d_year
}

# Circular moving average across columns [cells x 365] using vectorized matrix slicing
circular_smooth_cols <- function(mat, smooth_days = 7) {
  if (smooth_days <= 1) return(mat)
  nc <- ncol(mat)
  half_w <- floor(smooth_days / 2)
  offsets <- seq(-half_w, half_w)
  w_len <- length(offsets)
  
  acc <- matrix(0, nrow = nrow(mat), ncol = nc)
  for (off in offsets) {
    shifted_cols <- ((seq_len(nc) - 1L + off) %% nc) + 1L
    acc <- acc + mat[, shifted_cols, drop = FALSE]
  }
  acc / w_len
}

#' 5. Summarize 4 km Grid Desirability by Day of Year (1..365) with Caching & Borah Parallelism
summarize_grid_doy_desirability <- function(
    nc_dir = file.path(base_dir, "data/gridmet_nc"),
    states_sf = states_conus,
    desirability_args = list(),
    smooth_days = 7,
    cache_dir = file.path(local_cache_root, "grid_doy_cache")
) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  params <- do.call(resolve_desirability_params, desirability_args)
  slug <- build_param_slug(params)
  cache_tif <- file.path(cache_dir, sprintf("grid_doy_%s_sm%d.tif", slug, smooth_days))
  
  tmmx_files <- list.files(nc_dir, pattern = "^tmmx_\\d{4}\\.nc$")
  years <- sort(as.integer(str_extract(tmmx_files, "\\d{4}")))
  if (length(years) == 0) stop("No tmmx_YYYY.nc files found in ", nc_dir)
  
  if (file.exists(cache_tif)) {
    log_msg("Loading cached 365-day 4 km raster stack: ", cache_tif)
    r_doy_albers <- rast(cache_tif)
  } else {
    log_msg("Computing 365-day 4 km grid desirability across ", length(years), " years (", paste(years, collapse = ", "), ")...")
    
    # Share CONUS land mask across 03a, 03b, and 05
    mask_cache <- file.path(local_cache_root, "conus_land_mask.rds")
    legacy_mask <- file.path(local_cache_root, "grid_seasonal_cache/conus_land_mask.rds")
    if (!file.exists(mask_cache) && file.exists(legacy_mask)) {
      file.copy(legacy_mask, mask_cache)
    }
    
    r_tmpl  <- rast(file.path(nc_dir, sprintf("tmmx_%d.nc", years[1])))[[1]]
    n_cells <- ncell(r_tmpl)
    
    if (file.exists(mask_cache)) {
      log_msg("Loading cached CONUS land cell index...")
      mask_info <- readRDS(mask_cache)
      land_idx  <- mask_info$land_idx
      lat_land  <- mask_info$lat_land
    } else {
      log_msg("Building CONUS land cell mask via terra::rasterize()...")
      t_mask <- proc.time()
      states_wgs84 <- vect(st_transform(states_sf, crs(r_tmpl)))
      r_land <- rasterize(states_wgs84, r_tmpl, field = 1)
      land_idx <- which(!is.na(values(r_land)) & !is.na(values(r_tmpl)))
      lat_all  <- as.vector(values(init(r_tmpl, "y"))) * pi / 180
      lat_land <- lat_all[land_idx]
      saveRDS(list(land_idx = land_idx, lat_land = lat_land), mask_cache)
      log_msg(sprintf("Built & cached CONUS land mask in %.1fs", (proc.time() - t_mask)["elapsed"]))
    }
    
    sin_lat <- sin(lat_land)
    cos_lat <- cos(lat_land)
    tan_lat <- tan(lat_land)
    
    log_msg(sprintf(
      "Active CONUS land cells: %s (of %s grid cells)",
      format(length(land_idx), big.mark = ","),
      format(n_cells, big.mark = ",")
    ))
    
    # Parallelize across years on Borah HPC; stay sequential on local Windows PC to protect RAM
    n_workers <- if (on_borah) min(length(years), n_threads) else 1L
    threads_per_worker <- max(1L, floor(n_threads / n_workers))
    
    if (n_workers > 1L) {
      log_msg(sprintf("Scoring %d years in parallel across %d Borah workers (%d qs2 threads/worker)...",
                      length(years), n_workers, threads_per_worker))
      old_plan <- plan(multisession, workers = n_workers)
      old_max_size <- getOption("future.globals.maxSize")
      options(future.globals.maxSize = Inf)
      on.exit({
        plan(old_plan)
        options(future.globals.maxSize = old_max_size)
      }, add = TRUE)
    }
    
    score_one_year_doy <- function(yr) {
      t_yr <- proc.time()
      yw <- get_year_land_weather(
        yr, nc_dir, land_idx, sin_lat, cos_lat, tan_lat,
        read_threads = threads_per_worker
      )
      d_day <- score_year_daily_desirability(yw, params)
      md <- format(yw$dates, "%m-%d")
      md[md == "02-29"] <- "02-28"
      doy_vec <- yday(as.Date(paste0("2021-", md)))
      rm(yw)
      
      # Fold Feb 29 (if leap year) into Feb 28 so every year maps cleanly onto 1..365
      yr_sum   <- matrix(0, nrow = length(land_idx), ncol = 365)
      yr_count <- matrix(0L, nrow = length(land_idx), ncol = 365)
      for (d in 1:365) {
        cols <- which(doy_vec == d)
        if (length(cols) == 1L) {
          v <- d_day[, cols]
          ok <- !is.na(v)
          yr_sum[ok, d]   <- v[ok]
          yr_count[ok, d] <- 1L
        } else if (length(cols) > 1L) {
          sub_m <- d_day[, cols, drop = FALSE]
          yr_sum[, d]   <- rowSums(sub_m, na.rm = TRUE)
          yr_count[, d] <- rowSums(!is.na(sub_m))
        }
      }
      
      rm(d_day)
      gc(verbose = FALSE)
      log_msg(sprintf("  ==> Year %d complete in %.1fs", yr, (proc.time() - t_yr)["elapsed"]))
      list(sum = yr_sum, count = yr_count)
    }
    
    yr_results <- if (n_workers > 1L) {
      future_map(years, score_one_year_doy, .options = furrr_options(seed = TRUE))
    } else {
      map(years, score_one_year_doy)
    }
    
    doy_sum_mat   <- Reduce(`+`, map(yr_results, "sum"))
    doy_count_mat <- Reduce(`+`, map(yr_results, "count"))
    rm(yr_results)
    gc(verbose = FALSE)
    
    doy_pct_mat <- (doy_sum_mat / doy_count_mat) * 100
    rm(doy_sum_mat, doy_count_mat)
    
    if (smooth_days > 1) {
      log_msg(sprintf("Applying %d-day circular rolling smoother across 365 days...", smooth_days))
      doy_pct_mat <- circular_smooth_cols(doy_pct_mat, smooth_days = smooth_days)
    }
    
    log_msg("Reprojecting 365-day raster stack to CONUS Albers (EPSG:5070)...")
    t_proj <- proc.time()
    doy_dates <- seq.Date(as.Date("2021-01-01"), as.Date("2021-12-31"), by = "day")
    doy_names <- format(doy_dates, "doy_%j_%b%d")
    
    r_doy_wgs84 <- rast(map(1:365, \(d) {
      v <- rep(NA_real_, n_cells)
      v[land_idx] <- doy_pct_mat[, d]
      setValues(r_tmpl, v)
    }))
    names(r_doy_wgs84) <- doy_names
    rm(doy_pct_mat)
    gc(verbose = FALSE)
    
    states_albers_vect <- vect(states_sf)
    r_doy_albers <- project(r_doy_wgs84, "EPSG:5070", res = 4000, method = "bilinear", threads = TRUE) |>
      mask(states_albers_vect)
    names(r_doy_albers) <- doy_names
    rm(r_doy_wgs84)
    gc(verbose = FALSE)
    
    # Save compressed Float32 GeoTIFF (~150 MB instead of ~1.2 GB)
    writeRaster(
      r_doy_albers,
      cache_tif,
      overwrite = TRUE,
      datatype = "FLT4S",
      gdal = c("COMPRESS=ZSTD", "PREDICTOR=3", "NUM_THREADS=ALL_CPUS")
    )
    log_msg(sprintf("Cached 365-day 4 km raster stack in %.1fs: %s", (proc.time() - t_proj)["elapsed"], cache_tif))
  }
  
  doy_lookup <- tibble(
    doy      = 1:365,
    cal_date = seq.Date(as.Date("2021-01-01"), as.Date("2021-12-31"), by = "day"),
    date_lbl = format(cal_date, "%b %d")
  )
  
  list(
    raster      = r_doy_albers,
    doy_lookup  = doy_lookup,
    params      = params,
    smooth_days = smooth_days,
    year_range  = range(years)
  )
}

#' 6. Build Fast 365-Day 4 km Grid MP4 Animation (Static Background + In-Memory Raster Compositing)
build_grid_doy_animation <- function(
    doy_obj,
    states_sf = states_conus,
    palette_type = c("continuous", "binned"),
    n_bins = 10,
    scenario_label = NULL,
    fps = 15,
    out_dir = file.path(base_dir, "outputs")
) {
  palette_type <- match.arg(palette_type)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  r_doy <- doy_obj$raster
  pct_breaks <- seq(0, 100, length.out = n_bins + 1)
  slug <- build_param_slug(doy_obj$params)
  
  # 1. Render top 6-column parameter strip once
  p_params <- build_parameter_strip(doy_obj$params)
  strip_png <- tempfile(fileext = ".png")
  ggsave(strip_png, p_params, width = 12.2, height = 1.35, dpi = 150, bg = "white")
  strip_grob <- rasterGrob(readPNG(strip_png), width = unit(1, "npc"), height = unit(1, "npc"))
  unlink(strip_png)
  
  # 2. Extract coordinates & active CONUS land cells ONCE (~474k rows instead of all 810k)
  log_msg("Extracting 365-day raster values and pre-mapping Mako colors...")
  t_prep <- proc.time()
  xy_all  <- xyFromCell(r_doy, seq_len(ncell(r_doy)))
  val_mat <- values(r_doy)  # [n_cells x 365]
  keep    <- which(!is.na(val_mat[, 1]))
  
  base_df <- tibble(
    x               = xy_all[keep, 1],
    y               = xy_all[keep, 2],
    pct_comfortable = val_mat[keep, 1]
  )
  val_land <- val_mat[keep, , drop = FALSE]
  rm(xy_all, val_mat)
  gc(verbose = FALSE)
  
  pal_colors <- viridisLite::mako(if (palette_type == "binned") n_bins else 256)
  
  val_to_hex <- function(vals) {
    out <- rep(NA_character_, length(vals))
    ok <- !is.na(vals)
    v <- pmin(pmax(vals[ok], 0), 100)
    if (palette_type == "binned") {
      idx <- findInterval(v, pct_breaks, rightmost.closed = TRUE)
      idx <- pmin(pmax(idx, 1L), as.integer(n_bins))
      out[ok] <- pal_colors[idx]
    } else {
      idx <- pmin(pmax(floor(v / 100 * 255) + 1L, 1L), 256L)
      out[ok] <- pal_colors[idx]
    }
    out
  }
  
  hex_mat <- apply(val_land, 2, val_to_hex)
  rm(val_land)
  gc(verbose = FALSE)
  log_msg(sprintf("Color lookup matrix ready in %.1fs", (proc.time() - t_prep)["elapsed"]))
  
  # 3. Build single-layer ggplot template ONCE (geom_raster trains scales & builds legend natively)
  bb <- st_bbox(states_sf)
  x_span <- bb["xmax"] - bb["xmin"]
  y_span <- bb["ymax"] - bb["ymin"]
  strip_ymin <- bb["ymax"] + 0.02 * y_span
  strip_ymax <- bb["ymax"] + 0.24 * y_span
  
  fill_scale <- if (palette_type == "continuous") {
    scale_fill_viridis_c(
      option = "mako",
      limits = c(0, 100),
      breaks = pct_breaks,
      labels = label_percent(scale = 1, accuracy = 1),
      name = "Good\nDays (%)",
      na.value = "transparent"
    )
  } else {
    scale_fill_viridis_b(
      option = "mako",
      limits = c(0, 100),
      breaks = pct_breaks,
      labels = label_percent(scale = 1, accuracy = 1),
      show.limits = TRUE,
      name = "Good\nDays (%)",
      na.value = "transparent",
      guide = guide_colorsteps(barheight = unit(8.0, "cm"), barwidth = unit(0.5, "cm"))
    )
  }
  
  yr_range <- doy_obj$year_range
  yr_label <- if (yr_range[1] == yr_range[2]) {
    as.character(yr_range[1])
  } else {
    sprintf("%d–%02d", yr_range[1], yr_range[2] %% 100)
  }
  
  shift_note <- if ((doy_obj$params$seasonal_shift_f %||% 0) > 0) {
    sprintf(" | Adaptive Thermal Shift: ±%g°F", doy_obj$params$seasonal_shift_f)
  } else {
    ""
  }
  
  has_label <- !is.null(scenario_label) && nzchar(trimws(scenario_label))
  title_txt <- if (has_label) {
    sprintf("Measuring 'Good Weather' (%s), %s", trimws(scenario_label), yr_label)
  } else {
    sprintf("Measuring 'Good Weather', %s", yr_label)
  }
  
  p_base <- ggplot(base_df, aes(x = x, y = y, fill = pct_comfortable)) +
    geom_raster() +
    geom_sf(data = states_sf, fill = NA, color = "white", linewidth = 0.3, inherit.aes = FALSE) +
    annotation_custom(
      grob = strip_grob,
      xmin = bb["xmin"] - 0.02 * x_span,
      xmax = bb["xmax"] + 0.02 * x_span,
      ymin = strip_ymin,
      ymax = strip_ymax
    ) +
    coord_sf(
      crs    = 5070,
      xlim   = c(bb["xmin"] - 0.02 * x_span, bb["xmax"] + 0.02 * x_span),
      ylim   = c(bb["ymin"] - 0.01 * y_span, strip_ymax),
      expand = FALSE
    ) +
    fill_scale +
    labs(
      title    = title_txt,
      subtitle = sprintf("Calendar Day: Jan 01  (%d-Day Rolling Mean)", doy_obj$smooth_days),
      caption  = sprintf("Source: GridMET (4 km Native Grid Daily Reanalysis%s) & U.S. Census TIGER/Line", shift_note)
    ) +
    theme_void(base_size = 13) +
    theme(
      plot.title      = element_text(face = "bold", size = 16, margin = margin(b = 3)),
      plot.subtitle   = element_text(face = "bold", size = 13, color = "#1e3a8a", margin = margin(b = 6)),
      plot.caption    = element_text(size = 9, color = "grey40", margin = margin(t = 6)),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin     = margin(t = 10, r = 12, b = 8, l = 12),
      legend.position = "right"
    )
  
  # Build ggplot geometry ONCE (~0.4s)
  gb <- ggplot_build(p_base)
  
  # 4. Render 365 frames by swapping only the pre-mapped fill vector & subtitle
  frame_dir <- tempfile("comfort_frames_")
  dir.create(frame_dir)
  on.exit(unlink(frame_dir, recursive = TRUE), add = TRUE)
  
  frame_files <- file.path(frame_dir, sprintf("frame_%03d.png", 1:365))
  date_labels <- doy_obj$doy_lookup$date_lbl
  smooth_days <- doy_obj$smooth_days
  
  log_msg("Rendering 365 animation frames...")
  t_frames <- proc.time()
  for (d in 1:365) {
    gb$data[[1]]$fill <- hex_mat[, d]
    gb$plot$labels$subtitle <- sprintf(
      "Calendar Day: %s  (%d-Day Rolling Mean)",
      date_labels[d], smooth_days
    )
    
    gtable_frame <- ggplot_gtable(gb)
    png(frame_files[d], width = 1280, height = 900, res = 120, bg = "white", type = "cairo")
    grid.draw(gtable_frame)
    dev.off()
    
    if (d %% 50 == 0 || d == 365) {
      log_msg(sprintf("  Rendered %d / 365 frames (%.1fs elapsed)", d, (proc.time() - t_frames)["elapsed"]))
    }
  }
  
  # 5. Encode frames directly to MP4 via av
  clean_lbl <- if (has_label) {
    paste0(str_replace_all(trimws(scenario_label), "[^A-Za-z0-9]+", "_"), "_")
  } else {
    ""
  }
  out_mp4 <- file.path(out_dir, sprintf("us_grid4km_doy_%s_%s%s.mp4", palette_type, clean_lbl, slug))
  
  if (requireNamespace("av", quietly = TRUE)) {
    log_msg("Encoding MP4 video via av...")
    av::av_encode_video(
      input     = frame_files,
      output    = out_mp4,
      framerate = fps,
      verbose   = FALSE
    )
  } else {
    stage_dir <- file.path(base_dir, "cache", "anim_frames")
    dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(frame_files, stage_dir, overwrite = TRUE)
    
    
    ffmpeg_bin <- if (file.exists("/bsuscratch/joechampion/bin/ffmpeg")) {
      "/bsuscratch/joechampion/bin/ffmpeg"
    } else {
      "ffmpeg"
    }
    cmd <- sprintf(
      '"%s" -y -framerate %d -i "%s/frame_%%03d.png" -c:v libx264 -pix_fmt yuv420p -crf 20 -movflags +faststart "%s"',
      ffmpeg_bin, as.integer(fps), stage_dir, out_mp4
    )
    writeLines(cmd, file.path(stage_dir, "encode_cmd.txt"))
    log_msg("Staged 365 frames for host ffmpeg encoding -> ", out_mp4)
  }
  
  log_msg("Saved animation: ", out_mp4)
  invisible(out_mp4)
}

# --- Scenario Runs ---
# Joe's Preferences (reuses shared .qs2 daily caches and adds ±10°F seasonal thermal shift)
doy_joes <- summarize_grid_doy_desirability(
  desirability_args = list(
    temp_max_bounds  = c(35, 50, 80, 92),
    temp_min_bounds  = c(20, 35, 60, 70),
    dewpoint_bounds  = c(25, 42, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.2, 0.5),
    wind_bounds      = c(-0.1, 0, 10, 25),
    sun_bounds       = c(1, 6, 16, 24),
    seasonal_shift_f = 8,
    weights          = c(high = 30, low = 20, dew = 10, rain = 10, wind = 10, sun = 20)
  ),
  smooth_days = 7
)

build_grid_doy_animation(
  doy_joes,
  palette_type   = "continuous",
  scenario_label = "Joe's Preferences",
  fps            = 15
)
