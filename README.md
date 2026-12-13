# "Comfortable Weather" Desirability Mapping (`us-comfort-map`)

A high-resolution geospatial pipeline in *R* that evaluates daily weather comfort across the contiguous United States (CONUS) on a **4 km native GridMET grid** (~474,008 active land cells) over a multi-year period (initially, 2021–2025).

The pipeline combines multi-criteria **Derringer–Suich desirability functions**, optional adaptive seasonal thermal shifts, and a two-level caching architecture to generate:
1. **Four-Season Comfort Share Maps** (`Spring`, `Summer`, `Fall`, `Winter`) in continuous and binned Mako color palettes.
2. **Annual "Good Months" Maps** (`0–12` discrete months per year clearing a configurable daily comfort threshold, e.g., `≥60%` or `~18/30 days`).
3. **365-Day Rolling-Average MP4 Animations** illustrating average comfort across the calendar year.

------------------------------------------------------------------------

## Example Outputs

To track showcase media in Git without unignoring `outputs/`, copy your chosen PNGs into `assets/` (and unignore `!assets/*.png` in `.gitignore`), or drag-and-drop an H.264 `.mp4` video onto a GitHub issue/PR draft to embed its `user-attachments` URL cleanly.

------------------------------------------------------------------------

### 1. Four-Season Comfort Share (`03a_run_grid_desirability.R`)

Shows the percentage of days per meteorological season clearing the desirability profile across CONUS (`Spring`, `Summer`, `Fall`, `Winter`), using the Holiday Climate Index (HCI) baseline weights (`20%` High Temp, `5%` Low Temp, `20%` Dew Point, `30%` Precip, `12.5%` Wind, `12.5%` Sunshine) with no seasonal thermal shift (`seasonal_shift_f = 0`).

![Four-Season Comfort Share (HCI Preferences, 2021–25)](assets/example_seasonal_comfort.png)

```r
source("02a_grid_desirability_seasons.R")

hci_seasonal_res <- run_grid_seasonal_scenario(
  desirability_args = list(
    temp_max_bounds  = c(50, 68, 78, 92),
    temp_min_bounds  = c(35, 50, 65, 78),
    dewpoint_bounds  = c(25, 42, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.02, 0.25),
    wind_bounds      = c(-0.1, 0, 10, 25),
    sun_bounds       = c(1, 6, 16, 24),
    seasonal_shift_f = 0,
    weights          = c(high = 20, low = 5, dew = 20, rain = 30, wind = 12.5, sun = 12.5)
  ),
  palettes       = "continuous",
  scenario_label = "Holiday Climate Index Preferences"
)
```

------------------------------------------------------------------------

### 2. Annual "Good Weather" Months (`03b_run_good_months.R`)

Counts how many calendar months (`0–12`) per year average at least **`75%` good days** (`~22/30 days`) under custom preferences (`30%` High Temp, `20%` Low Temp, `10%` Dew Point, `10%` Precip, `10%` Wind, `20%` Sunshine) with a `±8°F` adaptive seasonal thermal shift and a `25°F–60°F` dew point plateau.

![Good Weather Months per Year (Joe's Preferences, 2021–25)](assets/example_good_months.png)

```r
source("02b_grid_good_months.R")

joes_good_months <- run_good_months_scenario(
  desirability_args = list(
    temp_max_bounds  = c(35, 50, 80, 92),
    temp_min_bounds  = c(20, 35, 60, 70),
    dewpoint_bounds  = c(10, 25, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.20, 0.50),
    wind_bounds      = c(-0.1, 0, 10, 25),
    sun_bounds       = c(1, 6, 16, 24),
    seasonal_shift_f = 8,
    weights          = c(high = 30, low = 20, dew = 10, rain = 10, wind = 10, sun = 20)
  ),
  good_month_cutoff = 75,
  scenario_label    = "Joe's Preferences"
)
```

------------------------------------------------------------------------

### 3. 365-Day Rolling-Average Comfort Animation (`04_animate_comfort_maps.R`)

Animates the 7-day circular rolling mean of daily comfort desirability across all 365 calendar days (`15 fps`), illustrating the seasonal northward expansion and southward retreat of comfortable weather across CONUS.

https://github.com/user-attachments/assets/10d30035-4182-4813-99d0-4df1aa29ce18

```r
source("04_animate_comfort_maps.R")

doy_joes <- summarize_grid_doy_desirability(
  desirability_args = list(
    temp_max_bounds  = c(35, 50, 80, 92),
    temp_min_bounds  = c(20, 35, 60, 70),
    dewpoint_bounds  = c(25, 42, 60, 72),
    precip_bounds    = c(-0.01, 0, 0.20, 0.50),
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
```

------------------------------------------------------------------------

## Methodology

### 1. Daily Weather Desirability Index

Each day $t$ and 4 km land cell $i$ is scored across six meteorological criteria derived from daily GridMET reanalysis (`tmmx`, `tmmn`, `rmin`, `pr`, `vs`, `srad`):

| Criterion | Variable | Default Bounds `[abs_min, ideal_low, ideal_high, abs_max]` | Default Weight | Default Power |
|:--------------|:--------------|:--------------|:-------------:|:-------------:|
| **Daily High Temp** | `tmax_f` (°F) | `[50, 68, 78, 92]` | `20.0%` | `1.2` |
| **Daily Low Temp** | `tmin_f` (°F) | `[35, 50, 65, 78]` | `5.0%` | `1.0` |
| **Afternoon Dew Point** | `dew_f` (°F, Magnus formula) | `[25, 42, 60, 72]` | `20.0%` | `1.5` |
| **Daily Precipitation** | `pr_in` (in) | `[-0.01, 0, 0.02, 0.25]` | `30.0%` | `1.5` |
| **Max Wind Speed** | `wind_mph` (mph) | `[-0.1, 0, 10, 25]` | `12.5%` | `1.2` |
| **Sunshine Duration** | `sun_hr` (hr, Ångström–Prescott) | `[1, 6, 16, 24]` | `12.5%` | `0.8` |

- **Trapezoidal Desirability ($d_k \in [0, 1]$):** Scores `1` inside `[ideal_low, ideal_high]`, `0` outside `[abs_min, abs_max]`, and follows power-curved ramps on the shoulders.
- **Adaptive Seasonal Thermal Shift (`seasonal_shift_f`):** Optionally shifts thermal bounds (`tmax_f`, `tmin_f`, `dew_f`) by $+\Delta^\circ\text{F}$ in Summer (Jun–Aug) and $-\Delta^\circ\text{F}$ in Winter (Dec–Feb) to reflect seasonal clothing and acclimatization.
- **Weighted Geometric Mean:** Daily overall comfort is aggregated as $D_{i,t} = \prod_{k=1}^{6} d_{i,t,k}^{w_k}$ where $\sum w_k = 1$. Any single criterion falling outside `[abs_min, abs_max]` ($d_k = 0$) sets $D_{i,t} = 0$.

### 2. Two-Level Caching & Performance Architecture

- **Level 1 (`grid_daily_land_cache/land_weather_<year>.qs2`):** Extracts CONUS land cells from raw GridMET NetCDF files once, derives dew point and sunshine hours, and stores scaled 16-bit signed integers via `qs2` (~1.2 GB/year). Shared across seasonal, monthly, and daily animation scripts.
- **Level 2 (`grid_seasonal_cache/*.tif`, `grid_monthly_cache/*.tif`, `grid_doy_cache/*.tif`):** Caches reprojected CONUS Albers (`EPSG:5070`, 4 km resolution) summary GeoTIFFs keyed by a deterministic parameter slug (`hi..._lo..._dew..._pr..._w..._sh..._<hash>`). Re-rendering plots with new color palettes, labels, or `good_month_cutoff` thresholds loads directly from GeoTIFF in seconds.
- **Vectorized 3-Block Scoring & Multi-Thread Execution:** Evaluates all 365/366 days per year in at most three thermal-shift matrix blocks (`Summer`, `Winter`, `Shoulder`), parallelizes across years on HPC nodes via `furrr` (`OMP_NUM_THREADS=1`), and uses multi-threaded GDAL warping (`terra::project(..., threads = TRUE)`) and ZSTD GeoTIFF compression (`NUM_THREADS=ALL_CPUS` with `GDAL_NUM_THREADS` matching allocated CPUs).

------------------------------------------------------------------------

## Repository Structure

```text
us-comfort-map/
├── 01_fetch_weather.R                # Download daily GridMET NetCDF files (2021–2025)
├── 02a_grid_desirability_seasons.R   # Core functions: 4-season 4 km grid scoring & plotting
├── 02b_grid_good_months.R            # Core functions: 12-month aggregation & 0–12 good-months maps
├── 03a_run_grid_desirability.R       # Scenario runner for 4-season desirability figures
├── 03b_run_good_months.R             # Scenario runner for 0–12 good-months figures
├── 04_animate_comfort_maps.R         # 365-day rolling-average MP4 animation pipeline
├── slurm/
│   ├── 01_fetch_weather.sh           # Slurm batch job for NetCDF download
│   ├── 03a_run_grid_desirability.sh  # Slurm batch job for seasonal maps
│   ├── 03b_run_good_months.sh        # Slurm batch job for good-months maps
│   └── 04_animate_comfort_maps.sh    # Slurm batch job for MP4 animation
├── data/                             # Ignored by Git: GridMET NetCDFs & .qs2/.tif caches
├── outputs/                          # Ignored by Git: rendered 300 DPI PNGs & MP4 videos
└── tigris_cache/                     # Ignored by Git: cached U.S. Census state boundaries
```

------------------------------------------------------------------------

## Requirements

- **R (`>= 4.2`)** with packages: `tidyverse`, `terra`, `sf`, `tigris`, `viridis`, `scales`, `patchwork`, `qs2`, `furrr`, `ragg`, `png` (plus `av` or a static `libx264`-enabled `ffmpeg` binary for MP4 encoding)
- **Storage & Memory:**
  - ~25 GB disk space for raw GridMET `.nc` files (`2021–2025`) and ~6 GB for `land_weather_<year>.qs2` caches.
  - ~16 GB RAM for sequential desktop runs; **32–48 GB RAM** (`--cpus-per-task=5`) when running 5 years concurrently on HPC.

------------------------------------------------------------------------

## Usage

### Local Execution (Windows / macOS / Linux)

Scripts auto-detect whether they are running locally or on Boise State's **Borah** HPC cluster (`/bsuscratch`). On a local workstation, heavy daily caches route to `local_cache_root` (`C:/Users/<user>/Documents/temp/us-comfort-map-cache` by default) to avoid network-drive I/O bottlenecks.

```r
# 1. Fetch GridMET NetCDF files (one-time)
source("01_fetch_weather.R")

# 2. Run seasonal 4 km desirability scenarios
source("03a_run_grid_desirability.R")

# 3. Run 0–12 Good Months scenarios
source("03b_run_good_months.R")

# 4. Render 365-day rolling-average MP4 animation
source("04_animate_comfort_maps.R")
```

### HPC Execution on Borah (Slurm + Apptainer)

On Borah, code lives in persistent `$HOME/us-comfort-map` while the Apptainer geospatial container (`rocker_geospatial.sif`), user-compiled R packages (`/bsuscratch/$USER/R_libs` via `APPTAINERENV_R_LIBS`), static `ffmpeg` (`libx264`), and multi-gigabyte caches reside on `/bsuscratch/$USER`.

| Stage | Slurm Script | Allocation | Typical Runtime (5 CPUs) |
|:------|:-------------|:-----------|:-------------------------|
| **1. Fetch NetCDFs** | `slurm/01_fetch_weather.sh` | 2 CPUs, 16G RAM | ~26 min (one-time, network-bound) |
| **2. Seasonal Maps** | `slurm/03a_run_grid_desirability.sh` | 5 CPUs, 32G RAM | ~25 min (cold `.qs2` build) / ~6–8 min (cached) |
| **3. Good Months** | `slurm/03b_run_good_months.sh` | 5 CPUs, 32G RAM | ~11 min (3 scenarios, cached) |
| **4. 365-Day MP4** | `slurm/04_animate_comfort_maps.sh` | 5 CPUs, 48G RAM | ~10–12 min (cold) / ~2.5 min (cached `.tif`) |

Ensure all shell wrappers use Unix (`LF`) line endings and have `/bsuscratch/$USER/bin/ffmpeg` (`libx264`) available before submitting:

```bash
dos2unix slurm/*.sh

# Step 1: Download GridMET NetCDFs (if not already present)
sbatch slurm/01_fetch_weather.sh

# Step 2: Run 03a first to build the shared .qs2 daily weather cache, then chain 03b and 04
JOB_03A=$(sbatch --parsable slurm/03a_run_grid_desirability.sh)
sbatch --dependency=afterok:${JOB_03A} slurm/03b_run_good_months.sh
sbatch --dependency=afterok:${JOB_03A} slurm/04_animate_comfort_maps.sh
```

Monitor progress via unbuffered timestamps in `logs/` or Slurm job queries:

```bash
squeue -u $USER
tail -f logs/03a_seasons_<jobid>.out
sacct -j <jobid> -o JobID,JobName%22,AllocCPUS,ReqMem,MaxRSS,Elapsed,State
```

------------------------------------------------------------------------

## Data Sources

- **Meteorology:** [GridMET](https://www.climatologylab.org/gridmet.html) (~4 km daily surface meteorological reanalysis over CONUS).
- **Boundaries:** U.S. Census Bureau TIGER/Line cartographic boundary files via `tigris` (`EPSG:5070`, NAD83 / Conus Albers).