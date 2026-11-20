# ==============================================================================
# Lake Simcoe seasonal meteorology
# Clean and combine ECCC daily records for two stations, compare the stations,
# build standardized seasonal anomalies and a winter severity index, and
# model Lake Simcoe ice phenology against that index.
#
# Stations
#   Shanty Bay  (Climate ID 6117684): 1973-present, manual climate station.
#               Reports rain, snowfall, total precip, snow on ground.
#   Barrie-Oro  (Climate ID 6117700): 2003-present, automated station.
#               Reports total precip (no rain/snow split) and snow on ground.
#
# Input
#   One ECCC daily CSV per station-year, in
#   here("data/climate/shanty_bay") and here("data/climate/barrie_oro")
#   Lake Simcoe ice phenology (DataStream CSV) at
#   here("data/ice/simcoe_ice_phenology.csv")
#
# Output
#   here("output/climate/data")     cleaned daily, composite daily, seasonal
#   here("output/climate/tables")   QC log, comparison metrics, index tables
#   here("output/climate/figures")  coverage, 1:1 plots, severity and ice figures
# ==============================================================================


# 1. Load libraries ------------------------------------------------------------

library(tidyverse)   # dplyr, tidyr, readr, purrr, stringr, lubridate, ggplot2
library(janitor)     # clean_names()
library(here)        # project-relative paths
library(patchwork)   # multi-panel figures
library(ggrepel)     # non-overlapping point labels
library(gridExtra)   # print-ready table graphic
library(mgcv)        # GAMMs (section 12); nlme is called with nlme::


# 2. Set parameters ------------------------------------------------------------

# Paths
dir_data <- here("data", "climate")
dir_dat  <- here("output", "climate", "data")
dir_tab  <- here("output", "climate", "tables")
dir_fig  <- here("output", "climate", "figures")
walk(c(dir_dat, dir_tab, dir_fig), dir.create, recursive = TRUE,
     showWarnings = FALSE)

# Station metadata. Shanty Bay is listed first: it is the reference station
# for the composite record because it is longest and reports snowfall.
stations <- tibble(
  station       = c("shanty_bay", "barrie_oro"),
  station_label = c("Shanty Bay", "Barrie-Oro"),
  climate_id    = c("6117684", "6117700"),
  folder        = file.path(dir_data, c("shanty_bay", "barrie_oro"))
)

# Climate reference period for standardized anomalies
base_years <- 1991:2020
min_base_n <- 20      # fewer valid baseline years than this -> use all years

# Completeness rule: a season (or month) is kept only if at least this
# fraction of its days has data for the variable in question.
min_complete <- 0.90

# Daily QC limits
qc_temp_range   <- c(-50, 45)   # degC
qc_precip_max   <- 200          # mm/day
qc_snow_max     <- 100          # cm/day
qc_snowgrnd_max <- 300          # cm

# Barrie-Oro leaves snow on ground blank (not flagged "M") when there is no
# snow, but also when the sensor is down during snow cover. If TRUE,
# unflagged blanks on days with temperature data are resolved as follows:
#   1. blanks in snow_free_months become 0
#   2. remaining blanks are grouped into runs of consecutive days. A run
#      stays missing (sensor outage) if it
#        a) has more than snowgrnd_max_blank_run days in
#           snow_core_months (a long mid-winter outage), or
#        b) has reported snow (>= snowgrnd_bridge_cm) on both sides
#      Otherwise the run becomes 0 (snow-free).
#   3. dropouts: a reported 0 whose nearest reported values on both sides
#      are >= snowgrnd_dropout_cm, each within snowgrnd_dropout_days, is a
#      sensor dropout and is set to missing
blank_snowgrnd_is_zero <- c(shanty_bay = FALSE, barrie_oro = TRUE)
snow_free_months       <- 5:9
snow_core_months       <- c(12, 1, 2, 3)
snowgrnd_max_blank_run <- 14     # core-winter days
snowgrnd_bridge_cm     <- 1
snowgrnd_dropout_cm    <- 5
snowgrnd_dropout_days  <- 2

# ECCC flags that make a daily precip value unsuitable for day-to-day
# comparison (A = accumulated, C = uncertain amount, F = accumulated and
# estimated, L = may or may not have occurred). These values are kept for
# monthly and seasonal totals.
precip_flags_exclude <- c("A", "C", "F", "L")

# Day-count thresholds
cold_day_tmin  <- -20   # degC, extreme cold day
hot_day_tmax   <- 30    # degC, hot day
snow_cover_cm  <- 1     # cm, day counts as snow covered
wet_day_mm     <- 1     # mm, wet day

# Season definitions. year_offset assigns December (and November for the
# extended cold season) to the following year, so "Winter 2024" is
# Dec 2023 to Feb 2024. NDJFMA spans the lake ice season.
season_def <- tribble(
  ~season,  ~month,               ~year_offset,
  "DJF",    c(12, 1, 2),          c(1, 0, 0),
  "MAM",    3:5,                  c(0, 0, 0),
  "JJA",    6:8,                  c(0, 0, 0),
  "SON",    9:11,                 c(0, 0, 0),
  "NDJFMA", c(11, 12, 1, 2, 3, 4), c(1, 1, 0, 0, 0, 0)
) |>
  unnest(c(month, year_offset))

season_labels <- c(
  DJF    = "Winter (DJF)",
  MAM    = "Spring (MAM)",
  JJA    = "Summer (JJA)",
  SON    = "Fall (SON)",
  NDJFMA = "Ice season (NDJFMA)"
)

# Season used for the winter severity index (NDJFMA matches ice duration;
# switch to "DJF" for a core-winter index)
wsi_season <- "NDJFMA"

# Years for the fingerprint figures (season year, so 2024 means the winter
# of 2023-24). Each gets its own fig08 file.
fingerprint_year  <- 2024
fingerprint_year2 <- 2025
fingerprint_year3 <- 2026
fingerprint_years <- c(fingerprint_year, fingerprint_year2, fingerprint_year3)

# Lake Simcoe ice phenology (DataStream long format)
ice_file <- here("data", "ice", "simcoe_ice_phenology.csv")

# Plot theme
theme_set(
  theme_bw(base_size = 14) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text       = element_text(face = "bold"),
          legend.position  = "bottom")
)


# 3. Import data ---------------------------------------------------------------

# Read every CSV in a station folder as character so flags and blanks are
# preserved, then stack the years.
read_eccc_folder <- function(folder) {
  files <- list.files(folder, pattern = "\\.csv$", full.names = TRUE)
  if (length(files) == 0) stop("No CSV files found in ", folder)
  
  files |>
    set_names(basename(files)) |>
    map(\(f) read_csv(f, col_types = cols(.default = col_character()),
                      show_col_types = FALSE, progress = FALSE)) |>
    list_rbind(names_to = "source_file")
}

raw <- stations$folder |>
  set_names(stations$station) |>
  map(read_eccc_folder)

# Import summary
import_summary <- imap(raw, \(df, st) tibble(
  station    = st,
  n_files    = n_distinct(df$source_file),
  n_rows     = nrow(df),
  first_date = min(as.Date(df$`Date/Time`), na.rm = TRUE),
  last_date  = max(as.Date(df$`Date/Time`), na.rm = TRUE)
)) |>
  list_rbind()

print(import_summary)


# 4. Clean data ----------------------------------------------------------------

# ECCC variables kept, with the stem janitor gives each column. Matching on
# the stem keeps the code robust to how the unit suffix is cleaned
# (e.g. max_temp_c).
eccc_vars <- tribble(
  ~var,        ~stem,
  "tmax",      "max_temp",
  "tmin",      "min_temp",
  "tmean",     "mean_temp",
  "rain",      "total_rain",
  "snow",      "total_snow",
  "precip",    "total_precip",
  "snow_grnd", "snow_on_grnd"
)

find_value_col <- function(nms, stem) {
  hit <- nms[str_starts(nms, stem) & !str_ends(nms, "flag")]
  if (length(hit) != 1) stop("Could not uniquely match column for: ", stem)
  hit
}

clean_station <- function(df, station_key) {
  
  df <- df |> clean_names()
  nms <- names(df)
  
  value_cols <- map_chr(eccc_vars$stem, \(s) find_value_col(nms, s))
  flag_cols  <- paste0(eccc_vars$stem, "_flag")
  
  out <- df |>
    transmute(
      station      = station_key,
      climate_id,
      date         = as.Date(date_time),
      data_quality = na_if(str_trim(data_quality), ""),
      !!!set_names(syms(value_cols), eccc_vars$var),
      !!!set_names(syms(flag_cols), paste0(eccc_vars$var, "_flag"))
    ) |>
    mutate(
      across(all_of(eccc_vars$var), parse_double),
      across(ends_with("_flag"), \(x) na_if(str_trim(x), ""))
    ) |>
    filter(!is.na(date))
  
  # Duplicate dates: keep the most complete row
  out <- out |>
    mutate(n_obs = rowSums(!is.na(pick(all_of(eccc_vars$var))))) |>
    arrange(date, desc(n_obs)) |>
    distinct(date, .keep_all = TRUE) |>
    select(-n_obs)
  
  n_dup <- nrow(df) - nrow(out)
  
  # Fill the full daily sequence so missing days are explicit
  out <- out |>
    complete(date = seq(min(date), max(date), by = "day"),
             fill = list(station = station_key))
  
  # QC checks, each counted for the log
  qc <- out |>
    mutate(
      qc_tmax_lt_tmin = !is.na(tmax) & !is.na(tmin) & tmax < tmin,
      qc_temp_range   = if_any(c(tmax, tmin, tmean),
                               \(x) !is.na(x) & (x < qc_temp_range[1] |
                                                   x > qc_temp_range[2])),
      qc_precip       = !is.na(precip) & (precip < 0 | precip > qc_precip_max),
      qc_rain         = !is.na(rain) & (rain < 0 | rain > qc_precip_max),
      qc_snow         = !is.na(snow) & (snow < 0 | snow > qc_snow_max),
      qc_snowgrnd     = !is.na(snow_grnd) &
        (snow_grnd < 0 | snow_grnd > qc_snowgrnd_max)
    )
  
  qc_log <- qc |>
    summarise(across(starts_with("qc_"), sum)) |>
    mutate(station = station_key, duplicate_rows = n_dup, .before = 1)
  
  out <- qc |>
    mutate(
      tmax      = if_else(qc_tmax_lt_tmin | qc_temp_range, NA, tmax),
      tmin      = if_else(qc_tmax_lt_tmin | qc_temp_range, NA, tmin),
      tmean     = if_else(qc_tmax_lt_tmin | qc_temp_range, NA, tmean),
      precip    = if_else(qc_precip, NA, precip),
      rain      = if_else(qc_rain, NA, rain),
      snow      = if_else(qc_snow, NA, snow),
      snow_grnd = if_else(qc_snowgrnd, NA, snow_grnd)
    ) |>
    select(-starts_with("qc_"))
  
  # Derive daily mean where ECCC left it blank
  out <- out |>
    mutate(
      tmean_derived = is.na(tmean) & !is.na(tmax) & !is.na(tmin),
      tmean         = if_else(tmean_derived, (tmax + tmin) / 2, tmean)
    )
  
  # Snow on ground at the automated station: resolve unflagged blanks and
  # remove dropouts (see section 2). snow_grnd_source records the outcome.
  out$snow_grnd_source <- if_else(is.na(out$snow_grnd), NA_character_,
                                  "reported")
  
  if (blank_snowgrnd_is_zero[[station_key]]) {
    mon   <- month(out$date)
    orig  <- out$snow_grnd
    blank <- is.na(orig) & is.na(out$snow_grnd_flag) &
      (!is.na(out$tmax) | !is.na(out$tmin))
    
    # Step 1: blanks in snow-free months are zero
    summer0 <- blank & mon %in% snow_free_months
    sg <- orig
    sg[summer0] <- 0
    
    # Step 2: remaining blanks, judged run by run. Runs are built over all
    # missing days (blank or not), so a single day without temperature data
    # cannot split one long outage into short ones.
    cand   <- blank & !summer0
    gap    <- is.na(sg)
    run_id <- cumsum(gap & !lag(gap, default = FALSE))
    nb <- tibble(obs = sg) |>
      mutate(prev = obs, nxt = obs) |>
      fill(prev, .direction = "down") |>
      fill(nxt, .direction = "up")
    
    runs <- tibble(i = which(gap), run = run_id[gap]) |>
      mutate(core = mon[i] %in% snow_core_months,
             prev = nb$prev[i], nxt = nb$nxt[i]) |>
      group_by(run) |>
      mutate(
        n_core  = sum(core),
        outage  = n_core > snowgrnd_max_blank_run |
          (coalesce(first(prev), 0) >= snowgrnd_bridge_cm &
             coalesce(last(nxt), 0)   >= snowgrnd_bridge_cm)
      ) |>
      ungroup() |>
      filter(cand[i])
    
    winter0 <- runs$i[!runs$outage]
    kept_na <- runs$i[runs$outage]
    sg[winter0] <- 0
    
    # Step 3: dropouts among reported zeros
    obs_i <- which(!is.na(orig))
    d_obs <- tibble(i = obs_i, date = out$date[obs_i], v = orig[obs_i]) |>
      mutate(
        prev_v = lag(v),  prev_gap = as.numeric(date - lag(date)),
        next_v = lead(v), next_gap = as.numeric(lead(date) - date),
        dropout = v == 0 &
          coalesce(prev_v, 0) >= snowgrnd_dropout_cm &
          coalesce(next_v, 0) >= snowgrnd_dropout_cm &
          coalesce(prev_gap, Inf) <= snowgrnd_dropout_days &
          coalesce(next_gap, Inf) <= snowgrnd_dropout_days
      )
    drop_i <- d_obs$i[d_obs$dropout]
    sg[drop_i] <- NA
    
    out$snow_grnd <- sg
    out$snow_grnd_source[summer0] <- "blank_to_zero_summer"
    out$snow_grnd_source[winter0] <- "blank_to_zero"
    out$snow_grnd_source[kept_na] <- "blank_kept_missing"
    out$snow_grnd_source[drop_i]  <- "dropout_removed"
    
    qc_log$snowgrnd_blank_set_zero     <- sum(summer0) + length(winter0)
    qc_log$snowgrnd_blank_kept_missing <- length(kept_na)
    qc_log$snowgrnd_dropout_removed    <- length(drop_i)
  } else {
    qc_log$snowgrnd_blank_set_zero     <- 0L
    qc_log$snowgrnd_blank_kept_missing <- 0L
    qc_log$snowgrnd_dropout_removed    <- 0L
  }
  
  # Convenience columns
  out <- out |>
    mutate(
      precip_compare_ok = !is.na(precip) &
        !(precip_flag %in% precip_flags_exclude),
      precip_trace      = precip_flag %in% "T",
      year              = year(date),
      month             = month(date),
      half_year         = if_else(month %in% c(11, 12, 1:4),
                                  "Cold season (Nov-Apr)",
                                  "Warm season (May-Oct)")
    )
  
  list(data = out, qc = qc_log)
}

cleaned <- imap(raw, clean_station)

clean   <- map(cleaned, "data")
qc_log  <- map(cleaned, "qc") |> list_rbind()

print(qc_log)
write_csv(qc_log, file.path(dir_tab, "01_qc_log.csv"))

iwalk(clean, \(df, st)
      write_csv(df, file.path(dir_dat, paste0(st, "_daily_clean.csv"))))

# Flag summary (how often each ECCC flag appears)
flag_summary <- clean |>
  list_rbind() |>
  select(station, ends_with("_flag")) |>
  pivot_longer(-station, names_to = "variable", values_to = "flag") |>
  filter(!is.na(flag)) |>
  count(station, variable, flag) |>
  mutate(variable = str_remove(variable, "_flag$"))

write_csv(flag_summary, file.path(dir_tab, "02_flag_summary.csv"))

# Completeness by station, year, and variable
coverage <- clean |>
  list_rbind() |>
  group_by(station, year) |>
  summarise(across(c(tmax, tmin, precip, snow, snow_grnd),
                   \(x) mean(!is.na(x))),
            .groups = "drop") |>
  pivot_longer(c(tmax, tmin, precip, snow, snow_grnd),
               names_to = "variable", values_to = "fraction") |>
  left_join(stations |> select(station, station_label), by = "station") |>
  mutate(station_label = factor(station_label, levels = stations$station_label))

fig_coverage <- coverage |>
  mutate(variable = fct_relevel(variable, "tmax", "tmin", "precip",
                                "snow", "snow_grnd")) |>
  ggplot(aes(year, fct_rev(variable), fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_viridis_c(limits = c(0, 1), labels = scales::percent,
                       name = "Days with data") +
  facet_wrap(~ station_label, ncol = 1) +
  labs(x = NULL, y = NULL, title = "Data coverage by year") +
  theme(legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig01_data_coverage.png"), fig_coverage,
       width = 9, height = 5, dpi = 300)

# Snow-depth conflicts: Barrie-Oro reads 0 while Shanty Bay has snow.
# Split by how the Barrie-Oro value arose, so any remaining false zeros
# can be traced to reported values or to the blank rule.
snow_conflicts <- inner_join(
  clean$shanty_bay |> select(date, sb = snow_grnd),
  clean$barrie_oro |> select(date, bo = snow_grnd, bo_source = snow_grnd_source),
  by = "date"
) |>
  filter(month(date) %in% c(10:12, 1:4), sb >= snowgrnd_dropout_cm, bo == 0) |>
  mutate(season_year = if_else(month(date) >= 10, year(date) + 1L,
                               year(date))) |>
  count(season_year, bo_source, name = "n_days") |>
  pivot_wider(names_from = bo_source, values_from = n_days, values_fill = 0)

print(snow_conflicts, n = Inf)
write_csv(snow_conflicts, file.path(dir_tab, "01b_snowgrnd_zero_conflicts.csv"))


# 5. Compare stations ----------------------------------------------------------

# 5.1 Pair overlapping days ----------------------------------------------------

compare_vars <- c("tmax", "tmin", "tmean", "precip", "snow_grnd")

var_meta <- tribble(
  ~variable,         ~label,                         ~units,
  "tmax",            "Daily max temperature",        "°C",
  "tmin",            "Daily min temperature",        "°C",
  "tmean",           "Mean temperature",             "°C",
  "precip",          "Total precipitation",          "mm",
  "snow_grnd",       "Snow on ground",               "cm",
  "rain",            "Rainfall",                     "mm",
  "snowfall",        "Snowfall",                     "cm",
  "fdd",             "Freezing degree days",         "°C d",
  "ice_days",        "Ice days (Tmax < 0)",          "days",
  "cold_days",       "Extreme cold days",            "days",
  "thaw_days",       "Thaw days (Tmax > 0)",         "days",
  "frost_days",      "Frost days (Tmin < 0)",        "days",
  "hot_days",        "Hot days",                     "days",
  "wet_days",        "Wet days",                     "days",
  "snow_cover_days", "Snow-cover days",              "days",
  "snow_depth_mean", "Mean snow depth",              "cm"
) |>
  mutate(label_units = paste0(label, " (", units, ")"))

paired <- inner_join(
  clean$shanty_bay |>
    select(date, month, half_year, all_of(compare_vars), precip_compare_ok),
  clean$barrie_oro |>
    select(date, all_of(compare_vars), precip_compare_ok),
  by = "date", suffix = c("_sb", "_bo")
) |>
  mutate(
    precip_sb = if_else(precip_compare_ok_sb, precip_sb, NA),
    precip_bo = if_else(precip_compare_ok_bo, precip_bo, NA)
  ) |>
  select(-starts_with("precip_compare_ok"))

message("Overlap: ", min(paired$date), " to ", max(paired$date),
        " (", nrow(paired), " days)")

# 5.2 Check the observing-day alignment ---------------------------------------
# Manual stations can record extremes on a morning-to-morning day, which
# shows up as a one-day offset against an automated station.

# lag_days = k pairs Shanty Bay on day t with Barrie-Oro on day t + k.
# paired holds consecutive overlapping days, so shifting rows shifts days.
shift_days <- function(x, k) if (k >= 0) lead(x, k) else lag(x, -k)

lag_check <- map(-1:1, \(k) tibble(
  lag_days = k,
  r_tmax   = cor(paired$tmax_sb, shift_days(paired$tmax_bo, k),
                 use = "complete.obs"),
  r_tmin   = cor(paired$tmin_sb, shift_days(paired$tmin_bo, k),
                 use = "complete.obs"),
  r_precip = cor(paired$precip_sb, shift_days(paired$precip_bo, k),
                 use = "complete.obs")
)) |>
  list_rbind()

print(lag_check)
write_csv(lag_check, file.path(dir_tab, "03_lag_check.csv"))

best_lag <- lag_check |> slice_max(r_tmax, n = 1) |> pull(lag_days)
if (best_lag != 0) {
  warning("Tmax agreement peaks at a ", best_lag, "-day lag. Consider ",
          "shifting Barrie-Oro before comparing.")
}

# 5.3 Agreement metrics --------------------------------------------------------

# x = Shanty Bay (reference), y = Barrie-Oro. Bias is Barrie-Oro minus
# Shanty Bay. Percent bias is reported for precipitation and snow only.
# CCC is Lin's concordance correlation coefficient (agreement with the
# 1:1 line, not just correlation).
agreement <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 3) return(tibble(n = n))
  if (sd(x) == 0 || sd(y) == 0) return(tibble(n = n))
  fit <- lm(y ~ x)
  r   <- cor(x, y)
  tibble(
    n         = n,
    mean_sb   = mean(x),
    mean_bo   = mean(y),
    bias      = mean(y - x),
    pbias     = 100 * sum(y - x) / sum(x),
    mae       = mean(abs(y - x)),
    rmse      = sqrt(mean((y - x)^2)),
    r         = r,
    r2        = r^2,
    slope     = unname(coef(fit)[2]),
    intercept = unname(coef(fit)[1]),
    ccc       = 2 * cov(x, y) / (var(x) + var(y) + (mean(x) - mean(y))^2)
  )
}

# Long format helper: one row per date (or period) and variable
to_long <- function(df, id_cols) {
  df |>
    pivot_longer(-all_of(id_cols),
                 names_to = c("variable", ".value"),
                 names_pattern = "(.*)_(sb|bo)$")
}

daily_long <- paired |>
  to_long(c("date", "month", "half_year")) |>
  filter(!is.na(sb), !is.na(bo))

# Monthly aggregation on paired days only, so both stations see the same
# days. Months need min_complete of their days with paired data.
monthly_long <- daily_long |>
  mutate(ym = floor_date(date, "month")) |>
  group_by(variable, ym, half_year) |>
  summarise(
    n_days = n(),
    sb     = if_else(first(variable) == "precip", sum(sb), mean(sb)),
    bo     = if_else(first(variable) == "precip", sum(bo), mean(bo)),
    .groups = "drop"
  ) |>
  filter(n_days >= min_complete * days_in_month(ym))

compare_by <- function(df, scale_label) {
  bind_rows(
    df |> mutate(period = "All year"),
    df |> mutate(period = half_year)
  ) |>
    # Snow on ground is not meaningful in the warm half-year
    filter(!(variable == "snow_grnd" & period == "Warm season (May-Oct)")) |>
    group_by(variable, period) |>
    summarise(agreement(sb, bo), .groups = "drop") |>
    mutate(scale = scale_label, .before = 1)
}

comparison <- bind_rows(
  compare_by(daily_long,   "Daily"),
  compare_by(monthly_long, "Monthly")
) |>
  mutate(pbias = if_else(variable %in% c("precip", "snow_grnd"), pbias, NA),
         variable = factor(variable, levels = compare_vars)) |>
  arrange(scale, variable, period) |>
  left_join(var_meta |> select(variable, label_units),
            by = join_by(variable == variable))

write_csv(comparison, file.path(dir_tab, "04_station_comparison_metrics.csv"))

# Print-ready table: all-year metrics, daily and monthly
comparison_print <- comparison |>
  filter(period == "All year") |>
  transmute(
    Scale       = scale,
    Variable    = label_units,
    n,
    `Mean SB`   = round(mean_sb, 2),
    `Mean BO`   = round(mean_bo, 2),
    `Bias (BO-SB)` = round(bias, 2),
    `PBIAS (%)` = round(pbias, 1),
    MAE         = round(mae, 2),
    RMSE        = round(rmse, 2),
    r           = round(r, 3),
    `R²`   = round(r2, 3),
    Slope       = round(slope, 2),
    CCC         = round(ccc, 3)
  )

print(comparison_print, n = Inf, width = Inf)

tbl_grob <- tableGrob(
  comparison_print |> mutate(across(everything(), \(x) replace_na(as.character(x), "-"))),
  rows  = NULL,
  theme = ttheme_minimal(base_size = 9,
                         core = list(bg_params = list(fill = c("grey97", "white"))),
                         colhead = list(fg_params = list(fontface = "bold")))
)

ggsave(file.path(dir_tab, "04_station_comparison_table.png"),
       arrangeGrob(tbl_grob,
                   top = "Barrie-Oro (BO) vs Shanty Bay (SB): agreement on overlapping days"),
       width = 13, height = 3.6, dpi = 300, bg = "white")

# 5.4 One-to-one plots ---------------------------------------------------------

plot_one_to_one <- function(long_df, metrics, title, point_alpha = 0.25) {
  
  lab_df <- metrics |>
    filter(period == "All year") |>
    transmute(
      variable,
      label = sprintf(
        "n = %s\nBias = %+.2f\nMAE = %.2f\nRMSE = %.2f\nr² = %.3f\nCCC = %.3f",
        scales::comma(n), bias, mae, rmse, r2, ccc)
    )
  
  # Equal x and y limits within each panel
  lims <- long_df |>
    group_by(variable) |>
    summarise(lo = min(c(sb, bo)), hi = max(c(sb, bo)), .groups = "drop") |>
    pivot_longer(c(lo, hi), values_to = "v")
  
  facet_labs <- set_names(var_meta$label_units, var_meta$variable)
  
  # Same panel order in every layer
  as_var <- \(d) mutate(d, variable = factor(as.character(variable),
                                             levels = compare_vars))
  long_df <- as_var(long_df); lab_df <- as_var(lab_df); lims <- as_var(lims)
  
  ggplot(long_df, aes(sb, bo)) +
    geom_blank(data = lims, aes(v, v)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey40") +
    geom_point(aes(colour = half_year), alpha = point_alpha, size = 0.8,
               shape = 16) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "black", linewidth = 0.6) +
    geom_label(data = lab_df, aes(x = -Inf, y = Inf, label = label),
               hjust = -0.05, vjust = 1.05, size = 2.7, label.size = 0,
               fill = alpha("white", 0.8), lineheight = 0.95,
               inherit.aes = FALSE) +
    facet_wrap(~ variable, scales = "free",
               labeller = as_labeller(facet_labs)) +
    scale_colour_manual(values = c("Cold season (Nov-Apr)" = "#2c7fb8",
                                   "Warm season (May-Oct)" = "#d95f0e"),
                        name = NULL) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5))) +
    coord_cartesian(clip = "off") +
    labs(x = "Shanty Bay", y = "Barrie-Oro", title = title,
         subtitle = "Dashed: 1:1 line. Solid: least-squares fit. Bias = Barrie-Oro minus Shanty Bay.")
}

metrics_daily   <- comparison |> filter(scale == "Daily")
metrics_monthly <- comparison |> filter(scale == "Monthly")

fig_1to1_daily <- plot_one_to_one(
  daily_long |> mutate(variable = factor(variable, levels = compare_vars)),
  metrics_daily, "Daily agreement between stations")

fig_1to1_monthly <- plot_one_to_one(
  monthly_long |> mutate(variable = factor(variable, levels = compare_vars)),
  metrics_monthly,
  "Monthly agreement between stations (means; precipitation as totals)",
  point_alpha = 0.7)

ggsave(file.path(dir_fig, "fig02_one_to_one_daily.png"), fig_1to1_daily,
       width = 11, height = 7.5, dpi = 300)
ggsave(file.path(dir_fig, "fig03_one_to_one_monthly.png"), fig_1to1_monthly,
       width = 11, height = 7.5, dpi = 300)


# 6. Build composite daily record ----------------------------------------------
# Shanty Bay is the reference. Its gaps are filled with Barrie-Oro values
# adjusted to the Shanty Bay scale with calendar-month transfer functions
# fitted on overlapping days:
#   temperature:     linear regression, SB = a + b * BO
#   precipitation:   ratio of totals, SB / BO
#   snow on ground:  ratio of means, SB / BO
# Rain and snowfall come from Shanty Bay only (Barrie-Oro does not report
# them), so they are never filled.

fit_transfer <- function(var, type) {
  d <- daily_long |> filter(variable == var)
  
  monthly_fit <- d |>
    group_by(month) |>
    summarise(
      n = n(),
      # Snow-depth ratios need days with snow, not just paired days
      n_use = if (type == "ratio_mean") sum(sb > 0 | bo > 0) else n(),
      a = if (type == "lm") coef(lm(sb ~ bo))[1] else 0,
      b = if (type == "lm") coef(lm(sb ~ bo))[2] else
        if (type == "ratio_sum") sum(sb) / sum(bo) else mean(sb) / mean(bo),
      .groups = "drop"
    ) |>
    mutate(b = if_else(is.finite(b) & b > 0 & n_use >= 30, b, NA))
  
  # Months with too little data (or no snow) fall back to the annual fit
  annual_b <- if (type == "lm") coef(lm(sb ~ bo, data = d))[2] else
    if (type == "ratio_sum") sum(d$sb) / sum(d$bo) else mean(d$sb) / mean(d$bo)
  annual_a <- if (type == "lm") coef(lm(sb ~ bo, data = d))[1] else 0
  
  monthly_fit |>
    right_join(tibble(month = 1:12), by = "month") |>
    mutate(fallback = is.na(b),
           a = if_else(fallback, unname(annual_a), a),
           b = if_else(fallback, unname(annual_b), b),
           variable = var, type = type) |>
    arrange(month)
}

transfer <- bind_rows(
  fit_transfer("tmax",      "lm"),
  fit_transfer("tmin",      "lm"),
  fit_transfer("precip",    "ratio_sum"),
  fit_transfer("snow_grnd", "ratio_mean")
)

# In-sample check: error of raw vs adjusted Barrie-Oro against Shanty Bay
transfer_check <- daily_long |>
  filter(variable %in% unique(transfer$variable)) |>
  left_join(transfer |> select(variable, month, a, b),
            by = c("variable", "month")) |>
  mutate(bo_adj = a + b * bo) |>
  group_by(variable) |>
  summarise(rmse_raw = sqrt(mean((bo - sb)^2)),
            rmse_adj = sqrt(mean((bo_adj - sb)^2)),
            bias_raw = mean(bo - sb),
            bias_adj = mean(bo_adj - sb),
            .groups = "drop")

print(transfer_check)
write_csv(transfer, file.path(dir_tab, "05_transfer_functions.csv"))
write_csv(transfer_check, file.path(dir_tab, "05_transfer_check.csv"))

adjust_bo <- function(bo_df, var) {
  tf <- transfer |> filter(variable == var) |> select(month, a, b)
  bo_df |>
    select(date, month, value = all_of(var)) |>
    left_join(tf, by = "month") |>
    transmute(date, "{var}_bo_adj" := pmax(
      a + b * value,
      if (var %in% c("precip", "snow_grnd")) 0 else -Inf))
}

bo_adj <- c("tmax", "tmin", "precip", "snow_grnd") |>
  map(\(v) adjust_bo(clean$barrie_oro, v)) |>
  reduce(full_join, by = "date")

composite <- clean$shanty_bay |>
  select(date, tmax, tmin, tmean, rain, snow, precip, snow_grnd) |>
  full_join(bo_adj, by = "date") |>
  complete(date = seq(min(date), max(date), by = "day")) |>
  mutate(
    src_temp      = case_when(!is.na(tmax) | !is.na(tmin) ~ "Shanty Bay",
                              !is.na(tmax_bo_adj) | !is.na(tmin_bo_adj) ~ "Barrie-Oro (adjusted)",
                              TRUE ~ "Missing"),
    src_precip    = case_when(!is.na(precip) ~ "Shanty Bay",
                              !is.na(precip_bo_adj) ~ "Barrie-Oro (adjusted)",
                              TRUE ~ "Missing"),
    src_snow_grnd = case_when(!is.na(snow_grnd) ~ "Shanty Bay",
                              !is.na(snow_grnd_bo_adj) ~ "Barrie-Oro (adjusted)",
                              TRUE ~ "Missing"),
    fill_temp     = is.na(tmax) & is.na(tmin),
    tmax          = if_else(fill_temp, tmax_bo_adj, tmax),
    tmin          = if_else(fill_temp, tmin_bo_adj, tmin),
    tmean         = coalesce(tmean, (tmax + tmin) / 2),
    precip        = coalesce(precip, precip_bo_adj),
    snow_grnd     = coalesce(snow_grnd, snow_grnd_bo_adj),
    snowfall      = snow
  ) |>
  select(date, tmax, tmin, tmean, rain, snowfall, precip, snow_grnd,
         starts_with("src_"))

write_csv(composite, file.path(dir_dat, "composite_daily.csv"))

# Source contribution by decade
source_summary <- composite |>
  mutate(decade = 10 * (year(date) %/% 10)) |>
  pivot_longer(starts_with("src_"), names_to = "variable",
               values_to = "source") |>
  count(variable, decade, source) |>
  group_by(variable, decade) |>
  mutate(pct = round(100 * n / sum(n), 1)) |>
  ungroup()

print(source_summary |> filter(source != "Shanty Bay"), n = 50)
write_csv(source_summary, file.path(dir_tab, "06_composite_sources.csv"))


# 7. Calculate seasonal metrics ------------------------------------------------

assign_seasons <- function(df) {
  df |>
    mutate(month = month(date), year = year(date)) |>
    inner_join(season_def, by = "month", relationship = "many-to-many") |>
    mutate(season_year = year + year_offset) |>
    select(-year_offset)
}

# Expected days per season, from a full calendar, so partial seasons at the
# start and end of the record fail the completeness rule.
yr_rng <- range(year(composite$date))
season_days <- tibble(date = seq(make_date(yr_rng[1] - 1, 1, 1),
                                 make_date(yr_rng[2] + 1, 12, 31), by = "day")) |>
  assign_seasons() |>
  count(season, season_year, name = "n_expected")

# Seasonal summaries. Totals and day counts are scaled to the full season
# length (mean x expected days) so seasons with a few missing days are not
# biased low; seasons below min_complete are set to NA.
calc_seasonal <- function(daily) {
  daily |>
    assign_seasons() |>
    group_by(season, season_year) |>
    summarise(
      n_temp     = sum(!is.na(tmean)),
      n_precip   = sum(!is.na(precip)),
      n_snowfall = sum(!is.na(snowfall)),
      n_snowgrnd = sum(!is.na(snow_grnd)),
      tmean_m          = mean(tmean, na.rm = TRUE),
      precip_m         = mean(precip, na.rm = TRUE),
      rain_m           = mean(rain, na.rm = TRUE),
      snowfall_m       = mean(snowfall, na.rm = TRUE),
      fdd_m            = mean(pmax(-tmean, 0), na.rm = TRUE),
      ice_m            = mean(tmax < 0, na.rm = TRUE),
      cold_m           = mean(tmin <= cold_day_tmin, na.rm = TRUE),
      thaw_m           = mean(tmax > 0, na.rm = TRUE),
      frost_m          = mean(tmin < 0, na.rm = TRUE),
      hot_m            = mean(tmax >= hot_day_tmax, na.rm = TRUE),
      wet_m            = mean(precip >= wet_day_mm, na.rm = TRUE),
      snow_cover_m     = mean(snow_grnd >= snow_cover_cm, na.rm = TRUE),
      snow_depth_mean  = mean(snow_grnd, na.rm = TRUE),
      .groups = "drop"
    ) |>
    left_join(season_days, by = c("season", "season_year")) |>
    mutate(
      ok_temp     = n_temp     / n_expected >= min_complete,
      ok_precip   = n_precip   / n_expected >= min_complete,
      ok_snowfall = n_snowfall / n_expected >= min_complete,
      ok_snowgrnd = n_snowgrnd / n_expected >= min_complete,
      tmean           = if_else(ok_temp, tmean_m, NA),
      fdd             = if_else(ok_temp, fdd_m * n_expected, NA),
      ice_days        = if_else(ok_temp, ice_m * n_expected, NA),
      cold_days       = if_else(ok_temp, cold_m * n_expected, NA),
      thaw_days       = if_else(ok_temp, thaw_m * n_expected, NA),
      frost_days      = if_else(ok_temp, frost_m * n_expected, NA),
      hot_days        = if_else(ok_temp, hot_m * n_expected, NA),
      precip          = if_else(ok_precip, precip_m * n_expected, NA),
      wet_days        = if_else(ok_precip, wet_m * n_expected, NA),
      rain            = if_else(ok_snowfall, rain_m * n_expected, NA),
      snowfall        = if_else(ok_snowfall, snowfall_m * n_expected, NA),
      snow_cover_days = if_else(ok_snowgrnd, snow_cover_m * n_expected, NA),
      snow_depth_mean = if_else(ok_snowgrnd, snow_depth_mean, NA)
    ) |>
    select(season, season_year, n_expected, starts_with("n_"),
           tmean, precip, rain, snowfall, fdd, ice_days, cold_days,
           thaw_days, frost_days, hot_days, wet_days, snow_cover_days,
           snow_depth_mean) |>
    mutate(across(where(is.double), \(x) if_else(is.nan(x), NA, x)))
}

seasonal <- calc_seasonal(composite)
write_csv(seasonal, file.path(dir_dat, "seasonal_metrics_composite.csv"))

# Variables that describe each season. Every season gets temperature and
# precipitation; the rest are season-specific.
season_vars <- tribble(
  ~season,  ~variable,
  "DJF",    c("tmean", "precip", "snowfall", "fdd", "ice_days", "cold_days",
              "thaw_days", "snow_cover_days", "snow_depth_mean"),
  "MAM",    c("tmean", "precip", "snowfall", "frost_days", "snow_cover_days"),
  "JJA",    c("tmean", "precip", "hot_days", "wet_days"),
  "SON",    c("tmean", "precip", "snowfall", "frost_days"),
  "NDJFMA", c("tmean", "precip", "snowfall", "fdd", "ice_days", "cold_days",
              "thaw_days", "snow_cover_days", "snow_depth_mean")
) |>
  unnest(variable)

# 7.1 Station agreement at the seasonal scale ----------------------------------
# Seasonal anomalies from each station on its own, standardized over their
# common years. Do both stations call the same seasons warm, wet, snowy?

seasonal_by_station <- imap(clean, \(df, st) df |>
                              transmute(date, tmax, tmin, tmean, rain, snowfall = snow, precip,
                                        snow_grnd) |>
                              calc_seasonal() |>
                              mutate(station = st)) |>
  list_rbind()

seasonal_agree <- seasonal_by_station |>
  filter(season %in% c("DJF", "MAM", "JJA", "SON")) |>
  select(station, season, season_year, tmean, precip, snow_cover_days) |>
  pivot_longer(c(tmean, precip, snow_cover_days), names_to = "variable") |>
  pivot_wider(names_from = station, values_from = value) |>
  filter(!is.na(shanty_bay), !is.na(barrie_oro)) |>
  group_by(season, variable) |>
  filter(n() >= 5) |>
  mutate(sb = as.numeric(scale(shanty_bay)),
         bo = as.numeric(scale(barrie_oro))) |>
  ungroup() |>
  filter(!(variable == "snow_cover_days" & season == "JJA"))

seasonal_agree_metrics <- seasonal_agree |>
  group_by(season, variable) |>
  summarise(n = n(),
            r_values  = cor(shanty_bay, barrie_oro),
            rho_rank  = cor(shanty_bay, barrie_oro, method = "spearman"),
            mae_z     = mean(abs(bo - sb)),
            rmse_z    = sqrt(mean((bo - sb)^2)),
            .groups = "drop")

print(seasonal_agree_metrics)
write_csv(seasonal_agree_metrics,
          file.path(dir_tab, "07_seasonal_anomaly_agreement.csv"))

fig_season_agree <- seasonal_agree |>
  left_join(seasonal_agree_metrics, by = c("season", "variable")) |>
  mutate(season = factor(season_labels[season], levels = season_labels),
         variable = factor(var_meta$label[match(variable, var_meta$variable)],
                           levels = var_meta$label)) |>
  ggplot(aes(sb, bo)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(colour = "#2c7fb8", size = 2) +
  geom_label(aes(x = -Inf, y = Inf,
                 label = sprintf("n = %d\nrho = %.2f\nRMSE = %.2f SD",
                                 n, rho_rank, rmse_z)),
             data = \(d) distinct(d, season, variable, n, rho_rank, rmse_z),
             hjust = -0.05, vjust = 1.05, size = 2.7, lineheight = 0.95,
             label.size = 0, fill = alpha("white", 0.8)) +
  facet_grid(variable ~ season) +
  coord_equal() +
  labs(x = "Shanty Bay anomaly (SD)", y = "Barrie-Oro anomaly (SD)",
       title = "Do the stations agree on seasonal anomalies?",
       subtitle = "Each point is one season, standardized at each station over the shared years")

ggsave(file.path(dir_fig, "fig04_seasonal_anomaly_agreement.png"),
       fig_season_agree, width = 10, height = 8, dpi = 300)


# 8. Standardize seasonal anomalies --------------------------------------------

# Word pairs used to describe the sign of each anomaly
direction_words <- tribble(
  ~variable,         ~word_pos,               ~word_neg,
  "tmean",           "warmer",                "colder",
  "precip",          "wetter",                "drier",
  "rain",            "more rain",             "less rain",
  "snowfall",        "more snow",             "less snow",
  "fdd",             "more freezing",         "less freezing",
  "ice_days",        "more ice days",         "fewer ice days",
  "cold_days",       "more extreme cold",     "less extreme cold",
  "thaw_days",       "more thaws",            "fewer thaws",
  "frost_days",      "more frost",            "less frost",
  "hot_days",        "more hot days",         "fewer hot days",
  "wet_days",        "more wet days",         "fewer wet days",
  "snow_cover_days", "longer snow cover",     "shorter snow cover",
  "snow_depth_mean", "deeper snowpack",       "shallower snowpack"
)

anomalies <- seasonal |>
  pivot_longer(tmean:snow_depth_mean, names_to = "variable") |>
  semi_join(season_vars, by = c("season", "variable")) |>
  group_by(season, variable) |>
  mutate(
    n_base    = sum(season_year %in% base_years & !is.na(value)),
    use_all   = n_base < min_base_n,
    ref       = if (first(use_all)) TRUE else season_year %in% base_years,
    base_mean = mean(value[ref], na.rm = TRUE),
    base_sd   = sd(value[ref], na.rm = TRUE),
    z         = if_else(base_sd > 0, (value - base_mean) / base_sd, NA),
    pctile    = 100 * percent_rank(value)
  ) |>
  ungroup() |>
  select(-ref) |>
  left_join(direction_words, by = "variable") |>
  left_join(var_meta |> select(variable, label, units), by = "variable") |>
  mutate(
    class = cut(z, c(-Inf, -1.5, -0.5, 0.5, 1.5, Inf),
                labels = c("well below normal", "below normal", "near normal",
                           "above normal", "well above normal")),
    phrase = case_when(
      is.na(z)       ~ NA_character_,
      abs(z) < 0.5   ~ sprintf("%s %+.1f SD (near normal)", label, z),
      z > 0          ~ sprintf("%s %+.1f SD (%s)", label, z, word_pos),
      TRUE           ~ sprintf("%s %+.1f SD (%s)", label, z, word_neg)
    )
  )

if (any(anomalies$use_all)) {
  message("Some season-variable pairs had < ", min_base_n,
          " baseline years and were standardized over all years.")
}

write_csv(anomalies |> select(-word_pos, -word_neg),
          file.path(dir_tab, "08_seasonal_anomalies.csv"))

# One-line description of every season, e.g.
# "Winter (DJF) 2024: Mean temperature +1.0 SD (warmer); ..."
season_descriptions <- anomalies |>
  filter(variable %in% c("tmean", "precip", "snowfall")) |>
  arrange(season, season_year,
          match(variable, c("tmean", "precip", "snowfall"))) |>
  group_by(season, season_year) |>
  summarise(description = paste(na.omit(phrase), collapse = "; "),
            .groups = "drop") |>
  filter(description != "") |>
  arrange(season_year, match(season, names(season_labels))) |>
  mutate(description = paste0(season_labels[season], " ", season_year, ": ",
                              description))

write_csv(season_descriptions, file.path(dir_tab, "09_season_descriptions.csv"))

season_descriptions |>
  filter(season_year %in% fingerprint_years) |>
  pull(description) |>
  walk(\(x) cat(x, "\n"))


# 9. Build winter severity index -----------------------------------------------
# Positive = more severe. Three versions are built from the same z-scores:
#   full:     FDD, ice days, fewer thaws, snowfall, snow cover
#   fdd:      FDD as the single temperature term, plus snowfall and snow cover
#   fdd_snow: FDD and snowfall only. Drops snow cover, which has the
#             shortest record, so the index covers more winters.
# Each version also has a temperature-only companion (_temp).
# The components are kept so they can enter the ice models individually.
# Snow insulates ice, so snowfall may act against ice growth even though it
# counts toward "severity" here.

wsi_specs <- list(
  full = list(
    label      = "Full index (FDD, ice days, thaws, snowfall, snow cover)",
    short      = "Full",
    components = c("fdd", "ice_days", "thaw_days", "snowfall",
                   "snow_cover_days"),
    temp_vars  = c("fdd", "ice_days", "thaw_days"),
    min_comp   = 4     # components required for a valid winter
  ),
  fdd = list(
    label      = "FDD index (FDD, snowfall, snow cover)",
    short      = "FDD + snow cover",
    components = c("fdd", "snowfall", "snow_cover_days"),
    temp_vars  = c("fdd"),
    min_comp   = 3
  ),
  fdd_snow = list(
    label      = "FDD-snowfall index (FDD, snowfall)",
    short      = "FDD + snowfall",
    components = c("fdd", "snowfall"),
    temp_vars  = c("fdd"),
    min_comp   = 2
  )
)

# Sign so that positive = more severe (fewer thaws counts as more severe)
comp_signs <- c(fdd = 1, ice_days = 1, thaw_days = -1,
                snowfall = 1, snow_cover_days = 1)

idx_cols   <- paste0("wsi_", names(wsi_specs))
idx_labels <- set_names(map_chr(wsi_specs, "short"), idx_cols)

# Signed component z-scores, one row per winter
wsi_z <- anomalies |>
  filter(season == wsi_season, variable %in% names(comp_signs)) |>
  mutate(z_signed = z * comp_signs[variable]) |>
  select(season_year, variable, value, z_signed) |>
  pivot_wider(names_from = variable, values_from = c(value, z_signed))

# Build one index version from the shared z-scores
build_wsi <- function(spec, name) {
  zc <- as.matrix(wsi_z[paste0("z_signed_", spec$components)])
  zt <- as.matrix(wsi_z[paste0("z_signed_", spec$temp_vars)])
  n_comp <- rowSums(!is.na(zc))
  
  tibble(
    season_year = wsi_z$season_year,
    "wsi_{name}"      := if_else(n_comp >= spec$min_comp,
                                 rowMeans(zc, na.rm = TRUE), NA),
    "wsi_{name}_temp" := rowMeans(zt)
  )
}

wsi_classify <- function(x) {
  cut(x, c(-Inf, -1, -0.5, 0.5, 1, Inf),
      labels = c("Very mild", "Mild", "Typical", "Harsh", "Severe"))
}

wsi <- imap(wsi_specs, build_wsi) |>
  reduce(left_join, by = "season_year") |>
  left_join(wsi_z, by = "season_year") |>
  mutate(
    across(all_of(idx_cols), wsi_classify, .names = "{.col}_class"),
    across(all_of(idx_cols), \(x) min_rank(desc(x)), .names = "{.col}_rank")
  ) |>
  relocate(season_year, starts_with("wsi_")) |>
  arrange(season_year)

write_csv(wsi, file.path(dir_tab, "10_winter_severity_index.csv"))

# 9.1 Record length of each version and of each component ----------------------

wsi_coverage <- bind_rows(
  map(idx_cols, \(v) tibble(series = v, type = "index",
                            yrs = list(wsi$season_year[!is.na(wsi[[v]])]))),
  map(names(comp_signs), \(v) tibble(
    series = v, type = "component",
    yrs = list(wsi$season_year[!is.na(wsi[[paste0("z_signed_", v)]])])))
) |>
  mutate(n_winters  = map_int(yrs, length),
         first_year = map_dbl(yrs, \(y) if (length(y)) min(y) else NA),
         last_year  = map_dbl(yrs, \(y) if (length(y)) max(y) else NA),
         pct_of_max = round(100 * n_winters / max(n_winters), 1)) |>
  select(-yrs)

print(wsi_coverage)
write_csv(wsi_coverage, file.path(dir_tab, "12a_wsi_coverage.csv"))

# Do the components move together? (justifies averaging them)
wsi |>
  select(starts_with("z_signed_")) |>
  rename_with(\(x) str_remove(x, "z_signed_")) |>
  cor(use = "pairwise.complete.obs") |>
  round(2) |>
  print()

# 9.2 Compare the versions pairwise on their shared winters --------------------

wsi_pairs <- combn(idx_cols, 2, simplify = FALSE)

compare_pair <- function(pair) {
  a <- pair[1]; b <- pair[2]
  d <- wsi |> filter(!is.na(.data[[a]]), !is.na(.data[[b]]))
  xa <- d[[a]]; xb <- d[[b]]
  top    <- \(x, k = 5) d$season_year[order(-x)][1:min(k, nrow(d))]
  bottom <- \(x, k = 5) d$season_year[order(x)][1:min(k, nrow(d))]
  tibble(
    version_a      = a,
    version_b      = b,
    n_shared       = nrow(d),
    r              = cor(xa, xb),
    rho_rank       = cor(xa, xb, method = "spearman"),
    mean_abs_diff  = mean(abs(xa - xb)),
    max_abs_diff   = max(abs(xa - xb)),
    same_class_pct = 100 * mean(wsi_classify(xa) == wsi_classify(xb)),
    top5_shared    = length(intersect(top(xa), top(xb))),
    bottom5_shared = length(intersect(bottom(xa), bottom(xb)))
  )
}

wsi_compare <- map(wsi_pairs, compare_pair) |> list_rbind()

print(wsi_compare, width = Inf)
write_csv(wsi_compare, file.path(dir_tab, "12b_wsi_version_comparison.csv"))

# Winters where FDD + snow cover and FDD + snowfall disagree most
wsi |>
  filter(!is.na(wsi_fdd), !is.na(wsi_fdd_snow)) |>
  mutate(diff = wsi_fdd_snow - wsi_fdd) |>
  slice_max(abs(diff), n = 5) |>
  select(season_year, wsi_fdd, wsi_fdd_snow, diff,
         z_signed_snow_cover_days) |>
  print()

# 9.3 Trends -------------------------------------------------------------------
# Each series is fitted on its own available winters and again on the
# winters common to every version. If the two slopes match, the winters
# gained by dropping snow cover do not change the trend.

common_years <- wsi |>
  filter(if_all(all_of(idx_cols), \(x) !is.na(x))) |>
  pull(season_year)

fit_trend <- function(v, yrs, label) {
  d <- wsi |> filter(season_year %in% yrs, !is.na(.data[[v]]))
  fit <- lm(reformulate("season_year", v), data = d)
  tibble(index = v, years_used = label,
         slope_per_decade = 10 * coef(fit)[2],
         p_value = summary(fit)$coefficients[2, 4],
         n = nobs(fit),
         first_year = min(d$season_year), last_year = max(d$season_year))
}

# Temperature-only companions that are identical (e.g. FDD alone in both
# FDD versions) are fitted once
temp_cols  <- paste0(idx_cols, "_temp")[!duplicated(map(wsi_specs, "temp_vars"))]
trend_vars <- c(idx_cols, temp_cols)

wsi_trend <- bind_rows(
  map(trend_vars, \(v) fit_trend(v, wsi$season_year, "own record")),
  map(trend_vars, \(v) fit_trend(v, common_years, "common winters"))
) |>
  arrange(index, years_used)

print(wsi_trend, n = Inf)
write_csv(wsi_trend, file.path(dir_tab, "11_wsi_trend.csv"))

# Most and least severe winters under each version
walk(idx_cols, \(v) {
  cat("\n", v, ": five most and five least severe winters\n", sep = "")
  wsi |>
    filter(!is.na(.data[[v]])) |>
    arrange(desc(.data[[v]])) |>
    select(season_year, all_of(c(v, paste0(v, "_class")))) |>
    slice(c(1:5, (n() - 4):n())) |>
    print()
})


# 10. Plot seasonal severity ---------------------------------------------------

z_fill <- scale_fill_distiller(palette = "RdBu", direction = -1,
                               limits = c(-2.5, 2.5), oob = scales::squish,
                               name = "Anomaly (SD from 1991-2020 normal)")

# 10.1 Anomaly stripes ---------------------------------------------------------
# Every season and variable as a row of colour, one tile per year.

stripe_df <- anomalies |>
  filter(season %in% c("DJF", "MAM", "JJA", "SON")) |>
  mutate(season = factor(season_labels[season], levels = season_labels),
         label  = factor(label, levels = rev(var_meta$label)))

fig_stripes <- ggplot(stripe_df, aes(season_year, label, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  z_fill +
  facet_grid(season ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(expand = c(0, 0), breaks = seq(1970, 2030, 10)) +
  labs(x = NULL, y = NULL,
       title = "Seasonal climate anomalies near Lake Simcoe",
       subtitle = "Red: above normal. Blue: below normal. Grey: incomplete season.") +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1),
        panel.grid = element_blank(),
        legend.key.width = unit(2, "cm"))

ggsave(file.path(dir_fig, "fig05_seasonal_anomaly_stripes.png"), fig_stripes,
       width = 11, height = 8, dpi = 300)

# 10.2 Winter phase space ------------------------------------------------------
# Temperature anomaly vs snowfall anomaly for each winter, with the decadal
# mean path showing how the typical winter has drifted.

phase_df <- anomalies |>
  filter(season == wsi_season, variable %in% c("tmean", "snowfall")) |>
  select(season_year, variable, z) |>
  pivot_wider(names_from = variable, values_from = z) |>
  filter(!is.na(tmean), !is.na(snowfall)) |>
  left_join(wsi |> select(season_year, wsi = wsi_full), by = "season_year")

decadal_path <- phase_df |>
  mutate(decade = 10 * (season_year %/% 10)) |>
  group_by(decade) |>
  summarise(tmean = mean(tmean), snowfall = mean(snowfall), n = n(),
            .groups = "drop") |>
  filter(n >= 5)

label_years <- phase_df |>
  filter(season_year %in% c(
    slice_max(phase_df, wsi, n = 3)$season_year,
    slice_min(phase_df, wsi, n = 3)$season_year,
    tail(sort(phase_df$season_year), 3),
    fingerprint_years))

ax_lim <- max(abs(c(phase_df$tmean, phase_df$snowfall)), 2.5) * 1.05

quad_labs <- tibble(
  x = c(-ax_lim, ax_lim, -ax_lim, ax_lim),
  y = c(ax_lim, ax_lim, -ax_lim, -ax_lim),
  hjust = c(0, 1, 0, 1), vjust = c(1, 1, 0, 0),
  label = c("Cold and snowy", "Warm and snowy",
            "Cold and low snow", "Warm and low snow")
)

fig_phase <- ggplot(phase_df, aes(tmean, snowfall)) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -1, ymax = 1,
           fill = "grey90", alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_text(data = quad_labs,
            aes(x, y, label = label, hjust = hjust, vjust = vjust),
            colour = "grey45", fontface = "italic", size = 3.5) +
  geom_point(aes(fill = season_year), shape = 21, size = 3,
             colour = "grey20", stroke = 0.3) +
  geom_path(data = decadal_path, colour = "black", linewidth = 0.8,
            arrow = arrow(length = unit(0.25, "cm"), type = "closed")) +
  geom_point(data = decadal_path, shape = 22, size = 2.5, fill = "white") +
  geom_label_repel(data = decadal_path, aes(label = paste0(decade, "s")),
                   size = 3, fontface = "bold", label.size = 0,
                   fill = alpha("white", 0.8), min.segment.length = 0,
                   seed = 4) +
  geom_text_repel(data = label_years, aes(label = season_year), size = 3,
                  min.segment.length = 0, seed = 1, box.padding = 0.4) +
  scale_fill_viridis_c(option = "magma", name = "Winter (season year)") +
  coord_equal(xlim = c(-ax_lim, ax_lim), ylim = c(-ax_lim, ax_lim)) +
  labs(x = "Temperature anomaly (SD)", y = "Snowfall anomaly (SD)",
       title = paste0("Winter character, ", season_labels[wsi_season]),
       subtitle = paste("Grey box: within 1 SD of normal. Black path: decadal mean winter.",
                        "Labelled: three most and least severe (full index), recent winters,",
                        "fingerprint years.", sep = "\n")) +
  theme(legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig06_winter_phase_space.png"), fig_phase,
       width = 8, height = 8.5, dpi = 300)

# 10.3 Winter severity index time series with component stripes ---------------
# One figure per index version: fig07_wsi_<version>.png

comp_labels <- c(fdd             = "Freezing degree days",
                 ice_days        = "Ice days (Tmax < 0)",
                 thaw_days       = "Fewer thaws",
                 snowfall        = "Snowfall",
                 snow_cover_days = "Snow-cover days")

plot_wsi <- function(name) {
  
  spec  <- wsi_specs[[name]]
  v     <- paste0("wsi_", name)
  vtemp <- paste0(v, "_temp")
  x_rng <- range(wsi$season_year) + c(-0.5, 0.5)
  
  d <- wsi |>
    transmute(season_year, idx = .data[[v]], idx_temp = .data[[vtemp]])
  
  n_valid <- sum(!is.na(d$idx))
  
  comp_long <- wsi |>
    select(season_year, paste0("z_signed_", spec$components)) |>
    pivot_longer(-season_year, names_to = "variable", values_to = "z",
                 names_prefix = "z_signed_") |>
    mutate(label = factor(comp_labels[variable],
                          levels = rev(comp_labels[spec$components])))
  
  temp_note <- if (length(spec$temp_vars) == 1) {
    "x: FDD alone."
  } else {
    "x: temperature terms only."
  }
  
  p_idx <- ggplot(d |> filter(!is.na(idx)), aes(season_year, idx)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.5, ymax = 0.5,
             fill = "grey92") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_col(aes(fill = idx), width = 0.85) +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.4, se = FALSE,
                colour = "black", linewidth = 0.8) +
    geom_point(data = d, aes(y = idx_temp), shape = 4, size = 1.4,
               colour = "grey20", na.rm = TRUE) +
    geom_text_repel(data = \(x) bind_rows(slice_max(x, idx, n = 3),
                                          slice_min(x, idx, n = 3)),
                    aes(label = season_year), size = 3, seed = 2,
                    min.segment.length = 0) +
    scale_fill_distiller(palette = "RdBu", direction = 1,
                         limits = c(-2, 2), oob = scales::squish,
                         guide = "none") +
    scale_x_continuous(limits = x_rng, expand = c(0, 0),
                       breaks = seq(1970, 2030, 10)) +
    labs(x = NULL, y = "Winter severity index (SD)",
         title = paste0("Winter severity, ", season_labels[wsi_season],
                        ": ", spec$label),
         subtitle = paste0("Bars: index (positive = more severe), ",
                           n_valid, " winters. ", temp_note,
                           " Line: LOESS."))
  
  p_comp <- ggplot(comp_long, aes(season_year, label, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_distiller(palette = "RdBu", direction = 1,
                         limits = c(-2.5, 2.5), oob = scales::squish,
                         name = "Component (SD, positive = more severe)") +
    scale_x_continuous(limits = x_rng, expand = c(0, 0),
                       breaks = seq(1970, 2030, 10)) +
    labs(x = "Winter (season year)", y = NULL) +
    theme(panel.grid = element_blank(),
          legend.key.width = unit(1.5, "cm"))
  
  p_idx / p_comp +
    plot_layout(heights = c(2.2, 0.25 + 0.2 * length(spec$components)))
}

iwalk(wsi_specs, \(spec, name) ggsave(
  file.path(dir_fig, paste0("fig07_wsi_", name, ".png")), plot_wsi(name),
  width = 11, height = 6 + 0.3 * length(spec$components), dpi = 300))

# 10.4 Compare the index versions ----------------------------------------------
# Top: each pair of versions on a one-to-one plot, on their shared winters.
# Bottom: all versions through time, with gaps where a version is missing.

pair_df <- map(wsi_pairs, \(p) wsi |>
                 transmute(season_year,
                           pair = paste(idx_labels[p[2]], "vs", idx_labels[p[1]]),
                           x = .data[[p[1]]], y = .data[[p[2]]],
                           x_lab = idx_labels[p[1]], y_lab = idx_labels[p[2]]) |>
                 filter(!is.na(x), !is.na(y))) |>
  list_rbind() |>
  mutate(pair = fct_inorder(pair))

pair_lab <- wsi_compare |>
  transmute(
    pair = factor(paste(idx_labels[version_b], "vs", idx_labels[version_a]),
                  levels = levels(pair_df$pair)),
    label = sprintf("n = %d\nr = %.2f\nrho = %.2f\nSame class: %.0f%%\nTop 5 shared: %d\nBottom 5 shared: %d",
                    n_shared, r, rho_rank, same_class_pct, top5_shared,
                    bottom5_shared))

pair_lim <- max(abs(c(pair_df$x, pair_df$y))) * 1.05

p_pairs <- ggplot(pair_df, aes(x, y)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(aes(fill = season_year), shape = 21, size = 2.2,
             colour = "grey20", stroke = 0.3) +
  geom_text_repel(data = \(d) d |> group_by(pair) |>
                    slice_max(abs(y - x), n = 3) |> ungroup(),
                  aes(label = season_year), size = 2.8, seed = 5,
                  min.segment.length = 0) +
  geom_label(data = pair_lab, aes(x = -pair_lim, y = pair_lim, label = label),
             hjust = 0, vjust = 1, size = 2.6, label.size = 0,
             fill = alpha("white", 0.85), lineheight = 0.95,
             inherit.aes = FALSE) +
  scale_fill_viridis_c(option = "magma", name = "Winter") +
  facet_wrap(~ pair) +
  coord_equal(xlim = c(-pair_lim, pair_lim), ylim = c(-pair_lim, pair_lim)) +
  labs(x = "Version named second (SD)", y = "Version named first (SD)",
       subtitle = "Shared winters only. Labelled: three largest differences per pair.") +
  theme(legend.key.width = unit(1.2, "cm"))

p_ts <- wsi |>
  select(season_year, all_of(idx_cols)) |>
  complete(season_year = full_seq(season_year, 1)) |>
  pivot_longer(-season_year, names_to = "version", values_to = "idx") |>
  mutate(version = factor(idx_labels[version], levels = idx_labels)) |>
  ggplot(aes(season_year, idx, colour = version)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.5, ymax = 0.5,
           fill = "grey92") +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(linewidth = 0.6, na.rm = TRUE) +   # breaks at missing winters
  geom_point(size = 1.3, na.rm = TRUE) +
  scale_colour_manual(values = set_names(c("#2c7fb8", "#d95f0e", "#1b9e77"),
                                         idx_labels),
                      name = NULL) +
  labs(x = "Winter (season year)", y = "Winter severity index (SD)",
       subtitle = "All versions through time")

fig_cmp <- p_pairs / p_ts +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(title = paste0("Winter severity index versions, ",
                                 season_labels[wsi_season]))

ggsave(file.path(dir_fig, "fig07_wsi_version_comparison.png"), fig_cmp,
       width = 12, height = 10, dpi = 300)

# 10.5 Seasonal fingerprints ---------------------------------------------------
# All anomalies for one season year, e.g. "Winter 2024 was 1 SD warmer
# and had 2 SD less snow". One figure per year in fingerprint_years.

plot_fingerprint <- function(yr) {
  
  d <- anomalies |>
    filter(season_year == yr, !is.na(z)) |>
    mutate(season = factor(season_labels[season], levels = season_labels),
           word   = case_when(abs(z) < 0.5 ~ "near normal",
                              z > 0 ~ word_pos, TRUE ~ word_neg),
           # Fixed variable order (as in var_meta) so years compare directly
           label  = factor(label, levels = rev(var_meta$label)))
  
  if (nrow(d) == 0) stop("No complete seasons for ", yr)
  
  # Index values for the subtitle, when the winter has them
  w <- wsi |> filter(season_year == yr)
  idx_note <- if (nrow(w) == 1) {
    parts <- map_chr(idx_cols, \(v) {
      if (is.na(w[[v]])) {
        paste0(idx_labels[v], " n/a")
      } else {
        sprintf("%s %+.2f (%s)", idx_labels[v], w[[v]],
                w[[paste0(v, "_class")]])
      }
    })
    paste("Winter severity (SD):", paste(parts, collapse = "; "))
  } else {
    "Winter severity index not available for this year."
  }
  
  # Room for the text labels beyond the largest anomaly; ticks on whole SDs
  z_max <- max(3, ceiling(max(abs(d$z))))
  x_lim <- z_max + 2.5
  
  ggplot(d, aes(z, label)) +
    annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf,
             fill = "grey92") +
    geom_vline(xintercept = 0, colour = "grey50") +
    geom_segment(aes(x = 0, xend = z, yend = label, colour = z),
                 linewidth = 1.2) +
    geom_point(aes(colour = z), size = 3.5) +
    geom_text(aes(label = sprintf("%+.1f SD, %s", z, word),
                  hjust = if_else(z >= 0, -0.15, 1.15)),
              size = 3) +
    scale_colour_distiller(palette = "RdBu", direction = -1,
                           limits = c(-2.5, 2.5), oob = scales::squish,
                           guide = "none") +
    scale_x_continuous(limits = c(-x_lim, x_lim),
                       breaks = seq(-z_max, z_max, by = 1)) +
    facet_wrap(~ season, scales = "free_y", ncol = 1) +
    labs(x = "Anomaly (SD from 1991-2020 normal)", y = NULL,
         title = paste("Seasonal fingerprint, season year", yr),
         subtitle = paste0("Grey band: within 1 SD of normal. ",
                           "Winter includes the preceding December.\n",
                           str_wrap(idx_note, width = 80)))
}

years_with_data <- unique(anomalies$season_year[!is.na(anomalies$z)])
fp_years <- intersect(fingerprint_years, years_with_data)

if (length(setdiff(fingerprint_years, fp_years)) > 0) {
  message("No complete seasons for: ",
          paste(setdiff(fingerprint_years, fp_years), collapse = ", "),
          ". Skipped.")
}

walk(fp_years, \(yr) ggsave(
  file.path(dir_fig, paste0("fig08_fingerprint_", yr, ".png")),
  plot_fingerprint(yr), width = 8, height = 10, dpi = 300))

# 10.6 Temperature-precipitation phase space for every season ------------------

tp_df <- anomalies |>
  filter(season %in% c("DJF", "MAM", "JJA", "SON"),
         variable %in% c("tmean", "precip")) |>
  select(season, season_year, variable, z) |>
  pivot_wider(names_from = variable, values_from = z) |>
  filter(!is.na(tmean), !is.na(precip)) |>
  mutate(season = factor(season_labels[season], levels = season_labels))

fig_tp <- ggplot(tp_df, aes(tmean, precip)) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -1, ymax = 1,
           fill = "grey90", alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(aes(fill = season_year), shape = 21, size = 2.4,
             colour = "grey20", stroke = 0.3) +
  geom_text_repel(data = \(d) filter(d, season_year %in% fp_years),
                  aes(label = season_year), size = 3, fontface = "bold",
                  min.segment.length = 0, seed = 3) +
  scale_fill_viridis_c(option = "magma", name = "Season year") +
  facet_wrap(~ season) +
  coord_equal() +
  labs(x = "Temperature anomaly (SD)", y = "Precipitation anomaly (SD)",
       title = "Seasonal temperature and precipitation anomalies",
       subtitle = paste("Grey box: within 1 SD of normal. Labelled:",
                        paste(fp_years, collapse = ", "))) +
  theme(legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig09_seasonal_phase_space.png"), fig_tp,
       width = 9, height = 9, dpi = 300)


# 11. Model ice phenology against winter severity ------------------------------
# Lake Simcoe (Kempenfelt Bay) ice record from DataStream: ice-on (100%
# cover), ice-off (100% loss) and ice duration, 1853 onward. Each ice season
# is labelled by the year of ice-off, which matches season_year.
# All predictors are z-scores (1991-2020 normal), so model coefficients read
# as days of change per 1 SD of the predictor.

# 11.1 Import and tidy the ice record ------------------------------------------

ice_long <- read_csv(ice_file, show_col_types = FALSE) |>
  clean_names() |>
  transmute(
    variable = case_when(
      characteristic_name == "Day, ice on"        ~ "ice_on",
      characteristic_name == "Day, ice off"       ~ "ice_off",
      characteristic_name == "Ice cover duration" ~ "duration"
    ),
    date  = as.Date(activity_start_date),
    value = result_value
  ) |>
  filter(!is.na(variable)) |>
  mutate(season_year = if_else(month(date) >= 7, year(date) + 1L, year(date)))

ice <- ice_long |>
  pivot_wider(id_cols = season_year, names_from = variable,
              values_from = c(date, value)) |>
  transmute(
    season_year,
    ice_on_date  = date_ice_on,
    ice_off_date = date_ice_off,
    ice_duration = value_duration,
    ice_on       = as.numeric(ice_on_date - make_date(season_year - 1L, 10, 1)),
    ice_off      = yday(ice_off_date)
  ) |>
  arrange(season_year)

# Check: duration should equal ice-off minus ice-on
ice_check <- ice |>
  filter(!is.na(ice_on_date), !is.na(ice_off_date), !is.na(ice_duration)) |>
  summarise(n = n(),
            n_mismatch = sum(as.numeric(ice_off_date - ice_on_date) != ice_duration))
print(ice_check)

write_csv(ice, file.path(dir_dat, "ice_phenology_tidy.csv"))

# 11.2 Join ice and winter severity --------------------------------------------

ice_met <- ice |>
  inner_join(
    wsi |>
      select(season_year, wsi_full, wsi_fdd, wsi_fdd_snow,
             fdd = value_fdd, snowfall = value_snowfall,
             snow_cover_days = value_snow_cover_days,
             z_fdd = z_signed_fdd, z_snowfall = z_signed_snowfall,
             z_snow_cover = z_signed_snow_cover_days),
    by = "season_year"
  ) |>
  filter(!is.na(z_fdd), !is.na(z_snowfall)) |>
  mutate(yr = (season_year - 2000) / 10)   # decades from 2000

message("Ice-met overlap: ", nrow(ice_met), " winters, ",
        min(ice_met$season_year), " to ", max(ice_met$season_year))

# 11.3 Fit models --------------------------------------------------------------
# Two sets, each fitted on its own common winters so AIC is comparable:
#   full:       1974 onward (FDD and snowfall)
#   snow_cover: 1992 onward (adds snow-cover days)
# The "+ year" model asks whether FDD and snowfall explain the long-term
# change in ice: if the year term shrinks toward zero, they do.
# Residual checks in table 13:
#   resid_ac1  lag-1 autocorrelation of residuals in year order
#   dw         Durbin-Watson statistic, about 2 * (1 - resid_ac1); 2 = none
#   shapiro_p  Shapiro-Wilk test; p < 0.05 = residuals depart from normal
#   bp_p       Breusch-Pagan test; p < 0.05 = residual variance not constant

ice_responses <- c(
  ice_duration = "Ice duration (days)",
  ice_on       = "Ice-on (days after 1 Oct)",
  ice_off      = "Ice-off (day of year)"
)

model_set <- tribble(
  ~model,                                ~rhs,                                 ~set,
  "FDD",                                 "z_fdd",                              "full",
  "Snowfall",                            "z_snowfall",                         "full",
  "FDD + snowfall",                      "z_fdd + z_snowfall",                 "full",
  "FDD + snowfall + year",               "z_fdd + z_snowfall + yr",            "full",
  "Year only",                           "yr",                                 "full",
  "WSI: FDD + snowfall",                 "wsi_fdd_snow",                       "full",
  "WSI: full",                           "wsi_full",                           "full",
  "FDD + snowfall",                      "z_fdd + z_snowfall",                 "snow_cover",
  "FDD + snow cover",                    "z_fdd + z_snow_cover",               "snow_cover",
  "FDD + snowfall + snow cover",         "z_fdd + z_snowfall + z_snow_cover",  "snow_cover",
  "WSI: FDD + snow cover",               "wsi_fdd",                            "snow_cover"
)

# Largest variance inflation factor among a model's predictors
vif_max <- function(fit) {
  X <- model.matrix(fit)[, -1, drop = FALSE]
  if (ncol(X) < 2) return(NA_real_)
  max(map_dbl(seq_len(ncol(X)), \(j) 1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared)))
}

# Breusch-Pagan (Koenker) test for non-constant residual variance:
# regress squared residuals on fitted values; n * R^2 ~ chi-squared(1)
bp_p <- function(fit) {
  e2  <- residuals(fit)^2
  aux <- summary(lm(e2 ~ fitted(fit)))$r.squared
  pchisq(length(e2) * aux, df = 1, lower.tail = FALSE)
}

fit_ice_models <- function(resp) {
  map(c("full", "snow_cover"), \(set_name) {
    d <- ice_met |>
      filter(!is.na(.data[[resp]]), !is.na(wsi_full), !is.na(wsi_fdd_snow))
    if (set_name == "snow_cover") d <- d |> filter(!is.na(z_snow_cover))
    
    model_set |>
      filter(set == set_name) |>
      mutate(
        response = resp,
        fit      = map(rhs, \(r) lm(reformulate(r, resp), data = d)),
        years    = paste(min(d$season_year), max(d$season_year), sep = "-")
      )
  }) |>
    list_rbind()
}

ice_fits <- map(names(ice_responses), fit_ice_models) |> list_rbind()

ice_fit_table <- ice_fits |>
  mutate(
    n         = map_int(fit, nobs),
    r2        = map_dbl(fit, \(f) summary(f)$r.squared),
    adj_r2    = map_dbl(fit, \(f) summary(f)$adj.r.squared),
    rmse_days = map_dbl(fit, \(f) sqrt(mean(residuals(f)^2))),
    aic       = map_dbl(fit, AIC),
    resid_ac1 = map_dbl(fit, \(f) acf(residuals(f), plot = FALSE)$acf[2]),
    dw        = map_dbl(fit, \(f) { e <- residuals(f); sum(diff(e)^2) / sum(e^2) }),
    shapiro_p = map_dbl(fit, \(f) shapiro.test(residuals(f))$p.value),
    bp_p      = map_dbl(fit, bp_p),
    vif_max   = map_dbl(fit, vif_max)
  ) |>
  group_by(response, set) |>
  mutate(delta_aic = aic - min(aic)) |>
  ungroup() |>
  select(response, set, years, model, rhs, n, r2, adj_r2, rmse_days, aic,
         delta_aic, resid_ac1, dw, shapiro_p, bp_p, vif_max) |>
  arrange(match(response, names(ice_responses)), set, delta_aic)

print(ice_fit_table |> mutate(across(where(is.double), \(x) round(x, 3))),
      n = Inf, width = Inf)
write_csv(ice_fit_table, file.path(dir_tab, "13_ice_model_fit.csv"))

ice_coefs <- ice_fits |>
  mutate(coefs = map(fit, \(f) broom::tidy(f, conf.int = TRUE))) |>
  select(response, set, years, model, coefs) |>
  unnest(coefs) |>
  filter(term != "(Intercept)")

write_csv(ice_coefs, file.path(dir_tab, "14_ice_model_coefficients.csv"))

ice_coefs |>
  filter(model %in% c("FDD + snowfall", "FDD + snowfall + year",
                      "FDD + snowfall + snow cover")) |>
  mutate(across(where(is.double), \(x) round(x, 3))) |>
  select(response, set, model, term, estimate, conf.low, conf.high, p.value) |>
  print(n = Inf)

# 11.4 Ice versus each component -----------------------------------------------

term_labels <- c(
  z_fdd        = "Freezing degree days",
  z_snowfall   = "Snowfall",
  z_snow_cover = "Snow-cover days",
  yr           = "Year (per decade)"
)

comp_long <- ice_met |>
  select(season_year, all_of(names(ice_responses)),
         fdd, snowfall, wsi_fdd_snow) |>
  pivot_longer(all_of(names(ice_responses)), names_to = "response",
               values_to = "y") |>
  pivot_longer(c(fdd, snowfall, wsi_fdd_snow), names_to = "predictor",
               values_to = "x") |>
  filter(!is.na(x), !is.na(y)) |>
  mutate(
    response  = factor(ice_responses[response], levels = ice_responses),
    predictor = factor(predictor, levels = c("fdd", "snowfall", "wsi_fdd_snow"),
                       labels = c("FDD, Nov-Apr (°C d)",
                                  "Snowfall, Nov-Apr (cm)",
                                  "WSI: FDD + snowfall (SD)"))
  )

comp_lab <- comp_long |>
  group_by(response, predictor) |>
  summarise(r2 = cor(x, y)^2, n = n(), .groups = "drop") |>
  mutate(label = sprintf("r² = %.2f\nn = %d", r2, n))

fig_ice_comp <- ggplot(comp_long, aes(x, y)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              fill = "grey80", linewidth = 0.7) +
  geom_point(aes(fill = season_year), shape = 21, size = 2,
             colour = "grey20", stroke = 0.3) +
  geom_text_repel(data = \(d) filter(d, season_year %in% fingerprint_years),
                  aes(label = season_year), size = 2.8, seed = 6,
                  min.segment.length = 0) +
  geom_label(data = comp_lab, aes(x = -Inf, y = Inf, label = label),
             hjust = -0.05, vjust = 1.05, size = 2.8, label.size = 0,
             fill = alpha("white", 0.8), inherit.aes = FALSE) +
  scale_fill_viridis_c(option = "magma", name = "Winter") +
  facet_grid(response ~ predictor, scales = "free", switch = "both") +
  labs(x = NULL, y = NULL,
       title = "Lake Simcoe ice phenology vs winter severity components",
       subtitle = paste0("Ice season labelled by year of ice-off. Labelled: ",
                         paste(fingerprint_years, collapse = ", "), ".")) +
  theme(strip.placement = "outside",
        legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig10_ice_vs_components.png"), fig_ice_comp,
       width = 11, height = 9.5, dpi = 300)

# 11.5 Observed vs modelled ice duration ---------------------------------------
# FDD + snowfall model: how much of the record, including its trend, does it
# reproduce? Residuals with no trend mean the model explains the decline.

fit_dur <- ice_fits |>
  filter(response == "ice_duration", set == "full",
         model == "FDD + snowfall") |>
  pull(fit) |>
  pluck(1)

dur_df <- ice_met |>
  filter(!is.na(ice_duration)) |>
  bind_cols(as_tibble(predict(fit_dur, newdata = filter(ice_met, !is.na(ice_duration)),
                              interval = "prediction"))) |>
  mutate(resid = ice_duration - fit) |>
  complete(season_year = full_seq(season_year, 1))   # gaps break the lines

p_dur <- ggplot(dur_df, aes(season_year)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey85", na.rm = TRUE) +
  geom_line(aes(y = fit, colour = "Modelled (FDD + snowfall)"),
            linewidth = 0.8, na.rm = TRUE) +
  geom_line(aes(y = ice_duration, colour = "Observed"), linewidth = 0.5,
            na.rm = TRUE) +
  geom_point(aes(y = ice_duration, colour = "Observed"), size = 1.6,
             na.rm = TRUE) +
  geom_text_repel(data = \(d) filter(d, season_year %in% fingerprint_years),
                  aes(y = ice_duration, label = season_year), size = 3,
                  seed = 7, min.segment.length = 0) +
  scale_colour_manual(values = c("Observed" = "black",
                                 "Modelled (FDD + snowfall)" = "#2c7fb8"),
                      name = NULL) +
  labs(x = NULL, y = "Ice duration (days)",
       title = "Observed and modelled ice duration, Lake Simcoe",
       subtitle = sprintf("Model: duration ~ FDD + snowfall (z-scores). R² = %.2f, RMSE = %.1f days. Band: 95%% prediction interval.",
                          summary(fit_dur)$r.squared,
                          sqrt(mean(residuals(fit_dur)^2))))

p_res <- ggplot(filter(dur_df, !is.na(resid)), aes(season_year, resid)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              linewidth = 0.6, se = TRUE, fill = "grey80", na.rm = TRUE) +
  geom_col(aes(fill = resid > 0), width = 0.8, show.legend = FALSE,
           na.rm = TRUE) +
  scale_fill_manual(values = c(`TRUE` = "#2c7fb8", `FALSE` = "#d95f0e")) +
  labs(x = "Ice season (year of ice-off)", y = "Residual (days)",
       subtitle = "Residuals: observed minus modelled. Line: linear trend in residuals.")

ggsave(file.path(dir_fig, "fig11_ice_duration_observed_modelled.png"),
       p_dur / p_res + plot_layout(heights = c(2, 1)),
       width = 11, height = 7.5, dpi = 300)

# 11.6 Effect sizes ------------------------------------------------------------
# Days of change per 1 SD of each component, with 95% CI.

coef_plot_df <- ice_coefs |>
  filter((set == "full" & model == "FDD + snowfall") |
           (set == "snow_cover" & model == "FDD + snowfall + snow cover")) |>
  mutate(
    response = factor(ice_responses[response], levels = ice_responses),
    term     = factor(term_labels[term], levels = rev(term_labels)),
    model    = paste0(model, " (", years, ")")
  )

fig_ice_coef <- ggplot(coef_plot_df,
                       aes(estimate, term, colour = model)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2,
                orientation = "y", position = position_dodge(width = 0.5)) +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("#2c7fb8", "#d95f0e"), name = NULL) +
  facet_wrap(~ response, ncol = 1, scales = "free_x") +
  labs(x = "Effect (days per 1 SD increase), 95% CI", y = NULL,
       title = "Effect of winter severity components on Lake Simcoe ice",
       subtitle = paste("Positive FDD = colder winter. Ice-on: negative = earlier freeze.",
                        "Ice-off and duration: positive = later or longer.", sep = "\n")) +
  guides(colour = guide_legend(nrow = 2))

ggsave(file.path(dir_fig, "fig12_ice_model_effects.png"), fig_ice_coef,
       width = 9, height = 8, dpi = 300)


# 11.7 Residual diagnostics ----------------------------------------------------
# Visual check of the main models: normal Q-Q plots (points on the line =
# normal residuals) and residuals vs fitted (no pattern or funnel = constant
# variance). Formal tests are in table 13 (shapiro_p, bp_p, dw).

diag_models <- ice_fits |>
  filter((set == "full" & model == "FDD + snowfall") |
           (set == "snow_cover" & model == "FDD + snow cover")) |>
  mutate(label = paste0(ice_responses[response], "\n", model, " (", years, ")"))

diag_df <- diag_models |>
  mutate(d = map(fit, \(f) tibble(fitted = fitted(f),
                                  resid  = residuals(f),
                                  std_resid = rstandard(f)))) |>
  select(label, d) |>
  unnest(d)

p_qq <- ggplot(diag_df, aes(sample = std_resid)) +
  stat_qq_line(colour = "grey40", linetype = "dashed") +
  stat_qq(size = 1.4, colour = "#2c7fb8") +
  facet_wrap(~ label, nrow = 1) +
  labs(x = "Theoretical quantile", y = "Standardized residual",
       title = "Residual diagnostics, linear ice models",
       subtitle = "Top: normal Q-Q. Bottom: residuals vs fitted.") +
  theme(strip.text = element_text(size = 8))

p_rvf <- ggplot(diag_df, aes(fitted, resid)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_point(size = 1.4, colour = "#2c7fb8") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "black", linewidth = 0.6) +
  facet_wrap(~ label, nrow = 1, scales = "free_x") +
  labs(x = "Fitted (days)", y = "Residual (days)") +
  theme(strip.text = element_text(size = 8))

ggsave(file.path(dir_fig, "fig14_ice_lm_diagnostics.png"),
       p_qq / p_rvf, width = 13, height = 7, dpi = 300)

# 11.8 Early-season windows for ice-on -----------------------------------------
# The Nov-Apr FDD total includes cold after freeze-up. Here ice-on is tested
# against cold accumulated before and around freeze-up only. FDD counts only
# days below 0 C, but the lake also loses heat on cool days above 0 C, so
# mean air temperature over each window is tested as well.
# Note: Sep and Oct rarely have daily means below 0 C, so Sep-Dec, Oct-Dec
# and Nov-Dec FDD will be very similar; the mean-temperature versions differ
# more. In years with December ice-on, the window includes some days after
# freeze-up.

ice_on_windows <- list(`Sep-Dec` = 9:12, `Oct-Dec` = 10:12, `Nov-Dec` = 11:12)

# z-score against the 1991-2020 normal (all years if too few baseline years)
z_base <- function(x, yr) {
  ref <- yr %in% base_years & !is.na(x)
  if (sum(ref) < min_base_n) ref <- !is.na(x)
  s <- sd(x[ref])
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x[ref])) / s
}

window_metrics <- imap(ice_on_windows, \(mons, w) {
  composite |>
    filter(month(date) %in% mons) |>
    mutate(season_year = year(date) + 1L) |>
    group_by(season_year) |>
    summarise(n_obs  = sum(!is.na(tmean)),
              fdd_m  = mean(pmax(-tmean, 0), na.rm = TRUE),
              tmean  = mean(tmean, na.rm = TRUE),
              .groups = "drop") |>
    mutate(
      n_expected = map_int(season_year, \(y)
                           sum(days_in_month(make_date(y - 1L, mons, 1)))),
      ok    = n_obs / n_expected >= min_complete,
      fdd   = if_else(ok, fdd_m * n_expected, NA),
      tmean = if_else(ok, tmean, NA),
      window = w
    ) |>
    select(window, season_year, fdd, tmean)
}) |>
  list_rbind() |>
  group_by(window) |>
  mutate(z_fdd   = z_base(fdd, season_year),
         z_tmean = z_base(tmean, season_year)) |>
  ungroup()

write_csv(window_metrics, file.path(dir_dat, "ice_on_window_metrics.csv"))

ion <- ice_met |>
  select(season_year, ice_on, fdd_nov_apr = fdd, z_fdd_nov_apr = z_fdd) |>
  inner_join(
    window_metrics |>
      mutate(key = str_to_lower(str_replace(window, "-", "_"))) |>
      select(season_year, key, fdd, tmean, z_fdd, z_tmean) |>
      pivot_wider(names_from = key, values_from = c(fdd, tmean, z_fdd, z_tmean)),
    by = "season_year"
  ) |>
  filter(if_all(everything(), \(x) !is.na(x)))   # same winters for every model

ion_specs <- tribble(
  ~predictor,           ~raw,               ~label,
  "z_fdd_nov_apr",      "fdd_nov_apr",      "FDD Nov-Apr (reference)",
  "z_fdd_sep_dec",      "fdd_sep_dec",      "FDD Sep-Dec",
  "z_fdd_oct_dec",      "fdd_oct_dec",      "FDD Oct-Dec",
  "z_fdd_nov_dec",      "fdd_nov_dec",      "FDD Nov-Dec",
  "z_tmean_sep_dec",    "tmean_sep_dec",    "Mean temp Sep-Dec",
  "z_tmean_oct_dec",    "tmean_oct_dec",    "Mean temp Oct-Dec",
  "z_tmean_nov_dec",    "tmean_nov_dec",    "Mean temp Nov-Dec"
)

ion_fits <- ion_specs |>
  mutate(fit = map(predictor, \(p) lm(reformulate(p, "ice_on"), data = ion)))

ion_table <- ion_fits |>
  mutate(
    n         = map_int(fit, nobs),
    years     = paste(min(ion$season_year), max(ion$season_year), sep = "-"),
    r2        = map_dbl(fit, \(f) summary(f)$r.squared),
    rmse_days = map_dbl(fit, \(f) sqrt(mean(residuals(f)^2))),
    aic       = map_dbl(fit, AIC),
    coef      = map(fit, \(f) broom::tidy(f, conf.int = TRUE) |>
                      filter(term != "(Intercept)")),
    resid_ac1 = map_dbl(fit, \(f) acf(residuals(f), plot = FALSE)$acf[2]),
    shapiro_p = map_dbl(fit, \(f) shapiro.test(residuals(f))$p.value)
  ) |>
  unnest(coef) |>
  mutate(delta_aic = aic - min(aic)) |>
  select(label, predictor, years, n, r2, rmse_days, aic, delta_aic,
         estimate, conf.low, conf.high, p.value, resid_ac1, shapiro_p) |>
  arrange(delta_aic)

print(ion_table |> mutate(across(where(is.double), \(x) round(x, 3))),
      width = Inf)
write_csv(ion_table, file.path(dir_tab, "15_ice_on_windows.csv"))

ion_long <- ion_specs |>
  mutate(d = map(raw, \(r) tibble(season_year = ion$season_year,
                                  x = ion[[r]], ice_on = ion$ice_on))) |>
  select(label, d) |>
  unnest(d) |>
  mutate(label = factor(label, levels = ion_specs$label))

ion_lab <- ion_table |>
  transmute(label = factor(label, levels = ion_specs$label),
            text = sprintf("r² = %.2f\nΔAIC = %.1f", r2, delta_aic))

fig_ion <- ggplot(ion_long, aes(x, ice_on)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              fill = "grey80", linewidth = 0.7) +
  geom_point(aes(fill = season_year), shape = 21, size = 2,
             colour = "grey20", stroke = 0.3) +
  geom_label(data = ion_lab, aes(x = -Inf, y = Inf, label = text),
             hjust = -0.05, vjust = 1.05, size = 2.8, label.size = 0,
             fill = alpha("white", 0.8), inherit.aes = FALSE) +
  scale_fill_viridis_c(option = "magma", name = "Winter") +
  facet_wrap(~ label, scales = "free_x", nrow = 2) +
  labs(x = "Predictor (FDD in °C d; mean temperature in °C)",
       y = "Ice-on (days after 1 Oct)",
       title = "Ice-on vs early-season cold",
       subtitle = paste0("Same ", nrow(ion), " winters in every panel (",
                         min(ion$season_year), "-", max(ion$season_year),
                         "). Lower ΔAIC = better.")) +
  theme(legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig13_ice_on_windows.png"), fig_ion,
       width = 12, height = 7.5, dpi = 300)


# 12. Account for autocorrelation and nonlinearity (GLS and GAMM) --------------
# Section 11 assumes each winter's residual is independent of the last.
# Where residuals are autocorrelated (resid_ac1 in table 13), standard errors
# are too small and p-values too optimistic. Two refits:
#   GLS with AR(1) errors: same straight-line models, but residuals are
#     allowed to follow e_t = phi * e_(t-1) + noise. phi is estimated.
#   GAMM with AR(1) errors: also lets the FDD effect be a smooth curve,
#     testing whether the straight line in section 11 is adequate
#     (edf near 1 = linear).

# AR(1) for consecutive years; continuous-time AR(1) if the series has gaps
ar_struct <- function(d) {
  if (all(diff(sort(d$season_year)) == 1)) {
    nlme::corAR1(form = ~ season_year)
  } else {
    nlme::corCAR1(form = ~ season_year)
  }
}

# Estimated AR(1) coefficient phi from a fitted gls or lme object
phi_est <- function(fit) {
  if (is.null(fit)) return(NA_real_)
  unname(coef(fit$modelStruct$corStruct, unconstrained = FALSE))[1]
}

# Same winters as the matching section 11 set
set_data <- function(resp, set_name) {
  d <- ice_met |>
    filter(!is.na(.data[[resp]]), !is.na(wsi_full), !is.na(wsi_fdd_snow)) |>
    arrange(season_year)
  if (set_name == "snow_cover") d <- d |> filter(!is.na(z_snow_cover))
  d
}

# 12.1 GLS with AR(1) errors ---------------------------------------------------

gls_specs <- tribble(
  ~response,      ~set,         ~model,                   ~rhs,
  "ice_duration", "full",       "FDD",                    "z_fdd",
  "ice_duration", "full",       "FDD + snowfall",         "z_fdd + z_snowfall",
  "ice_duration", "full",       "FDD + snowfall + year",  "z_fdd + z_snowfall + yr",
  "ice_duration", "snow_cover", "FDD + snow cover",       "z_fdd + z_snow_cover",
  "ice_on",       "full",       "FDD",                    "z_fdd",
  "ice_on",       "full",       "FDD + year",             "z_fdd + yr",
  "ice_off",      "full",       "FDD",                    "z_fdd",
  "ice_off",      "full",       "FDD + year",             "z_fdd + yr",
  "ice_off",      "snow_cover", "FDD + snow cover",       "z_fdd + z_snow_cover"
)

fit_gls_pair <- function(response, set, rhs, ...) {
  d <- set_data(response, set)
  f <- reformulate(rhs, response)
  ols <- nlme::gls(f, data = d, method = "REML")
  ar1 <- tryCatch(
    nlme::gls(f, data = d, correlation = ar_struct(d), method = "REML"),
    error = function(e) NULL)
  list(d = d, ols = ols, ar1 = ar1)
}

gls_fits <- gls_specs |>
  mutate(pair = pmap(list(response, set, rhs), fit_gls_pair))

gls_fit_table <- gls_fits |>
  mutate(
    n     = map_int(pair, \(p) nrow(p$d)),
    years = map_chr(pair, \(p) paste(min(p$d$season_year), max(p$d$season_year),
                                     sep = "-")),
    phi_ci = map(pair, \(p) tryCatch(
      nlme::intervals(p$ar1, which = "var-cov")$corStruct[1, ],
      error = function(e) c(lower = NA, est. = NA, upper = NA))),
    phi       = map_dbl(pair, \(p) phi_est(p$ar1)),
    phi_low   = map_dbl(phi_ci, \(x) unname(x[1])),
    phi_high  = map_dbl(phi_ci, \(x) unname(x[3])),
    aic_ols   = map_dbl(pair, \(p) AIC(p$ols)),
    aic_ar1   = map_dbl(pair, \(p) if (is.null(p$ar1)) NA else AIC(p$ar1)),
    lrt_p     = map_dbl(pair, \(p) if (is.null(p$ar1)) NA else
      anova(p$ols, p$ar1)$`p-value`[2]),
    resid_ac1_ols = map_dbl(pair, \(p) acf(residuals(p$ols, type = "normalized"),
                                           plot = FALSE)$acf[2]),
    resid_ac1_ar1 = map_dbl(pair, \(p) if (is.null(p$ar1)) NA else
      acf(residuals(p$ar1, type = "normalized"),
          plot = FALSE)$acf[2])
  ) |>
  select(response, set, years, model, rhs, n, phi, phi_low, phi_high,
         aic_ols, aic_ar1, lrt_p, resid_ac1_ols, resid_ac1_ar1)

print(gls_fit_table |> mutate(across(where(is.double), \(x) round(x, 3))),
      width = Inf)
write_csv(gls_fit_table, file.path(dir_tab, "16_gls_ar1_fit.csv"))

gls_coef_tidy <- function(fit, label) {
  if (is.null(fit)) return(NULL)
  ci <- tryCatch(nlme::intervals(fit, which = "coef")$coef,
                 error = function(e) NULL)
  tt <- summary(fit)$tTable
  tibble(errors    = label,
         term      = rownames(tt),
         estimate  = tt[, "Value"],
         std.error = tt[, "Std.Error"],
         p.value   = tt[, "p-value"],
         conf.low  = if (is.null(ci)) NA_real_ else ci[, "lower"],
         conf.high = if (is.null(ci)) NA_real_ else ci[, "upper"])
}

gls_coefs <- gls_fits |>
  mutate(coefs = map(pair, \(p) bind_rows(gls_coef_tidy(p$ols, "Independent (OLS)"),
                                          gls_coef_tidy(p$ar1, "AR(1)")))) |>
  select(response, set, model, coefs) |>
  unnest(coefs) |>
  filter(term != "(Intercept)")

write_csv(gls_coefs, file.path(dir_tab, "17_gls_ar1_coefficients.csv"))

gls_coefs |>
  mutate(across(where(is.double), \(x) round(x, 3))) |>
  select(response, model, term, errors, estimate, conf.low, conf.high, p.value) |>
  print(n = Inf)

fig_gls <- gls_coefs |>
  mutate(term  = factor(term_labels[term], levels = rev(term_labels)),
         panel = paste0(ice_responses[response], "\n", model),
         panel = factor(panel, levels = unique(paste0(
           ice_responses[gls_specs$response], "\n", gls_specs$model)))) |>
  ggplot(aes(estimate, term, colour = errors)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.25,
                orientation = "y", position = position_dodge(width = 0.5)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("Independent (OLS)" = "grey45",
                                 "AR(1)" = "#d95f0e"), name = "Errors") +
  facet_wrap(~ panel, scales = "free", ncol = 3) +
  labs(x = "Effect (days per 1 SD; year = days per decade), 95% CI", y = NULL,
       title = "Do the ice effects survive autocorrelated errors?",
       subtitle = "Same fixed effects fitted with independent errors and with AR(1) errors.") +
  theme(strip.text = element_text(size = 8))

ggsave(file.path(dir_fig, "fig15_gls_ar1_effects.png"), fig_gls,
       width = 12, height = 8.5, dpi = 300)

# 12.2 GAMM with AR(1) errors --------------------------------------------------
# Smooths are kept stiff (low k) because the series are short.

gamm_specs <- tribble(
  ~response,      ~set,         ~model,                        ~formula,
  "ice_duration", "full",       "s(FDD)",                      "ice_duration ~ s(z_fdd, k = 5)",
  "ice_on",       "full",       "s(FDD)",                      "ice_on ~ s(z_fdd, k = 5)",
  "ice_off",      "full",       "s(FDD)",                      "ice_off ~ s(z_fdd, k = 5)",
  "ice_duration", "snow_cover", "s(FDD) + s(snow cover)",      "ice_duration ~ s(z_fdd, k = 4) + s(z_snow_cover, k = 4)",
  "ice_off",      "snow_cover", "s(FDD) + s(snow cover)",      "ice_off ~ s(z_fdd, k = 4) + s(z_snow_cover, k = 4)"
)

gamm_fits <- gamm_specs |>
  mutate(
    d   = map2(response, set, set_data),
    fit = map2(formula, d, \(f, d) tryCatch(
      gamm(as.formula(f), data = d, correlation = ar_struct(d),
           method = "REML"),
      error = function(e) { message("GAMM failed: ", f, ": ", conditionMessage(e)); NULL }))
  ) |>
  filter(!map_lgl(fit, is.null))

gamm_table <- gamm_fits |>
  mutate(
    n      = map_int(d, nrow),
    years  = map_chr(d, \(x) paste(min(x$season_year), max(x$season_year), sep = "-")),
    r2_adj = map_dbl(fit, \(m) summary(m$gam)$r.sq),
    phi    = map_dbl(fit, \(m) phi_est(m$lme)),
    s_tab  = map(fit, \(m) {
      st <- summary(m$gam)$s.table
      tibble(smooth = rownames(st), edf = st[, "edf"], F = st[, "F"],
             p.value = st[, "p-value"])
    })
  ) |>
  select(response, set, years, model, n, r2_adj, phi, s_tab) |>
  unnest(s_tab)

print(gamm_table |> mutate(across(where(is.double), \(x) round(x, 3))),
      width = Inf)
write_csv(gamm_table, file.path(dir_tab, "18_gamm_ar1_smooths.csv"))

# Partial effect of FDD from the full-record GAMMs
gamm_fdd <- gamm_fits |>
  filter(set == "full") |>
  mutate(curve = map2(fit, d, \(m, d) {
    nd <- tibble(z_fdd = seq(min(d$z_fdd), max(d$z_fdd), length.out = 200))
    p  <- predict(m$gam, newdata = nd, se.fit = TRUE)
    nd |> mutate(fit = p$fit, lo = p$fit - 1.96 * p$se.fit,
                 hi = p$fit + 1.96 * p$se.fit)
  }),
  pts = map2(d, response, \(d, r) tibble(z_fdd = d$z_fdd, y = d[[r]],
                                         season_year = d$season_year)))

edf_lab <- gamm_table |>
  filter(set == "full", smooth == "s(z_fdd)") |>
  transmute(response = factor(ice_responses[response], levels = ice_responses),
            text = sprintf("edf = %.2f\nphi = %.2f\nR² adj = %.2f",
                           edf, phi, r2_adj))

fig_gamm <- ggplot() +
  geom_ribbon(data = gamm_fdd |> select(response, curve) |> unnest(curve) |>
                mutate(response = factor(ice_responses[response],
                                         levels = ice_responses)),
              aes(z_fdd, ymin = lo, ymax = hi), fill = "grey80") +
  geom_point(data = gamm_fdd |> select(response, pts) |> unnest(pts) |>
               mutate(response = factor(ice_responses[response],
                                        levels = ice_responses)),
             aes(z_fdd, y, fill = season_year), shape = 21, size = 2,
             colour = "grey20", stroke = 0.3) +
  geom_line(data = gamm_fdd |> select(response, curve) |> unnest(curve) |>
              mutate(response = factor(ice_responses[response],
                                       levels = ice_responses)),
            aes(z_fdd, fit), colour = "black", linewidth = 0.8) +
  geom_label(data = edf_lab, aes(x = -Inf, y = Inf, label = text),
             hjust = -0.05, vjust = 1.05, size = 2.8, label.size = 0,
             fill = alpha("white", 0.8)) +
  scale_fill_viridis_c(option = "magma", name = "Winter") +
  facet_wrap(~ response, scales = "free_y", nrow = 1) +
  labs(x = "Freezing degree days, Nov-Apr (SD from 1991-2020 normal)",
       y = NULL,
       title = "Ice response to FDD: GAMM with AR(1) errors",
       subtitle = "Line: fitted smooth with 95% CI. edf near 1 = effectively linear.") +
  theme(legend.key.width = unit(1.5, "cm"))

ggsave(file.path(dir_fig, "fig16_gamm_fdd_smooths.png"), fig_gamm,
       width = 12, height = 4.8, dpi = 300)


# 13. Session summary ----------------------------------------------------------

cat("\nOutputs written to:\n",
    " ", dir_dat, "\n",
    " ", dir_tab, "\n",
    " ", dir_fig, "\n")

sessionInfo()