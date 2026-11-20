
# 1. Libraries ------------------------------------------------------------

# install.packages('rLakeAnalyzer')

library(rLakeAnalyzer)
library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------

#Bathymetry data from script 08
bathy <- read_csv(here("data/kempenfelt_bay_hypsography_1m.csv")) %>%
  transmute(depths = depth_m, areas = area_m2)

#Temp and DO profiles
simcoe_temp <- read_csv(here('data/simcoe_temp_dissolved_oxygen_1980_2024.csv')) |> 
  clean_names() |> 
  select(
    # -c(dissolved_oxygen_mg_l, year),
    station = stn,
    date = sample_date,
    depth_m = sample_depth,
    temp_c = temperature_c,
    do_mgl = dissolved_oxygen_mg_l
  ) |> 
  mutate(
    date = dmy(date)
  ) |> 
  filter(
    station == 'K42'
  )


# 3. Alter data to wide format --------------------------------------------

#Rename to 'wtr' as required by 
wtr <- simcoe_temp %>%
  select(datetime = date, depth_m, temp_c) %>%
  pivot_wider(names_from = depth_m, values_from = temp_c, names_prefix = "wtr_") %>%
  arrange(datetime) #%>%
  # mutate(datetime = as.POSIXct(datetime))


# 4. Calculate Schmidt stability ------------------------------------------

# Calculate Schmidt stability across the whole time series ---
schmidt_ts <- ts.schmidt.stability(wtr, bathy, na.rm = TRUE)
thermo_ts  <- ts.thermo.depth(wtr, Smin = 0.1, na.rm = TRUE)
meta_ts    <- ts.meta.depths(wtr, slope = 0.1, na.rm = TRUE) %>%
  rename(meta_top = top, meta_bottom = bottom)

combined <- schmidt_ts %>%
  left_join(thermo_ts, by = "datetime") |> 
  left_join(meta_ts, by = "datetime") |> 
  mutate(
    meta_thickness   = meta_bottom - meta_top,
    thermo_from_top   = thermo.depth - meta_top,
    thermo_from_bottom = meta_bottom - thermo.depth
  )

annual_max <- combined %>%
  mutate(
    year = year(datetime),
    doy = yday(datetime)
  ) %>%
  group_by(year) %>%
  slice_max(schmidt.stability, n = 1, with_ties = FALSE) %>%
  ungroup()

# 5. Visualize Schmidt stability ------------------------------------------



# **5a. Schmidt stability time series -------------------------------------

ggplot(annual_max, aes(x = year, y = schmidt.stability)) +
  geom_point(size = 2.2, color = "#1f5fa8") +
  geom_line(color = "#1f5fa8", linewidth = 0.4, alpha = 0.5) +
  geom_smooth(method = "lm", color = "firebrick", fill = "firebrick", alpha = 0.15) +
  labs(x = "Year", y = expression("Peak Schmidt stability (J/m"^2*")"),
       title = "Annual peak Schmidt stability through time") +
  theme_minimal(base_size = 12)

summary(lm(schmidt.stability ~ year, data = annual_max))

# ggsave(
#   here('output/thermal_stability/schmidt_stability.png'),
#   dpi = 300,
#   width = 6.5,
#   height = 4.5,
#   units = 'in'
# )

# **5b. Schmidt stability timing ------------------------------------------

ggplot(annual_max, aes(x = year, y = doy)) +
  geom_point(size = 2.2, color = "#1f5fa8") +
  geom_line(color = "#1f5fa8", linewidth = 0.4, alpha = 0.5) +
  geom_smooth(method = "lm", color = "firebrick", fill = "firebrick", alpha = 0.15) +
  labs(x = "Year", y = "Day of year of peak Schmidt stability",
       title = "Timing of peak Schmidt stability through time") +
  theme_minimal(base_size = 12)

# ggsave(
#   here('output/thermal_stability/schmidt_timing.png'),
#   dpi = 300,
#   width = 6.5,
#   height = 4.5,
#   units = 'in'
# )

# **5c. Thermocline depth time series -------------------------------------

ggplot(annual_max, aes(x = year)) +
  geom_ribbon(aes(ymin = meta_top, ymax = meta_bottom), fill = "grey60", alpha = 0.4) +
  geom_line(aes(y = thermo.depth), color = "black", linewidth = 0.8) +
  scale_y_reverse() +
  labs(x = "Year", y = "Depth (m)",
       title = "Thermocline depth and metalimnion boundaries"
       # subtitle = "Shaded band = metalimnion (top-bottom); line = thermocline depth"
       ) +
  theme_minimal(base_size = 12)

ggsave(
  here('output/thermal_stability/thermocine_depth.png'),
  dpi = 300,
  width = 6.5,
  height = 4.5,
  units = 'in'
)

# **5d. Metalimnion thickness ---------------------------------------------

ggplot(annual_max, aes(x = year, y = meta_thickness)) +
  geom_point(size = 2.2, color = "#1f5fa8") +
  geom_line(color = "#1f5fa8", linewidth = 0.4, alpha = 0.5) +
  geom_smooth(method = "lm", color = "firebrick", fill = "firebrick", alpha = 0.15) +
  labs(x = "Year", y = "Metalimnion thickness (m)",
       title = "Metalimnion thickness through time") +
  theme_minimal(base_size = 12)

ggsave(
  here('output/thermal_stability/thermocine_thickness.png'),
  dpi = 300,
  width = 6.5,
  height = 4.5,
  units = 'in'
)

# 6. Trend test thermal structure time series -----------------------------

library(trend)       # standard MK + Sen's slope
library(modifiedmk)  # Hamed & Rao (1998) variance correction
library(zyp)         # Zhang et al. (2000) iterative prewhitening (zyp's current default)

# First test the ACF using a Ljung-Box test
Box.test(residuals(lm(schmidt.stability ~ year, data = annual_max)), lag = 1, type = "Ljung-Box")
# p-value = 0.4112, so serial autocorrelation may not be an issue
# Therefore a standard MK test may be defensible

# standard, uncorrected
mk.test(annual_max$schmidt.stability)
sens.slope(annual_max$schmidt.stability)

# Hamed-Rao variance correction — adjusts the MK variance for autocorrelation
# without altering the data itself
mmkh(annual_max$schmidt.stability)

# Zhang method — iteratively removes trend, re-estimates autocorrelation, repeats
zyp.trend.vector(annual_max$schmidt.stability, x = annual_max$year)

#Given the visible dip in 1992, want to test a breakpoint
trend::pettitt.test(annual_max$schmidt.stability)


# *6a. Trend function -----------------------------------------------------

library(tidyverse)
library(trend)
library(zyp)
library(modifiedmk)

#' Run the full trend-testing pipeline on one variable
#'
#' Fits a linear trend, checks residual autocorrelation, runs standard and
#' autocorrelation-corrected Mann-Kendall/Sen's slope, and tests for a
#' single abrupt breakpoint (Pettitt's test).
#'
#' @param data A data frame containing the time and value columns.
#' @param value_col Unquoted column name of the variable to test (e.g. schmidt.stability).
#' @param time_col Unquoted column name of the time variable (default: year).
#' @return A one-row tibble summarizing all test results.
test_trend <- function(data, value_col, time_col = year) {
  
  var_name <- rlang::as_name(rlang::ensym(value_col))
  
  df <- data %>%
    transmute(time = {{ time_col }}, value = {{ value_col }}) %>%
    filter(!is.na(time), !is.na(value)) %>%
    arrange(time)
  
  n_dropped <- nrow(data) - nrow(df)
  if (n_dropped > 0) {
    message(sprintf("[%s] dropped %d row(s) with NA", var_name, n_dropped))
  }
  
  mod <- lm(value ~ time, data = df)
  lm_summary <- summary(mod)
  lb <- Box.test(residuals(mod), lag = 1, type = "Ljung-Box")
  
  mk <- mk.test(df$value)
  sens <- sens.slope(df$value)
  hr <- mmkh(df$value)
  zt <- zyp.trend.vector(df$value, x = df$time)
  pett <- pettitt.test(df$value)
  breakpoint_time <- df$time[pett$estimate[1]]
  
  tibble(
    variable                = var_name,
    n                       = nrow(df),
    lm_slope                = coef(mod)[["time"]],
    lm_r2_adj               = lm_summary$adj.r.squared,
    lm_p                    = coef(lm_summary)["time", "Pr(>|t|)"],
    ljungbox_p              = lb$p.value,
    autocorrelated          = lb$p.value < 0.05,
    mk_tau                  = unname(mk$estimates["tau"]),
    mk_p                    = mk$p.value,
    sens_slope              = unname(sens$estimates),
    sens_slope_lwr          = sens$conf.int[1],
    sens_slope_upr          = sens$conf.int[2],
    hr_corrected_p          = unname(hr["new P-value"]),
    zyp_slope               = zt[["trend"]],
    zyp_corrected_p         = zt[["sig"]],
    pettitt_p               = pett$p.value,
    pettitt_breakpoint_year = if (pett$p.value < 0.05) breakpoint_time else NA_real_
  )
}

trend_results <- bind_rows(
  test_trend(annual_max, schmidt.stability),
  test_trend(annual_max, thermo.depth),
  test_trend(annual_max, meta_thickness),
  test_trend(annual_max, doy)
)

trend_results


# 7. Zonal depth temp and DO ----------------------------------------------

library(tidyverse)

# metalimnion boundaries per date, from your earlier `combined` output
meta_bounds <- combined %>%
  select(datetime, meta_top, meta_bottom) |> 
  rename(date = datetime)

# join onto your long-format profile data (adjust column names to match yours)
zone_avg <- simcoe_temp %>%
  left_join(meta_bounds, by = "date") %>%
  mutate(
    zone = case_when(
      depth_m <= meta_top    ~ "epilimnion",
      depth_m >= meta_bottom ~ "hypolimnion",
      TRUE                   ~ "metalimnion"
    )
  ) %>%
  filter(zone %in% c("epilimnion", "hypolimnion")) %>%
  group_by(date, zone) %>%
  summarize(
    mean_temp_c = mean(temp_c, na.rm = TRUE),
    mean_do_mgl = mean(do_mgl, na.rm = TRUE),
    n_depths    = n(),
    .groups = "drop"
  )

zone_avg_wide <- zone_avg %>%
  pivot_wider(
    id_cols = date,
    names_from = zone,
    values_from = c(mean_temp_c, mean_do_mgl, n_depths)
  )


# one value per year, on the annual peak stratification date
annual_max <- annual_max |> 
  rename(date = datetime)

zone_annual <- zone_avg %>%
  semi_join(annual_max, by = "date") %>%
  mutate(year = year(date)) %>%
  pivot_wider(
    id_cols = year,
    names_from = zone,
    values_from = c(mean_temp_c, mean_do_mgl)
  )

plot_zone_ts <- function(data, y_col, title, y_lab) {
  ggplot(data, aes(x = year, y = {{ y_col }})) +
    geom_line(linewidth = 0.3, colour = "grey70") +
    geom_point(size = 0.8, alpha = 0.7, colour = "steelblue") +
    geom_smooth(method = "loess", se = TRUE, span = 0.75,
                linewidth = 0.6, colour = "#d7301f",
                fill = "#d7301f", alpha = 0.12, na.rm = TRUE) +
    labs(title = title, x = "", y = y_lab) +
    theme_bw(base_size = 15)
}

epi_temp_plt  <- plot_zone_ts(zone_annual, mean_temp_c_epilimnion,
                              "Epilimnion", "Temperature °C")
hypo_temp_plt <- plot_zone_ts(zone_annual, mean_temp_c_hypolimnion,
                              "Hypolimnion", "Temperature °C")
epi_do_plt    <- plot_zone_ts(zone_annual, mean_do_mgl_epilimnion,
                              "Epilimnion", "DO mg/L")
hypo_do_plt   <- plot_zone_ts(zone_annual, mean_do_mgl_hypolimnion,
                              "Hypolimnion", "DO mg/L")

epi_temp_plt
hypo_temp_plt
epi_do_plt
hypo_do_plt
ggsave(
  plot = epi_temp_plt,
  here('output/thermal_stability/epi_temp_ts.png'),
  dpi = 300,
  width = 10,
  height = 7,
  units = 'in'
)
ggsave(
  plot = hypo_temp_plt,
  here('output/thermal_stability/hypo_temp_ts.png'),
  dpi = 300,
  width = 10,
  height = 7,
  units = 'in'
)
ggsave(
  plot = epi_do_plt,
  here('output/thermal_stability/epi_do_ts.png'),
  dpi = 300,
  width = 10,
  height = 7,
  units = 'in'
)
ggsave(
  plot = hypo_do_plt,
  here('output/thermal_stability/hypo_do_ts.png'),
  dpi = 300,
  width = 10,
  height = 7,
  units = 'in'
)
