# 05_secchi_GAM.R
#
# PURPOSE
#   Detect long-term trends in Secchi depth at each station. For every
#   station, this script fits a smooth curve (a GAM) through the annual mean
#   Secchi depth, finds the periods when the curve was significantly
#   increasing, significantly decreasing, or showing no detectable trend,
#   and saves a figure.
#
# INPUT
#   data/clean/secchi_clean.csv  (produced by script 01)
#   Required columns: station, year, secchi_depth_meter
#
# OUTPUTS  (all written to output/secchi/)
#   gam_diagnostics.csv    One row per station. Model checks; read first.
#   gam_trend_periods.csv  One row per trend period per station, with the
#                          start year, end year, and mean rate of change.
#   gam_<station>.png      Figure for each station: fitted trend (top) and
#                          rate of change (bottom), coloured by period.
#
# HOW THE TREND DETECTION WORKS
#   a. Average all Secchi readings to one value per station per year.
#   b. Fit a GAM: a smooth curve through the annual values whose
#      wiggliness is chosen from the data.
#   c. Check whether the model errors are autocorrelated (one year's error
#      predicts the next). If they are, refit with an AR1 error structure.
#      Ignoring autocorrelation makes the confidence intervals too narrow
#      and produces false trends.
#   d. Calculate the slope of the fitted curve, with a 95% confidence
#      interval, every quarter year across the record.
#   e. Classify each point in time:
#        whole interval above zero  -> increasing
#        whole interval below zero  -> decreasing
#        interval includes zero     -> no trend
#   f. Merge consecutive points with the same class into periods.
#
# ADAPTING TO ANOTHER VARIABLE
#   Edit sections 3 and 4 so the annual data frame has a column named
#   secchi_mean (or rename secchi_mean throughout), and update the axis
#   labels in section 8.


# 1. Libraries ------------------------------------------------------------

library(tidyverse)  # data handling (dplyr, purrr, readr) and plotting (ggplot2)
library(here)       # builds file paths relative to the project folder
library(mgcv)       # gam(), gamm(), k.check(): fitting and checking GAMs
library(nlme)       # corAR1(): the AR1 error structure used by gamm()
library(patchwork)  # stacks the two figure panels into one image



# 2. Settings -------------------------------------------------------------

# Change these values here rather than inside the functions below.

K         <- 10    # Maximum flexibility of the smooth curve (basis size).
# 10 suits ~40 years of data. The model shrinks the curve
# toward a straight line if the data do not support
# wiggles, so K is an upper limit, not a target.
MIN_YEARS <- 5     # Stations with fewer years than this are skipped.
LAG       <- 5     # Number of lags tested for autocorrelation.
P_THRESH  <- 0.05  # If the autocorrelation test p-value is below this,
# the station is refit with an AR1 error structure.
STEP      <- 0.25  # Spacing (years) of the time points where the slope
# is calculated. Smaller = finer period boundaries.

IN_FILE <- here('data/clean/secchi_clean.csv')
OUT_DIR <- here('output/secchi')

# Create the output folder if it does not exist yet
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)



# 3. Import cleaned data --------------------------------------------------

# See data cleaning in script 01
secchi <- read_csv(IN_FILE)



# 4. Calculate annual means -----------------------------------------------

# The GAM is fit to one value per station per year. Summarising first means
# years with many samples do not outweigh years with few.
secchi_annual <- secchi |>
  group_by(station, year) |>
  summarise(
    secchi_mean = mean(secchi_depth_meter, na.rm = TRUE),
    secchi_min  = min(secchi_depth_meter, na.rm = TRUE),
    secchi_max  = max(secchi_depth_meter, na.rm = TRUE),
    secchi_sd   = sd(secchi_depth_meter, na.rm = TRUE),
    n_obs       = n(),           # number of readings behind each mean
    .groups     = "drop"
  )



# 5. Function: fitted curve and slope -------------------------------------

# predict_curve() takes a fitted model and a vector of years. It returns a
# table with one row per year containing:
#   fit, fit_lower, fit_upper        fitted Secchi depth and its 95% CI
#   slope, slope_lower, slope_upper  rate of change (m per yr) and its 95% CI
#   trend                            "increasing", "decreasing", or "no trend"
#
# How the slope is calculated:
#   A GAM prediction is (basis functions evaluated at year) x (coefficients).
#   predict(type = "lpmatrix") returns the basis functions. Evaluating them
#   at year and at year + a tiny amount (eps), and dividing the difference
#   by eps, gives the slope of each basis function. Multiplying by the
#   coefficients gives the slope of the curve. Multiplying by the
#   coefficient covariance matrix gives the slope's standard error.

predict_curve <- function(model, years, eps = 1e-6) {
  
  z <- qnorm(0.975)  # 1.96, the multiplier for a 95% interval
  
  # Fitted values and their standard errors
  pred <- predict(model, data.frame(year = years), se.fit = TRUE)
  
  # Slope of each basis function at each year (finite difference)
  X0 <- predict(model, data.frame(year = years),       type = "lpmatrix")
  X1 <- predict(model, data.frame(year = years + eps), type = "lpmatrix")
  X_slope <- (X1 - X0) / eps
  
  # Coefficient covariance matrix. unconditional = TRUE also accounts for
  # uncertainty in how wiggly the curve is. Models fit with gamm() do not
  # support this option, so they fall back to the standard version.
  V <- tryCatch(vcov(model, unconditional = TRUE),
                error = function(e) vcov(model))
  
  # Slope of the fitted curve and its standard error
  slope    <- as.numeric(X_slope %*% coef(model))
  slope_se <- sqrt(rowSums((X_slope %*% V) * X_slope))
  
  tibble(
    year        = years,
    fit         = as.numeric(pred$fit),
    fit_lower   = as.numeric(pred$fit - z * pred$se.fit),
    fit_upper   = as.numeric(pred$fit + z * pred$se.fit),
    slope       = slope,
    slope_lower = slope - z * slope_se,
    slope_upper = slope + z * slope_se,
    trend = case_when(
      slope_lower > 0 ~ "increasing",  # entire CI above zero
      slope_upper < 0 ~ "decreasing",  # entire CI below zero
      TRUE            ~ "no trend"     # CI includes zero
    )
  )
}



# 6. Function: fit one station --------------------------------------------

# fit_site() takes the annual data for ONE station and returns a list with:
#   gam    the fitted model (NULL if the station was skipped or failed)
#   diag   a one-row table of model diagnostics (see section 10)
#   curve  the predict_curve() table (NULL if skipped or failed)
#
# Every station returns the same diagnostic columns. Values stay NA when a
# step does not apply, for example ar1_phi when no AR1 refit was needed.
# Errors are caught, so one problem station does not stop the whole run.

fit_site <- function(df) {
  
  station <- as.character(df$station[1])
  
  # Sort by year and drop years without a valid annual mean
  df <- df |>
    arrange(year) |>
    filter(is.finite(secchi_mean))
  
  n_years <- n_distinct(df$year)
  
  # Diagnostics row, filled in as the steps below run
  diag <- tibble(
    station       = station,
    n_years       = n_years,
    start         = if (n_years > 0) min(df$year) else NA,
    end           = if (n_years > 0) max(df$year) else NA,
    model         = NA_character_,
    k_used        = NA_real_,
    edf           = NA_real_,
    smooth_p      = NA_real_,
    k_index       = NA_real_,
    k_p           = NA_real_,
    acf_lag1      = NA_real_,
    ljung_p       = NA_real_,
    ljung_p_after = NA_real_,
    ar1_phi       = NA_real_
  )
  
  # Skip stations with too little data to fit a curve
  if (n_years < MIN_YEARS) {
    diag$model <- paste0("skipped: fewer than ", MIN_YEARS, " years")
    return(list(gam = NULL, diag = diag, curve = NULL))
  }
  
  # A curve cannot have more basis functions than data points, and the
  # autocorrelation test needs fewer lags than data points. Cap both.
  k_use   <- min(K, n_years - 1)
  lag_use <- min(LAG, n_years - 2)
  diag$k_used <- k_use
  
  tryCatch({
    
    # Step 1: fit a GAM. s(year) is a smooth function of year. REML
    # (restricted maximum likelihood) chooses how wiggly the curve is.
    model <- gam(secchi_mean ~ s(year, k = k_use), data = df, method = "REML")
    diag$model <- "gam"
    
    # Step 2: test the residuals for autocorrelation.
    #   acf_lag1: correlation between consecutive years' residuals
    #   ljung_p:  Ljung-Box test across the first lag_use lags; a small
    #             p-value means the residuals are autocorrelated
    res <- residuals(model, type = "response")
    diag$acf_lag1 <- acf(res, plot = FALSE)$acf[2]
    diag$ljung_p  <- Box.test(res, lag = lag_use, type = "Ljung-Box")$p.value
    
    # Step 3: if autocorrelated, refit with gamm() and an AR1 error
    # structure, which models each year's error as partly carried over from
    # the previous year. gamm() can fail to converge; if it does, the plain
    # GAM is kept and the model column records the failure.
    if (isTRUE(diag$ljung_p < P_THRESH)) {
      
      ar1_fit <- tryCatch(
        gamm(secchi_mean ~ s(year, k = k_use), data = df,
             correlation = corAR1(form = ~ year)),
        error = function(e) NULL
      )
      
      if (is.null(ar1_fit)) {
        diag$model <- "gam (AR1 refit failed)"
      } else {
        model      <- ar1_fit$gam   # the GAM part of the gamm() fit
        diag$model <- "gamm + AR1"
        
        # phi: estimated year-to-year correlation of the errors
        diag$ar1_phi <- as.numeric(
          coef(ar1_fit$lme$modelStruct$corStruct, unconstrained = FALSE)
        )
        
        # Normalized residuals have the AR1 structure removed. If the
        # refit worked, they should no longer be autocorrelated.
        res_ar1 <- residuals(ar1_fit$lme, type = "normalized")
        diag$ljung_p_after <- Box.test(res_ar1, lag = lag_use,
                                       type = "Ljung-Box")$p.value
      }
    }
    
    # Step 4: record model summaries.
    #   edf:      effective degrees of freedom (~1 = straight line)
    #   smooth_p: p-value for any change over time
    #   k_index, k_p: k.check() test of whether K was large enough
    smooth <- summary(model)$s.table[1, ]
    k_test <- k.check(model)[1, ]
    diag$edf      <- smooth[["edf"]]
    diag$smooth_p <- smooth[["p-value"]]
    diag$k_index  <- k_test[["k-index"]]
    diag$k_p      <- k_test[["p-value"]]
    
    # Step 5: fitted curve, slope, and trend class every STEP years
    years <- seq(diag$start, diag$end, by = STEP)
    
    list(gam = model, diag = diag, curve = predict_curve(model, years))
    
  }, error = function(e) {
    diag$model <- paste("failed:", conditionMessage(e))
    list(gam = NULL, diag = diag, curve = NULL)
  })
}



# 7. Function: group time points into trend periods -----------------------

# trend_periods() takes one station's fit_site() result and collapses its
# curve table into periods of consecutive time points with the same trend.
#
# Boundaries are placed halfway between the last point of one period and
# the first point of the next, so adjacent periods share a boundary year
# (e.g. decreasing 1982-1999, then no trend 1999-2004). The first and last
# periods start and end at the first and last years of data.

trend_periods <- function(f) {
  
  series_start <- f$diag$start
  series_end   <- f$diag$end
  
  f$curve |>
    # consecutive_id() numbers each run of identical trend values, so a
    # second "no trend" period later in the record gets a new number
    mutate(period = consecutive_id(trend)) |>
    group_by(period, trend) |>
    summarise(
      start_year = round(max(first(year) - STEP / 2, series_start)),
      end_year   = round(min(last(year)  + STEP / 2, series_end)),
      mean_rate  = signif(mean(slope), 3),   # average m per yr in period
      .groups    = "drop"
    ) |>
    mutate(station = f$diag$station, model = f$diag$model, .before = 1) |>
    select(-period)
}



# 8. Function: plot one station -------------------------------------------

# plot_site() takes one station's fit_site() result and the annual data and
# returns a two-panel figure:
#   top:    annual means (points), fitted curve (line), and 95% CI (band)
#   bottom: rate of change (line), 95% CI (band), and zero (dashed)
# Lines in both panels are coloured by trend period.

TREND_COLOURS <- c(
  increasing = "#1b7837",  # green
  decreasing = "#762a83",  # purple
  `no trend` = "grey60"
)

plot_site <- function(f, annual = secchi_annual) {
  
  points <- filter(annual, station == f$diag$station)
  curve  <- f$curve
  
  # group = 1 keeps each line continuous where its colour changes
  p_trend <- ggplot(curve, aes(year)) +
    geom_point(data = points, aes(y = secchi_mean), alpha = 0.5) +
    geom_ribbon(aes(ymin = fit_lower, ymax = fit_upper), alpha = 0.15) +
    geom_line(aes(y = fit, colour = trend, group = 1), linewidth = 1) +
    labs(
      title = paste0(f$diag$station, "  (", f$diag$model,
                     ", edf ", round(f$diag$edf, 1), ")"),
      x = NULL,
      y = "Mean Secchi depth (m)"
    )
  
  p_slope <- ggplot(curve, aes(year)) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_ribbon(aes(ymin = slope_lower, ymax = slope_upper), alpha = 0.15) +
    geom_line(aes(y = slope, colour = trend, group = 1), linewidth = 1) +
    labs(x = "Year", y = "Rate of change (m per yr)")
  
  # Stack the panels. The & applies the colour scale and theme to both, and
  # guides = "collect" shows a single shared legend.
  (p_trend / p_slope) +
    plot_layout(guides = "collect") &
    scale_colour_manual(values = TREND_COLOURS, name = NULL) &
    theme_minimal() &
    theme(legend.position = "bottom")
}



# 9. Fit models for all stations ------------------------------------------

# split() makes a list with one data frame per station; drop = TRUE leaves
# out stations with no rows. map() runs fit_site() on each, so `fits` is a
# named list with one fit_site() result per station.
# To inspect one station: fits[["C6"]]$gam, fits[["C6"]]$curve
fits <- secchi_annual |>
  split(~ station, drop = TRUE) |>
  map(fit_site)



# 10. Diagnostics table ---------------------------------------------------

# Check these before trusting any trend.
#   model          gam = no autocorrelation; gamm + AR1 = refit was needed;
#                  skipped/failed = no trends or figure for this station
#   edf            ~1 = straight line; > 1 = curved
#   smooth_p       < 0.05 = significant change over time somewhere
#   k_index, k_p   k_p < 0.05 AND k_index < 1 = curve may be too stiff;
#                  increase K in section 2
#   acf_lag1       residual correlation between consecutive years
#   ljung_p        < P_THRESH = residuals autocorrelated (triggers AR1)
#   ljung_p_after  should be > 0.05 if the AR1 refit fixed the problem
#   ar1_phi        estimated AR1 correlation
diagnostics <- fits |>
  map("diag") |>        # pull the diag table out of each station's result
  bind_rows() |>        # stack them into one table
  mutate(
    across(c(edf, k_index, acf_lag1, ar1_phi), \(x) round(x, 2)),
    across(c(smooth_p, k_p, ljung_p, ljung_p_after), \(x) signif(x, 3))
  )

print(diagnostics, n = Inf, width = Inf)
write_csv(diagnostics, file.path(OUT_DIR, 'gam_diagnostics.csv'))



# 11. Trend periods table -------------------------------------------------

# One row per period per station. Skipped and failed stations are dropped.
trends <- fits |>
  keep(\(f) !is.null(f$gam)) |>
  map(trend_periods) |>
  bind_rows()

print(trends, n = Inf)
write_csv(trends, file.path(OUT_DIR, 'gam_trend_periods.csv'))



# 12. Save a figure for each station --------------------------------------

# To view one station without saving: plot_site(fits[["C6"]])
for (f in fits) {
  
  # Skipped and failed stations have no model to plot
  if (is.null(f$gam)) {
    message("No figure for ", f$diag$station, ": ", f$diag$model)
    next
  }
  
  ggsave(
    filename = file.path(OUT_DIR, paste0('gam_', tolower(f$diag$station), '.png')),
    plot     = plot_site(f),
    dpi      = 300,
    width    = 6.5,
    height   = 8,
    units    = 'in',
    bg       = 'white'
  )
}
