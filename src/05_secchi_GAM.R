#The goal of this script is to run a GAM on the Secchi data

# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)
library(padr)



# 2. Import cleaned data --------------------------------------------------

#See data cleaning in script 01
secchi <- read_csv(
  here('data/clean/secchi_clean.csv')
) %>% 
  mutate(
    year = as.factor(year),
    station = as.factor(station)
  )

#Take the mean

secchi_sum <- secchi |>  
  group_by(station, year) |>  
  summarise(
    secchi_mean = mean(secchi_depth_meter, na.rm = T),
    secchi_min = min(secchi_depth_meter, na.rm = T),
    secchi_max = max(secchi_depth_meter, na.rm = T),
    secchi_sd = sd(secchi_depth_meter, na.rm = T)
  ) |> 
  ungroup() |>  
  mutate(
    year = as.numeric(as.character(year))
  )

# =====================================================================
#  Per-station GAM trend detection
#  Design : annual values, one row per station-year, ~1980-2024 (~44 yr/station)
#  Input  : data frame `dat` with columns  station | year | value
#  Output : `diagnostics` (one row per station)  and  `trends`
#           (one row per significant increasing/decreasing period)
# =====================================================================

library(mgcv)     # gam(), gamm(), k.check()
library(nlme)     # corAR1()  (ships with mgcv; made explicit here)
library(ggplot2)  # only used by plot_site() at the end

# ---------------------------------------------------------------------
# 0.  Your data
#     Rename the observed variable to `value`, or edit references below.
# ---------------------------------------------------------------------
# dat <- read.csv("your_data.csv")
# names(dat)[names(dat) == "your_variable"] <- "value"
# dat$station <- as.factor(dat$station)

K        <- 10     # basis size for s(year): generous but safe for ~44 pts
LAG      <- 5      # lags for the Ljung-Box autocorrelation test
P_THRESH <- 0.05   # below this -> refit that station with gamm + AR1
STEP     <- 0.25   # grid spacing (yr) for evaluating the derivative

# ---------------------------------------------------------------------
# 1.  Helpers
# ---------------------------------------------------------------------

# First derivative of the fitted smooth, with pointwise CI, by finite
# differences on the linear predictor matrix.  Pass a gam object; for a
# gamm fit pass fit$gam.
deriv_with_ci <- function(model, years, eps = 1e-6, level = 0.95) {
  X0 <- predict(model, data.frame(year = years),       type = "lpmatrix")
  X1 <- predict(model, data.frame(year = years + eps), type = "lpmatrix")
  Xp <- (X1 - X0) / eps                       # d(basis)/d(year)
  b  <- coef(model)
  V  <- tryCatch(vcov(model, unconditional = TRUE),  # incl. smoothing unc.
                 error = function(e) vcov(model))
  drv  <- as.numeric(Xp %*% b)
  se   <- sqrt(rowSums((Xp %*% V) * Xp))
  crit <- qnorm(1 - (1 - level) / 2)
  data.frame(year = years, derivative = drv,
             lower = drv - crit * se, upper = drv + crit * se)
}

# Collapse the per-year derivative into contiguous significant periods.
sig_periods <- function(d) {
  state <- ifelse(d$lower > 0, "increasing",
                  ifelse(d$upper < 0, "decreasing", "ns"))
  r   <- rle(state)
  end <- cumsum(r$lengths); start <- end - r$lengths + 1
  out <- data.frame(state = r$values,
                    start_year = round(d$year[start]),
                    end_year   = round(d$year[end]))
  out[out$state != "ns", , drop = FALSE]
}

# Full routine for one station's data frame.  Robust to short/gappy series:
# k is capped at each station's length, NA/Inf are dropped, very short sites
# are skipped, and any fitting failure is caught and reported (not fatal)
# so one bad station never crashes the whole batch.
fit_site <- function(df, k = K, lag = LAG, p_thresh = P_THRESH) {
  df  <- df[order(df$year), ]
  df  <- df[is.finite(df$secchi_mean) & is.finite(df$year), ]   # drop NA / Inf
  nuy <- length(unique(df$year))
  
  # too few points to fit a smooth at all
  if (nuy < 5)
    return(list(station = as.character(df$station[1]), type = "SKIPPED: <5 yrs",
                n = nrow(df), year_range = range(df$year)))
  
  k_use <- max(3, min(k, nuy - 1))          # a smooth can't have more basis
  lag_use <- min(lag, nuy - 2)              # functions than unique covariates
  
  tryCatch({
    # --- plain GAM first, then inspect residual autocorrelation ---
    m0   <- gam(secchi_mean ~ s(year, k = k_use), data = df, method = "REML")
    res  <- residuals(m0, type = "response")
    lb   <- Box.test(res, lag = lag_use, type = "Ljung-Box")
    acf1 <- as.numeric(acf(res, plot = FALSE)$acf[2])
    
    type <- "gam"; gobj <- m0; phi <- NA_real_; lb_after <- NA_real_
    
    # --- refit with AR1 only if residuals are autocorrelated ---
    if (is.finite(lb$p.value) && lb$p.value < p_thresh) {
      fit <- tryCatch(
        gamm(secchi_mean ~ s(year, k = k_use), data = df,
             correlation = corAR1(form = ~ year)),
        error = function(e) NULL)            # gamm can fail to converge
      if (!is.null(fit)) {
        type <- "gamm + AR1"; gobj <- fit$gam
        phi  <- as.numeric(coef(fit$lme$modelStruct$corStruct,
                                unconstrained = FALSE))
        nres <- residuals(fit$lme, type = "normalized")  # should be clean now
        lb_after <- Box.test(nres, lag = lag_use, type = "Ljung-Box")$p.value
      }
    }
    
    s  <- summary(gobj)$s.table[1, ]
    kc <- k.check(gobj)[1, ]
    list(station = as.character(df$station[1]), model = gobj, type = type,
         n = nrow(df), k_used = k_use, year_range = range(df$year),
         edf = unname(s["edf"]), smooth_p = unname(s["p-value"]),
         k_index = unname(kc["k-index"]), k_p = unname(kc["p-value"]),
         acf1 = acf1, ljung_p = lb$p.value, ljung_p_after = lb_after,
         phi = phi)
  },
  error = function(e)
    list(station = as.character(df$station[1]),
         type = paste("FAILED:", conditionMessage(e)),
         n = nrow(df), year_range = range(df$year)))
}

# ---------------------------------------------------------------------
# 2.  Run across all sites
# ---------------------------------------------------------------------
fits <- lapply(split(secchi_sum, ~ station), fit_site)

# ---------------------------------------------------------------------
# 3.  Diagnostics table  (inspect BEFORE trusting any trend)
#     - model        : did this station need the AR1 correction?
#     - edf          : ~1 = linear, >1 = genuinely nonlinear
#     - smooth_p     : is there any trend at all?
#     - k_index/k_p  : was k big enough? (k_p small & k_index < 1 -> raise k)
#     - ljung_p      : autocorrelation in the plain-GAM residuals
#     - ljung_p_after: should be > 0.05 if AR1 did its job
# ---------------------------------------------------------------------
# v1(): scalar-or-NA. Guarantees a length-1 value, so a degenerate or
# zero-length field (the usual cause of "arguments imply differing
# number of rows: 0, 1") becomes a visible NA instead of crashing the
# whole table. base rbind is used (not map_dfr/bind_rows) because it
# coerces types rather than erroring on NA fields.
v1 <- function(x) if (is.null(x) || length(x) == 0) NA else x[[1]]

diagnostics <- do.call(rbind, lapply(fits, function(f) {
  yr <- if (is.null(f$year_range)) c(NA, NA) else f$year_range
  data.frame(
    station = v1(f$station), n = v1(f$n),
    start = yr[1], end = yr[2],
    model = v1(f$type),
    k_used = v1(f$k_used),
    edf = round(v1(f$edf), 2),
    smooth_p = signif(v1(f$smooth_p), 3),
    k_index = round(v1(f$k_index), 2),
    k_p = signif(v1(f$k_p), 3),
    acf_lag1 = round(v1(f$acf1), 2),
    ljung_p = signif(v1(f$ljung_p), 3),
    ljung_p_after = signif(v1(f$ljung_p_after), 3),
    ar1_phi = round(v1(f$phi), 2)
  )
}))
print(diagnostics, row.names = FALSE)

# ---------------------------------------------------------------------
# 4.  Trends table  -> "station X increased significantly 1995-2008", etc.
# ---------------------------------------------------------------------
trends <- do.call(rbind, lapply(fits, function(f) {
  if (is.null(f$model)) return(NULL)            # skip SKIPPED/FAILED sites
  yrs <- seq(f$year_range[1], f$year_range[2], by = STEP)
  sp  <- sig_periods(deriv_with_ci(f$model, yrs))
  if (nrow(sp) == 0) return(NULL)
  cbind(station = f$station, sp)
}))
print(trends)

# ---------------------------------------------------------------------
# 5.  Eyeball a single station: fitted trend (top) + derivative (bottom).
#     Green/purple = derivative CI excludes zero; grey = not significant.
# ---------------------------------------------------------------------
plot_site <- function(f, raw = secchi_sum) {
  df  <- raw[raw$station == f$station, ]
  yrs <- seq(f$year_range[1], f$year_range[2], by = STEP)
  pr  <- as.data.frame(predict(f$model, data.frame(year = yrs), se.fit = TRUE))
  tr  <- data.frame(year = yrs, fit = pr$fit,
                    lo = pr$fit - 1.96 * pr$se.fit,
                    hi = pr$fit + 1.96 * pr$se.fit)
  d   <- deriv_with_ci(f$model, yrs)
  d$sig <- ifelse(d$lower > 0, "increasing",
                  ifelse(d$upper < 0, "decreasing", "ns"))
  
  p1 <- ggplot() +
    geom_point(data = df, aes(year, secchi_mean), alpha = .5) +
    geom_ribbon(data = tr, aes(year, ymin = lo, ymax = hi), alpha = .15) +
    geom_line(data = tr, aes(year, fit), linewidth = 1) +
    labs(title = paste0(f$station, "  (", f$type, ", edf ", round(f$edf, 1), ")"),
         x = NULL, y = "value") +
    theme_minimal()
  
  p2 <- ggplot(d, aes(year, derivative)) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .15) +
    geom_line(aes(colour = sig, group = 1), linewidth = 1) +
    scale_colour_manual(values = c(increasing = "#1b7837",
                                   decreasing = "#762a83", ns = "grey60"),
                        name = NULL) +
    labs(x = "year", y = "rate of change (per yr)") +
    theme_minimal()
  
  list(trend = p1, derivative = p2)   # combine with patchwork: p1 / p2
}
# Example:  ps <- plot_site(fits[["your_site_name"]]); ps$trend; ps$derivative

ps <- plot_site(fits[["C6"]]); ps$trend; ps$derivative
# ---------------------------------------------------------------------
# NOTES
#  * Pointwise derivative CIs (above) over-declare significance slightly
#    across a whole curve. For a manuscript, switch to SIMULTANEOUS
#    intervals: simulate coefficients from MASS::mvrnorm(n, coef(m),
#    vcov(m, unconditional = TRUE)), form the derivative for each draw,
#    and take the interval that contains the whole simulated curve with
#    (1 - alpha) probability. (gratia::derivatives(interval = "simultaneous")
#    does this too, if you prefer.)
#  * Watch the series ENDS (1980, 2024): widest CIs, least-constrained
#    smooth. Be conservative about trends declared at the boundaries.
#  * If many within-year samples per annual mean and the count varies a
#    lot by year, pass weights = n_samples_per_year to gam()/gamm().
# =====================================================================

