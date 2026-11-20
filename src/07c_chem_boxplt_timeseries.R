# =============================================================================
# Lake chemistry: basic visualizations
#   1. Time series of test_value, one figure per species, faceted by station
#   2. Boxplots across stations (median = box centre, mean = overlaid diamond)
#
# Input : chem_var.csv  (columns: station, sample_date, year, test_name,
#                         test_code, test_value, unit, remark)
# =============================================================================

library(tidyverse)

# --- Load & prep -------------------------------------------------------------
chem <- read_csv(here("data/chem_var.csv")) |>
  mutate(
    sample_date = ymd(sample_date),          # dates are ISO YYYY-MM-DD here
    station     = factor(station),
    censored    = str_detect(remark %||% "", "^<") & !is.na(remark)  # DL flag
  ) |>
  filter(!is.na(test_value))

# Each species carries exactly one unit in this file -> safe lookup for axes.
units <- chem |> distinct(test_name, unit) |> deframe()

species_list <- sort(unique(as.character(chem$test_name)))

# =============================================================================
# 1. TIME SERIES  -- one figure per species, faceted by station
#    Free y-axis per station: each panel scales to its own range, so within-
#    station dynamics are visible even where stations differ in magnitude.
#    (Trade-off: you can no longer read the spatial gradient off the facets.)
#    Each point is an ANNUAL MEAN (mean test_value per station per year); the
#    blue line connects them and the orange curve is a loess smoother.
#    Set log_y = TRUE for right-skewed species (TP, chl-a).
# =============================================================================
ts_by_station <- function(data, species, log_y = FALSE) {
  # collapse to one value per station-year. n_obs kept in case you later want
  # to weight or drop thinly-sampled years.
  annual <- data |>
    filter(test_name == species) |>
    group_by(station, year) |>
    summarise(test_value = mean(test_value, na.rm = TRUE),
              n_obs = n(), .groups = "drop")
  
  p <- ggplot(annual, aes(year, test_value)) +
    geom_line(linewidth = 0.3, colour = "grey70") +
    geom_point(size = 0.8, alpha = 0.7, colour = "steelblue") +
    geom_smooth(method = "loess", se = TRUE, span = 0.75,
                linewidth = 0.6, colour = "#d7301f",
                fill = "#d7301f", alpha = 0.12, na.rm = TRUE) +
    facet_wrap(~ station, scales = "free_y") +
    labs(
      title = str_to_sentence(species),
      x     = NULL,
      y     = units[[species]]
    ) +
    theme_bw(base_size = 10)
  if (log_y) p + scale_y_log10() else p
}

# =============================================================================
# 2. BOXPLOTS  -- distribution across stations, with both mean and median
#    Box centre line = median; red diamond = mean. The gap between them
#    reads as skew (mean above median => right-skewed, expected for TP/chl-a).
# =============================================================================
box_by_station <- function(data, species, log_y = FALSE) {
  d <- filter(data, test_name == species)
  
  p <- ggplot(d, aes(station, test_value)) +
    # outlier.shape = NA HIDES the outlier points but does NOT rescale the
    # axis on its own -- the zoom below is what actually un-skews the scale.
    geom_boxplot(outlier.shape = NA, fill = "grey90") +
    stat_summary(fun = mean, geom = "point",
                 shape = 23, size = 2, fill = "firebrick", colour = "black") +
    labs(
      title    = str_to_sentence(species),
      subtitle = "Box = median & IQR \u00b7 red diamond = mean \u00b7 outliers hidden",
      x        = NULL,
      y        = units[[species]]
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (log_y) return(p + scale_y_log10())
  
  # Zoom to the Tukey whisker range (widened to keep every mean diamond in
  # view). coord_cartesian zooms WITHOUT dropping rows, so the box stats stay
  # computed on the full data -- unlike ylim()/scale limits, which would drop
  # the outliers first and silently recompute the quartiles and whiskers.
  lims <- d |>
    group_by(station) |>
    summarise(
      iqr = IQR(test_value, na.rm = TRUE),
      lo  = max(min(test_value, na.rm = TRUE),
                quantile(test_value, 0.25, na.rm = TRUE) - 1.5 * iqr),
      hi  = min(max(test_value, na.rm = TRUE),
                quantile(test_value, 0.75, na.rm = TRUE) + 1.5 * iqr),
      mu  = mean(test_value, na.rm = TRUE),
      .groups = "drop"
    )
  y_lo <- min(lims$lo, lims$mu)
  y_hi <- max(lims$hi, lims$mu)
  pad  <- 0.04 * (y_hi - y_lo)
  
  p + coord_cartesian(ylim = c(y_lo - pad, y_hi + pad))
}

# =============================================================================
# PREVIEW a single species interactively
# =============================================================================
# ts_by_station(chem, "PHOSPHORUS; TOTAL", log_y = TRUE)
# box_by_station(chem_box, "PHOSPHORUS; TOTAL")   # chem_box defined below

# =============================================================================
# GENERATE & SAVE all species, both figure types
# =============================================================================
# Right-skewed species are easier to read on a log axis; flag them here.
log_species <- c("PHOSPHORUS; TOTAL", "CHLOROPHYLL - A; CORRECTED")

# Boxplots only: drop these stations. droplevels() removes the now-empty
# factor levels so they don't show as blank slots on the x-axis. (Time series
# still use the full `chem` so nothing changes there.)
drop_stations <- c("H3", "H4", "H6")
chem_box <- chem |>
  filter(!station %in% drop_stations) |>
  droplevels()

dir.create("figs3", showWarnings = FALSE)

walk(species_list, function(sp) {
  use_log <- sp %in% log_species
  fname   <- make.names(sp)
  
  ggsave(file.path("figs3", paste0("ts_",  fname, ".png")),
         ts_by_station(chem, sp, log_y = use_log),
         width = 10, height = 7, dpi = 150)
  
  ggsave(file.path("figs3", paste0("box_", fname, ".png")),
         box_by_station(chem_box, sp),   # H3/H4/H6 excluded; outlier zoom
         width = 9, height = 5, dpi = 150)
})

# =============================================================================
# NOTE on censored (below-detection-limit) values
#   ~7,000 rows carry remark flags; those starting with "<" are below-DL and
#   were likely substituted at the detection limit in test_value. They inflate
#   counts at the low end and can pull the median/mean down. To exclude them:
#       chem_dl <- filter(chem, !censored)
#   ...then pass chem_dl to the functions above. Or map remark onto point
#   shape/colour in ts_by_station() to see where censoring concentrates.
# =============================================================================