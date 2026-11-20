# The goal of this script is lake hypsography extraction 
# from a color-banded bathymetric map (North et al., 2013: 10.5268/IW-3.1.529)

#Additional information on extracting lake hypsography from 
#bathymetrc pdfs located here: "https://conservancy.umn.edu/items/555df6b2-5924-45b5-82fa-eb0e3d7a1505"
# install.packages("png")

library(png)
library(tidyverse)

# ============================================================
# MANUAL INPUTS -- change these for every new map / basin
# ============================================================

image_path <- here("data/simcoe_bathy.png")

# --- 1. Axis calibration: two tick marks per axis, known real-world coords ---
x_tick_px  <- c(164, 659)
x_tick_val <- c(610000, 640000)
y_tick_px  <- c(43, 702)
y_tick_val <- c(4940000, 4900000)
# Note: these pixel positions assume 0-indexed columns/rows (as you'd get
# inspecting the image in Python). R's arrays are 1-indexed, so there's a
# ~1-pixel offset if you reuse Python-derived tick positions directly --
# negligible for area calculations. If you find your tick positions using
# R directly (e.g. via the pixel-scanning snippet in the HOWTO), they'll
# already be correctly 1-indexed and this doesn't matter.

# --- 2. Legend colors: shallowest -> deepest ---
depth_bins <- tribble(
  ~min_depth, ~max_depth, ~R,  ~G,  ~B,
  0,  5,  211, 236, 242,
  5,  10, 181, 219, 239,
  10, 15, 145, 200, 232,
  15, 20, 104, 177, 222,
  20, 25, 80,  154, 211,
  25, 30, 69,  124, 193,
  30, 35, 55,  95,  178,
  35, 40, 38,  70,  164,
  40, 99, 18,  39,  145
)

# --- 3. Region to classify, in pixel coords: (x0, x1, y0, y1) ---
plot_box_px   <- c(60, 781, 30, 799)
legend_box_px <- c(395, 790, 715, 800)   # set to NULL if no legend to exclude

# --- 4. Known total area for this region (km2), for rescale/validation ---
known_total_area_km2 <- 722.0

# --- 5. Optional sub-region clip in real-world easting (NA = whole box) ---
clip_easting_max <- NA_real_   # e.g. 618242

# --- 6. Color-match distance threshold ---
dist_threshold <- 40

# ============================================================
# PIPELINE -- shouldn't need to change anything below this line
# ============================================================

px_per_m <- function() {
  mx <- (x_tick_px[2] - x_tick_px[1]) / (x_tick_val[2] - x_tick_val[1])
  my <- (y_tick_px[2] - y_tick_px[1]) / (y_tick_val[2] - y_tick_val[1])
  if (abs(abs(mx) - abs(my)) / abs(mx) > 0.05) {
    warning("x/y pixel scales disagree by >5% -- double-check tick coordinates")
  }
  abs(mx)
}

px_to_easting <- function(px) {
  x_tick_val[1] + (px - x_tick_px[1]) * (x_tick_val[2] - x_tick_val[1]) / (x_tick_px[2] - x_tick_px[1])
}

load_and_classify <- function(save_qa_path = NULL) {
  img <- readPNG(image_path) * 255   # array [row=y, col=x, channel], 0-255
  ppm <- px_per_m()
  area_per_px_km2 <- (1 / ppm)^2 / 1e6
  
  x0 <- plot_box_px[1]; x1 <- plot_box_px[2]
  y0 <- plot_box_px[3]; y1 <- plot_box_px[4]
  
  grid <- expand.grid(x = (x0 + 1):x1, y = (y0 + 1):y1)
  xs <- grid$x; ys <- grid$y
  
  if (!is.null(legend_box_px)) {
    lx0 <- legend_box_px[1]; lx1 <- legend_box_px[2]
    ly0 <- legend_box_px[3]; ly1 <- legend_box_px[4]
    in_legend <- xs > lx0 & xs <= lx1 & ys > ly0 & ys <= ly1
    xs <- xs[!in_legend]; ys <- ys[!in_legend]
  }
  
  if (!is.na(clip_easting_max)) {
    eastings <- px_to_easting(xs)
    keep2 <- eastings <= clip_easting_max
    xs <- xs[keep2]; ys <- ys[keep2]
  }
  
  pix <- cbind(
    r = img[cbind(ys, xs, 1)],
    g = img[cbind(ys, xs, 2)],
    b = img[cbind(ys, xs, 3)]
  )
  
  ref_colors <- rbind(as.matrix(depth_bins[, c("R", "G", "B")]), c(255, 255, 255))
  n_ref <- nrow(ref_colors)
  
  dists <- matrix(NA_real_, nrow(pix), n_ref)
  for (i in seq_len(n_ref)) {
    dists[, i] <- sqrt((pix[, "r"] - ref_colors[i, 1])^2 +
                         (pix[, "g"] - ref_colors[i, 2])^2 +
                         (pix[, "b"] - ref_colors[i, 3])^2)
  }
  assign <- max.col(-dists, ties.method = "first")   # index of minimum distance
  mindist <- dists[cbind(seq_len(nrow(dists)), assign)]
  valid <- mindist <= dist_threshold
  
  counts <- table(factor(assign[valid], levels = seq_len(n_ref)))
  bin_area_raw <- as.numeric(counts[seq_len(nrow(depth_bins))]) * area_per_px_km2
  
  if (!is.null(save_qa_path)) {
    qa <- img
    chosen <- ref_colors[assign, , drop = FALSE]
    chosen[!valid, ] <- matrix(c(255, 0, 0), nrow = sum(!valid), ncol = 3, byrow = TRUE)
    qa[cbind(ys, xs, 1)] <- chosen[, 1] / 255
    qa[cbind(ys, xs, 2)] <- chosen[, 2] / 255
    qa[cbind(ys, xs, 3)] <- chosen[, 3] / 255
    writePNG(qa[, , 1:3], save_qa_path)
    message("QA overlay saved to ", save_qa_path, " -- inspect before trusting the results")
  }
  
  bin_area_raw
}

build_hypsography <- function(bin_area_raw) {
  scale <- known_total_area_km2 / sum(bin_area_raw)
  bin_area_scaled <- bin_area_raw * scale
  message(sprintf(
    "Rescale factor applied: %.3f  (raw classified total %.1f km2 -> %.1f km2)",
    scale, sum(bin_area_raw), known_total_area_km2
  ))
  
  depths <- depth_bins$min_depth
  cum_area <- numeric(length(depths))
  running <- known_total_area_km2
  for (i in seq_along(depths)) {
    cum_area[i] <- running
    running <- running - bin_area_scaled[i]
  }
  list(depths = depths, cum_area = cum_area)
}

interpolate_and_validate <- function(depths, cum_area, known_mean_depth_m = NA) {
  max_depth <- max(depths)
  depths_1m <- 0:max_depth
  area_1m <- approx(depths, cum_area, xout = depths_1m, rule = 2)$y
  
  vol_km3 <- sum((head(area_1m, -1) + tail(area_1m, -1)) / 2 * diff(depths_1m)) / 1000
  mean_depth <- vol_km3 * 1000 / known_total_area_km2
  message(sprintf("Estimated volume: %.3f km3   Implied mean depth: %.1f m", vol_km3, mean_depth))
  if (!is.na(known_mean_depth_m)) {
    pct_off <- 100 * (mean_depth - known_mean_depth_m) / known_mean_depth_m
    message(sprintf("Literature mean depth: %.1f m  (%+.1f%% difference)", known_mean_depth_m, pct_off))
  } else {
    message("--> compare this to a published mean depth/volume for your lake/basin as a sanity check")
  }
  
  tibble(
    depth_m = depths_1m,
    area_m2 = round(area_1m * 1e6),
    area_km2 = round(area_1m, 3)
  )
}

# ============================================================
# RUN
# ============================================================

bin_area_raw <- load_and_classify(save_qa_path = "qa_overlay.png")
result <- build_hypsography(bin_area_raw)
df <- interpolate_and_validate(result$depths, result$cum_area)
write.csv(df, "hypsography_output.csv", row.names = FALSE)
print(df, n = Inf)

ggplot(df, aes(x = area_km2, y = depth_m)) +
  geom_path(color = "#1f5fa8", linewidth = 1) +
  scale_y_reverse() +
  labs(x = "Lake surface area (km\u00b2)", y = "Depth (m)",
       title = "Digitized hypsographic curve") +
  theme_minimal()
ggsave("hypsographic_curve.png", width = 5.5, height = 6, dpi = 150)