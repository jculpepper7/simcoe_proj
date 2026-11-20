# ---- Packages ----
library(tidyverse)
library(here)

# ---- Read ----
clim_files <- list.files(here("data/climate"),
                         pattern = "en_climate_daily_ON_6117700_.*\\.csv$",
                         full.names = TRUE)

clim_raw <- clim_files %>%
  map(read_csv, show_col_types = FALSE) %>%
  list_rbind() %>%
  select(date   = `Date/Time`,
         tmax   = starts_with("Max Temp ("),
         tmin   = starts_with("Min Temp ("),
         tmean  = starts_with("Mean Temp ("),
         precip = starts_with("Total Precip ("))

# ---- Winter subset (Nov 1 to Mar 31, complete winters only) ----
winter <- clim_raw %>%
  mutate(date = as.Date(date)) %>%
  filter(month(date) %in% c(11, 12, 1, 2, 3)) %>%
  mutate(start_year    = if_else(month(date) >= 11, year(date), year(date) - 1L),
         winter_label  = paste0(start_year, "-", str_sub(start_year + 1, 3, 4)),
         day_of_winter = as.numeric(date - make_date(start_year, 11, 1)) + 1) %>%
  group_by(winter_label) %>%
  filter(min(date) == make_date(first(start_year), 11, 1),
         max(date) == make_date(first(start_year) + 1, 3, 31),
         sum(!is.na(tmean)) > 0) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(across(c(tmax, tmin, tmean), ~ zoo::na.approx(.x, na.rm = FALSE)),
         precip = replace_na(precip, 0)) %>%
  ungroup()

# ---- Rain/snow partition and cumulative sums ----
winter_cum <- winter %>%
  mutate(f_rain = case_when(tmin >= 0 ~ 1,
                            tmax <= 0 ~ 0,
                            TRUE      ~ tmax / (tmax - tmin)),
         rain = precip * f_rain,
         snow = precip * (1 - f_rain)) %>%
  group_by(winter_label) %>%
  mutate(cum_fdd  = cumsum(-tmean),
         cum_rain = cumsum(rain),
         cum_snow = cumsum(snow)) %>%
  ungroup()

# ---- Reshape to long ----
var_labels <- c(cum_fdd  = "Cum. freezing degree days",
                cum_rain = "Cum. rainfall (mm)",
                cum_snow = "Cum. snowfall (mm SWE)")

winter_long <- winter_cum %>%
  select(winter_label, day_of_winter, all_of(names(var_labels))) %>%
  pivot_longer(all_of(names(var_labels)),
               names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(variable, levels = names(var_labels)))

# ---- Plot ----
focal_winter <- "2025-26"

winters      <- unique(winter_long$winter_label)
winter_colours <- setNames(c("#56B4E9", "#009E73", "#D55E00"), winters)
alpha_values <- setNames(if_else(winters == focal_winter, 1, 0.4), winters)

p_winter <- ggplot(winter_long,
                   aes(x = day_of_winter, y = value,
                       colour = winter_label, alpha = winter_label)) +
  geom_line(linewidth = 1.2) +
  scale_alpha_manual(values = alpha_values) +
  scale_colour_manual(values = winter_colours)+
  facet_wrap(~ variable, ncol = 1, scales = "free_y",
             strip.position = "left",
             labeller = labeller(variable = var_labels)) +
  labs(x = "Day of winter (Nov - March)", y = NULL,
       colour = NULL, alpha = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position  = "top",
        strip.placement  = "outside",
        strip.background = element_blank(),
        strip.text       = element_text(size = 12))

p_winter

ggsave(
  here("figures", "winter_cumulative.png"), 
  p_winter,
  width = 8, 
  height = 9, 
  dpi = 300
)
