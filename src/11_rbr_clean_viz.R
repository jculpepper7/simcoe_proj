#import raw RBR maestro and concerto data
#clean data to have only under-ice values
#Produce simple vizualizations for Simcoe report


# 1. Library --------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------


# **2a. Maestro data ------------------------------------------------------

rbr_m1 <- read_csv(
  here('data/rbr_maestro/KB_2026.02.07.csv')
)
rbr_m2 <- read_csv(
  here('data/rbr_maestro/KB_2026.02.13.csv')
)
rbr_m3 <- read_csv(
  here('data/rbr_maestro/KB_2026.02.21.csv')
)
rbr_m4 <- read_csv(
  here('data/rbr_maestro/KB_2026.02.26.csv')
)

# **2b. Concerto data -----------------------------------------------------

rbr_c1 <- read_csv(
  here('data/rbr_concerto/KB_concerto_2026.02.07.csv')
)
rbr_c2 <- read_csv(
  here('data/rbr_concerto/KB_concerto_2026.02.13.csv')
)
rbr_c3 <- read_csv(
  here('data/rbr_concerto/KB_concerto_2026.02.21.csv')
)
rbr_c4 <- read_csv(
  here('data/rbr_concerto/KB_concerto_2026.02.26.csv')
)



# 3. Combine data ---------------------------------------------------------

rbr_m <- rbr_m1 |> 
  bind_rows(rbr_m2,rbr_m3,rbr_m4)

rbr_c <- rbr_c1 |> 
  bind_rows(rbr_c2,rbr_c3,rbr_c4)


# 4. Clean data -----------------------------------------------------------

rbr_m_clean <- rbr_m |> 
  clean_names() |> 
  select(-temperature_5) |> 
  rename(temperature = temperature_2) |> 
  mutate(
    date = as_date(time),
    par = if_else(
      par < 0, NA_real_, par
    )
  ) |> 
  group_by(date) |> 
  filter(
    depth>0.5,
  ) |> 
  arrange(time)



# 5. Plot RBR Maestro -----------------------------------------------------
#Problem with the downcast on Feb. 7. It jumps too much.
#Going to use the upcast for that date. Not ideal, but looks better.

# ---- Settings ----
upcast_dates <- as.Date("2026-02-07")  # dates where the upcast is used
smooth_span <- 0.1  # smaller = follows thermocline/DCM features more closely


var_labels <- c(
  chlorophyll_a = "Chl-a\n(µg/L)",
  dissolved_o2_saturation = "DO saturation\n(%)",
  par = "PAR\n(µmol/m²/s)",
  temperature = "Temperature\n(°C)"
)

# ---- Prep: select cast direction by date ----
profiles <- rbr_m_clean %>%
  arrange(date, time) %>%
  group_by(date) %>%
  mutate(cast = if_else(row_number() <= which.max(depth), "down", "up")) %>%
  ungroup() %>%
  filter(if_else(as.Date(date) %in% upcast_dates, cast == "up", cast == "down"),
         depth > 0.2) %>%
  filter(!(as.Date(date) == as.Date("2026-02-07") & depth > 30))

# ---- Reshape to long ----
profiles_long <- profiles %>%
  select(date, time, depth, all_of(names(var_labels))) %>%
  pivot_longer(all_of(names(var_labels)),
               names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(variable, levels = names(var_labels)),
         date     = factor(date))

# ---- Plot ----
p_profiles <- ggplot(profiles_long, aes(x = value, y = depth)) +
  geom_point() +
  geom_smooth(
    method = "loess", 
    formula = y~x, orientation = "y",
    se = FALSE, 
    span = smooth_span,
    method.args = list(degree = 1, family = "symmetric"),
    # colour = "#1f78b4", 
    # linewidth = 0.8
  ) +
  scale_y_reverse() +
  facet_grid(
    date ~ variable, scales = "free_x", 
    # switch = "x",
    labeller = labeller(variable = var_labels)
  ) +
  labs(x = NULL, y = "Depth (m)") +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "white", colour = NA),
    strip.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )+
  scale_x_continuous(
    breaks = scales::breaks_pretty(n=3)
  )

p_profiles

# ggsave(
#   here("figures", "rbr_profiles.png"), 
#   p_profiles,
#   width = 10, 
#   height = 9, 
#   dpi = 300
# )


# 6. Plot RBR Concerto ----------------------------------------------------

rbr_c_clean <- rbr_c |> 
  clean_names() |> 
  select(
    time,
    depth,
    specific_conductivity
  ) |> 
  filter(
    depth > 0.25
  ) |> 
  mutate(
    date = as_date(time)
  )

# ---- Settings ----
smooth_span <- 0.1

cond_labels <- c(specific_conductivity = "Specific conductivity\n(µS/cm)")

# ---- Prep: keep downcast only ----
cond_profiles <- rbr_c_clean %>%
  group_by(date) %>%
  filter(row_number() <= which.max(depth), depth > 0.2) %>%
  ungroup()

# ---- Reshape to long ----
cond_long <- cond_profiles %>%
  select(date, depth, all_of(names(cond_labels))) %>%
  pivot_longer(all_of(names(cond_labels)),
               names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(variable, levels = names(cond_labels)),
         date     = factor(date))

# ---- LOWESS smooths ----
cond_smooth <- cond_long %>%
  filter(!is.na(value)) %>%
  arrange(date, variable, depth) %>%
  group_by(date, variable) %>%
  reframe(as_tibble(lowess(depth, value, f = smooth_span))) %>%
  rename(depth = x, value = y)

# ---- Plot ----
p_cond <- ggplot(cond_long, aes(x = value, y = depth)) +
  geom_point() +
  geom_path(data = cond_smooth, colour = "blue", linewidth = 1) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_y_reverse() +
  facet_grid(date ~ variable, scales = "free_x",
             labeller = labeller(variable = cond_labels)) +
  labs(x = NULL, y = "Depth (m)") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "white", colour = NA),
        strip.text       = element_text(size = 10),
        panel.grid.minor = element_blank())

p_cond

# ggsave(
#   here("figures", "rbr_conductivity.png"), 
#   p_cond,
#   width = 3.5, 
#   height = 9, 
#   dpi = 300
# )
