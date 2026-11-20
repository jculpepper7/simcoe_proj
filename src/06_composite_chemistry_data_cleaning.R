#The goal of this script is to import the raw composite chemistry data
#from the MECP and clean it into a consistent format
#I also need to apply some data correction measures, based on the 
#MECP metadata (data and metadata here: https://data.ontario.ca/dataset/lake-simcoe-monitoring)


# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------

chem_raw <- read_csv(
  here('data/simcoe_composite_chemistry_1980_2024.csv')
)

# 3. Clean data -----------------------------------------------------------

test <- head(chem_raw)

chem_clean <- chem_raw |> 
  clean_names() |> 
  mutate(
    sample_date = dmy(sample_date),
    station = as.factor(station),
    test_value = if_else(
      test_name %in% c(
        'CHLOROPHYLL - A; CORRECTED',
        'CHLOROPHYLL - A; TOTAL',
        'CHLOROPHYLL - B; TOTAL'
      ) & year<=1985, test_value*1.35, as.numeric(test_value)
    ),
    test_name = as.factor(test_name),
    test_name = make_clean_names(test_name),
  )


# 3. Basic visualizations -------------------------------------------------

#Filter to variables of interest
vars <- chem_clean |> 
  filter(
    test_name %in% c(
      'CARBON; DISSOLVED INORGANIC',
      'CARBON; DISSOLVED ORGANIC',
      'CHLOROPHYLL - A; CORRECTED',
      'CONDUCTIVITY',
      'NITROGEN; AMMONIA+AMMONIUM',
      'NITROGEN; NITRATE+NITRITE',
      'PHOSPHORUS; TOTAL',
      'SILICON; REACTIVE SILICATE'
    )
  )

# write_csv(
#   vars,
#   here('data/chem_var.csv')
# )
# --- 2. Inventory ------------------------------------------------------------
inv <- chem_clean %>%
  group_by(test_name) %>%
  summarise(
    n          = n(),
    n_stations = n_distinct(station),
    units      = paste(unique(unit), collapse = ", "),
    start      = min(sample_date),
    end        = max(sample_date),
    .groups    = "drop"
  ) %>%
  arrange(test_name)
# --- 3. Time series, one panel per species -----------------------------------
ggplot(vars, aes(sample_date, test_value, colour = station)) +
  geom_line(alpha = 0.6) +
  geom_point(size = 0.8, alpha = 0.7) +
  facet_wrap(~ test_name, scales = "free_y") +
  labs(x = NULL, y = NULL, colour = "Station") +
  theme_bw()

# --- 4. Distribution by station ----------------------------------------------
ggplot(vars, aes(station, test_value)) +
  geom_boxplot(outlier.size = 0.6) +
  facet_wrap(~ test_name, scales = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# --- 6. Interannual spread (uses your `year` column) -------------------------
ggplot(vars |> filter(station == 'K42'), aes(factor(year), test_value)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ station, scales = "free_y", labeller = label_wrap_gen(width = 22)) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6))
