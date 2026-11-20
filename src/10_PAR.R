#PAR for winter of 2026 (Feb - March of 2026)


# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------

par <- read_csv(
  here('data/par.csv')
)


# 3. Clean data -----------------------------------------------------------

#import and average data by depth
#6 values were taken per depth (one every 10 seconds)

par_clean <- par |>
  clean_names() |> 
  select(station, date, depth, par, air) |> 
  filter(station == 'KB42') |> 
  mutate(
    station = as.factor(station),
    date = dmy(date)
  ) |> 
  group_by(station, date, depth) |> 
  summarise(
    par_mean = mean(par, na.rm = T),
    air_mean = mean(air, na.rm = T)
  ) |> 
  arrange(date, depth)
  
