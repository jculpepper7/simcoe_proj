#This script cleans datasets from the raw state downloaded from the 
#Ministry of Environment, Conservation, and Parks


# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------

#Chemistry
chem <- read_csv(here('data/simcoe_discrete_chemistry_1989_2024.csv'))

#Temperature and Dissolved Oxygen
temp_do <- read_csv(here('data/simcoe_temp_dissolved_oxygen_1980_2024.csv'))

#Secchi Depth
secchi <- read_csv(here('data/simcoe_secchi_1980_2024.csv'))

#Phytoplankton
phyto <- read_csv(here('data/simcoe_phytoplankton_biovolume.csv'))

#Zooplankton
zoop <- read_csv(here('data/simcoe_zooplankton.csv'))

#Bythotrephes
bytho <- read_csv(here('data/simcoe_bythotrephes.csv'))

# 3. Clean data -----------------------------------------------------------

#**3a. Chemistry----
chem_clean <- chem %>% 
  clean_names() %>% 
  mutate(
    station = as.factor(station),
    sample_date = dmy(sample_date),
    year = as.factor(year),
    test_name = as.factor(str_to_lower(test_name)),
    test_code = as.factor(test_code)
  ) %>% 
  filter(
    remark != '<' | is.na(remark)
  )

#Check for remark codes in case of unusable or unreliable values
# chem_remark <- chem_clean %>%
#   filter(
#     remark == '<'
#   )
#I'm going to remove the values with '<' because the values can
# be quite high (e.g., Fe = 30 ug/L).The other Fe values are much lower.
#Also, I'm unlikely to use these metals e.g., beryllium, silver, etc. 
#The values are all the same values repeated. It must have something
#to do with detection limits. Ask Joelle and Claire about it.
#But again, unlikely that we'll need these metals for our analysis.
#Maybe they'll be more important for Lorena's work, so I'll let her know.

#**3b. Secchi----
secchi_clean <- secchi %>% 
  clean_names() %>% 
  mutate(
    station = as.factor(stn),
    sample_date = dmy(sample_date),
    year = as.factor(year)
  ) %>% 
  select(
    -stn
  )

#**3c. Temp & DO----
temp_do_clean <- temp_do %>% 
  clean_names() %>% 
  mutate(
    station = as.factor(stn),
    sample_date = dmy(sample_date)
  ) %>% 
  select(
    -stn
  )

#**3d. Phyto biovol----
phyto_clean <- phyto %>% 
  clean_names() %>% 
  select(
    -c(x11,x12)
  )

#**3e. Zoop----
zoop_clean <- zoop %>% 
  clean_names() %>% 
  select(
    station = stn, everything()
  ) %>% 
  mutate(
    date = dmy(date),
    species = str_to_lower(species)
  )

#**3f. Bytho----
bytho_clean <- bytho %>% 
  clean_names() %>% 
  select(
    station, everything()
  ) %>% 
  mutate(
    date = dmy(date),
    species = str_to_lower(species)
  )

# 4. Write clean data -----------------------------------------------------

#**4a. Cleaned chem data----
write_csv(
  chem_clean,
  here('data/clean/chem_clean.csv')
)

#**4b. Clean secchi data----
write_csv(
  secchi_clean,
  here('data/clean/secchi_clean.csv')
)

#**4c. Clean temp & DO data----
write_csv(
  temp_do_clean,
  here('data/clean/temp_do_clean.csv')
)

#**4d. Clean phyto biovolume data----
write_csv(
  phyto_clean,
  here('data/clean/phyto_biovol_clean.csv')
)

#**4e. Clean zoop count data----
write_csv(
  zoop_clean,
  here('data/clean/zoop_count_clean.csv')
)

#**4f. Clean bytho count data----
write_csv(
  bytho_clean,
  here('data/clean/bytho_count_clean.csv')
)
