# The goal of this script is some initial data exploration with the 
# secchi data, including summary stats and basic visualizations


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


# 3. Full time series viz -------------------------------------------------

secchi_plt <- ggplot(data = secchi) +
  geom_point(
    mapping = aes(x = sample_date, y = secchi_depth_meter)
  )+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = 'Secchi Disk Depth (m)')+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
secchi_plt  

# ggsave(
#   plot = secchi_plt,
#   here('output/secchi/secchi_all_plt.png'),
#   dpi = 300,
#   width = 12.5,
#   height = 9,
#   units = 'in'
# )


# 4. Summary stat df ------------------------------------------------------

secchi_sum <- secchi %>% 
  group_by(station, year) %>% 
  summarise(
    secchi_mean = mean(secchi_depth_meter, na.rm = T),
    secchi_min = min(secchi_depth_meter, na.rm = T),
    secchi_max = max(secchi_depth_meter, na.rm = T),
    secchi_sd = sd(secchi_depth_meter, na.rm = T)
  ) %>% 
  ungroup() %>% 
  mutate(
    year = as.numeric(as.character(year))
  )


# 5. Secchi time series plots ---------------------------------------------

#**5a. Mean TS plot----
secchi_mean_plt <- ggplot(data = secchi_sum) +
  geom_point(
    mapping = aes(x = year, y = secchi_mean)
  )+
  # geom_smooth(aes(x = year, y = secchi_mean))+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = 'Secchi Disk Depth (m)')+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
secchi_mean_plt  

ggsave(
  plot = secchi_mean_plt,
  here('output/secchi/secchi_mean_plt.png'),
  dpi = 300,
  width = 12.5,
  height = 9,
  units = 'in'
)

#**5b. Min TS plot----
secchi_min_plt <- ggplot(data = secchi_sum) +
  geom_point(
    mapping = aes(x = year, y = secchi_min)
  )+
  # geom_smooth(aes(x = year, y = secchi_mean))+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = 'Secchi Disk Depth (m)')+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
secchi_min_plt  

ggsave(
  plot = secchi_min_plt,
  here('output/secchi/secchi_min_plt.png'),
  dpi = 300,
  width = 12.5,
  height = 9,
  units = 'in'
)

#**5c. Max TS plot----
secchi_max_plt <- ggplot(data = secchi_sum) +
  geom_point(
    mapping = aes(x = year, y = secchi_max)
  )+
  # geom_smooth(aes(x = year, y = secchi_mean))+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = 'Secchi Disk Depth (m)')+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
secchi_max_plt  

ggsave(
  plot = secchi_max_plt,
  here('output/secchi/secchi_max_plt.png'),
  dpi = 300,
  width = 12.5,
  height = 9,
  units = 'in'
)

#**5d. Std Dev TS plot----
secchi_sd_plt <- ggplot(data = secchi_sum) +
  geom_point(
    mapping = aes(x = year, y = secchi_sd)
  )+
  # geom_smooth(aes(x = year, y = secchi_mean))+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = 'Secchi Disk Depth (m)')+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
secchi_sd_plt  

ggsave(
  plot = secchi_sd_plt,
  here('output/secchi/secchi_sd_plt.png'),
  dpi = 300,
  width = 12.5,
  height = 9,
  units = 'in'
)

# 6. Summary stats --------------------------------------------------------

secchi_sum_stat <- secchi %>%
  group_by(station) %>%
  summarise(
    
  )
  
