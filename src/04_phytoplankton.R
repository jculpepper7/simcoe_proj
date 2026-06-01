
# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)


# 2. Import data ----------------------------------------------------------

phyto <- read_csv(
  here('data/simcoe_phytoplankton_biovolume.csv')
) %>% 
  clean_names() %>% 
  select(
    everything(),
    total_biovolume_mm3_l = total_biovolume_mm3l_1,
    -c(x11,x12)
  ) %>% 
  mutate(
    station = as.factor(station)
  )


# 3. Basic data viz -------------------------------------------------------

phyto_plt <- ggplot(data = phyto) +
  geom_point(
    mapping = aes(x = year, y = total_biovolume_mm3_l)
  )+
  facet_wrap(~station, scales = 'free_y')+
  labs(x = 'Date', y = expression(Total~Biovolume~(mm^3~L^-1)))+
  theme_classic()+
  theme(
    text = element_text(size = 14),
    strip.background = element_blank(),
    strip.text = element_text(size = 18)
  )
phyto_plt  

ggsave(
  plot = phyto_plt,
  here('output/phytp/phyto_all_plt.png'),
  dpi = 300,
  width = 12.5,
  height = 9,
  units = 'in'
)
