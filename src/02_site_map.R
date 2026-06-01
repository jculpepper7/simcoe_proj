# 1. Libraries ------------------------------------------------------------

library(tidyverse)
library(here)
library(janitor)
library(sf)
library(sp)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(patchwork)

# 2. Create a data set ----------------------------------------------------


# **2a. Import Simcoe data lat/longs --------------------------------------

sites <- read_csv(
  here('data/simcoe_stations.csv')
) %>% 
  clean_names() %>% 
  select(-description)

#Convert to an SF object for map plotting
lake_pts <- st_as_sf(
  sites,
  coords = c('longitude', 'latitude'),
  crs = 4326,
  agr = 'constant'
) 

# **2b. HydroLAKES polygons for lake shapes -------------------------------

#Create a bounding box to reduce the size of HydroLAKES
#Otherwise, it's a bit too large of a file to work with easily

# Bounding box for southern Ontario
poly_wkt <- 'POLYGON ((
  -75.0 44.0,
  -85.0 44.0,
  -85.0 46.0,
  -75.0 46.0,
  -75.0 44.0
))'

#Read in data from only within the bounding box to limit memory use
test <- st_read(
  dsn = here('data/lake_polys/HydroLAKES_polys_v10.shp'),
  wkt_filter = poly_wkt
) %>% 
  filter(
    Hylak_id == 109230 | Hylak_id == 759 | Hylak_id == 7 | Hylak_id == 8
  ) %>% 
  mutate(
    Lake_name = if_else(
      is.na(Lake_name), 'Paint', Lake_name
    )
  )

# 3. Map ------------------------------------------------------------------

#Create a map layered with:
#1. North American map
#2. HydroLAKES of sites (w/ Great Lakes for reference)
#3. Boxes around the sites for a zoom in of the sampling sites

# **3a. Set up map of North America ---------------------------------------

na <- rnaturalearth::ne_countries(
  scale = "medium", returnclass = "sf") %>%
  select(name, continent, geometry) %>%
  filter(continent == 'North America')


# **3b. Create large map --------------------------------------------------


full_map <- ggplot() +
  ggplot2::geom_sf(data = na, fill = 'forestgreen', alpha = 0.5) +
  ggplot2::geom_sf(data = test, fill = 'blue', color = 'grey25', alpha = 0.5) +
  geom_sf(
    data = lake_pts, 
    colour = 'red',
    size = 3,
    alpha = 0.8, 
    shape = 17
  )+
  geom_sf_text(
    data = lake_pts, 
    aes(label = stn), size = 3, 
    nudge_x = 0.025,
    nudge_y = -0.008
  ) +
  theme_minimal()+
  coord_sf(xlim = c(-79.75, -79), ylim = c(44.15, 44.75), expand = FALSE)+
  xlab('')+
  ylab('')+
  annotation_north_arrow(
    location = 'br',
    which_north = 'true',
    height = unit(1, "cm"),
    width = unit(1, "cm"),
    style = north_arrow_fancy_orienteering,
    pad_y = unit(0.7, 'cm'),
    pad_x = unit(0.9, 'cm')
  )+
  annotation_scale(
    location = "br", # "bl" for bottom left, other options: "tl", "tr", "br"
    width_hint = 0.2 # Scale bar width as a proportion of the map width
  )
full_map

#Save map
# ggsave(
#   here('output/map/sample_sites_map.png'),
#   dpi = 300,
#   width = 6.5,
#   height = 5.5,
#   units = 'in',
#   bg = 'white'
# )

