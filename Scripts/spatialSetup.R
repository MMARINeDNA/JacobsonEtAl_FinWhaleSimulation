library(sf)
library(ggplot2)

load("./ProcessedData/box.RData") # created in ???
load("./ProcessedData/coastline.RData") # created in getCoastline.R

area <- st_as_sfc(box)

ggplot() +
  geom_sf(data = area) +
  coord_sf(crs = 32610) +
  geom_sf(data = stations, color = "red") +
  geom_sf(data = coastline, alpha = 0.5) +
  theme_minimal()

rect_sf <- area
isobath_sf <- coastline

install.packages("lwgeom")
library(lwgeom)
rect_split <- lwgeom::st_split(rect_sf, isobath_sf) %>%
  st_collection_extract("POLYGON")

study_area <- rect_split[1]

ggplot() +
  geom_sf(data = study_area) +
  geom_sf(data = stations, color = "red") +
  theme_minimal()

save(study_area, file = "./ProcessedData/study_area.RData")
