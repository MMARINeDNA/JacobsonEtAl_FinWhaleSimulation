
# Script to read in whale particle locations, 
# combine whales into a single df,
# add info on depth bins and UTM lat/lon

n_hours <- 121 # works for 1, 97, or 121

library(sf)
library(dplyr)
library(ks)
library(here)
library(ggplot2)
library(stringr)

# get info on whales that did make it to N = 120 hours
if(n_hours == 97){
load("./ProcessedData/BpLocs_1-729.RData")} else {
  if(n_hours == 121){load("./ProcessedData/BpLocs_1-548.RData")}
}

IDok <- BpLocs$ID 

# combine particle locations from 750 whales

all_dat <- readRDS(here("ProcessedData","1_Combined_whale_eDNA.rds")) %>%
  filter(hour == n_hours)

# NOTE that Time is release time, hour is timestamp corresponding to the xyz loc
# Particle has values 1-100 for each release

for (i in 2:15){ 
  
  new_dat <- readRDS(here(paste0("ProcessedData/",i, "_Combined_whale_eDNA.rds"))) %>%
    filter(hour == n_hours)
  all_dat <- rbind(all_dat, new_dat)
}

# exclude any whales/particles that leave the boundary of the model?
# -130W, -122W, 42N, 52N
# 32/500 whales have particles that are outside the boundary at some point

# exclude all particles from whales that didn't make it to 120 hours

all_dat <- all_dat %>%
  mutate(ID = as.numeric(str_split_i(whale, "W", i = 2))) %>%
  filter(ID %in% IDok)

# First, summarize depths into bins.
depths <- seq(0,500,by=10)
all_dat <- all_dat %>% mutate(depth_bin = -z,
                              depth_bin = ifelse(depth_bin<0,-0.01,depth_bin))
all_dat$depth_bin = depths[cut(all_dat$depth_bin,breaks=depths,labels=FALSE)]

# transform coordinates to UTM

all_dat_sf <- st_as_sf(x = all_dat,
                       coords = c("lon", "lat"),
                       crs = 4326)
all_dat_utm <-st_transform(all_dat_sf,
                           crs = 32610)

all_dat <- cbind(all_dat,st_coordinates(all_dat_utm)) %>% mutate(X_km = X/1000,Y_km=Y/1000)

# rename this thing
# only keep particles released in the first n_hours
particle_locs <- all_dat %>%
  filter(Time %in% 1:n_hours)

# and save
save(particle_locs, file = paste0("./ProcessedData/particle_locs_", n_hours, "hrs.RData"))
