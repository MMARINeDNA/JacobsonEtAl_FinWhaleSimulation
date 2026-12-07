
library(raster)
library(pracma) # use for 2D linear interpolation
library(statmod) # rinvGauss
library(mgcv) # in.out
library(oce) # interpBarnes
library(ggplot2)
library(sf)
library(tidyr)
library(dplyr)

load("./Results/PacNWBp_501-750.RData")

N <- 750 # number of whales

df <- data.frame()

for (n in 501:N){
  
  w.df <- as.data.frame(loop.array[,,n])
  names(w.df) <- c("X", "Y", "Z", "Displacement", "Cumulative.Time", "Dive.Dur", "Surface.Dur", 
                   paste0("D.", seq(10,400,by=10), ".m"))
  #w.df$Time <- seq(30, nrow(w.df)*30, length.out = nrow(w.df))
  w.df$Z <- NA
  w.df$ID <- n
  df <- rbind.data.frame(df, w.df)
  
}



#pts <- st_multipoint(x = matrix(c(df$X, df$Y, df$Z), 
#                                nrow = nrow(df), ncol = 3), dim = "XYZ")
#df$X <- df$X*1000
#df$Y <- df$Y*1000
pts <- st_as_sf(df, coords = c("X", "Y"))
st_crs(pts) <- 32610

df.dd <- st_transform(pts, crs = "WGS84")

ggplot() +
  geom_sf(data=df.dd) 


df$Lon <- st_coordinates(df.dd)[,1]
df$Lat <- st_coordinates(df.dd)[,2]

df <- df[,-48]

save(df, file = "./Results/PacNWBpTracks_1-750.RData")
write.csv(df, file = "./Results/PacNWBpTracks_1-750.csv")

# plot tracks with original density surface

usa <- map_data("state")
wa <- usa[which(usa$region == "washington"),]
or <- usa[which(usa$region == "oregon"),]

odf <- read.csv("./Data/Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv")

both_xmin <- -77605.01
both_ymin <- 4659576.4
both_xmax <- 429809.3 
both_ymax <- 5351363.0

bbox_df <- data.frame("X" = c(both_xmin, both_xmin, both_xmax, both_xmax, both_xmin),
                      "Y" = c(both_ymin, both_ymax, both_ymax, both_ymin, both_ymin))

bbox_pts <- st_as_sf(bbox_df, coords = c("X", "Y"))
st_crs(bbox_pts) <- 32610

bbox_dd <- st_transform(bbox_pts, crs = "WGS84")

bbox_df$Lon <- st_coordinates(bbox_dd)[,1]
bbox_df$Lat <- st_coordinates(bbox_dd)[,2]

ggplot(odf[which(odf$mlat>42),]) +
  geom_point(aes(x=mlon-360, y = mlat, color = Bp.2018Avg.Dens)) +
  scale_color_continuous(type = "viridis")+
  coord_map() +
#  geom_polygon(data = wa, aes(x=long, y=lat, group=group), fill = "lightgray") +
#  geom_polygon(data = or, aes(x=long,y = lat, group = group), fill ="lightgray") +
  geom_polygon(data = bbox_df, aes(x=Lon, y = Lat), color = "red", fill = NA) +
  geom_path(data = df, aes(x=Lon,y=Lat,group=ID), color = "red") +
  theme_bw()

