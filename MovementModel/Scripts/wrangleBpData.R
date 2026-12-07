library(stars)
library(tidyr)
library(dplyr)
library(starsExtra)
library(raster)
library(sfheaders)
library(pracma)

# script to take a .csv file from EB with columns for lat midpoint, lon midpoint, and 
# density, and turn it into a matrix representing a regularized grid in UTM 

BpDensity <- read.csv(file = "./Data/Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv") %>%
  filter(mlat>42, mlat<48, mlon-360 > -130) # 60 lats and 71 lons

# calculate abundance
Nhat <- sum(BpDensity$Bp.2018Avg.Dens*10*10)

bp_df <- data.frame("Lon" = BpDensity$mlon - 360, 
                    "Lat" = BpDensity$mlat, 
                    "Density" = BpDensity$Bp.2018Avg.Dens)

dfr <- rasterFromXYZ(bp_df, crs = "WGS84")  # Convert first two columns as lon-lat and third as value 60 x 71 x 1  
# note the extent(dfr) is slightly larger than the extent of BpDensity, so cells have been created around midpoints

bp_stars <- st_as_stars(dfr)
bp_stars_utm <- st_transform(bp_stars, crs = 32610)

grid <- st_make_grid(bp_stars_utm, cellsize = 1000, square = TRUE)

grid_stars <- st_as_stars(grid) # x 236, y 276

save(grid_stars, file = "./Data/grid_stars.R")

bp_newgrid <- st_warp(bp_stars_utm, grid_stars)

bp_bbox <- st_bbox(bp_newgrid)

bp_matrix <- layer_to_matrix(bp_newgrid) # rows represent y axis, columns represent x axis dim = 276 x 236


bp_matrix <- replace(bp_matrix, is.na(bp_matrix), 0)

ydim <- dim(bp_matrix)[1]
xdim <- dim(bp_matrix)[2]

xmin <- bp_bbox$xmin
ymin <- bp_bbox$ymin
xmax <- bp_bbox$xmax
ymax <- bp_bbox$ymax

xvals <- seq(xmin, xmax, length.out = (xdim*2)+1)[seq(2,xdim*2,by=2)]
yvals <- seq(ymax, ymin, length.out = (ydim*2)+1)[seq(2,ydim*2,by=2)]

bp_mat <- bp_matrix[nrow(bp_matrix):1,]
xasc <- xvals
yasc <- rev(yvals)


# visual check that matrix is the right orientation

grid.df <- expand.grid(xasc, yasc)
w <- sapply(1:nrow(grid.df), function(pp) interp2(x=xasc, y=yasc, Z=bp_mat, 
                                                  xp=grid.df[pp,1], yp=grid.df[pp,2], "nearest"))
grid.df.bp <- grid.df
ggplot(grid.df) + geom_point(aes(x=Var1, y=Var2, color = w)) 



save(bp_mat, file = "./Data/bp_mat.RData")
save(xasc, file = "./Data/bp_xasc.RData")
save(yasc, file = "./Data/bp_yasc.RData")


interp2(x=xvals, y=rev(yvals), Z = bp_matrix, 
        xp = 200000, yp = 5350000, "nearest")


bp_pdf <- data.frame("X" = rep(xvals, each = ydim), 
                  "Y" = rep(yvals, times = xdim), 
                  "BpDensity" = as.vector(bp_matrix))

ggplot(bp_pdf) +
  geom_point(aes(x=X, y = Y, color = BpDensity)) +
  coord_equal() +
  scale_colour_continuous(type = "viridis")

# both_xmin <- -77605.01
# both_ymin <- 4659576.4
# both_xmax <- 429809.3 
# both_ymax <- 5351363.0
# 
# bp_mat <- bp_matrix[,which(xvals > both_xmin & xvals < both_xmax)]
# bp_mat <- bp_mat[which(yvals>both_ymin & yvals<both_ymax),]

bp_mat <- replace(bp_matrix, is.na(bp_matrix), 0)

#xvals <- xvals[which(xvals > both_xmin & xvals < both_xmax)]
#yvals <- yvals[which(yvals>both_ymin & yvals<both_ymax)]

#pdf <- data.frame("X" = rep(xvals, each = nrow(bp_mat)), 
#                  "Y" = rep(yvals, times = ncol(bp_mat)), 
#                  "BpDensity" = as.vector(bp_mat))

#ggplot(pdf) +
#  geom_point(aes(x=X, y = Y, color = BpDensity)) +
#  coord_equal() +
#  scale_colour_continuous(type = "viridis")

ggplot(bp_pdf) +
  geom_tile(aes(x=X, y=Y, fill=BpDensity))

bp_test <- raster::rasterFromXYZ(bp_pdf)
bp_mat2 <- as.matrix(bp_test)


bp_image <- bp_pdf %>% 
  arrange(Y) %>%
  pivot_wider(names_from = Y, values_from = BpDensity)

bp_mat <- as.matrix(bp_image[,2:ncol(bp_image)])

xasc <- sort(xvals)
yasc <- sort(yvals)

save(bp_mat, file = "./Data/bp_mat.RData")
save(xasc, file = "./Data/bp_xasc.RData")
save(yasc, file = "./Data/bp_yasc.RData")

