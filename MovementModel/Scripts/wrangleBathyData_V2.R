

bathy <- getNOAA.bathy(-130, -122, 42, 52, resolution = 0.5) 

bathy_raster <- as.raster(bathy)



bathy_stars <- st_as_stars(bathy_raster)

bathy_stars_utm <- st_transform(bathy_stars, crs = 32610)

load("./Data/grid_stars.R")

bathy_newgrid <- st_warp(bathy_stars_utm, grid_stars)

bathy_bbox <- st_bbox(bathy_newgrid)

bathy_matrix <- layer_to_matrix(bathy_newgrid) # rows represent y axis, columns represent x axis dim = 276 x 236

bathy_matrix <- replace(bathy_matrix, is.na(bathy_matrix), 0)

bydim <- dim(bathy_matrix)[1]
bxdim <- dim(bathy_matrix)[2]

bxmin <- bathy_bbox$xmin
bymin <- bathy_bbox$ymin
bxmax <- bathy_bbox$xmax
bymax <- bathy_bbox$ymax

bxvals <- seq(bxmin, bxmax, length.out = (bxdim*2)+1)[seq(2,bxdim*2,by=2)]
byvals <- seq(bymax, bymin, length.out = (bydim*2)+1)[seq(2,bydim*2,by=2)]

bathy_mat <- bathy_matrix[nrow(bathy_matrix):1,]
bxasc <- bxvals
byasc <- rev(byvals)



bathy.grid.df <- expand.grid(bxasc, byasc)
bw <- sapply(1:nrow(bathy.grid.df), function(pp) interp2(x=bxasc, y=byasc, Z=bathy_mat, 
                                                  xp=bathy.grid.df[pp,1], yp=bathy.grid.df[pp,2], "nearest"))

bathy.grid.df$bw <- bw
grid.df.bathy <- bathy.grid.df
ggplot(grid.df.bathy) + geom_point(aes(x=Var1, y=Var2, color = bw)) 

bathy_mat <- -1*bathy_mat

save(bathy_mat, file = "./Data/bathy_mat.RData")
save(bxasc, file = "./Data/bathy_xasc.RData")
save(byasc, file = "./Data/bathy_yasc.RData")
