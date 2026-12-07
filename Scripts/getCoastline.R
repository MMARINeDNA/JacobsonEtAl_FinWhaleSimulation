# Load required libraries
library(marmap)
library(sf)
library(dplyr)

# Define the bounding box for the U.S. West Coast
lon_min <- -126
lon_max <- -123
lat_min <- 40
lat_max <- 49

# Download bathymetry data (from NOAA)
# Lower resolution = faster download; 0.5 gives ~1 km resolution
bathy <- getNOAA.bathy(lon1 = lon_min,
                       lon2 = lon_max,
                       lat1 = lat_min,
                       lat2 = lat_max,
                       resolution = 10)

# Convert 'bathy' object to a matrix for contour extraction
z <- as.matrix(bathy)

# Extract the -10 m contour line using base R
contours <- contourLines(
  x = as.numeric(rownames(z)),   # longitudes
  y = as.numeric(colnames(z)),   # latitudes
  z = z,
  levels = 0
)

# Convert to sf LINESTRING object
isobath_sf <- lapply(contours, function(cl) {
  st_linestring(cbind(cl$x, cl$y))
}) %>%
  st_sfc(crs = 4326) %>%
  st_sf(depth = 0)

# Plot for quick visualization
plot(bathy, image = TRUE, land = TRUE)
plot(isobath_sf, add = TRUE, col = "red", lwd = 2)

coastline <- st_transform(isobath_sf[1,], crs = 32610)

save(coastline, file = "./ProcessedData/coastline.RData")

# Optionally export as shapefile or GeoPackage
# st_write(isobath_sf, "us_west_coast_5m_isobath.gpkg")


