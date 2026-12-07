
# Need to convert the track histories into point locations (X,Y,Z) for each whale (ID)

load("./Results/PacNWBpTracks_1-500.RData")

N <- 100 # number of whales

dbins <- seq(0, 400, by = 10) # depth bins

ldf <- data.frame() # initialize data frame to store results


for (w in 1:N){
  
  wdf <- df[which(df$ID == w),]
  
  ndives <- nrow(wdf)
  
  for (d in 1:(ndives-1)){

    xold <- wdf[d, 1:2]
    xnew <- wdf[d+1, 1:2]
    
    nlocs <- wdf$Dive.Dur[d]+wdf$Surface.Dur[d]
    
    xlocs <- seq(xold$X, xnew$X, length.out = nlocs)
    ylocs <- seq(xold$Y, xnew$Y, length.out = nlocs)
    
    depths <- vector()
    
    for (i in 1:length(dbins)){
      depths <- c(depths, rep(dbins[i], times = abs(wdf[d,i+6])))
    } # end depths
    
    # randomly sort depths
    
    depths <- sample(depths, nlocs, replace = FALSE)
    
    time <- seq(wdf$Cumulative.Time[d], wdf$Cumulative.Time[d+1], by = 1)
    
    time <- time[1:(length(time)-1)]
    
    ndf <- data.frame(w, d, time, xlocs, ylocs, depths)
    
    ldf <- rbind.data.frame(ldf, ndf)
    
  } # end ndives
} # end w

names(ldf) <- c("ID", "Dive", "Time", "X", "Y"," Z")

pts <- st_as_sf(ldf, coords = c("X", "Y"))
st_crs(pts) <- 32610
df.dd <- st_transform(pts, crs = "WGS84")

ldf$Lon <- st_coordinates(df.dd)[,1]
ldf$Lat <- st_coordinates(df.dd)[,2]

save(ldf, file = "./Results/FinWhaleLocsPerSec_1-50.RData")
write.csv(ldf, file = "./Results/FinWhaleLocsPerSec_1-50.csv")


ldf <- filter(ldf, Time %in% seq(0, max(ldf$Time), by = 60))

save(ldf, file = "./Results/FinWhaleLocsPerMin_1-50.RData")
write.csv(ldf, file = "./Results/FinWhaleLocsPerMin_1-50.csv")


