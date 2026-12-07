
# Script to get final locations of whales at N = 96 hours
# and to save observed group sizes from 2019 survey

# This is what was given to Jilian to start the particle releases
BpLocs1 <- read.csv("./ProcessedData/FinWhaleLocsPerHr_1-500.csv")
BpLocs2 <- read.csv("./ProcessedData/FinWhaleLocsPerHr_501-750.csv")

# These 548 tracks made it the full five days
# this data is zero-indexed so 5 days = 120 hrs
BpLocs <- rbind(BpLocs1, BpLocs2) %>%
  filter(Time == 4*24*60*60)

# at 120 hrs we're missing the right side of this curve bc the timestep arg was = 1000
# tracks are biased towards whales that took longer (in terms of time) dives
hist(BpLocs$Dive)

# These can be used as group locations
# and contain the IDs of complete particle tracks
save(BpLocs, file = "./ProcessedData/BpLocs_1-729.RData")

# Observed fin whale group sizes from 2018 survey

BpGS <- c(
  1,1,1,1,6,1,1,2,1,2,1,1,2,1,1,1,2,3,2,1,4,1,1,4,2,2,2,1,2,2,1,3,2,1,
  1,1,2,1,1,4,1,1,1,2,4,2,5,2,10,2,1,1,1,1,1,1,1,1,2,1,2,2,1,1,2,1,1,1,
  1,2,1,4,2,1,2,1,1,1,3,1,3,1,2,2,1,1,1,1,2,1,1,1,2,3,1,1,1,2,1,2,2,3,
  1,6,2,2,1,1,2,3,2,3,1,1,2,2,3,1,2,2,2,1,2,2,1,2,1,7,5,1,5,1,1,1,1,2,
  4,1,2,2,1,4,1,2,1,3,4,2,2,1,2,1,1,1,2,1,1
)

# These 157 group sizes can be used to generate simulated group sizes
save(BpGS, file = "./ProcessedData/BpGS.RData")
