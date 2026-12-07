
# calculate fin whale dive stats for manuscript

load("./Data/Bp_Dive_Stats.RData")
load("./Data/Bp_Time_Depth.RData")


ndives <- 0
horiz <- vector()
time <- vector()
for (i in 1:26){
  ndives <- ndives + nrow(Fin.dive.stats[[i]])
  horiz <- c(horiz, fin.time.depth.dives[[i]]$horiz.disp)
  tot.dive.times <- fin.time.depth.dives[[i]]$dive.dur + 
    fin.time.depth.dives[[i]]$surface.t
  time <- c(time, tot.dive.times)  
  }


maxdepth <- 0

for (i in 1:26){
  for (j in 1:41){
    if(any(fin.time.depth.dives[[i]][,j] != 0) & j > maxdepth){
      maxdepth <- j
    }
  }}
 
