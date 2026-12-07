
# Script to simulate fin whale movement off the coast of Washington, USA
# Adapted from code provided by Ruth Joy
# Last modified by EKJ 2024-08-14

# EKJ Notes:
# Bathymetry should always be a positive number
# Bp density and bathymetry are both in m (UTM Zone 10)
# Movement model operates on the scale of km

library(pracma) # use for 2D linear interpolation

source("./Scripts/rw_movement_model.R")

# Data Inputs

# Bp dive information
load("./Data/Bp_Dive_Files.RData")
load("./Data/Bp_Dive_Stats.RData")
load("./Data/Bp_Time_Depth.RData")

# Bp density and grid points
load("./Data/bp_mat.RData")
load("./Data/bp_xasc.RData")
load("./Data/bp_yasc.RData")
xgrid <- xasc
ygrid <- yasc

# Bathy and bathy grid points
load("./Data/bathy_mat.RData")
load("./Data/bathy_xasc.RData")
load("./Data/bathy_yasc.RData")
bxgrid <- bxasc
bygrid <- byasc

# Define the domain of the simulation

both_xmin <- -77605.01
both_ymin <- 4659576.4
both_xmax <- 429809.3 
both_ymax <- 5351363.0

# Simulation Parameters

nsim <- 750 # number of whales to simulate
T.step <- 1000 # number of time steps to run movement simulation for each whale 
np <- 30 # number of test points for random walk
sig.w <- 0.5 # std dev of the random walk process

# 48 = number of fields for which to store info
# x,vertical.depth, horiz.displace, cumulative.time...
loop.array <- array(NA, dim = c(T.step, 48, nsim)) 

for (sim in 501:nsim) {
  
  print(paste("Starting simulation", sim, "of", nsim))
  
  set.seed(sim+2024)
  
  x <- matrix(0, T.step, 2) # matrix to hold locations in x, y = lon, lat

  horiz.displace=vertical.depth=cumulative.time=dive.dur=surface.dur=rep(NA,T.step)
  cumulative.time[1]=0
  
  bathy.at.whale <- 0
  while(bathy.at.whale < 10 | is.na(bathy.at.whale)){

    
    #bp_vec <- as.vector(bp_mat)
    #bp_vec[is.na(bp_vec)] <- 0
    #bp_vec[]
    
    # pick a random starting point from within the domain of the model at least 10 m deep
    # according to the density surface
    sp.ind <- sample(x=as.vector(1:prod(dim(bp_mat))), size=1,
                   prob=as.vector(bp_mat))
  
    # find the x and y indices that correspond to the index chosen above
    row.ind <- (rep(1:nrow(bp_mat), ncol(bp_mat)))[sp.ind]
    col.ind <- (rep(1:ncol(bp_mat), each=nrow(bp_mat)))[sp.ind]
  
    # fill the first position with this random start point
    x[1,1:2] <- c(xgrid[col.ind], ygrid[row.ind])
  
    bathy.at.whale <- interp2(x=bxgrid, y=bygrid, Z=bathy_mat, 
                              xp=x[1,1], yp=x[1,2], "nearest")
    
    density.at.whale <- interp2(x=xgrid, y=ygrid, Z = bp_mat, 
                                xp = x[1,1], yp = x[1,2], "nearest")
  } # end while bathy < 10
 
  # matrix to hold info on depths for each of k = 1:T.step dives, for this individual
  dive.depths <- matrix(rep(0, T.step*41), nrow = T.step)
  
  # loop over time 
  for (k in 1:(T.step-1)){
    
    # choose dives that fit with current location 
    dive.within.bathy <- FALSE # whether dive depth is less than bathy at whale
    
    while(dive.within.bathy == FALSE){
      
      count <- 0 # if this fails 10 times, give up and don't dive
      
      # pick a whale to use dives from (whales with more dives are more likely to be chosen)
      rand.whale <- sample(c(1:length(files)), size=1, replace=T, 
                           prob=unlist(lapply(lapply(1:length(files), function(tag) fin.time.depth.dives[[tag]]['dive.dur']),nrow)))
      
      rand.dive <- sample(nrow(Fin.dive.stats[[rand.whale]]),1)
      
      dive.max <- max(as.numeric(fin.time.depth.dives[[rand.whale]][rand.dive,1:41]))
      
      ifelse(dive.max>bathy.at.whale | count>10, dive.within.bathy <- FALSE, dive.within.bathy <- TRUE)
      
      count <- count+1
      
    } # end while dive within bathy
    
    # if the whale couldn't successfully dive, keep whale at surface and move on
    if(dive.max>bathy.at.whale){
      
      r.new <- sample(nrow(Fin.dive.stats[[rand.whale]]),1)
      
      time.temp=sum(fin.time.depth.dives[[rand.whale]][r.new,c('surface.t','dive.dur')]); 
      
      surface.dur[k] <- time.temp
      
    } # end if dive unsuccessful
    
    # if the whale did successfully dive, store the dive information
    if(dive.max<bathy.at.whale){
      
      time.temp <- sum(fin.time.depth.dives[[rand.whale]][rand.dive,c('surface.t','dive.dur')]) 
      
      surface.dur[k] <-  fin.time.depth.dives[[rand.whale]][rand.dive,c('surface.t')]
      
      dive.dur[k] <- fin.time.depth.dives[[rand.whale]][rand.dive,c('dive.dur')]
      
      dive.depths[k,] <- as.numeric(fin.time.depth.dives[[rand.whale]][rand.dive,1:41])
    
      } # end if dive successful
    
    xold <- matrix(x[k,]) # old position (at time t-1)
    xnew <- matrix(NA,1,ncol(x)) # new position (at time t), not yet determined
    
    x.in <- FALSE # indicator for whether proposed location is within the domain
    speed.okay <- FALSE # indicator for whether distance between old and new loc is reasonable
    
    # choose a new location according to density surface
    while  (x.in == FALSE) { # ensures xtrial comes from where we have density surface
      
        # propose np possible locations
        xpred <- t(sapply(1:np, function(pp) rw_movement_model(t(xold)/1000, sig.w)*1000))
        
        # get weights (densities) at those locations
        weights <- sapply(1:np, function(pp) interp2(x=xgrid, y=ygrid, Z=bp_mat, 
                                                  xp=xpred[pp,1], yp=xpred[pp,2], "nearest")) 
        
        step.lengths <- sqrt((xpred[,1]-xold[1])^2 + (xpred[,2]-xold[2])^2)
        
        speeds <- step.lengths/sum(time.temp)
        
        weights <- ifelse(is.na(weights), 0, weights)
        # set weights of far away points to 0
        weights <- ifelse(speeds>5, 0, weights)
      
        # as long as at least one is > 0, pick a location according to density
        ifelse(sum(weights)>0, 
              xtrial <- t(t(xpred[sample(1:np,size=1, prob=weights,replace=T),])), 
              xtrial <- matrix(c(0,0), ncol = 1))
      
        # if the trial location is within the domain, proceed, otherwise repeat
        ifelse(xtrial[1,1] < both_xmax & 
                 xtrial[1,1] > both_xmin & 
                 xtrial[2,1] > both_ymin & 
                 xtrial[2,1] < both_ymax,
              x.in <- TRUE, x.in <- FALSE)
        
        } # end domain and speed check
    
    step.length <- sqrt((xtrial[1]-xold[1])^2 + (xtrial[2]-xold[2])^2)
    
    speed <- step.length/time.temp
    
    speed <- ifelse(is.na(speed), 0, speed)
    
#    if(speed>5) {print(paste("SPEEDING TICKET for WHALE", sim, "DIVE", k)); stop}

    cumulative.time[k+1] <- cumulative.time[k]+sum(time.temp)
    
    horiz.displace[k] <- step.length  
    
    vertical.depth[k] <- dive.max
    
    xnew = xtrial
    
    x[k+1,]=xnew
      
    } # end k timesteps

  loop.array[,,sim] <- cbind(x, vertical.depth, horiz.displace, cumulative.time, 
                             dive.dur, surface.dur, dive.depths)
  
	nam <- paste0("./Results/PacNWBp_501-",sim,".RData")
	
  if (sim%%750==0) {save(loop.array, file=nam)}

} # end sim loop  
 

