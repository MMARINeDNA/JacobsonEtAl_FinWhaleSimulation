library(tidyverse)
library(tidync)
library(ncdf4)
library(here)
library(data.table)
library(tictoc)

dir_names <- dir(here("Data"))
meta <- nc_open(here("Data", dir_names[1],"W001_R000","release.nc"))
# nom <- here("data","particles_50whales") %>% dir()
# keep every X hours
#n_hour = 24
# Figure out times to keep from the first release of particles (R000) of the first whale (W001)
File <- tidync(here("Data",dir_names[1],"W001_R000","release.nc"))
dat2 <- activate(File,"D0") %>% hyper_tibble()

keep.times <- dat2 %>% filter(Time %in% c(1, 97, 121)) %>% pull(ot)


# This loops over the directories in 750 whales... should do about 50 whales at a time.
for(k in 1:length(dir_names)){
  
  nom <- dir(here("Data",dir_names[k]))
  
  
  N_files <- length(nom)
  PRINT <- seq(1,N_files,length.out = 10)
  
  all_dat <- NULL
  tic('Time')
  # This is a not-very-efficient way to extract all of the netcdf files... but it doesn't take that long given
  # that you only have to do it once or a few times.
  for(i in 1:N_files){ 
    
    if(i %in% round(PRINT)){print(paste(k," of ",length(dir_names),"folders",";", i, " of ",N_files,"files"))}
    
    whale = sub("\\_.*", "", nom[i])
    rel = sub('.+_(.+)', '\\1', nom[i])
    
    File <- tidync(here("Data",dir_names[k],nom[i],"release.nc"))
    dat1  <- hyper_tibble(File)
    
    dat2 <- activate(File,"D0") %>% hyper_tibble()
    # merge together dat1, dat2, add whale and release identifiers
    dat <- left_join(dat1,dat2,by=c("Time")) %>% mutate(whale=whale, rel=rel) %>% 
      dplyr::select(c(lon,lat,z,Particle,Time,ot,whale,rel)) %>% 
      filter(ot %in% keep.times)
    
    all_dat <- rbindlist(list(all_dat,dat))
    # #all_dat <- rbind(all_dat,dat)
    # all_dat <- bind_rows(all_dat,dat)
    # all_dat <- do.call(rbind(all_dat,dat)
  }
  toc()
  
  kt <- data.frame(ot=keep.times,hour=c(1, 97, 121))
  all_dat <- left_join(all_dat,kt) %>% mutate(Time= as.numeric(Time))
  
  #####################################################
  # Write extracted, combined data to file here.
  #####################################################
  
  saveRDS(all_dat,file=here("ProcessedData",paste0(k,"_Combined_whale_eDNA.rds")))
}# End k loop over directories.


########################
