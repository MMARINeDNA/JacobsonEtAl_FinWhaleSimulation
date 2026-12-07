
simReleaseDecay <- function(file, 
                            n_whales = 750, parts_per_release = 100, decay_constant = 0.05,
                            get_time = 96, get_depth = 50, hex_cellsize = 10000, iter_hexgrid = 1){
  
  # file is particle locations from 01/01.5
  # n_whales is the number of whales to use, defaults to 750
  # parts_per_release = how many particles to release per particle release
  # release_type uniform, stochastic, episodic (not yet implemented)
  # decay_rate
  # time = time in hours
  # depth = depth to filter
  # iter_hexgrid
  
  # filters output to designated depth(s)
  
  # set values for testing
  #file = "./ProcessedData/particle_locs.RData"
  #decay_constant <- 0.05 # This is k in the equation C(t) = C(0)exp(-kt)... t is in hours.
  #parts_per_release <- 100
  #release_type <- "uniform" # not yet implemented
  #get_depth = 50
  #get_time = 121
  
  # load particles
  load(file)
  # load group sizes
  load("./ProcessedData/BpGS.RData")
  load("./ProcessedData/BpLocs_1-729.RData")

  # draw group IDs and assign group sizes
  groups <- vector()
  nwhales <- 0
  while(nwhales < n_whales){
    groups <- c(groups, BpGS[runif(1, 1, length(BpGS))])
    nwhales <- sum(groups)
  }
  ngroups <- length(groups)
                    
  # choose ngroups random groups WITH replacement, only from tracks that have
  # particle data (tracks 179-181 are in BpLocs but have no particles, so
  # drawing them would add whales that release no eDNA)
  track_ids <- intersect(BpLocs$ID, unique(particle_locs$ID))
  rgroups <- sample(track_ids, ngroups, replace = TRUE)
  
  # create a lookup table with group IDs and group sizes
  gdf <- data.frame("ID" = rgroups, "GS" = groups)
  
  # Add that info onto the particle locs
  
  # distinct() drops exact duplicate rows before the join (track 500 is in two
  # Data/ folders, so every one of its particles appears twice in the file);
  # the right_join then deliberately repeats rows for tracks drawn more than once
  particle_locs <- particle_locs %>%
    filter(ID %in% rgroups) %>%
    distinct() %>%
    right_join(gdf, by = "ID")

  particle_locs %>% select(ID, GS) %>% distinct()
  
  # Compute the bbox from the FULL set of hour=get_time particles (across
  # all depths) so the hex grid matches the spatial extent the original
  # code used. simSurveyLocs places stations against this same wider
  # extent (via ProcessedData/box.RData), so if we shrink hexgrid to the
  # depth-only bbox here, most stations fall outside pphex and get
  # true_pp = 0 -> CV collapses. Build the bbox from all-depth particles,
  # then filter to get_depth for the actual st_intersects (which is what
  # used to OOM at small hex_cellsize when many workers ran in parallel).
  particle_locs_t <- particle_locs %>%
    filter(hour == get_time) %>%
    st_as_sf(coords = c("X", "Y"), crs = 32610)

  box <- st_bbox(particle_locs_t)

  # Time is the hourly step since release (1 = just released), so age = Time - 1
  hr121_utm <- particle_locs_t %>%
    filter(depth_bin == get_depth) %>%
    mutate(NParticles = parts_per_release * GS *
                        exp(-decay_constant * (Time - 1)))

  # Free the big intermediates now that bbox and depth-filtered sf are set.
  rm(particle_locs, particle_locs_t)
  gc(verbose = FALSE)

  # make a grid on the order of one hour of whale movement (same as particle release)
  hexgrid <- st_make_grid(box, cellsize = hex_cellsize, square = FALSE) %>%
    st_sf() %>%
    mutate(polygon_id = as.character(row_number()))

  # Spatial join: index of the hex containing each particle. Use vapply on
  # the sparse list rather than as.character() on the sgbp object —
  # vapply produces a tight integer/character vector instead of a list of
  # 1-element vectors that needs toString-ing per element.
  poly_idx <- st_intersects(hr121_utm, hexgrid, sparse = TRUE)
  hr121_utm$polygon_id <- vapply(poly_idx, function(x) {
    if (length(x) == 0L) NA_character_ else as.character(x[1L])
  }, character(1))
  rm(poly_idx)
  gc(verbose = FALSE)

  # Sum particle weights per hex. Drop geometry before grouping so dplyr
  # doesn't carry per-point geometry through the reduce.
  hexpts <- hr121_utm %>%
    st_drop_geometry() %>%
    group_by(polygon_id) %>%
    summarise(PP = sum(NParticles), .groups = "drop")

  rm(hr121_utm)
  gc(verbose = FALSE)

  # Attach PP to each hex and tag with the run metadata. Only one
  # depth_bin in this run (we filtered to get_depth above) so no
  # expand_grid / post-filter is needed.
  pphex <- hexgrid %>%
    left_join(hexpts, by = "polygon_id") %>%
    replace_na(list(PP = 0)) %>%
    mutate(depth_bin        = get_depth,
           n_whales         = n_whales,
           parts_per_release = parts_per_release,
           hex_cellsize     = hex_cellsize,
           hex_cellm2       = as.numeric(unique(round(st_area(hexgrid$geometry),
                                                        digits = 0))),
           decay_constant   = decay_constant,
           get_time         = get_time,
           n_hex            = nrow(hexgrid),
           hex_totarea      = sum(st_area(hexgrid$geometry)),
           iter_hexgrid     = iter_hexgrid)
  
#  save(pphex, file = paste0("./ProcessedData/pphex_", 
#  							hex_cellsize, "km_",
#                            decay_constant, "r_", 
#                            get_depth, "m_", get_time, "hr.RData"))
                 
  return(pphex)               

}