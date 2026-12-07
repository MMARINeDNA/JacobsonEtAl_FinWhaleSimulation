simSurveyLocs <- function(type = NULL,
                          n_lines = NULL,
                          n_samples = NULL,
                          spacing = NULL,
                          iter_surveylocs = NULL,
                          transect_length_m = NULL,
                          ship_speed_knots = 10,
                          sample_volume_L  = 2.5,
                          transects_per_lat = "fit"){

  # type: discrete or continuous
  # n_lines: number of unique latitudes surveyed (perpendicular to coast)
  # n_samples: # discrete samples per latitude (discrete only)
  # spacing: perfect, offset, random or none (discrete only)
  # transect_length_m: length of each 50 km (or other) transect in metres
  #                    (continuous only; e.g. 50000)
  # ship_speed_knots: ship speed for the continuous model (default 10)
  # sample_volume_L: per-sample filter volume (default 2.5)
  # transects_per_lat: "fit" (pack all qualifying sections to capacity) or
  #                    a positive integer cap (round-robin across sections)

  source("./R/continuousSampling.R")
  
  # set the bounding box of the simulation 
  
  load("./ProcessedData/study_area.RData")
  
  # this is the bounding box of pphex
  
  load("./ProcessedData/box.RData")
  b_xmin <- box$xmin
  b_ymin <- box$ymin
  b_xmax <- box$xmax
  b_ymax <- box$ymax
  area <- st_area(st_as_sfc(box))
  
  yspan <- b_ymax - b_ymin
  xspan <- b_xmax - b_xmin
  
  # figure out how far apart transect lines would be if perfectly spaced
  btwn_lines <- yspan/n_lines
  
  # choose a random starting y val
  y_start <- runif(1, min = b_ymin, max = b_ymax)
  
  # find the resulting y vals
  y_up <- seq(y_start, b_ymax, by = btwn_lines)
  y_down <- seq(y_start, b_ymin, by = -btwn_lines)
  
  y_coords <- unique(c(sort(y_down), y_up))
  
  if (type == "discrete"){
  if(spacing == "perfect"){
    x_coords <- seq(b_xmin, b_xmax, length.out = (n_samples-1))
    x_coords = seq(b_xmin, b_xmax, length.out = n_samples)
    stations <- expand_grid("Y" = y_coords, "X" = x_coords)
  } # end if perfect
  
  if(spacing == "offset"){
    x_coords <- seq(b_xmin, b_xmax, length.out = n_samples*2)
    odd_y <- y_coords[seq(1, length(y_coords), by = 2)]
    even_y <- y_coords[seq(2, length(y_coords), by = 2)]
    odd_x <- x_coords[seq(1, length(x_coords), by = 2)]
    even_x <- x_coords[seq(2, length(x_coords), by = 2)]
    odd_stations = expand_grid("Y" = odd_y, "X" = odd_x)
    even_stations = expand_grid("Y" = even_y, "X" = even_x)
    stations <- rbind(odd_stations, even_stations)
  } # end if offset
  
  if(spacing == "random"){
    x_coords <- runif(n_samples*n_lines, b_xmin, b_xmax)
    stations <- data.frame("Y" = y_coords, "X" = x_coords)
  } # end if random
  
  if(spacing == "none"){
    x_coords <- runif(n_samples*n_lines, b_xmin, b_xmax)
    y_coords <- runif(n_samples*n_lines, b_ymin, b_ymax)
    stations <- data.frame("Y" = y_coords, "X" = x_coords)
  }
    n_transects <- NULL
    } # end discrete options
  
  if(type == "continuous"){
    stations <- generateContinuousStations(
      study_area        = study_area,
      y_coords          = y_coords,
      transect_length_m = transect_length_m,
      ship_speed_knots  = ship_speed_knots,
      sample_volume_L   = sample_volume_L,
      transects_per_lat = transects_per_lat
    )
    n_transects <- length(unique(stations$transect_id))
    }

  # okay now we have our x and y locs, let's make it into a spatial points
    ship_speed_meta    <- if (type == "continuous") ship_speed_knots else NA_real_
    sample_volume_meta <- if (type == "continuous") sample_volume_L  else NA_real_
    # transects_per_lat may be "fit", "1", "5", 1, 5, ... — store as character
    # so a single column can carry both keyword and integer cases.
    tpl_meta           <- if (type == "continuous") as.character(transects_per_lat) else NA_character_

    stations <- st_as_sf(stations, coords = c("X", "Y"), crs = 32610) %>%
  			  mutate(type = type, n_lines = n_lines, n_samples = n_samples, spacing = spacing,
  			         transect_length_m = transect_length_m,
  			         n_transects = n_transects, transects_per_lat = tpl_meta,
  			         ship_speed_knots = ship_speed_meta,
  			         sample_volume_L  = sample_volume_meta,
  			  surv_area_km2 = as.numeric(st_area(study_area))/1E6,
  			  iter_surveylocs = iter_surveylocs)
  
  # remove stations that are not in the ocean
  
  stations <- st_intersection(stations, study_area) %>%
    mutate(tot_samples = nrow(stations)) # tot_samples might differ from n_lines * n_samples
  
  # ggplot() +
  #   geom_sf(data = study_area) +
  #   geom_sf(data = stations, color = "red") +
  #   theme_minimal()
  
  return(stations)
  
} # end function

