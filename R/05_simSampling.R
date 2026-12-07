library(dplyr)
library(sf)

simulate_one_sampling <- function(pphex, stations, phi) {
  
  load("./ProcessedData/study_area.RData")
  surv_area_km2 = as.numeric(st_area(study_area))/1E6
  
  # -----------------------------------------------------
  # 1. Safe polygon index matching
  # -----------------------------------------------------
  poly_idx <- st_within(stations$geometry, pphex) |>
    lapply(function(x) if (length(x) == 0) NA_integer_ else x[1]) |>
    unlist()
  
  
  # -----------------------------------------------------
  # 2. Attach the true particle load at each sample location
  # -----------------------------------------------------
  stations_sampled <- stations %>%
    mutate(
      polygon_id = poly_idx,
      true_pp    = ifelse(is.na(polygon_id), 0, pphex$PP[polygon_id]),
      total_pp   = sum(pphex$PP),
      phi        = phi
    )

  # -----------------------------------------------------
  # 3. Draw an observation at each sample
  # -----------------------------------------------------
  # For discrete designs each row is one point sample; for continuous designs
  # each row is one 2.5 L sub-sample along a transect (these are averaged in
  # step 4 below).
  if (phi == 0) {
    stations_sampled$pp_obs <- round(stations_sampled$true_pp)
  } else {
    stations_sampled$pp_obs <- rnbinom(
      n    = nrow(stations_sampled),
      mu   = round(stations_sampled$true_pp),
      size = phi
    )
  }

  # -----------------------------------------------------
  # 4. Continuous: collapse 2.5 L sub-samples to one value per transect
  # -----------------------------------------------------
  # A single filter is used over each 50 km transect, so the transect yields a
  # single observation equal to the mean of its 2.5 L sub-sample observations.
  # The survey's effective sample size therefore becomes the number of
  # transects rather than the number of 2.5 L sub-samples.
  if (unique(stations_sampled$type) == "continuous") {
    tx_means <- stations_sampled %>%
      st_drop_geometry() %>%
      group_by(transect_id) %>%
      summarise(pp_obs  = mean(pp_obs),
                true_pp = mean(true_pp),
                .groups = "drop")
    stations_sampled <- stations_sampled %>%
      group_by(transect_id) %>%
      slice(1) %>%                 # one representative row/point per transect
      ungroup() %>%
      select(-pp_obs, -true_pp) %>%
      left_join(tx_means, by = "transect_id")
  }

  # -----------------------------------------------------
  # 5. Attach pphex metadata and survey-level scaling
  # -----------------------------------------------------
  # tot_samples is the number of observations (point samples for discrete;
  # transects for continuous, after the collapse above), and frac_surveyed is
  # the corresponding sampled fraction of the study area.
  pphex_meta <- pphex |>
    st_drop_geometry() |>
    slice(1) %>%   # one row, contains scenario metadata
    transmute(
      depth_bin     = depth_bin,
      n_whales      = n_whales,
      parts_per_release = parts_per_release,
      hex_cellsize  = hex_cellsize,
      n_hex         = n_hex,
      hex_cellkm2   = hex_cellm2 / 1e6,
      decay_constant = decay_constant,
      get_time       = get_time,
      iter_hexgrid = iter_hexgrid
    )

  stations_sampled <- stations_sampled %>%
    bind_cols(pphex_meta) %>%
    mutate(
      surv_area_km2 = surv_area_km2,
      tot_samples   = n(),
      frac_surveyed = tot_samples * hex_cellkm2 / surv_area_km2
    )

  stations_sampled
}

simSampling <- function(pphex_list, stations_list, phi) {
  
  out <- list()
  
  for (s in seq_along(stations_list)) {
    stations_s <- stations_list[[s]]
    
    for (p in seq_along(pphex_list)) {
      pphex_p <- pphex_list[[p]]
      
      tmp <- simulate_one_sampling(pphex_p, stations_s, phi)
      tmp$stations_index <- s
      tmp$pphex_index    <- p
      
      out[[length(out) + 1]] <- tmp
    }
  }
  
  dplyr::bind_rows(out)
}

