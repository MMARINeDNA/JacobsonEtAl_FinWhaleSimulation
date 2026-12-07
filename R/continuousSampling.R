# Continuous sampling — variable-rate flow over straight transects.
#
# Ship cruises at constant speed (ship_speed_knots) along straight
# transects of fixed length (transect_length_m). Water is filtered
# continuously, with the rate (L/min) varying through time:
#
#   minutes       L / min
#   0   - 10        2.0      (20 L per 10-min window)
#   10  - 60        1.0      (10 L per 10-min window)
#   60  - 120       0.5      (5  L per 10-min window)
#   120 - end       0.2      (2  L per 10-min window)
#
# Each filter "sample" is a fixed sample_volume_L (default 2.5 L).
# Sample boundaries fall at cumulative volumes of 2.5, 5.0, 7.5, ... L.
# Each sample is recorded as a single POINT at the midpoint (in time)
# of the segment it covers.
#
# Remainder rule: after all complete 2.5 L samples are drawn, the
# leftover water at the end of the transect is included as one extra
# sample with probability (remainder_time / time_to_fill_2.5L at the
# current rate). Over many transects this gives the correct expected
# sample count.
#
# Transect placement:
#   - n_lines y-coordinates are chosen along the study area.
#   - At each y, the horizontal line is intersected with the study area
#     polygon. Each connected "section" of that intersection that is at
#     least transect_length_m long can host one or more transects.
#   - Within a section we pack as many non-overlapping transects as fit,
#     end-to-end, with a single random offset distributing the leftover
#     space at the start of the section.
#   - Direction alternates per latitude: all transects at the same y
#     face the same direction (W->E or E->W), and the direction flips
#     between successive latitudes.

library(sf)
library(dplyr)
library(tibble)

flow_schedule <- tibble::tibble(
  phase_id      = 1:4,
  phase_end_min = c(10, 60, 120, Inf),
  L_per_min     = c(2.0, 1.0, 0.5, 0.2)
)

# Cumulative volume filtered by time t (piecewise linear in t).
volume_at_time <- function(t, schedule = flow_schedule) {
  v <- 0; prev_end <- 0
  for (i in seq_len(nrow(schedule))) {
    pe <- schedule$phase_end_min[i]
    dt <- min(t, pe) - prev_end
    if (dt > 0) v <- v + dt * schedule$L_per_min[i]
    if (t <= pe) break
    prev_end <- pe
  }
  v
}

# Time at which cumulative filtered volume reaches v_target.
time_at_volume <- function(v_target, schedule = flow_schedule) {
  v <- 0; t <- 0
  for (i in seq_len(nrow(schedule))) {
    rate <- schedule$L_per_min[i]
    cap  <- (schedule$phase_end_min[i] - t) * rate
    if (v + cap >= v_target) return(t + (v_target - v) / rate)
    v <- v + cap
    t <- schedule$phase_end_min[i]
  }
  NA_real_
}

rate_at_time <- function(t, schedule = flow_schedule) {
  schedule$L_per_min[which(t < schedule$phase_end_min)[1]]
}

phase_at_time <- function(t, schedule = flow_schedule) {
  schedule$phase_id[which(t < schedule$phase_end_min)[1]]
}

# Build one transect's worth of sample-midpoint rows.
# direction: +1 for W->E, -1 for E->W. x0_m is the ship's x at t = 0.
build_transect_samples <- function(transect_id, x0_m, y_m, length_m,
                                    direction, ship_km_per_min,
                                    sample_volume_L = 2.5) {
  duration <- (length_m / 1000) / ship_km_per_min
  total_v  <- volume_at_time(duration)
  n_full   <- floor(total_v / sample_volume_L)

  if (n_full > 0) {
    end_t   <- vapply(seq_len(n_full) * sample_volume_L,
                      time_at_volume, numeric(1))
    start_t <- c(0, head(end_t, -1))
  } else {
    end_t   <- numeric(0)
    start_t <- numeric(0)
  }
  mid_t <- (start_t + end_t) / 2

  out <- tibble::tibble(
    transect_id  = transect_id,
    sample_id    = seq_len(n_full),
    t_start_min  = start_t,
    t_end_min    = end_t,
    t_mid_min    = mid_t,
    volume_L     = sample_volume_L,
    is_remainder = FALSE
  )

  last_end <- if (n_full > 0) tail(end_t, 1) else 0
  rem_time <- duration - last_end
  rem_prob <- rem_time / (sample_volume_L / rate_at_time(duration))

  if (runif(1) < rem_prob) {
    out <- dplyr::bind_rows(out, tibble::tibble(
      transect_id  = transect_id,
      sample_id    = n_full + 1,
      t_start_min  = last_end,
      t_end_min    = duration,
      t_mid_min    = (last_end + duration) / 2,
      volume_L     = sample_volume_L,
      is_remainder = TRUE
    ))
  }

  out |>
    dplyr::mutate(
      direction = direction,
      phase     = vapply(t_mid_min, phase_at_time, integer(1)),
      X         = x0_m + direction * t_mid_min * ship_km_per_min * 1000,
      Y         = y_m
    )
}

# Top-level entry point. Returns a tibble with one row per sample point;
# coords X and Y are in the same projected CRS as study_area.
#
# transects_per_lat:
#   - "fit" (default): fit as many transects as will physically fit at each
#     latitude, packing every qualifying section to capacity.
#   - a positive integer N: cap at N transects total per latitude. Round-
#     robin across the qualifying sections at that latitude (first round
#     gives one to each section, second round adds a second to each that
#     still has capacity, etc.) until N is reached or no section has
#     capacity left. If sections collectively can't fit N, places as many
#     as fit and moves on (no warning per latitude; just fewer transects).
generateContinuousStations <- function(study_area, y_coords,
                                        transect_length_m,
                                        ship_speed_knots  = 10,
                                        sample_volume_L   = 2.5,
                                        transects_per_lat = "fit") {

  # transects_per_lat may arrive as numeric (1, 5) or as character ("fit",
  # or "1" / "5" when expand_grid coerced a mixed c(1, 5, "fit") vector).
  if (identical(as.character(transects_per_lat), "fit")) {
    transects_per_lat <- "fit"
  } else {
    n <- suppressWarnings(as.numeric(transects_per_lat))
    stopifnot(length(n) == 1, !is.na(n), n >= 0, n == as.integer(n))
    transects_per_lat <- as.integer(n)
  }

  knot_to_kmh     <- 1.852
  ship_kmh        <- ship_speed_knots * knot_to_kmh
  ship_km_per_min <- ship_kmh / 60

  bbox        <- sf::st_bbox(study_area)
  study_union <- sf::st_union(study_area)

  all_samples  <- list()
  transect_idx <- 0L

  for (i in seq_along(y_coords)) {
    y <- y_coords[i]
    direction <- if (i %% 2 == 1L) 1 else -1   # per-latitude alternation

    base_line <- sf::st_sfc(
      sf::st_linestring(matrix(c(bbox["xmin"], y, bbox["xmax"], y),
                               ncol = 2, byrow = TRUE)),
      crs = sf::st_crs(study_area)
    )
    line_in_poly <- suppressWarnings(sf::st_intersection(study_union, base_line))
    if (length(line_in_poly) == 0) next

    line_geoms <- sf::st_collection_extract(sf::st_geometry(line_in_poly),
                                            "LINESTRING")
    if (length(line_geoms) == 0) next

    # Collect qualifying sections (>= 1 transect capacity) at this latitude.
    sections <- list()
    for (geom in line_geoms) {
      coords        <- sf::st_coordinates(geom)
      x_min         <- min(coords[, "X"])
      x_max         <- max(coords[, "X"])
      section_width <- x_max - x_min
      capacity      <- as.integer(floor(section_width / transect_length_m))
      if (capacity >= 1L) {
        sections <- c(sections,
                      list(list(x_min    = x_min,
                                width    = section_width,
                                capacity = capacity)))
      }
    }
    if (length(sections) == 0L) next

    capacities <- vapply(sections, function(s) s$capacity, integer(1))

    # Decide how many transects each section will get.
    if (identical(transects_per_lat, "fit")) {
      n_to_place <- capacities
    } else {
      n_to_place <- integer(length(sections))
      remaining  <- transects_per_lat
      # Round-robin until N satisfied or all sections full.
      while (remaining > 0L && any(n_to_place < capacities)) {
        for (j in seq_along(sections)) {
          if (n_to_place[j] < capacities[j]) {
            n_to_place[j] <- n_to_place[j] + 1L
            remaining     <- remaining - 1L
            if (remaining <= 0L) break
          }
        }
      }
    }

    # Place transects in each section.
    for (j in seq_along(sections)) {
      sec <- sections[[j]]
      n_k <- n_to_place[j]
      if (n_k < 1L) next

      leftover       <- sec$width - n_k * transect_length_m
      section_offset <- if (leftover > 0) runif(1, 0, leftover) else 0

      for (k in seq_len(n_k)) {
        transect_idx <- transect_idx + 1L
        x_start_in_section <- section_offset + (k - 1L) * transect_length_m

        if (direction == 1) {
          x0 <- sec$x_min + x_start_in_section
        } else {
          # E->W: ship begins at the east end of this transect's slot
          x0 <- sec$x_min + x_start_in_section + transect_length_m
        }

        samples_k <- build_transect_samples(
          transect_id     = transect_idx,
          x0_m            = x0,
          y_m             = y,
          length_m        = transect_length_m,
          direction       = direction,
          ship_km_per_min = ship_km_per_min,
          sample_volume_L = sample_volume_L
        )
        all_samples[[length(all_samples) + 1]] <- samples_k
      }
    }
  }

  if (length(all_samples) == 0) {
    warning("No qualifying line sections found for the requested transect length.")
    return(NULL)
  }

  dplyr::bind_rows(all_samples)
}
