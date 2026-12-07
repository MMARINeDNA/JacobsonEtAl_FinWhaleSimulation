library(targets)
library(tarchetypes)
library(crew)
library(clustermq)

#options(clustermq.scheduler = "multicore")
tar_option_set(
  packages = c(
    "sf", "tidyr", "dplyr", "purrr",
    "ggplot2", "stringr", "readr", "rnaturalearth"
  ),
  controller = crew_controller_local(workers = 32),
  storage = "worker", retrieval = "worker"
)

tar_source("R")

# ============================================================
# STATIC PARAMETER GRIDS (PLAIN R OBJECTS)
# ============================================================
# grid_pphex is built inside a tar_target (below) so dynamic branching
# can iterate over its rows. grid_discrete / grid_continuous stay as
# plain objects because they're small lists used via purrr::pmap.

# ---- discrete sampling parameter grid ----
# 4 n_lines x 4 n_samples x 1 spacing x 10 iter_surveylocs = 160 rows
grid_discrete <- tidyr::expand_grid(
  type            = "discrete",
  n_lines         = c(10, 15, 25, 50),
  n_samples       = c(10, 15, 25, 50),
  spacing         = c("offset"),
  iter_surveylocs = c(1:10)
)

# ---- continuous sampling parameter grid ----
# Variable-rate flow model: transect_length_m is each transect's length in
# metres; ship_speed_knots controls transect duration (and thus the number
# of 2.5 L samples that fall within it). n_lines is the number of unique
# latitudes surveyed; transects_per_lat controls how many transects are
# placed per latitude.
# 4 n_lines x 1 transect_length_m x 1 ship_speed_knots x 3 transects_per_lat
# x 10 iter_surveylocs = 120 rows
grid_continuous <- tidyr::expand_grid(
  type              = "continuous",
  n_lines           = c(10, 15, 25, 50),
  transect_length_m = 50000,
  ship_speed_knots  = 10,
  transects_per_lat = c(1, 5, "fit"),   # "fit" or a positive integer
  iter_surveylocs   = c(1:10)
)


# ============================================================
# SHARED TARGETS
# ============================================================

shared <- list(

  # ---- pphex parameter grid (now a target so we can branch over it) ----
  tar_target(
    grid_pphex,
    tidyr::expand_grid(
      n_whales          = c(250, 500, 750, 1000, 2000),
      parts_per_release = c(10, 100),
      depth             = c(0, 50),
      decay_constant    = c(0.05, 0.15),
      hex_cellsize      = c(5000, 10000, 15000),
      iter_hexgrid      = c(1:10),
      get_time          = 97
    )
  ),

  # ---- pphex (dynamically branched: one branch per row of grid_pphex) ----
  # iteration = "list" so consumers without `pattern` see a list of sf
  # objects (matching the previous behaviour where pphex was a list).
  tar_target(
    pphex,
    simReleaseDecay(
      file              = "./ProcessedData/particle_locs_97hrs.RData",
      n_whales          = grid_pphex$n_whales,
      get_depth         = grid_pphex$depth,
      decay_constant    = grid_pphex$decay_constant,
      hex_cellsize      = grid_pphex$hex_cellsize,
      parts_per_release = grid_pphex$parts_per_release,
      iter_hexgrid      = grid_pphex$iter_hexgrid,
      get_time          = grid_pphex$get_time
    ),
    pattern   = map(grid_pphex),
    iteration = "list"
  )
)

# ============================================================
# PIPELINE 1 — DISCRETE SAMPLING
# ============================================================

pipeline_discrete <- list(

  # ---- stations_d: list, not branched (cheap to hold; small) ----
  tar_target(
    stations_d,
    purrr::pmap(
      grid_discrete,
      function(type, n_lines, n_samples, spacing, iter_surveylocs) {
        simSurveyLocs(
          type            = type,
          n_lines         = n_lines,
          n_samples       = n_samples,
          spacing         = spacing,
          iter_surveylocs = iter_surveylocs
        )
      }
    )
  ),

  tar_target(phi_d, c(0, 1, 10)),

  # Branch on (phi_d x pphex). Each branch holds exactly ONE pphex and
  # the whole stations_d list, so memory per worker stays bounded by
  # the size of a single pphex. simSampling expects a list, so wrap.
  tar_target(
    sampled_discrete,
    simSampling(list(pphex), stations_d, phi_d),
    pattern = cross(phi_d, pphex)
  ),

  # Branch summary_discrete to match sampled_discrete (3 phi x 1200 pphex).
  # Otherwise targets has to concatenate the full sampled_discrete (hundreds
  # of GB) in one worker just to feed it to calcDensity — and crashes. Each
  # sampled_discrete branch represents a unique (phi, pphex) combination, so
  # per-branch summarise + concatenation yields the same rows as one giant
  # summarise() would have.
  tar_target(
    summary_discrete,
    calcDensity(sampled_discrete),
    pattern = map(sampled_discrete)
  ),

  # Write summary_discrete to Results/ as an RDS file. tracking via
  # format = "file" means targets re-runs this whenever summary_discrete
  # changes (or the file is deleted), keeping the on-disk snapshot fresh
  # so plotting scripts can readRDS() it directly. RDS is faster and
  # smaller than save()/load() RData; the file holds a single object.
  tar_target(
    summary_discrete_file,
    {
      dir.create("./Results", showWarnings = FALSE, recursive = TRUE)
      saveRDS(summary_discrete, file = "./Results/summary_discrete.rds")
      "./Results/summary_discrete.rds"
    },
    format = "file"
  )
)


# ============================================================
# PIPELINE 2 — CONTINUOUS SAMPLING
# ============================================================

pipeline_continuous <- list(

  tar_target(
    stations_c,
    purrr::pmap(
      grid_continuous,
      function(type, n_lines, transect_length_m, ship_speed_knots,
               transects_per_lat, iter_surveylocs) {
        simSurveyLocs(
          type              = type,
          n_lines           = n_lines,
          transect_length_m = transect_length_m,
          ship_speed_knots  = ship_speed_knots,
          transects_per_lat = transects_per_lat,
          iter_surveylocs   = iter_surveylocs
        )
      }
    )
  ),

  tar_target(phi_c, c(0, 1, 10)),

  # Branch on (phi_c x pphex). Same memory-bounding rationale as
  # sampled_discrete above.
  tar_target(
    sampled_continuous,
    simSampling(list(pphex), stations_c, phi_c),
    pattern = cross(phi_c, pphex)
  ),

  # Branch summary_continuous to match sampled_continuous. Same memory
  # rationale as summary_discrete above.
  tar_target(
    summary_continuous,
    calcDensity(sampled_continuous),
    pattern = map(sampled_continuous)
  ),

  # Same on-disk snapshot pattern as summary_discrete_file above.
  tar_target(
    summary_continuous_file,
    {
      dir.create("./Results", showWarnings = FALSE, recursive = TRUE)
      saveRDS(summary_continuous, file = "./Results/summary_continuous.rds")
      "./Results/summary_continuous.rds"
    },
    format = "file"
  )
)


# ============================================================
# COMBINED PIPELINE
# ============================================================

c(
  shared,
  pipeline_discrete,
  pipeline_continuous
)
