# _targets.R — MINIMAL pipeline for the example figures (Fig 1, Fig 2, Fig 2b).
#
# The full parameter sweep lives in _targets_full.R (run that on a multi-core workstation). This
# file builds only the single scenario those figures display, so it runs
# quickly on a laptop:
#
#   2000 whales, decay 0.05/hr, 10 km hexes, 100 particles/whale, 50 m depth,
#   discrete 15 x 15 design (225 samples), survey-loc & hex-grid iteration 1,
#   phi in {0, 1, 10}.
#
# It produces the targets the figure scripts read (pphex, sampled_discrete);
# they stream the matching branch(es) via tar_read_raw(). Summary / continuous
# / file targets are intentionally omitted — they aren't needed for these
# figures (and the CV figures read Results/summary_*.rds from the full run).
#
# Run:  targets::tar_make()
# (The top panel of Fig 2, in plotFigure2.R, reads ProcessedData directly and
#  needs no targets at all; the bottom panel reads sampled_discrete/pphex.)

library(targets)

tar_option_set(
  packages = c("sf", "dplyr", "tidyr", "purrr", "tibble")
  # sequential, main storage: the pipeline is tiny, so no crew/clustermq needed
)

tar_source("R")

# ── Minimal parameter grids (single figure scenario) ─────────────────────────
grid_discrete <- tidyr::expand_grid(
  type            = "discrete",
  n_lines         = 15,
  n_samples       = 15,
  spacing         = "offset",
  iter_surveylocs = 1:10
)

list(
  # one pphex scenario -> one branch
  tar_target(
    grid_pphex,
    tidyr::expand_grid(
      n_whales          = 2000,
      parts_per_release = 100,
      depth             = 50,
      decay_constant    = 0.05,
      hex_cellsize      = 10000,
      iter_hexgrid      = 1,
      get_time          = 97
    )
  ),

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
  ),

  # the single 15 x 15 discrete design, iterations 1:10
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

  # cross(phi_d, pphex) = 3 branches (one per phi), matching the full pipeline's
  # structure so the figure scripts' branch-streaming loaders work unchanged.
  tar_target(
    sampled_discrete,
    simSampling(list(pphex), stations_d, phi_d),
    pattern = cross(phi_d, pphex)
  )
)
