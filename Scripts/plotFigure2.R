# Figure 2 — combined builder
# Merged from the three former scripts:
#   - Scripts/plotFigure2_GridCells.R          (top panel "a")
#   - Scripts/plotFigure2b_TrueVEstParticles.R (bottom panel "b")
#   - Scripts/compileFig2.R                     (stack a over b)
#
# Top panel (a): true number of whales vs true number of particles per grid
# cell, across eight grid resolutions (NxN divisions of the study area,
# clipped to the study-area polygon).
# Bottom panel (b): true vs estimated particles per cell, faceted phi (rows)
# x design (cols), with 95% confidence-interval error bars on the estimates.
#
# Facet strip labels use plotmath so "km^2" renders as a proper superscript,
# and the design line reads "n x n" (e.g. "2 x 2").

library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)     # facet_grid2() + facetted_pos_scales() (Fig2b)
library(targets)
library(scales)
library(cowplot)   # plot_grid (compile step)

# ── Shared inputs ─────────────────────────────────────────────────────────────
load("./ProcessedData/study_area.RData")
load("./ProcessedData/particle_locs_97hrs.RData")
# drop exact duplicate rows (track 500 is in two Data/ folders)
particle_locs <- dplyr::distinct(particle_locs)

# Format a km^2 area for use inside a plotmath strip label. The trailing "^2"
# in the label string superscripts the 2; here we just produce the number.
fmt_area <- function(v) trimws(format(round(v), big.mark = ","))

# Study-area extent, used to annotate approximate cell dimensions in the strips.
bbox_sa   <- st_bbox(study_area)
xrange_km <- as.numeric(bbox_sa["xmax"] - bbox_sa["xmin"]) / 1000
yrange_km <- as.numeric(bbox_sa["ymax"] - bbox_sa["ymin"]) / 1000

# Build the named vector of plotmath strip labels for one set of grid
# resolutions. Three stacked lines via atop():
#   line 1: design        "n x n"
#   line 2: mean cell area "[prefix]<area> km^2"  (km^2 as a real superscript)
#   line 3: approx dims    "(~W x H km)"
# `prefix` lets the top panel say "Mean = " while the bottom panel omits it.
make_strip_labels <- function(n_vec, mean_km2_vec, prefix = "") {
  setNames(
    sprintf(
      'atop("%d x %d", atop("%s%s km"^2, "(~%d x %d km)"))',
      n_vec, n_vec,
      prefix, fmt_area(mean_km2_vec),
      as.integer(round(xrange_km / n_vec)),
      as.integer(round(yrange_km / n_vec))
    ),
    paste0(n_vec, "x", n_vec)
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# TOP PANEL (a): true whales vs true particles per grid cell
# ══════════════════════════════════════════════════════════════════════════════

# ── Inputs ───────────────────────────────────────────────────────────────────
n_whales          <- 2000
parts_per_release <- 100
get_time          <- 97
decay_constant    <- 0.05
n_values          <- c(2, 3, 4, 5, 10, 25, 50, 100)
set.seed(20260325)

load("./ProcessedData/BpGS.RData")
load("./ProcessedData/BpLocs_1-729.RData")

# ── Random groups -> group sizes ─────────────────────────────────────────────
groups <- vector()
nwhales <- 0
while (nwhales < n_whales) {
  groups  <- c(groups, BpGS[runif(1, 1, length(BpGS))])
  nwhales <- sum(groups)
}
ngroups <- length(groups)
# sample only tracks that have particle data (179-181 have none)
rgroups <- sample(intersect(BpLocs$ID, unique(particle_locs$ID)), ngroups, replace = TRUE)
gdf     <- data.frame(ID = rgroups, GS = groups)

# ── Weighted particles at hour=97, surface bin ───────────────────────────────
particle_locs_weights <- particle_locs |>
  filter(ID %in% rgroups) |>
  right_join(gdf, by = "ID") |>
  filter(hour == get_time) |>
  st_as_sf(coords = c("X", "Y"), crs = 32610) |>
  # Time is the hourly step since release (1 = just released), so age = Time - 1
  mutate(NParticles = parts_per_release * GS *
                      exp(-decay_constant * (Time - 1))) |>
  filter(depth_bin == 50)   # 50 m, matching the scenario in the lower panel

# ── Whale locations with group sizes ─────────────────────────────────────────
whales_sf <- BpLocs |>
  filter(ID %in% gdf$ID) |>
  right_join(gdf, by = "ID") |>
  st_as_sf(coords = c("X", "Y"), crs = 32610)

# ── N x N grid builder ───────────────────────────────────────────────────────
build_grid_clipped <- function(study_area, n) {
  bbox     <- st_bbox(study_area)
  x_breaks <- seq(bbox["xmin"], bbox["xmax"], length.out = n + 1)
  y_breaks <- seq(bbox["ymin"], bbox["ymax"], length.out = n + 1)

  cells <- vector("list", n * n)
  k <- 1L
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      poly <- st_polygon(list(rbind(
        c(x_breaks[i],     y_breaks[j]),
        c(x_breaks[i + 1], y_breaks[j]),
        c(x_breaks[i + 1], y_breaks[j + 1]),
        c(x_breaks[i],     y_breaks[j + 1]),
        c(x_breaks[i],     y_breaks[j])
      )))
      cells[[k]] <- st_sf(
        cell_id  = k,
        geometry = st_sfc(poly, crs = st_crs(study_area))
      )
      k <- k + 1L
    }
  }
  grid_sf <- do.call(rbind, cells)
  st_intersection(grid_sf, st_union(study_area))
}

# ── Per-grid summarisation ───────────────────────────────────────────────────
compute_grid_stats <- function(n) {
  grid     <- build_grid_clipped(study_area, n)
  parts_t  <- st_transform(particle_locs_weights, crs = st_crs(grid))
  whales_t <- st_transform(whales_sf,             crs = st_crs(grid))

  particles_in_cells <- st_join(parts_t, grid, join = st_within) |>
    st_drop_geometry() |>
    group_by(cell_id) |>
    summarise(PP = sum(NParticles, na.rm = TRUE), .groups = "drop")

  whales_in_cells <- st_join(whales_t, grid, join = st_within) |>
    st_drop_geometry() |>
    group_by(cell_id) |>
    summarise(NWhales = sum(GS, na.rm = TRUE), .groups = "drop")

  grid_with_area <- grid |>
    mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)

  grid_with_area |>
    st_drop_geometry() |>
    left_join(particles_in_cells, by = "cell_id") |>
    left_join(whales_in_cells,    by = "cell_id") |>
    replace_na(list(PP = 0, NWhales = 0)) |>
    mutate(n_label = paste0(n, "x", n))
}

grids_all <- bind_rows(lapply(n_values, compute_grid_stats)) |>
  mutate(n_label = factor(n_label,
                          levels = paste0(n_values, "x", n_values)))

# Compact "1e4 / 1.5e6" style scientific notation for the y-axis.
sci_label_top <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) return(NA_character_)
    if (v == 0)  return("0")
    s     <- formatC(v, format = "e", digits = 1)
    parts <- strsplit(s, "e")[[1]]
    mant  <- sub("\\.0$", "", parts[1])         # drop trailing ".0"
    paste0(mant, "e", as.integer(parts[2]))     # strip "+" and leading zeros
  }, character(1))
}

# Mean clipped-cell area per resolution, for the strip labels.
mean_km2_top <- vapply(n_values, function(n) {
  mean(grids_all$area_km2[grids_all$n_label == paste0(n, "x", n)])
}, numeric(1))

top_labels <- make_strip_labels(n_values, mean_km2_top, prefix = "Mean = ")

# ── Plot: 2 rows x 4 cols, free scales per panel ─────────────────────────────
Fig2 <- ggplot(grids_all, aes(x = NWhales, y = PP)) +
  geom_point(alpha = 0.5) +
  facet_wrap(~ n_label, nrow = 2, scales = "free",
             labeller = as_labeller(top_labels, label_parsed)) +
  xlab("True Number of Whales") +
  ylab("True Number of Particles") +
  theme_minimal() +
  expand_limits(x = 0, y = 0) +
  scale_x_continuous(breaks = pretty_breaks(n = 3)) +
  scale_y_continuous(breaks = pretty_breaks(n = 3), labels = sci_label_top)

ggsave(plot = Fig2,
       filename = "./Figures/Figure2_GridCells_WhalesVParticles.png",
       width = 10, height = 5, units = "in")

saveRDS(Fig2, "./Results/Figure2_GridCells.rds")

# Per-resolution correlations for reference.
cor_table <- grids_all |>
  group_by(n_label) |>
  summarise(
    n_cells       = n(),
    mean_cell_km2 = mean(area_km2),
    cor_NW_PP     = cor(NWhales, PP),
    .groups       = "drop"
  ) |>
  mutate(cell_width_km = sqrt(mean_cell_km2))   # approx cell dimension, for
                                                # mapping to the 10/50/100 km
                                                # correlations cited in the text

print(cor_table)

write.csv(cor_table, "./Results/Figure2_correlations.csv", row.names = FALSE)

# ── Companion: correlation vs mean cell size, linear fit on log(area) ────────
p_cor <- ggplot(cor_table,
                aes(x = mean_cell_km2, y = cor_NW_PP)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_point(size = 3) +
  geom_text(aes(label = n_label),
            vjust = 1.8, size = 3.2, color = "grey25") +
  scale_x_log10(labels = sci_label_top) +
  expand_limits(y = c(0, 1)) +
  theme_minimal() +
  xlab(expression("Mean grid cell area (km"^2*", log scale)")) +
  ylab("Correlation: # whales vs # particles per cell")

ggsave(plot = p_cor,
       filename = "./Figures/Figure2_GridCells_CorByCellSize.png",
       width = 6, height = 4, units = "in")

# ══════════════════════════════════════════════════════════════════════════════
# BOTTOM PANEL (b): true vs estimated particles per cell
# ══════════════════════════════════════════════════════════════════════════════

# ── Single scenario shown in this panel ──────────────────────────────────────
# Figure 2b is one coherent scenario, not the whole sweep: 2000 whales, decay
# 0.05/hr, 10 km hexes, 100 particles/whale, 50 m, discrete 15x15 design (225
# samples), one survey-loc and hex-grid iteration. phi is NOT fixed here -- it
# varies across the panel rows. Filtering at load time also keeps memory tiny
# (loading the whole branched sampled_discrete is what gets OOM-killed).
scn <- list(n_whales = 2000, decay_constant = 0.05, hex_cellsize = 10000,
            parts_per_release = 100, depth_bin = 50,
            n_lines = 15, n_samples = 15,
            iter_surveylocs = 1, iter_hexgrid = 1)

# stream sampled_discrete branch-by-branch, keeping only this scenario's rows
sampled_branches <- tar_meta(targets_only = TRUE) |>
  dplyr::filter(name == "sampled_discrete") |>
  dplyr::pull(children) |>
  unlist()

.keep <- list()
for (b in sampled_branches) {
  x <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (is.null(x)) next
  x <- dplyr::filter(x,
        n_whales == scn$n_whales, decay_constant == scn$decay_constant,
        hex_cellsize == scn$hex_cellsize, parts_per_release == scn$parts_per_release,
        depth_bin == scn$depth_bin, n_lines == scn$n_lines, n_samples == scn$n_samples,
        iter_surveylocs == scn$iter_surveylocs, iter_hexgrid == scn$iter_hexgrid)
  if (nrow(x) > 0) .keep[[b]] <- x
  rm(x); gc(FALSE)
}
sampled_discrete <- do.call(rbind, .keep)   # rbind preserves the sf class / CRS
rm(.keep); gc(FALSE)

# pphex: keep only the single matching hex grid (same scenario)
match_scn <- function(p) {
  g <- function(col, val) length(unique(p[[col]])) == 1 && unique(p[[col]]) == val
  g("n_whales", scn$n_whales) && g("decay_constant", scn$decay_constant) &&
    g("hex_cellsize", scn$hex_cellsize) && g("parts_per_release", scn$parts_per_release) &&
    g("depth_bin", scn$depth_bin) && g("iter_hexgrid", scn$iter_hexgrid)
}
pphex_branches <- tar_meta(targets_only = TRUE) |>
  dplyr::filter(name == "pphex") |>
  dplyr::pull(children) |>
  unlist()

pphex <- list()
for (b in pphex_branches) {
  p <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (!is.null(p) && match_scn(p)) pphex[[length(pphex) + 1]] <- p
  rm(p); gc(FALSE)
}
stopifnot(length(pphex) == 1)   # exactly one grid matches the scenario

# ── Core function: one iteration, one n ──────────────────────────────────────
summarise_pp_by_grid <- function(study_area, sampled_discrete_iter,
                                 pphex_iter, n) {

  # Hex area pulled from the simulation metadata — was hard-coded as 115.5
  # (the hex's bounding-box area, ~1.333x its true area).
  hex_cellkm2 <- unique(sampled_discrete_iter$hex_cellkm2)
  stopifnot(length(hex_cellkm2) == 1)

  # ── 1. Build n x n grid ────────────────────────────────────────────────────
  bbox     <- st_bbox(study_area)
  x_breaks <- seq(bbox["xmin"], bbox["xmax"], length.out = n + 1)
  y_breaks <- seq(bbox["ymin"], bbox["ymax"], length.out = n + 1)

  grid_cells <- vector("list", n * n)
  cell_id    <- 1L

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      cell_poly <- st_polygon(list(rbind(
        c(x_breaks[i],     y_breaks[j]),
        c(x_breaks[i + 1], y_breaks[j]),
        c(x_breaks[i + 1], y_breaks[j + 1]),
        c(x_breaks[i],     y_breaks[j + 1]),
        c(x_breaks[i],     y_breaks[j])
      )))
      grid_cells[[cell_id]] <- list(
        cell_id  = cell_id,
        col_idx  = i,
        row_idx  = j,
        geometry = cell_poly
      )
      cell_id <- cell_id + 1L
    }
  }

  grid_sf <- do.call(rbind, lapply(grid_cells, function(x) {
    st_sf(
      cell_id  = x$cell_id,
      col_idx  = x$col_idx,
      row_idx  = x$row_idx,
      geometry = st_sfc(x$geometry, crs = st_crs(study_area))
    )
  }))

  # ── 2. Clip to study_area boundary ─────────────────────────────────────────
  study_area_union <- st_union(study_area)

  grid_clipped <- st_intersection(grid_sf, study_area_union) |>
    mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)

  # ── 3. Spatial join: pp_obs points ─────────────────────────────────────────
  sampled_iter    <- st_transform(sampled_discrete_iter,
                                  crs = st_crs(study_area))
  points_in_cells <- st_join(sampled_iter, grid_clipped, join = st_within)

  pp_by_cell <- points_in_cells |>
    st_drop_geometry() |>
    group_by(cell_id, col_idx, row_idx) |>
    summarise(
      pp_obs_sum = sum(pp_obs, na.rm = TRUE),
      k          = n(),
      var_obs    = if (n() > 1)
        (1 / (n() * (n() - 1))) * sum((pp_obs - mean(pp_obs))^2,
                                      na.rm = TRUE)
      else
        NA_real_,
      .groups = "drop"
    )

  # ── 4. Truth: area-weighted sum of pphex$PP per cell ───────────────────────
  # This is the correct comparison for est_particles (both in "weighted PP"
  # units: parts_per_release * GS * decay summed over particles at the sampled
  # depth bin). Computed from the hex grid (a few hundred polygons), so no
  # join against the raw particle locations is needed.
  pphex_iter <- st_transform(pphex_iter, crs = st_crs(study_area)) |>
    select(polygon_id, PP)

  hex_cell_inter <- suppressWarnings(st_intersection(pphex_iter, grid_clipped))
  hex_cell_inter$inter_km2 <- as.numeric(st_area(hex_cell_inter)) / 1e6

  cell_truth <- hex_cell_inter |>
    st_drop_geometry() |>
    mutate(contrib_true = PP * inter_km2 / hex_cellkm2) |>
    group_by(cell_id) |>
    summarise(true_pp_in_cell = sum(contrib_true, na.rm = TRUE), .groups = "drop")

  # ── 5. Assemble: design-based scaling estimator and its SE ─────────────────
  # est_particles[cell] = pp_obs_sum / (k * hex_area / cell_area). var_obs is
  # Var(mean(pp_obs)) (SE^2 of the per-sample mean), so the cell-estimate SE
  # scales by cell_area / hex_area.
  grid_clipped |>
    st_drop_geometry() |>
    left_join(pp_by_cell, by = c("cell_id", "col_idx", "row_idx")) |>
    left_join(cell_truth, by = "cell_id") |>
    mutate(
      pp_obs_sum       = replace(pp_obs_sum,      is.na(pp_obs_sum),      0),
      k                = replace(k,               is.na(k),               0),
      true_pp_in_cell  = replace(true_pp_in_cell, is.na(true_pp_in_cell), 0),
      conv_fact        = k * hex_cellkm2 / area_km2,
      est_particles    = if_else(conv_fact > 0, pp_obs_sum / conv_fact, NA_real_),
      se_est_particles = sqrt(var_obs) * (area_km2 / hex_cellkm2)
    ) |>
    arrange(cell_id)
}

# ── Wrapper: loop over phi, iter_hexgrid, iter_surveylocs, and n ────────────
run_all_grids <- function(study_area, sampled_discrete,
                          pphex, n_values = c(2, 3, 4, 5)) {

  # Build lookup: iter_hexgrid -> index in the pphex list.
  pphex_iter_ids <- vapply(pphex, function(p) unique(p$iter_hexgrid), numeric(1))

  iter_combos <- sampled_discrete |>
    st_drop_geometry() |>
    distinct(phi, iter_hexgrid, iter_surveylocs)

  results_list <- vector("list", nrow(iter_combos) * length(n_values))
  idx          <- 1L

  for (n in n_values) {
    for (row in seq_len(nrow(iter_combos))) {

      phi_val     <- iter_combos$phi[row]
      hexgrid_val <- iter_combos$iter_hexgrid[row]
      survey_val  <- iter_combos$iter_surveylocs[row]

      iter_data <- sampled_discrete |>
        filter(phi           == phi_val,
               iter_hexgrid    == hexgrid_val,
               iter_surveylocs == survey_val)

      pphex_iter <- pphex[[which(pphex_iter_ids == hexgrid_val)]]

      grid_result <- summarise_pp_by_grid(
        study_area            = study_area,
        sampled_discrete_iter = iter_data,
        pphex_iter            = pphex_iter,
        n                     = n
      )

      results_list[[idx]] <- grid_result |>
        mutate(
          n_label         = paste0(n, "x", n),
          phi             = phi_val,
          iter_hexgrid    = hexgrid_val,
          iter_surveylocs = survey_val
        )

      idx <- idx + 1L
    }
  }

  bind_rows(results_list)
}

# ── Run ───────────────────────────────────────────────────────────────────────
# sampled_discrete was already restricted to keep_surveyloc / keep_hexgrid at
# load time (see above), so the phi panels differ only in observation noise and
# no further subsetting is needed.
sampled_subset <- sampled_discrete

# Fig 2b shows a single example realization (survey-loc iteration 1, pinned at
# load time above). The across-realization interval-coverage analysis lives in
# Scripts/coverageFig2b.R.
results <- run_all_grids(study_area, sampled_subset, pphex,
                         n_values = c(2, 3, 4, 5))

save(results, file = "./Results/plotFigure2b_TrueVEstParticles.RData")

# ── Plot ──────────────────────────────────────────────────────────────────────
# Cell/hex scaling estimator only, faceted by phi (rows) and n_label (cols).
# Error bars are the 95% confidence interval for est_particles
# (+/- 1.96 * SE; NA when k <= 1 in the cell).
#
# We want each panel square with equal x/y scaling (so the 1:1 line is a true
# 45-degree diagonal), but coord_equal() / coord_fixed() error with the per-
# panel free scales used here ("coord_cartesian() doesn't support free
# scales"). Equivalent result without a coord: give every panel identical x
# and y limits and force a square panel box via theme(aspect.ratio = 1). With
# x-range == y-range, a square box maps one data unit to the same physical
# distance on both axes — exactly what coord_equal() would do.
#
# Limits are the tightest possible per column: the minimum upper bound that
# still contains every point and its 95% CI whisker anywhere in that column,
# shared across the phi rows so a column reads on one common scale.

# 95% CI half-width per estimate; panel limits must contain the upper whisker.
ci_mult <- 1.96

# One limit per column (n_label), taken over all phi rows so it is the
# smallest [0, lim_max] window that contains every point and CI whisker
# in the column.
panel_lims <- results |>
  group_by(n_label) |>
  summarise(
    lim_max = pmax(1, max(c(true_pp_in_cell,
                            est_particles + ci_mult * se_est_particles),
                          na.rm = TRUE)),
    .groups = "drop"
  ) |>
  arrange(n_label)   # alphabetical: 2x2, 3x3, 4x4, 5x5

# Scientific notation in "2E6" style: one sig fig mantissa, capital E, no
# leading zeros or sign on the exponent. "0" shown plainly at the origin.
sci_label_bottom <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) return(NA_character_)
    if (v == 0)  return("0")
    s     <- formatC(v, format = "e", digits = 0)   # e.g. "2e+06"
    parts <- strsplit(s, "e")[[1]]
    paste0(parts[1], "e", as.integer(parts[2]))     # "2E6"
  }, character(1))
}

# x and y share identical limits per column, so default breaks fall at the
# same positions on both axes and the 1:1 line stays a real diagonal. The
# default 5% expansion keeps points/whiskers off the panel edge symmetrically.
make_scale <- function(m, axis = c("x", "y")) {
  fun <- if (match.arg(axis) == "x") scale_x_continuous else scale_y_continuous
  fun(limits = c(0, m), labels = sci_label_bottom)
}
# One scale per column, then repeat across the phi rows. facet_grid2's
# panel order is row-major (phi=0:all n_labels, phi=1:all n_labels, ...),
# so we tile the per-column scales `n_phi` times.
n_phi    <- length(unique(results$phi))
col_x    <- lapply(panel_lims$lim_max, make_scale, axis = "x")
col_y    <- lapply(panel_lims$lim_max, make_scale, axis = "y")
scales_x <- rep(col_x, times = n_phi)
scales_y <- rep(col_y, times = n_phi)

# Column strip labels (plotmath: design "n x n" / mean km^2 / approx dims).
n_values_2b <- sort(as.integer(sub("x.*", "", unique(as.character(results$n_label)))))

mean_km2_2b <- vapply(n_values_2b, function(n) {
  mean(results$area_km2[results$n_label == paste0(n, "x", n)])
}, numeric(1))

bottom_labels <- make_strip_labels(n_values_2b, mean_km2_2b)

# Row order (top -> bottom): phi = NA (the noiseless phi = 0 case), then 10, then 1.
Fig2b <- ggplot(results |> mutate(phi = factor(phi, levels = c(0, 10, 1))),
                aes(x = true_pp_in_cell, y = est_particles)) +
  geom_abline(intercept = 0, slope = 1, color = "gray") +
  geom_errorbar(
    aes(ymin = est_particles - ci_mult * se_est_particles,
        ymax = est_particles + ci_mult * se_est_particles),
    width = 0, alpha = 0.4
  ) +
  geom_point(alpha = 0.6) +
  facet_grid2(phi ~ n_label,
              scales = "free", independent = "all",
              labeller = labeller(
                phi     = as_labeller(c("0"  = 'phi == "NA"',
                                        "1"  = 'phi == 1',
                                        "10" = 'phi == 10'),
                                      label_parsed),
                n_label = as_labeller(bottom_labels, label_parsed)
              )) +
  facetted_pos_scales(x = scales_x, y = scales_y) +
  theme_minimal() +
  theme(aspect.ratio = 1) +
  xlab("True Number of Particles") +
  ylab("Estimated Number of Particles")

ggsave(plot = Fig2b,
       file = "./Figures/Figure2b_TrueVEstParticles.png",
       width = 8, height = 7, units = "in")

saveRDS(Fig2b, "./Results/Figure2b.rds")

# ── Companion plot: the grid cells themselves ────────────────────────────────
# 2x2 panel layout, one facet per n. Reuses the same grid construction logic
# as summarise_pp_by_grid so the cells match what was used in the analysis.
n_values_cells <- c(2, 3, 4, 5)
grid_cells_all <- do.call(rbind, lapply(n_values_cells, function(n) {
  g <- build_grid_clipped(study_area, n)
  g$n_label <- paste0(n, "x", n)
  g
}))

p_gridcells <- ggplot() +
  geom_sf(data = study_area, fill = "grey90", color = "grey40") +
  geom_sf(data = grid_cells_all, fill = NA, color = "red", linewidth = 0.5) +
  facet_wrap(~ n_label, ncol = 2) +
  theme_minimal() +
  theme(axis.text  = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave(plot = p_gridcells,
       file = "./Figures/Figure2b_GridCells.png",
       width = 8, height = 8, units = "in")

# Interval-coverage of the Fig 2b estimates (pooled over survey-loc
# realizations) is computed separately in Scripts/coverageFig2b.R.

# ══════════════════════════════════════════════════════════════════════════════
# COMPILE: stack Fig2 (top, "a") over Fig2b (bottom, "b")
# ══════════════════════════════════════════════════════════════════════════════
# Fig2b has right-side phi strips (from facet_grid2); Fig2 doesn't.
# align = "v" with axis = "lr" tells cowplot to pad the narrower plot
# so the left AND right edges of the panel areas line up vertically.
combined <- plot_grid(
  Fig2, Fig2b,
  ncol           = 1,
  rel_heights    = c(5, 7),
  labels         = c("a", "b"),
  label_size     = 18,
  label_fontface = "bold",
  label_x        = 0.01,
  label_y        = 0.99,
  hjust          = 0,
  vjust          = 1,
  align          = "v",
  axis           = "lr"
)

# Full-page vertical: US Letter portrait (8.5 x 11 in).
ggsave(plot     = combined,
       filename = "./Figures/Figure2_Combined.pdf",
       width    = 8.5, height = 11, units = "in")

ggsave(plot     = combined,
       filename = "./Figures/Figure2_Combined.png",
       width    = 8.5, height = 11, units = "in", dpi = 300)
