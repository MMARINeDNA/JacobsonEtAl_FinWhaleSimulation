# Scripts/coverageFig2b.R
# -----------------------------------------------------------------------------
# Lightweight interval-coverage analysis for Figure 2b.
#
# For the Fig 2b scenario (2000 whales, 100 particles/whale, decay 0.05/hr,
# 10 km hexes, discrete 15x15 design at 50 m), pool over ALL survey-loc
# realizations in the _targets store and report, per resolution (n x n) and
# overdispersion (phi), the fraction of subareas whose +/-1 SE and +/-2 SE
# interval on the estimated particle count contains the true count.
#
# EFFICIENCY: because the hexgrid iteration is fixed, the per-subarea TRUTH and
# the grid geometry are identical across survey-loc iterations -- only the
# sampler locations change. So we build the grid and the area-weighted truth
# (from pphex) ONCE per resolution, then only the cheap station->cell join
# (~200 points) varies per iteration. We never touch the 7M-particle file: the
# truth used by Fig 2b is the area-weighted pphex sum (the raw particle count
# was a diagnostic that the figure/coverage do not use). This mirrors the
# estimator in plotFigure2.R::summarise_pp_by_grid (steps 3 and 5).
#
# Prerequisite: targets store built with iter_surveylocs = 1:10  (tar_make()).
# Run (lid open):  caffeinate -i Rscript Scripts/coverageFig2b.R
# Writes: Results/Figure2b_coverage_table.csv, Results/manuscript_values/coverage_values.tex
# -----------------------------------------------------------------------------

suppressMessages({
  library(sf); library(dplyr); library(tidyr); library(targets)
})

load("./ProcessedData/study_area.RData")
study_area_union <- st_union(study_area)
sa_crs           <- st_crs(study_area)

# ── Fig 2b scenario: ALL survey-loc iterations, hex-grid iteration 1 ─────────
scn <- list(n_whales = 2000, decay_constant = 0.05, hex_cellsize = 10000,
            parts_per_release = 100, depth_bin = 50,
            n_lines = 15, n_samples = 15, iter_hexgrid = 1)

# stream sampled_discrete branch-by-branch, keeping all iter_surveylocs
sampled_branches <- tar_meta(targets_only = TRUE) |>
  filter(name == "sampled_discrete") |> pull(children) |> unlist()
.keep <- list()
for (b in sampled_branches) {
  x <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (is.null(x)) next
  x <- filter(x,
              n_whales == scn$n_whales, decay_constant == scn$decay_constant,
              hex_cellsize == scn$hex_cellsize,
              parts_per_release == scn$parts_per_release,
              depth_bin == scn$depth_bin, n_lines == scn$n_lines,
              n_samples == scn$n_samples, iter_hexgrid == scn$iter_hexgrid)
  if (nrow(x) > 0) .keep[[b]] <- x
  rm(x); gc(FALSE)
}
sampled <- do.call(rbind, .keep) |> st_transform(sa_crs)
rm(.keep); gc(FALSE)

hex_cellkm2 <- unique(sampled$hex_cellkm2)
stopifnot(length(hex_cellkm2) == 1)

# pphex: the single matching hex grid (the fixed truth)
match_scn <- function(p) {
  g <- function(col, val) length(unique(p[[col]])) == 1 && unique(p[[col]]) == val
  g("n_whales", scn$n_whales) && g("decay_constant", scn$decay_constant) &&
    g("hex_cellsize", scn$hex_cellsize) &&
    g("parts_per_release", scn$parts_per_release) &&
    g("depth_bin", scn$depth_bin) && g("iter_hexgrid", scn$iter_hexgrid)
}
pphex_branches <- tar_meta(targets_only = TRUE) |>
  filter(name == "pphex") |> pull(children) |> unlist()
pphex <- NULL
for (b in pphex_branches) {
  p <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (!is.null(p) && match_scn(p)) { pphex <- p; break }
  rm(p); gc(FALSE)
}
stopifnot(!is.null(pphex))
pphex <- st_transform(pphex, sa_crs) |> select(polygon_id, PP)

# ── n x n grid clipped to the study area (geometry only) ─────────────────────
build_grid <- function(n) {
  bbox <- st_bbox(study_area)
  xb <- seq(bbox["xmin"], bbox["xmax"], length.out = n + 1)
  yb <- seq(bbox["ymin"], bbox["ymax"], length.out = n + 1)
  cells <- list(); id <- 1L
  for (i in seq_len(n)) for (j in seq_len(n)) {
    cells[[id]] <- st_sf(cell_id = id,
                         geometry = st_sfc(st_polygon(list(rbind(
                           c(xb[i], yb[j]), c(xb[i+1], yb[j]),
                           c(xb[i+1], yb[j+1]), c(xb[i], yb[j+1]),
                           c(xb[i], yb[j])))), crs = sa_crs))
    id <- id + 1L
  }
  do.call(rbind, cells) |>
    st_intersection(study_area_union) |>
    mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)
}

# ── Per-resolution: truth once, then est/SE per (phi, iter) ──────────────────
per_n <- function(n) {
  grid <- build_grid(n)

  # TRUTH (iteration-independent): area-weighted pphex sum per cell.
  true_by_cell <- suppressWarnings(st_intersection(pphex, grid)) |>
    mutate(inter_km2 = as.numeric(st_area(geometry)) / 1e6) |>
    st_drop_geometry() |>
    group_by(cell_id) |>
    summarise(true_pp_in_cell = sum(PP * inter_km2 / hex_cellkm2, na.rm = TRUE),
              .groups = "drop")

  # SAMPLES (all iters at once): which cell each station falls in, then the
  # design-based scaling estimator per (cell, phi, iter_surveylocs).
  pts <- st_join(sampled, grid, join = st_within) |>
    st_drop_geometry() |>
    filter(!is.na(cell_id))

  est <- pts |>
    group_by(cell_id, phi, iter_surveylocs) |>
    summarise(k          = n(),
              pp_obs_sum  = sum(pp_obs, na.rm = TRUE),
              var_obs     = if (n() > 1)
                (1 / (n() * (n() - 1))) * sum((pp_obs - mean(pp_obs))^2, na.rm = TRUE)
                else NA_real_,
              .groups = "drop") |>
    left_join(select(st_drop_geometry(grid), cell_id, area_km2), by = "cell_id") |>
    mutate(conv_fact        = k * hex_cellkm2 / area_km2,
           est_particles    = if_else(conv_fact > 0, pp_obs_sum / conv_fact, NA_real_),
           se_est_particles = sqrt(var_obs) * (area_km2 / hex_cellkm2)) |>
    left_join(true_by_cell, by = "cell_id") |>
    mutate(n_label = paste0(n, "x", n))
  est
}

results <- bind_rows(lapply(c(2, 3, 4, 5), per_n))

# ── Coverage: fraction of valid cell-observations whose +/-k SE covers truth ─
covat <- function(mult) results |>
  filter(!is.na(se_est_particles)) |>
  mutate(covers = true_pp_in_cell >= est_particles - mult * se_est_particles &
                  true_pp_in_cell <= est_particles + mult * se_est_particles) |>
  group_by(n_label, phi) |>
  summarise(n_obs = n(), prop = mean(covers), .groups = "drop")

n_realizations <- n_distinct(results$iter_surveylocs)

coverage_table <- covat(1) |> rename(cov_1se = prop) |>
  left_join(covat(2) |> select(n_label, phi, cov_2se = prop),
            by = c("n_label", "phi")) |>
  mutate(n_grid_cells = as.integer(sub("x.*", "", n_label))^2) |>
  select(design = n_label, n_grid_cells, phi, n_obs, cov_1se, cov_2se) |>
  arrange(match(phi, c(0, 10, 1)), n_grid_cells)   # phi blocks: NA (0), then 10, then 1

cat(sprintf("\nInterval coverage pooled over %d survey-location realisations\n", n_realizations))
cat("(proportion of cell-observations whose +/-1 SE and +/-2 SE interval contains the truth):\n")
print(as.data.frame(coverage_table), digits = 2)

write.csv(coverage_table, "./Results/Figure2b_coverage_table.csv", row.names = FALSE)

# ── Headline macros for the manuscript ───────────────────────────────────────
cov_get <- function(des, ph, col)
  coverage_table[[col]][coverage_table$design == des & coverage_table$phi == ph]
writeLines(c(
  "% coverage_values.tex - AUTO-GENERATED by Scripts/coverageFig2b.R",
  "% +/-1SE and +/-2SE interval coverage (%) of estimated particle counts (Fig 2b",
  "% scenario), pooled across survey-location realisations. Do not edit by hand.",
  sprintf("\\newcommand{\\nCoverageReals}{%d}",       n_realizations),
  sprintf("\\newcommand{\\covOneSEFine}{%.0f}",       100 * cov_get("5x5", 0, "cov_1se")),
  sprintf("\\newcommand{\\covTwoSEFine}{%.0f}",       100 * cov_get("5x5", 0, "cov_2se")),
  sprintf("\\newcommand{\\covTwoSEFinePhiOne}{%.0f}", 100 * cov_get("5x5", 1, "cov_2se"))
), "Results/manuscript_values/coverage_values.tex")

# ── Auto-generated SI table (\input in 05_SI.tex) ────────────────────────────
n_int    <- as.integer(sub("x.*", "", coverage_table$design))
# Display the noiseless phi = 0 case as "NA" (matching Fig 2b's row labels).
phi_disp <- ifelse(coverage_table$phi == 0, "NA", as.character(coverage_table$phi))
rows <- paste0("$", n_int, " \\times ", n_int, "$ & ",
               phi_disp, " & ", coverage_table$n_obs, " & ",
               round(100 * coverage_table$cov_1se), " & ",
               round(100 * coverage_table$cov_2se), " \\\\")
writeLines(c(
  "% coverage_table.tex - AUTO-GENERATED by Scripts/coverageFig2b.R. Do not edit by hand.",
  "\\begin{table}[H]",
  "\\centering",
  paste0("\\caption{Interval coverage for the Fig.~\\ref{fig:whalesvparticles}b ",
         "scenario: the percentage of subareas whose $\\pm1$ and $\\pm2$ ",
         "standard-error (SE) intervals on the estimated particle count contained ",
         "the true count, pooled across ", n_realizations, " survey-location ",
         "realisations, by subarea resolution and sampling variability parameter $\\phi$. ",
         "Nominal coverage under a normal approximation is approximately 68\\% ",
         "($\\pm1$SE) and 95\\% ($\\pm2$SE); $n$ is the number of cell-observations.}"),
  "\\label{tab:coverage}",
  "\\begin{tabular}{llrrr}",
  "\\hline",
  "Resolution & $\\phi$ & $n$ & $\\pm1$SE (\\%) & $\\pm2$SE (\\%) \\\\",
  "\\hline",
  rows,
  "\\hline",
  "\\end{tabular}",
  "\\end{table}"
), "Results/manuscript_values/coverage_table.tex")

cat("Wrote Results/Figure2b_coverage_table.csv, Results/manuscript_values/coverage_values.tex, coverage_table.tex\n")
