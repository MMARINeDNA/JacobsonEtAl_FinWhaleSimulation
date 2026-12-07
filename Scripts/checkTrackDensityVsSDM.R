# Validation: does simulated whale track density reproduce the observed SDM
# density surface (Becker et al. 2018)? Addresses Reviewer 1's Figure 1 comment
# (why the simulated fields do not show the shelf-break hotspot of the observed
# densities). Run both UNWEIGHTED (each group counts as 1) and WEIGHTED (each
# group weighted by its assigned group size), and examine how the correlation
# changes with the spatial scale of aggregation.
#
# Track density = time-integrated occupancy: the count of hourly whale positions
# (<= 96 h) falling in each grid cell, summed over all 750 simulated groups and
# all hours. The observed SDM is individuals km^-2, so for a given cell the
# expected number of whales is Density x cell area.
#
# Run from the project root (paths are relative). Requires ProcessedData/.

suppressPackageStartupMessages({
  library(dplyr); library(sf); library(ggplot2); library(patchwork)
})
set.seed(42)

MAX_H  <- 96                               # simulation window (h)
N_DRAW <- 50                               # random group-size assignments
SDM_CELL_KM2 <- 100                        # each SDM grid point represents a 10 km cell

load("./ProcessedData/study_area.RData")   # study_area (sf, UTM 32610)
load("./ProcessedData/BpGS.RData")         # BpGS: 157 observed group sizes

# ── 1. Hourly whale occupancy (all 750 groups, <= MAX_H) ─────────────────────
hrs <- bind_rows(
  read.csv("./ProcessedData/FinWhaleLocsPerHr_1-500.csv"),
  read.csv("./ProcessedData/FinWhaleLocsPerHr_501-750.csv")
) |>
  filter(Time <= MAX_H * 3600) |>
  select(ID, X, Y)
whales_sf <- st_as_sf(hrs, coords = c("X", "Y"), crs = 32610)
ids <- sort(unique(hrs$ID))
cat(sprintf("Occupancy: %d whale-hours from %d groups (<=%dh)\n",
            nrow(hrs), length(ids), MAX_H))

# ── 2. Observed SDM as points (one per 10 km grid cell) ──────────────────────
BpDensity <- read.csv("./ProcessedData/Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv") |>
  filter(mlat > 42)
sdm_pts <- st_as_sf(
  data.frame(Density = BpDensity$Bp.2018Avg.Dens),
  geometry = st_geometry(st_transform(st_as_sf(
    data.frame(Lon = BpDensity$mlon - 360, Lat = BpDensity$mlat),
    coords = c("Lon", "Lat"), crs = 4326), 32610))
)

# ── Helper: aggregate occupancy + SDM to an arbitrary grid and correlate ─────
# grid: sf polygons with cell_id. Returns correlations of occupancy vs the
# expected number of whales per cell (sum of Density x SDM_CELL area).
corr_on_grid <- function(grid, gs = NULL) {
  sdm_cell <- st_join(sdm_pts, grid, join = st_within, left = FALSE) |>
    st_drop_geometry() |>
    group_by(cell_id) |>
    summarise(exp_whales = sum(Density) * SDM_CELL_KM2, .groups = "drop")
  occ_pts <- st_join(whales_sf, grid, join = st_within, left = FALSE) |>
    st_drop_geometry()
  if (is.null(gs)) {
    occ <- occ_pts |> count(cell_id, name = "occ")
  } else {
    occ <- occ_pts |> left_join(gs, by = "ID") |>
      group_by(cell_id) |> summarise(occ = sum(GS), .groups = "drop")
  }
  d <- grid |> st_drop_geometry() |> select(cell_id) |>
    left_join(sdm_cell, by = "cell_id") |>
    left_join(occ, by = "cell_id") |>
    filter(!is.na(exp_whales)) |>
    mutate(occ = coalesce(occ, 0))
  c(pearson  = cor(d$exp_whales, d$occ),
    spearman = cor(d$exp_whales, d$occ, method = "spearman"),
    n_cells  = nrow(d))
}

# ── Grid builder: n x n cells clipped to the study area ──────────────────────
build_grid <- function(n) {
  bb <- st_bbox(study_area)
  xb <- seq(bb["xmin"], bb["xmax"], length.out = n + 1)
  yb <- seq(bb["ymin"], bb["ymax"], length.out = n + 1)
  cells <- list(); k <- 1L
  for (i in seq_len(n)) for (j in seq_len(n)) {
    cells[[k]] <- st_sf(cell_id = k, geometry = st_sfc(st_polygon(list(rbind(
      c(xb[i], yb[j]), c(xb[i+1], yb[j]), c(xb[i+1], yb[j+1]),
      c(xb[i], yb[j+1]), c(xb[i], yb[j])))), crs = st_crs(study_area)))
    k <- k + 1L
  }
  st_intersection(do.call(rbind, cells), st_union(study_area))
}

# ── 3. Core comparison at ~10 km resolution (SDM-native cells) ───────────────
grid10 <- build_grid(50)                   # ~10 km cells over the ~500 km domain
gs_draws <- lapply(seq_len(N_DRAW), function(i)
  data.frame(ID = ids, GS = sample(BpGS, length(ids), replace = TRUE)))

unw10 <- corr_on_grid(grid10)
w10   <- vapply(gs_draws, function(gs) corr_on_grid(grid10, gs)[c("pearson","spearman")],
                numeric(2))

cat("\n==== Track occupancy vs observed SDM, ~10 km cells ====\n")
cat(sprintf("Cells: %d\n", unw10["n_cells"]))
cat(sprintf("UNWEIGHTED: Pearson r = %.3f | Spearman = %.3f\n",
            unw10["pearson"], unw10["spearman"]))
cat(sprintf("WEIGHTED (x group size, %d draws): Pearson r = %.3f (sd %.3f) | Spearman = %.3f (sd %.3f)\n",
            N_DRAW, mean(w10["pearson",]), sd(w10["pearson",]),
            mean(w10["spearman",]), sd(w10["spearman",])))

# ── 4. Correlation vs aggregation scale ──────────────────────────────────────
# At finer scales, few whale-hours fall in each cell so Poisson sampling noise
# dominates; at coarser scales that noise averages out. This shows whether the
# moderate 10 km correlation is a finite-sample (low-density) effect rather than
# a structural failure of the movement model.
ns <- c(2, 4, 5, 10, 20, 35, 50)
scale_tbl <- do.call(rbind, lapply(ns, function(n) {
  g  <- build_grid(n)
  uw <- corr_on_grid(g)
  wv <- vapply(gs_draws, function(gs) corr_on_grid(g, gs)["pearson"], numeric(1))
  data.frame(n = n, n_cells = uw["n_cells"],
             mean_cell_km = sqrt(as.numeric(st_area(st_union(study_area))) / 1e6 / uw["n_cells"]),
             r_unweighted = uw["pearson"],
             r_weighted   = mean(wv))
}))
row.names(scale_tbl) <- NULL
cat("\n==== Pearson r by aggregation scale ====\n")
print(scale_tbl, digits = 3)
write.csv(scale_tbl, "./Results/TrackDensityVsSDM_byScale.csv", row.names = FALSE)

# ── 5. Figures ───────────────────────────────────────────────────────────────
# (a) Scatterplots at 10 km (one representative weighted draw)
occ_pts <- st_join(whales_sf, grid10, join = st_within, left = FALSE) |> st_drop_geometry()
sdm_cell <- st_join(sdm_pts, grid10, join = st_within, left = FALSE) |> st_drop_geometry() |>
  group_by(cell_id) |> summarise(exp_whales = sum(Density) * SDM_CELL_KM2, .groups = "drop")
base <- grid10 |> st_drop_geometry() |> select(cell_id) |> left_join(sdm_cell, by = "cell_id") |>
  filter(!is.na(exp_whales))
d_uw <- base |> left_join(count(occ_pts, cell_id, name = "occ"), by = "cell_id") |> mutate(occ = coalesce(occ, 0))
d_w  <- base |> left_join(occ_pts |> left_join(gs_draws[[1]], by = "ID") |>
         group_by(cell_id) |> summarise(occ = sum(GS), .groups = "drop"), by = "cell_id") |>
         mutate(occ = coalesce(occ, 0))
p1 <- ggplot(d_uw, aes(exp_whales, occ)) + geom_point(alpha=.4, size=.8) +
  geom_smooth(method="lm", se=FALSE, colour="firebrick", linewidth=.6) +
  labs(title="Unweighted (group occupancy)",
       x="Expected whales per cell (SDM)", y="Whale-hours per cell") + theme_minimal()
p2 <- ggplot(d_w, aes(exp_whales, occ)) + geom_point(alpha=.4, size=.8) +
  geom_smooth(method="lm", se=FALSE, colour="firebrick", linewidth=.6) +
  labs(title="Weighted by group size",
       x="Expected whales per cell (SDM)", y="Weighted whale-hours per cell") + theme_minimal()
ggsave("./Figures/TrackDensityVsSDM_Scatter.png",
       (p1 | p2) + plot_annotation(
         title = sprintf("Simulated track occupancy (<=%dh) vs observed SDM density, ~10 km cells", MAX_H)),
       width = 11, height = 5, dpi = 130)

# (b) Correlation vs scale
scale_long <- tidyr::pivot_longer(scale_tbl, c(r_unweighted, r_weighted),
                                  names_to = "weighting", values_to = "r")
p3 <- ggplot(scale_long, aes(mean_cell_km, r, colour = weighting)) +
  geom_line() + geom_point(size = 2) +
  scale_x_log10() + expand_limits(y = c(0, 1)) +
  labs(title = "Track density vs SDM: Pearson r increases with aggregation scale",
       x = "Mean cell width (km, log scale)", y = "Pearson r (occupancy vs expected whales)",
       colour = NULL) + theme_minimal()
ggsave("./Figures/TrackDensityVsSDM_ByScale.png", p3, width = 7, height = 4.5, dpi = 130)

cat("\nSaved: Figures/TrackDensityVsSDM_Scatter.png, Figures/TrackDensityVsSDM_ByScale.png,",
    "Results/TrackDensityVsSDM_byScale.csv\n")
