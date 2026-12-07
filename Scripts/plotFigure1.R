
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)
library(targets)
library(gridExtra)
library(patchwork)

load("ProcessedData/study_area.RData")

# Make a four panel figure of
# whale density, whale tracks, pphex, and example sampling
#
# Colour scheme: colourblind-friendly viridis-family palettes (all
# perceptually uniform and CVD-tested):
#   a) whale density   -> "mako"    (cool blue/teal)
#   b) track time      -> "rocket"  (warm; reversed so early = light)
#   c) eDNA particles  -> "cividis" colourbar (weighted particles per cell)
#   d) observed copies -> point SIZE in a single cividis-blue, x's for zeros.
#      Observed copies are small relative to the particle maximum, so a colour
#      scale shared with panel c rendered nearly every station at the dark end
#      and its colour legend looked like it belonged to c. Panel d therefore
#      encodes magnitude by size, not colour.

# whale density plot


# import density data
BpDensity <- read.csv(file = "./ProcessedData/Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv") %>%
  filter(mlat>42) # 60 lats and 71 lons

bp_df <- data.frame("Lon" = BpDensity$mlon - 360, 
                    "Lat" = BpDensity$mlat, 
                    "Density" = BpDensity$Bp.2018Avg.Dens)

# 1) Convert  dataset to sf points in WGS84
grid_centers <- st_as_sf(
  bp_df,
  coords = c("Lon", "Lat"),
  crs = 4326
)
# 2) Transform to a projected CRS in meters
grid_centers_proj <- st_transform(grid_centers, 32610)

# 3) Build 10 km x 10 km square polygons centered on each grid point
# alternate version
grid_polygons <- st_sf(
  cell_id = seq_len(nrow(grid_centers_proj)),
  bp_df,
  geometry = st_sfc(lapply(st_geometry(grid_centers_proj), function(g) {
    xy <- st_coordinates(g)
    st_polygon(list(matrix(c(
      xy[1] - 5000, xy[2] - 5000,
      xy[1] + 5000, xy[2] - 5000,
      xy[1] + 5000, xy[2] + 5000,
      xy[1] - 5000, xy[2] + 5000,
      xy[1] - 5000, xy[2] - 5000
    ), ncol = 2, byrow = TRUE)))
  }), crs = st_crs(grid_centers_proj))
) 

density_sa <- grid_polygons %>%
  st_intersection(st_union(study_area))

density_plot <- ggplot(density_sa) +
  geom_sf(data= study_area)+
  geom_sf(aes(fill = Density)) +
  theme_minimal()+
  
  scale_fill_viridis_c(name = expression("Whale density (km"^-2*")"), option = "mako")+
  theme(legend.position = "bottom") +
  guides(fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5
  )) +
  scale_x_continuous(n.breaks = 6)


## Plot 2: whale tracks

load("ProcessedData/PacNWBpTracks_1-750.RData")
load("ProcessedData/BpLocs_1-729.RData")

df_sf <- st_as_sf(df, 
                  crs = 32610, 
                  coords = c("X", "Y")) %>%
  st_intersection(st_union(study_area))  %>%
  mutate(Hours = Cumulative.Time/60/60) %>%
  filter(Hours <= 97) %>%
  filter(ID %in% BpLocs$ID)
  #group_by(ID) %>%
  #arrange(Cumulative.Time) %>%
  #summarise(do_union = FALSE) %>%
  #st_cast("LINESTRING")

whale_tracks <- ggplot(df_sf) +
  geom_sf(data = study_area) +
  geom_sf(data = df_sf, aes(color = Hours), size = 0.1) +
  theme_minimal()  +
  scale_color_viridis_c(name = "Time (hrs)", breaks = c(0, 48, 96), option = "rocket",
                        direction = -1) +
  theme(legend.position = "bottom")+
  guides(color = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5
  )) +
  scale_x_continuous(n.breaks = 6)



### Plots 3 & 4: Particles per hex (truth) and example samples (observed).
# Load both data objects first so panel c's colour limits and panel d's size
# limits can share the same maximum (shared_limits), keeping the two panels on a
# common magnitude scale even though c uses colour and d uses size.

# ── Single scenario shown in Figure 1 (matches Figure 2) ─────────────────────
# 2000 whales, decay 0.05/hr, 10 km hexes, 100 particles/whale, 50 m, discrete
# 15x15 design (225 samples), one survey-loc and hex-grid iteration, phi = 10.
# Pinning at load time also keeps memory tiny (loading the whole branched
# sampled_discrete is what gets OOM-killed).
scn <- list(n_whales = 2000, decay_constant = 0.05, hex_cellsize = 10000,
            parts_per_release = 100, depth_bin = 50,
            n_lines = 15, n_samples = 15,
            iter_surveylocs = 1, iter_hexgrid = 1, phi = 10)

# pphex map: the single matching hex grid
match_scn <- function(p) {
  g <- function(col, val) length(unique(p[[col]])) == 1 && unique(p[[col]]) == val
  g("n_whales", scn$n_whales) && g("decay_constant", scn$decay_constant) &&
    g("hex_cellsize", scn$hex_cellsize) && g("parts_per_release", scn$parts_per_release) &&
    g("depth_bin", scn$depth_bin) && g("iter_hexgrid", scn$iter_hexgrid)
}
pphex_branches <- tar_meta(targets_only = TRUE) |>
  dplyr::filter(name == "pphex") |> dplyr::pull(children) |> unlist()
pphex_2plot <- NULL
for (b in pphex_branches) {
  p <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (!is.null(p) && match_scn(p)) { pphex_2plot <- p; break }
  rm(p); gc(FALSE)
}
stopifnot(!is.null(pphex_2plot))
pphex_2plot <- pphex_2plot %>%
  st_intersection(st_union(study_area))

# discrete stations (phi = 10): stream branches, keep only this scenario/design
sampled_branches <- tar_meta(targets_only = TRUE) |>
  dplyr::filter(name == "sampled_discrete") |> dplyr::pull(children) |> unlist()
.keep <- list()
for (b in sampled_branches) {
  x <- tryCatch(tar_read_raw(b), error = function(e) NULL)
  if (is.null(x)) next
  x <- dplyr::filter(x,
        phi == scn$phi, n_whales == scn$n_whales, decay_constant == scn$decay_constant,
        hex_cellsize == scn$hex_cellsize, parts_per_release == scn$parts_per_release,
        depth_bin == scn$depth_bin, n_lines == scn$n_lines, n_samples == scn$n_samples,
        iter_surveylocs == scn$iter_surveylocs, iter_hexgrid == scn$iter_hexgrid)
  if (nrow(x) > 0) .keep[[b]] <- x
  rm(x); gc(FALSE)
}
sampled_discrete_phi10 <- do.call(rbind, .keep)
rm(.keep); gc(FALSE)

# Station counts for this example design, cited in the Fig 1 and Fig 2
# captions. Offset placement drops stations that fall outside the study area,
# so the realised count is below n_lines x n_samples.
writeLines(c(
  "% example_values.tex - AUTO-GENERATED by Scripts/plotFigure1.R. Do not edit by hand.",
  "% Example discrete survey shown in Fig 1d and Fig 2b.",
  sprintf("\\newcommand{\\exampleStationsTarget}{%d}", scn$n_lines * scn$n_samples),
  sprintf("\\newcommand{\\exampleStationsRealised}{%d}", nrow(sampled_discrete_phi10))),
  "Results/manuscript_values/example_values.tex")

breaks        <- c(0, 100000, 200000)
shared_limits <- c(0, max(c(pphex_2plot$PP,
                            sampled_discrete_phi10$pp_obs),
                          na.rm = TRUE))

pphex_plot <- ggplot(pphex_2plot) +
  geom_sf(data = study_area) +
  geom_sf(aes(fill = PP)) +
  theme_minimal() +
  scale_fill_viridis_c(name   = "Weighted eDNA particles (per 10km cell)",
                       option = "cividis",
                       breaks = breaks,
                       labels = scales::label_comma(),
                       limits = shared_limits) +
  theme(legend.position = "bottom") +
  guides(fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5
  )) +
  scale_x_continuous(n.breaks = 6)

# Panel d: observed eDNA copies at discrete stations, with magnitude encoded by
# point SIZE (not colour; see colour-scheme note above). Positive counts are
# drawn as sized dots in a single cividis-blue; zero observations (stations in
# cells with no eDNA) are drawn as small x's. Both appear in one "Observed copies
# of eDNA" size legend: 0 is the first break and that key is overridden to an x
# (via override.aes), so the x sits to the left of the dots; the zero layer
# itself is drawn with show.legend = FALSE.
samples_pos  <- dplyr::filter(sampled_discrete_phi10, pp_obs >  0)
samples_zero <- dplyr::filter(sampled_discrete_phi10, pp_obs == 0)

point_col  <- viridisLite::cividis(256)[96]  # single mid-blue from the cividis ramp
leg_breaks <- c(0, 25000, 50000, 75000)      # 0 -> x key, rest -> sized dots

eDNA_guide <- guide_legend(
  title.position = "top",  title.hjust = 0.5,
  label.position = "bottom", label.hjust = 0.5,
  override.aes = list(shape  = c(4, 16, 16, 16),
                      colour = c("grey30", point_col, point_col, point_col))
)

samples <- ggplot() +
  geom_sf(data = study_area) +
  geom_sf(data = samples_pos, aes(size = pp_obs), color = point_col) +
  geom_sf(data = samples_zero, shape = 4, size = 1.2, stroke = 0.4,
          color = "grey30", show.legend = FALSE) +
  theme_minimal() +
  scale_size_continuous(
    name   = "Observed copies of eDNA",
    breaks = leg_breaks,
    limits = shared_limits,
    guide  = eDNA_guide
  ) +
  theme(legend.position = "bottom") +
  scale_x_continuous(n.breaks = 6)



###

panels <- grid.arrange(density_plot, 
                       whale_tracks, 
                       pphex_plot,
                       samples,
                       nrow = 2)

panels <-
  (density_plot | whale_tracks) /
  (pphex_plot   | samples) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(plot = panels, file = "./Figures/Figure1_4PanelPlot.pdf",
       width = 8, height = 11, units = "in")
