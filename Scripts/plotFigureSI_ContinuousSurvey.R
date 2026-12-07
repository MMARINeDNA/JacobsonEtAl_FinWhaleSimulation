# Scripts/plotFigureSI_ContinuousSurvey.R
# -----------------------------------------------------------------------------
# SI figure: an example continuous-sampling survey design over the study area.
# Layout of Figures/ContinuousSampling_Map.png but stripped down: grey study
# area (no particle background), no title, 2.5 L sample locations along the
# transects with the end-of-transect remainder samples marked.
#
# Design: 15 E-W survey lines, 5 transects per line (~75 transects). Continuous
# stations are generated standalone with simSurveyLocs() (the minimal
# _targets.R builds only the discrete branch).
#
# Run:  Rscript Scripts/plotFigureSI_ContinuousSurvey.R
# -----------------------------------------------------------------------------

library(sf)
library(dplyr)
library(ggplot2)

source("./R/continuousSampling.R")
source("./R/04_simSurveyLocs.R")

load("./ProcessedData/study_area.RData")

# ── Example continuous survey design: 15 lines x 5 transects ─────────────────
set.seed(42)
stations <- simSurveyLocs(
  type              = "continuous",
  n_lines           = 15,
  transect_length_m = 50000,
  ship_speed_knots  = 10,
  sample_volume_L   = 2.5,
  transects_per_lat = 5,
  iter_surveylocs   = 1
)
n_transects <- length(unique(stations$transect_id))

stations <- stations |>
  mutate(sample_type = factor(ifelse(is_remainder,
                                     "End-of-transect remainder",
                                     "Standard 2.5 L sample"),
                              levels = c("Standard 2.5 L sample",
                                         "End-of-transect remainder")))

# transect lines, reconstructed from sample X-ranges at each latitude
xy <- st_coordinates(stations); stations$X <- xy[, "X"]; stations$Y <- xy[, "Y"]
transect_lines <- stations |>
  st_drop_geometry() |>
  group_by(transect_id, Y) |>
  summarise(x_min = min(X), x_max = max(X), .groups = "drop") |>
  rowwise() |>
  mutate(geometry = list(st_linestring(matrix(c(x_min, Y, x_max, Y),
                                              ncol = 2, byrow = TRUE)))) |>
  ungroup() |>
  st_as_sf(sf_column_name = "geometry", crs = st_crs(stations))

# ── Map: grey study area + sample markers (remainders distinguished) ─────────
p <- ggplot() +
  geom_sf(data = study_area, fill = "grey88", color = "grey55", linewidth = 0.3) +
  geom_sf(data = transect_lines, color = "grey55", linewidth = 0.25) +
  geom_sf(data = stations,
          aes(shape = sample_type, colour = sample_type, size = sample_type)) +
  scale_shape_manual(values = c("Standard 2.5 L sample"     = 16,
                                "End-of-transect remainder" = 17), name = NULL) +
  scale_colour_manual(values = c("Standard 2.5 L sample"     = "black",
                                 "End-of-transect remainder" = "red"), name = NULL) +
  scale_size_manual(values = c("Standard 2.5 L sample"      = 0.9,
                               "End-of-transect remainder"  = 2.8), name = NULL) +
  coord_sf(crs = 32610) +
  scale_x_continuous(n.breaks = 6) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("./Figures/FigSI_ContinuousSurvey.pdf", p, width = 6.5, height = 8)
ggsave("./Figures/FigSI_ContinuousSurvey.png", p, width = 6.5, height = 8, dpi = 150)

cat(sprintf("Wrote Figures/FigSI_ContinuousSurvey.{pdf,png}: %d transects, %d samples (%d remainders)\n",
            n_transects, nrow(stations), sum(stations$is_remainder)))
