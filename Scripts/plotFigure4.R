# Figure 4: discrete and continuous sampling results, two stacked panels.
#   a = discrete  (1 row x 2 columns: aggregation 5 km / 15 km)
#   b = continuous(1 row x 2 columns: aggregation 5 km / 15 km)
#   Series  = number of whales (250 vs 2000), coloured/shaped
#   Shown for phi = 10 only.
#
# Discrete x is the number of samples; continuous x is the number of 50 km
# transects -- different effort metrics with different ranges, so each method
# gets its own plot with its own (quantitative, log-scaled) x-axis. The two
# whale series are offset multiplicatively so they separate uniformly on the
# log x-axis, making the (often overlapping) ranges easy to tell apart. The two
# panels share the colour scale and the aggregation column labels.

library(dplyr)
library(ggplot2)
library(patchwork)

# tar_make() writes these snapshots via the summary_*_file targets in
# _targets.R; just re-run tar_make() to refresh.
summary_discrete   <- readRDS("./Results/summary_discrete.rds")
summary_continuous <- readRDS("./Results/summary_continuous.rds")

# Collapse near-identical continuous transect counts to one representative x.
# Stochastic transect placement makes a single design realise slightly
# different totals (e.g. 92/93, 137/138/139, 230/231, 460/461/462); we map
# every count in such a cluster to its most common (modal) value so they plot
# at a single x. Clusters are maximal runs of counts within `gap` of each
# other, so the well-separated clean designs (10, 15, 25, 50, 75, 125, 250)
# are each their own cluster and unaffected.
collapse_to_mode <- function(x, gap = 3) {
  vals    <- sort(unique(x))
  freq    <- tabulate(match(x, vals))
  cluster <- cumsum(c(TRUE, diff(vals) > gap))
  lut     <- numeric(length(vals))
  for (cl in unique(cluster)) {
    idx      <- which(cluster == cl)
    lut[idx] <- vals[idx][which.max(freq[idx])]
  }
  lut[match(x, vals)]
}

# ── Shared settings ──────────────────────────────────────────────────────────
n_whales_keep   <- c(250, 2000)
hex_size_order  <- c(5000, 15000)          # 5 and 15 km hexes
hex_label_order <- paste0("Grid cell size = ", hex_size_order / 1000, " km")
phi_keep        <- 10                       # phi = 10 only

# Okabe-Ito colourblind-safe palette: blue + bluish green, easy to distinguish.
whale_cols <- c("250" = "#0072B2", "2000" = "#009E73")

# ── Discrete: aggregate to (n_target, n_whales, hex_cellsize) ────────────────
discrete_summ <- summary_discrete |>
  mutate(effort = n_lines * n_samples) |>
  filter(is.finite(cv_obs),
         n_whales     %in% n_whales_keep,
         hex_cellsize %in% hex_size_order,
         phi          %in% phi_keep) |>
  group_by(effort, n_whales, hex_cellsize) |>
  summarise(mean_cv = mean(cv_obs), lo_cv = min(cv_obs), hi_cv = max(cv_obs),
            .groups = "drop") |>
  mutate(method = "Discrete")

# ── Continuous: collapse transect clusters, aggregate across phi nuisance ────
continuous_summ <- summary_continuous |>
  ungroup() |>   # calcDensity returns a grouped tibble; collapse needs full col
  filter(is.finite(cv_obs),
         depth_bin    == 0,           # continuous sampling is surface-only
         n_whales     %in% n_whales_keep,
         hex_cellsize %in% hex_size_order,
         phi          %in% phi_keep) |>
  mutate(effort = collapse_to_mode(n_transects)) |>
  group_by(effort, n_whales, hex_cellsize) |>
  summarise(mean_cv = mean(cv_obs), lo_cv = min(cv_obs), hi_cv = max(cv_obs),
            .groups = "drop") |>
  mutate(method = "Continuous")

# ── Combine into one long data frame for a single faceted plot ───────────────
fig4 <- bind_rows(discrete_summ, continuous_summ) |>
  mutate(
    method    = factor(method, levels = c("Discrete", "Continuous")),
    hex_label = factor(paste0("Grid cell size = ", hex_cellsize / 1000, " km"),
                       levels = hex_label_order),
    n_whales  = factor(n_whales, levels = n_whales_keep),
    # Multiplicative horizontal offset so the two whale series separate by a
    # constant visual amount on the log10 x-axis (a fixed additive dodge would
    # shrink to nothing at large effort). 2 levels -> x * (1 -/+ 0.045).
    effort_jit = effort * (1 + (as.integer(n_whales) - 1.5) * 0.09)
  )

# ── One panel per method: 1 row x 2 aggregation columns ──────────────────────
# Whiskers span the range (min-max) of cv_obs across iterations, not SE/CI; no
# connecting lines between points. The whale series are offset on the log x so
# their overlapping ranges are distinguishable.
make_panel <- function(df, xlab_txt, show_strip) {
  p <- ggplot(df, aes(x = effort_jit, y = mean_cv,
                      colour = n_whales, shape = n_whales)) +
    geom_linerange(aes(ymin = lo_cv, ymax = hi_cv), alpha = 0.5) +
    geom_point(aes(y = lo_cv), shape = 95, size = 2.5) +
    geom_point(aes(y = hi_cv), shape = 95, size = 2.5) +
    geom_point(size = 2) +
    facet_wrap(~ hex_label, nrow = 1) +
    scale_x_log10() +
    scale_colour_manual(values = whale_cols, name = "Number of whales") +
    scale_shape_manual(values = c(16, 17),   name = "Number of whales") +
    coord_cartesian(ylim = c(0, 1)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom",
          panel.spacing.x  = unit(0.9, "lines"),
          strip.text       = element_text(face = "bold")) +
    xlab(xlab_txt) +
    ylab("CV of estimated number of particles")
  if (!show_strip) p <- p + theme(strip.text = element_blank())
  p
}

# Aggregation column labels shown on the top (discrete) panel only, so the two
# panels read as shared columns.
p_disc <- make_panel(filter(fig4, method == "Discrete"),
                     "Number of discrete samples (log scale)",   show_strip = TRUE)
p_cont <- make_panel(filter(fig4, method == "Continuous"),
                     "Number of 50 km transects (log scale)",    show_strip = FALSE)

p_out <- (p_disc / p_cont) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 13))

ggsave(plot = p_out,
       file = "Figures/Fig4_DiscreteContinuousResults.pdf",
       width = 8, height = 7, units = "in")
ggsave(plot = p_out,
       file = "Figures/Fig4_DiscreteContinuousResults.png",
       width = 8, height = 7, units = "in", dpi = 150)

cat("Wrote Figures/Fig4_DiscreteContinuousResults.{pdf,png}\n")
