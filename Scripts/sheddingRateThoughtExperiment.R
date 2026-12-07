# sheddingRateThoughtExperiment.R
#
# Thought experiment: if we could convert estimated number of PARTICLES back
# to number of WHALES via a shedding rate s (particles per whale), and that
# shedding rate carried its own uncertainty CV(s), what would the CV of the
# estimated total number of whales look like?
#
# Model:
#   N_hat = P_hat / s
#     P_hat = estimated total particles; CV(P_hat) = cv_obs (headline summary)
#     s     = shedding rate (particles per whale), known up to CV(s)
#
# P_hat (survey/observation process) and s (external biology) are independent,
# so by the delta method (exact to first order for a ratio):
#
#   CV(N_hat) = sqrt( CV(P_hat)^2 + CV(s)^2 )
#
# Here the curves are keyed to the SAME design points as Figure 4: number of
# discrete samples (panel a) and number of 50 km transects (panel b). Each
# curve's cv_obs is the across-sweep mean at that design size, matching the
# aggregation in plotFigure4.R.

library(dplyr)
library(ggplot2)
library(patchwork)

combine_cv  <- function(cv_obs, cv_s) sqrt(cv_obs^2 + cv_s^2)
cv_s_grid   <- seq(0, 1, by = 0.01)
highlight   <- c(0.1, 0.2)            # target CV(s) reference lines

# ---- 1. cv_obs at each design point (mean across the sweep) ----------------

disc <- readRDS("Results/summary_discrete.rds") |> filter(is.finite(cv_obs))
# Continuous sampling is surface-only (depth = 0); 50 m is feasible only for
# discrete Niskin sampling, so drop the spurious 50 m continuous rows.
cont <- readRDS("Results/summary_continuous.rds") |>
  filter(is.finite(cv_obs), depth_bin == 0)

disc_pts <- disc |>
  group_by(tot_samples) |>
  summarise(cv_obs = mean(cv_obs), .groups = "drop")

cont_pts <- cont |>
  mutate(n_transects_round = round(n_transects / 5) * 5) |>
  group_by(n_transects_round) |>
  summarise(cv_obs = mean(cv_obs), .groups = "drop")

# Representative subset of design sizes spanning the range (avoid clutter).
# Snap to the nearest realised value: clipping makes the actual sample/transect
# counts differ from the nominal design targets, so exact matches would miss.
nearest_vals <- function(vals, targets)
  unique(vapply(targets, function(t) vals[which.min(abs(vals - t))], numeric(1)))
disc_keep <- nearest_vals(disc_pts$tot_samples,       c(100, 250, 500, 1250, 2500))
cont_keep <- nearest_vals(cont_pts$n_transects_round, c(10, 50, 90, 250, 460))

disc_sc <- disc_pts |> filter(tot_samples %in% disc_keep) |>
  transmute(design = tot_samples,
            label  = sprintf("%d samples (cv_obs=%.2f)", tot_samples, cv_obs),
            cv_obs)
cont_sc <- cont_pts |> filter(n_transects_round %in% cont_keep) |>
  transmute(design = n_transects_round,
            label  = sprintf("%d transects (cv_obs=%.2f)", n_transects_round, cv_obs),
            cv_obs)

# ---- 2. Propagate across assumed CV(s) -------------------------------------

build_curves <- function(sc) {
  sc |>
    arrange(design) |>
    mutate(label = factor(label, levels = label)) |>
    tidyr::crossing(cv_s = cv_s_grid) |>
    mutate(cv_whales = combine_cv(cv_obs, cv_s))
}
disc_curves <- build_curves(disc_sc)
cont_curves <- build_curves(cont_sc)
ref <- tibble(cv_s = cv_s_grid, cv_whales = cv_s_grid)   # perfect particle est.

# ---- 3. Two-panel figure mirroring Figure 4 (discrete top, continuous bot) -

panel <- function(curves, title, legend_title) {
  ggplot(curves, aes(cv_s, cv_whales, colour = label)) +
    geom_line(data = ref, aes(cv_s, cv_whales), inherit.aes = FALSE,
              linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = highlight, linetype = "dotted", colour = "grey70") +
    geom_line(linewidth = 1) +
    scale_colour_viridis_d(name = legend_title, end = 0.9, direction = -1) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Assumed CV of shedding rate,  CV(s)",
         y = expression(CV~of~estimated~whales~","~CV(hat(N))),
         title = title) +
    theme_minimal(base_size = 11) +
    theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
          legend.background = element_rect(fill = scales::alpha("white", 0.7),
                                           colour = NA),
          legend.title = element_text(size = 9), legend.text = element_text(size = 8))
}

p_disc <- panel(disc_curves, "(a) Discrete sampling",   "Survey effort")
p_cont <- panel(cont_curves, "(b) Continuous sampling", "Survey effort")

# ---- 3b. Panel (c): the best-vs-worst design GAP decaying with CV(s) -------
# Delta(cv_s) = sqrt(b^2+cv_s^2) - sqrt(a^2+cv_s^2), a=best (smallest cv_obs),
# b=worst (largest). At cv_s=0 this is the full Figure-4 spread (b-a); it
# decays toward 0 as the shedding rate takes over. Markers show where the gap
# has shrunk to 75% / 50% of its cv_s=0 value -- i.e. where "design choice
# still matters" stops being true.

gap_fun <- function(cv_s, a, b) sqrt(b^2 + cv_s^2) - sqrt(a^2 + cv_s^2)
thresh  <- function(a, b, frac)
  uniroot(function(cv_s) gap_fun(cv_s, a, b) - frac * (b - a), c(1e-6, 50))$root

ab <- list(
  discrete   = c(a = min(disc_sc$cv_obs), b = max(disc_sc$cv_obs)),
  continuous = c(a = min(cont_sc$cv_obs), b = max(cont_sc$cv_obs))
)

gap_curves <- bind_rows(lapply(names(ab), function(nm) {
  a <- ab[[nm]]["a"]; b <- ab[[nm]]["b"]
  tibble(design_type = nm, cv_s = cv_s_grid,
         gap = gap_fun(cv_s, a, b), full = b - a)
}))

gap_marks <- bind_rows(lapply(names(ab), function(nm) {
  a <- ab[[nm]]["a"]; b <- ab[[nm]]["b"]
  tibble(design_type = nm,
         frac = c(0.75, 0.50),
         cv_s = c(thresh(a, b, 0.75), thresh(a, b, 0.50)),
         gap  = c(0.75, 0.50) * (b - a))
}))

cols <- c(discrete = "#e6550d", continuous = "#3182bd")

p_gap <- ggplot(gap_curves, aes(cv_s, gap, colour = design_type)) +
  geom_vline(xintercept = highlight, linetype = "dotted", colour = "grey70") +
  geom_line(linewidth = 1) +
  geom_point(data = gap_marks, size = 2.4) +
  ggrepel::geom_text_repel(
    data = gap_marks,
    aes(label = sprintf("%.0f%% @ CV(s)=%.2f", frac * 100, cv_s)),
    size = 3, show.legend = FALSE, min.segment.length = 0,
    box.padding = 0.4, seed = 1) +
  scale_colour_manual(values = cols, name = NULL,
                      labels = c(
                        discrete = sprintf("Discrete (%d vs %d samples)",
                          disc_sc$design[which.max(disc_sc$cv_obs)],
                          disc_sc$design[which.min(disc_sc$cv_obs)]),
                        continuous = sprintf("Continuous (%d vs %d transects)",
                          cont_sc$design[which.max(cont_sc$cv_obs)],
                          cont_sc$design[which.min(cont_sc$cv_obs)]))) +
  labs(x = "Assumed CV of shedding rate,  CV(s)",
       y = expression("Best"-"worst gap in"~CV(hat(N))),
       title = "(c) Does the design choice still matter?",
       subtitle = "Gap between best and worst design, decaying as CV(s) grows") +
  coord_cartesian(xlim = c(0, 1)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.7),
                                         colour = NA),
        legend.text = element_text(size = 8))

p_out <- (p_disc / p_cont / p_gap) +
  plot_layout(heights = c(1, 1, 0.85)) +
  plot_annotation(
    title = "Shedding-rate uncertainty propagated into the whale estimate",
    subtitle = expression(CV(hat(N)) == sqrt(CV(hat(P))^2 + CV(s)^2)~
                          "; dashed = perfect particle estimation"))

ggsave("Figures/Fig5_SheddingRateCV.pdf", p_out, width = 6.5, height = 13.5)
ggsave("Figures/Fig5_SheddingRateCV.png", p_out, width = 6.5, height = 13.5, dpi = 200)
cat("Wrote Figures/Fig5_SheddingRateCV.{pdf,png}\n")

# ---- 4. Tables -------------------------------------------------------------

tab_at <- function(sc, design_name) {
  sc |>
    tidyr::crossing(cv_s = c(0, 0.1, 0.2, 0.3, 0.5)) |>
    mutate(cv_whales = round(combine_cv(cv_obs, cv_s), 3)) |>
    transmute(design, cv_obs = round(cv_obs, 3), cv_s, cv_whales) |>
    tidyr::pivot_wider(names_from = cv_s, values_from = cv_whales,
                       names_prefix = "cvs_") |>
    rename(!!design_name := design)
}
cat("\nDISCRETE  CV(N_hat) by # samples x assumed CV(s):\n")
print(as.data.frame(tab_at(disc_sc, "n_samples")))
cat("\nCONTINUOUS  CV(N_hat) by # transects x assumed CV(s):\n")
print(as.data.frame(tab_at(cont_sc, "n_transects")))

write.csv(rbind(
  cbind(design_type = "discrete",   tab_at(disc_sc, "design") ),
  cbind(design_type = "continuous", tab_at(cont_sc, "design") )
), "Results/sheddingRate_CV_table.csv", row.names = FALSE)
cat("\nWrote Results/sheddingRate_CV_table.csv\n")

# ===========================================================================
# 5. "How do I HIT a target whale CV?"  — effort required vs CV(s)
# ===========================================================================
# Budget:  cv_obs^2 + cv_s^2 = target^2  =>  cv_obs = sqrt(target^2 - cv_s^2),
# which is real only while cv_s < target. Empirically cv_obs = c / sqrt(n)
# (a Poisson-like 1/sqrt(effort) law; c is stable across the sweep), so the
# effort needed to reach the target at a given shedding-rate CV is
#
#     n(cv_s) = c^2 / (target^2 - cv_s^2)        (-> Inf as cv_s -> target)
#
# c is estimated as median(cv_obs * sqrt(n)) over the simulated design points,
# in three currencies: discrete point samples, continuous samples, continuous
# 50 km transects.

target <- 0.2

# continuous cv_obs vs total 2.5 L samples (separate currency from transects)
cont_samp_pts <- cont |>
  mutate(ts = round(tot_samples / 10) * 10) |>
  group_by(ts) |>
  summarise(cv_obs = mean(cv_obs), .groups = "drop")

c_const <- function(n, cv) median(cv * sqrt(n))
cc <- c(
  disc_samp  = c_const(disc_pts$tot_samples,       disc_pts$cv_obs),
  cont_trans = c_const(cont_pts$n_transects_round, cont_pts$cv_obs)
)
cat(sprintf("\nFitted cv_obs = c/sqrt(n) constants: disc_samp=%.2f  cont_trans=%.2f\n",
            cc["disc_samp"], cc["cont_trans"]))

# max simulated effort in each currency -> where the curve becomes extrapolation
ceil_effort <- c(disc_samp  = max(disc_pts$tot_samples),
                 cont_trans = max(cont_pts$n_transects_round))

cv_s_eff <- seq(0, target - 0.002, by = 0.002)
effort_lvls <- c(
  disc_samp  = "Discrete: 2.5 L point samples",
  cont_trans = "Continuous: 50 km transects"
)
effort_curves <- bind_rows(lapply(names(cc), function(k) {
  tibble(key = k,
         series = effort_lvls[[k]],
         cv_s = cv_s_eff,
         n_req = cc[[k]]^2 / (target^2 - cv_s^2),
         ceil  = ceil_effort[[k]])
})) |>
  mutate(series = factor(series, levels = effort_lvls),
         # within simulated range vs extrapolation; keep both levels present in
         # every panel so the collected linetype legend merges to one entry set
         feasible = factor(n_req <= ceil, levels = c("TRUE", "FALSE")))

# One panel per design type: y-axes differ (point samples vs transects), so
# they get independent scales rather than being forced onto a shared axis.
panel_eff <- function(key, ylab, ptitle, col) {
  df <- filter(effort_curves, key == !!key)
  # extend the y-axis a decade below the lowest plotted value so the lowest
  # labelled tick sits beneath every point (e.g. 10 transects / 100 samples)
  y_low <- 10^floor(log10(min(df$n_req)))
  ggplot(df, aes(cv_s, n_req)) +
    # solid within simulated range, dashed where extrapolated beyond it
    geom_line(aes(linetype = feasible), linewidth = 1, colour = col) +
    geom_vline(xintercept = target, linetype = "solid", colour = "grey40") +
    scale_y_log10(labels = scales::label_comma(), limits = c(y_low, NA)) +
    # solid = within simulated effort range, dashed = extrapolated (see caption)
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"),
                          drop = FALSE, guide = "none") +
    coord_cartesian(xlim = c(0, target + 0.005)) +
    labs(x = "CV(s)", y = ylab, title = ptitle) +
    theme_minimal(base_size = 11)
}

p_eff_disc <- panel_eff("disc_samp",  "Number of point samples (log scale)",
                        "Discrete",   "#e6550d")
p_eff_cont <- panel_eff("cont_trans", "Number of 50 km transects (log scale)",
                        "Continuous", "#3182bd")

p_eff <- (p_eff_disc / p_eff_cont) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave("Figures/Fig6_TargetCV02_Effort.pdf", p_eff, width = 6.5, height = 8)
ggsave("Figures/Fig6_TargetCV02_Effort.png", p_eff, width = 6.5, height = 8, dpi = 200)
cat("Wrote Figures/Fig6_TargetCV02_Effort.{pdf,png}\n")

# effort table at representative CV(s)
eff_tab <- effort_curves |>
  filter(cv_s %in% c(0, 0.05, 0.1, 0.15, 0.18)) |>
  mutate(n_req = round(n_req)) |>
  select(series, cv_s, n_req) |>
  tidyr::pivot_wider(names_from = cv_s, values_from = n_req, names_prefix = "cvs_")
cat("\nEffort required to reach CV(N)=0.2, by CV(s):\n")
print(as.data.frame(eff_tab))
