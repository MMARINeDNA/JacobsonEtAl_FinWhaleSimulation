# Script to simulate conventional visual line-transect (distance-sampling)
# surveys over the same study area, as a benchmark for the eDNA continuous
# survey designs.
#
# This repeats the visual-survey simulation across a RANGE of total line
# lengths chosen to match the continuous eDNA designs in Figure 4: each
# continuous design runs some number of 50 km transects, so the equivalent
# visual-survey ship effort is (number of transects x 50 km) of total
# trackline. Running dsims at those same total line lengths lets the visual
# CV-vs-effort curve be compared directly with the eDNA continuous curve.
#
# Output:
#   Results/visualSurvey_results.rds / .csv   per-line-length CV + diagnostics
#   Figures/SI_VisualSurveyCV.{pdf,png}       supplemental figure
#
# NOTE on the comparison: dsims returns the CV of the abundance estimate
# (CV of N). The eDNA cv_obs is the CV of the estimated number of PARTICLES,
# which equals the eDNA CV of whales only if the shedding rate were known
# exactly (the CV(s) = 0 case of the shedding-rate thought experiment). The
# eDNA curve here is therefore a best-case (lower-bound) eDNA whale CV.

library(tidyr)
library(dplyr)
library(dsims)
library(sf)
library(methods)
library(mgcv)
library(MASS)
library(ggplot2)

set.seed(20240610)

# Total line lengths to simulate: continuous-transect counts from Figure 4
# (n_lines {10,15,25,50} x transects_per_lat {1, 5, "fit"->~9.2}) x 50 km.
transect_counts  <- c(10, 15, 25, 50, 75, 92, 125, 138, 231, 250, 461)
transect_len_m   <- 50000
line_lengths_m   <- transect_counts * transect_len_m
reps             <- 100

# Population levels to simulate, matched to the eDNA n_whales levels. In the
# eDNA sim n_whales counts INDIVIDUALS; dsims models GROUPS, so each level is
# run with N = round(n_whales / mean group size) groups (mean GS computed
# below). 250 / 750 / 2000 whales -> ~136 / ~409 / ~1091 groups.
whale_levels <- c(250, 750, 2000)

# ─────────────────────────────────────────────────────────────────────────────
# 1. Region, density surface, population, detectability, analysis (built once)
# ─────────────────────────────────────────────────────────────────────────────

load("ProcessedData/study_area.RData")
pnw_region <- make.region(region.name = "PNW", shape = study_area)

BpDensity <- read.csv("./ProcessedData/Bp_CCE_SDM_2018_AveDens_CVs_forErinJ.csv") %>%
  filter(mlat > 42)
load("./ProcessedData/BpGS.RData")

# density of GROUPS (divide individual density by mean group size)
bp_df <- data.frame(Lon = BpDensity$mlon - 360,
                    Lat = BpDensity$mlat,
                    Density = BpDensity$Bp.2018Avg.Dens / mean(BpGS))

grid_centers_proj <- st_transform(
  st_as_sf(bp_df, coords = c("Lon", "Lat"), crs = 4326), 32610)
bp_proj <- cbind(grid_centers_proj, st_coordinates(grid_centers_proj)) %>%
  rename(density = Density, x = X, y = Y)

gam_obj <- gam(density ~ s(x, y, k = 1000), data = bp_proj,
               family = gaussian(link = "log"))
gam_density <- make.density(region = pnw_region, x.space = 10000,
                            y.space = 10000, fitted.model = gam_obj)

# whales -> groups for each population level
mean_gs    <- mean(BpGS)
pop_levels <- tibble(n_whales = whale_levels,
                     n_groups = round(whale_levels / mean_gs))
cat("Population levels (mean group size = ", round(mean_gs, 3), "):\n", sep = "")
print(as.data.frame(pop_levels))

make_pop <- function(N_groups) {
  make.population.description(region = pnw_region, density = gam_density,
                             N = N_groups, fixed.N = TRUE)
}

# half-normal detection function, truncation 2500 m
detect <- make.detectability(key.function = "hn", scale.param = 1250,
                             truncation = 2500)

analyses <- make.ds.analysis(dfmodel = list(~1), key = c("hn"),
                             truncation = 2500, er.var = "R2",
                             criteria = "AIC")

# ─────────────────────────────────────────────────────────────────────────────
# 2. Run a visual survey simulation at a given total line length
# ─────────────────────────────────────────────────────────────────────────────

run_visual_survey <- function(line_length_m, pop_desc, reps = 100) {
  design <- make.design(region = pnw_region, design = "systematic",
                        line.length = line_length_m, edge.protocol = "minus",
                        design.angle = 90, truncation = 2500)
  sim <- make.simulation(reps = reps, design = design,
                         population.description = pop_desc,
                         detectability = detect, ds.analysis = analyses)
  sim <- run.simulation(sim)

  # per-rep abundance results: dims [strata, {Estimate,se,cv,lcl,ucl,df}, rep]
  arr <- sim@results$individuals$N
  est <- arr[1, "Estimate", seq_len(reps)]
  cvr <- arr[1, "cv",       seq_len(reps)]
  ok  <- is.finite(est) & is.finite(cvr)            # reps that yielded a fit

  smry  <- summary(sim, description.summary = FALSE)@individuals
  truth <- smry$N$Truth

  tibble(
    line_length_m  = line_length_m,
    line_length_km = line_length_m / 1000,
    n_transects    = round(line_length_m / transect_len_m),
    reps           = reps,
    n_success      = sum(ok),
    success_rate   = sum(ok) / reps,                 # design viability
    mean_n         = smry$summary$mean.n,            # mean detections / survey
    truth          = truth,
    # robust per-survey summaries over reps that produced an estimate
    est_median     = median(est[ok]),
    bias_median    = 100 * (median(est[ok]) - truth) / truth,
    ci_coverage    = smry$N$CI.coverage.prob,
    cv_median      = median(cvr[ok]),                # robust analytic CV (~ cv_obs)
    cv_mean        = mean(cvr[ok])                   # mean analytic CV (outlier-prone)
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# 3. Sweep all line lengths
# ─────────────────────────────────────────────────────────────────────────────

# Set RERUN_SIMS <- FALSE (or have the cached file present) to skip the dsims
# sweep (~8 min per population level) and just re-make the figure.
results_file <- "Results/visualSurvey_results.rds"
RERUN_SIMS   <- !exists("RERUN_SIMS") || isTRUE(RERUN_SIMS)

if (RERUN_SIMS || !file.exists(results_file)) {
  vis_results <- bind_rows(lapply(seq_len(nrow(pop_levels)), function(j) {
    w  <- pop_levels$n_whales[j]
    ng <- pop_levels$n_groups[j]
    pd <- make_pop(ng)
    message(sprintf("=== population %d/%d: %d whales (~%d groups) ===",
                    j, nrow(pop_levels), w, ng))
    bind_rows(lapply(seq_along(line_lengths_m), function(i) {
      ll <- line_lengths_m[i]
      message(sprintf("  [%d/%d] %d transects (%d km) ...",
                      i, length(line_lengths_m), round(ll / transect_len_m), ll / 1000))
      run_visual_survey(ll, pop_desc = pd, reps = reps)
    })) %>% mutate(n_whales = w, n_groups = ng, .before = 1)
  }))
  saveRDS(vis_results, results_file)
  write.csv(vis_results, "Results/visualSurvey_results.csv", row.names = FALSE)
} else {
  message("Loading cached visual-survey results from ", results_file)
  vis_results <- readRDS(results_file)
}
cat("\nVisual-survey results:\n"); print(as.data.frame(vis_results), digits = 3)

# ─────────────────────────────────────────────────────────────────────────────
# 4. eDNA continuous cv_obs at the matching effort (for overlay) + plot
# ─────────────────────────────────────────────────────────────────────────────

# eDNA continuous cv_obs at each matching population level (n_whales), averaged
# over the Figure-4 hex sizes and iterations.
edna <- readRDS("Results/summary_continuous.rds") %>%
  filter(is.finite(cv_obs),
         n_whales %in% whale_levels, hex_cellsize %in% c(5000, 15000)) %>%
  mutate(n_transects = round(n_transects / 5) * 5) %>%
  group_by(n_whales, n_transects) %>%
  summarise(cv = mean(cv_obs), .groups = "drop") %>%
  mutate(source = "eDNA continuous (CV of estimated particles)")

reliable_cut <- 0.90

vis_plot <- vis_results %>%
  transmute(n_whales, n_transects, cv = cv_median,
            source = "Visual line-transect (CV of abundance)")

edna_plot <- edna %>% transmute(n_whales, n_transects, cv, source)

# Restrict to interpretable CVs (< 1). Low-effort visual designs with too few
# detections produce CV >= 1 and are dropped from the figure (their numbers
# remain in Results/visualSurvey_results.{rds,csv}).
plot_df <- bind_rows(vis_plot, edna_plot) %>% filter(cv < 1)
cat("\nDropped visual designs with CV >= 1 per population level:\n")
print(vis_plot %>% group_by(n_whales) %>%
        summarise(dropped = sum(cv >= 1, na.rm = TRUE), .groups = "drop") %>%
        as.data.frame())

# facet label: whale level + corresponding group count
plot_df <- plot_df %>%
  left_join(pop_levels, by = "n_whales") %>%
  mutate(panel = factor(sprintf("%d whales (~%d groups)", n_whales, n_groups),
                        levels = sprintf("%d whales (~%d groups)",
                                         pop_levels$n_whales, pop_levels$n_groups)))

p <- ggplot(plot_df, aes(n_transects, cv, colour = source)) +
  geom_point(size = 2.2) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = c(
    "Visual line-transect (CV of abundance)"      = "#d95f02",
    "eDNA continuous (CV of estimated particles)" = "#1b9e77"), name = NULL) +
  scale_x_continuous(name = "Number of 50 km transects") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(y = "CV of estimate (whales or particles)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.spacing = unit(12, "pt"))

ggsave("Figures/SI_VisualSurveyCV.pdf", p, width = 12, height = 5)
ggsave("Figures/SI_VisualSurveyCV.png", p, width = 12, height = 5, dpi = 200)
cat("\nWrote Figures/SI_VisualSurveyCV.{pdf,png}\n")

# ─────────────────────────────────────────────────────────────────────────────
# 5. (Optional) inspect one example survey realisation — not run in the sweep
# ─────────────────────────────────────────────────────────────────────────────
if (FALSE) {
  design <- make.design(region = pnw_region, design = "systematic",
                        line.length = 22500000, edge.protocol = "minus",
                        design.angle = 90, truncation = 2500)
  sim <- make.simulation(reps = 100, design = design,
                         population.description = make_pop(pop_levels$n_groups[2]),
                         detectability = detect, ds.analysis = analyses)
  plot(run.survey(sim), pnw_region)
}
