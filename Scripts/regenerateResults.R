# Scripts/regenerateResults.R
# -----------------------------------------------------------------------------
# Regenerate the Results-section figures and ALL of the numbers cited in
# the Results section of the paper after a pipeline re-run, and write them to a LaTeX
# macro file (Results/manuscript_values/results_values.tex) so the manuscript updates via
# \input -- no manual editing of numbers.
#
# Run from the repo root:
#     Rscript Scripts/regenerateResults.R
#
# In the manuscript preamble add:
#     \input{results_values.tex}
# then replace each hard-coded number with its \macro (mapping is printed in
# the header of the generated file).
#
# Prerequisite: Results/summary_discrete.rds, summary_continuous.rds and
# visualSurvey_results.rds are current (i.e. the full-pipeline re-run has been pulled
# back). The RDS-based figures are regenerated here; the few store-dependent
# figures (Fig 1, 2, 2b, 3) must be run where the _targets store lives.
# -----------------------------------------------------------------------------

suppressMessages({
  library(dplyr)
  library(ggplot2)
})

# ============================== CONFIG =======================================

# Decay rates present in the current sweep. The log-log models treat decay as a
# FACTOR, so >= 2 levels are needed to estimate its coefficient (the lowest
# level is the reference). Edit here if the sweep changes.
decay_keep      <- c(0.05, 0.15)

make_figures    <- TRUE    # re-make Fig 4, Fig 5/6, SI visual (all read RDS)
do_figure2_corr <- FALSE   # whales-vs-particles correlations: needs
                           # ProcessedData/particle_locs_97hrs.RData (slow)

out_tex         <- "Results/manuscript_values/results_values.tex"

# Worked percentage examples cited in the text (predictor transitions).
# Each is a (from, to) pair on the real scale; c = to/from is the fold change.
ex_samples   <- list(c(100, 200), c(100, 500), c(100, 1000))   # discrete effort
ex_whales_d  <- list(c(250, 500), c(500, 750))                 # discrete whales
ex_hex_c     <- list(c(5000, 10000), c(10000, 15000))          # continuous aggregation
ex_transects <- list(c(100, 250))                              # continuous effort
ex_whales_c  <- list(c(250, 500), c(250, 750))                 # continuous whales

# ============================== LOAD =========================================

summary_discrete   <- readRDS("Results/summary_discrete.rds")   |> ungroup()
summary_continuous <- readRDS("Results/summary_continuous.rds") |> ungroup()

sd_df <- summary_discrete   |>
  filter(is.finite(cv_obs), decay_constant %in% decay_keep)
# Continuous sampling was only ever intended at the surface (0 m); 50 m is
# feasible only for discrete (Niskin) sampling. The pipeline nonetheless emitted
# a spurious depth = 50 m half for the continuous runs, so drop it here.
sc_df <- summary_continuous |>
  filter(is.finite(cv_obs), decay_constant %in% decay_keep, depth_bin == 0)

# ============================== MACRO MACHINERY ==============================

macros   <- list()   # name -> formatted string
mapping  <- list()   # name -> human description (printed into the .tex header)

addm <- function(name, value, digits = 2, desc = "", big.mark = "") {
  val <- if (is.numeric(value)) formatC(round(value, digits), format = "f",
                                        digits = digits, big.mark = big.mark)
         else as.character(value)
  macros[[name]]  <<- val
  mapping[[name]] <<- desc
  invisible(val)
}

# % change in CV for a c-fold change in a log-scale predictor (delta method on
# the log-log model: CV scales as c^beta). Returned as a signed percentage.
pct_log    <- function(beta, c) (c^beta - 1) * 100
# % change in CV for a factor level relative to its reference.
pct_factor <- function(delta)   (exp(delta) - 1) * 100

# pull a single coefficient by exact name, or by a unique partial match
getco <- function(co, name) {
  if (name %in% names(co)) return(unname(co[name]))
  hit <- grep(name, names(co), fixed = TRUE)
  if (length(hit) != 1) stop("coef '", name, "' not uniquely found")
  unname(co[hit])
}

# ============================== B1/B2: log-log models ========================

# include_depth = FALSE drops depth_bin from the formula (used for the
# continuous model, where depth is constant at the surface).
fit_model <- function(df, effort_term, include_depth = TRUE) {
  df <- df |>
    mutate(depth_bin         = factor(depth_bin),
           decay_constant    = factor(decay_constant),
           phi               = factor(phi),
           parts_per_release = factor(parts_per_release))
  depth_term <- if (include_depth) "depth_bin + " else ""
  f <- stats::as.formula(paste0(
    "log(cv_obs) ~ log(n_whales) + log(hex_cellsize) + parts_per_release + ",
    depth_term, "decay_constant + ", effort_term, " + phi"))
  lm(f, data = df)
}

md <- fit_model(sd_df, "log(tot_samples)")
mc <- fit_model(sc_df, "log(n_transects)", include_depth = FALSE)
cd <- coef(md); cc <- coef(mc)

# ---- discrete coefficients (Table 1 "Discrete Estimate") --------------------
b_whales_d <- getco(cd, "log(n_whales)")
b_hex_d    <- getco(cd, "log(hex_cellsize)")
b_parts_d  <- getco(cd, "parts_per_release")
b_depth_d  <- getco(cd, "depth_bin")
b_decay_d  <- getco(cd, "decay_constant")
b_eff_d    <- getco(cd, "log(tot_samples)")
d_phi1_d   <- getco(cd, "phi1")
d_phi10_d  <- getco(cd, "phi10")

addm("discreteWhalesCoef",  b_whales_d, 2, "Table: discrete log(n_whales) coef")
addm("discreteHexCoef",     b_hex_d,    2, "Table: discrete log(hex_cellsize) coef (aggregation)")
addm("discretePartsCoef",   b_parts_d,  3, "Table: discrete parts_per_release coef")
addm("discreteDepthCoef",   b_depth_d,  2, "Table: discrete depth_bin coef")
addm("discreteDecayCoef",   b_decay_d,  2, "Table: discrete decay_constant coef (0.15 vs 0.05)")
addm("discreteSamplesCoef", b_eff_d,    2, "Discrete log(tot_samples) coef")
addm("discretePhiOneCoef",  d_phi1_d,   2, "Table: discrete phi=1 coef")
addm("discretePhiTenCoef",  d_phi10_d,  2, "Table: discrete phi=10 coef")

# ---- continuous coefficients (Table 1 "Continuous Estimate") ----------------
b_whales_c <- getco(cc, "log(n_whales)")
b_hex_c    <- getco(cc, "log(hex_cellsize)")
b_parts_c  <- getco(cc, "parts_per_release")
b_decay_c  <- getco(cc, "decay_constant")
b_eff_c    <- getco(cc, "log(n_transects)")
d_phi1_c   <- getco(cc, "phi1")
d_phi10_c  <- getco(cc, "phi10")

addm("continuousWhalesCoef",    b_whales_c, 2, "Table: continuous log(n_whales) coef")
addm("continuousHexCoef",       b_hex_c,    2, "Table: continuous log(hex_cellsize) coef (aggregation)")
addm("continuousPartsCoef",     b_parts_c,  3, "Table: continuous parts_per_release coef")
addm("continuousDepthCoef",     "NA",       0, "Table: depth not varied for continuous (surface only)")
addm("continuousDecayCoef",     b_decay_c,  2, "Table: continuous decay_constant coef (0.15 vs 0.05)")
addm("continuousTransectsCoef", b_eff_c,    2, "Continuous log(n_transects) coef")
addm("continuousPhiOneCoef",    d_phi1_c,   2, "Table: continuous phi=1 coef")
addm("continuousPhiTenCoef",    d_phi10_c,  2, "Table: continuous phi=10 coef")

# ---- derived percentage changes (absolute magnitude; direction is in prose) -
fold <- function(p) p[2] / p[1]
addm("discreteSamplesPctHundredToTwoHundred", abs(pct_log(b_eff_d, fold(ex_samples[[1]]))), 1, "discrete: 100->200 samples, % CV reduction")
addm("discreteSamplesPctHundredToFiveHundred", abs(pct_log(b_eff_d, fold(ex_samples[[2]]))), 1, "discrete: 100->500 samples, % CV reduction")
addm("discreteSamplesPctHundredToThousand",   abs(pct_log(b_eff_d, fold(ex_samples[[3]]))), 1, "discrete: 100->1000 samples, % CV reduction")
addm("discreteWhalesPctTwoFiftyToFiveHundred", abs(pct_log(b_whales_d, fold(ex_whales_d[[1]]))), 1, "discrete: 250->500 whales, % CV reduction")
addm("discreteWhalesPctFiveHundredToSevenFifty", abs(pct_log(b_whales_d, fold(ex_whales_d[[2]]))), 1, "discrete: 500->750 whales, % CV reduction")
addm("discretePhiOnePct", abs(pct_factor(d_phi1_d)), 1, "discrete: phi=1 vs none, % CV increase")
addm("discretePhiTenPct", abs(pct_factor(d_phi10_d)), 1, "discrete: phi=10 vs none, % CV increase")
addm("discreteHexPctFiveToTen",    abs(pct_log(b_hex_d, fold(ex_hex_c[[1]]))), 1, "discrete: 5->10 km aggregation, % CV reduction")
addm("discreteHexPctTenToFifteen", abs(pct_log(b_hex_d, fold(ex_hex_c[[2]]))), 1, "discrete: 10->15 km aggregation, % CV reduction")
addm("discreteDecayPct", abs(pct_factor(b_decay_d)), 1, "discrete: decay 0.15 vs 0.05, % CV increase")
addm("discreteDepthPct", abs(pct_factor(b_depth_d)), 1, "discrete: 50 m vs 0 m, % CV change (sign in prose)")
addm("continuousDecayPct", abs(pct_factor(b_decay_c)), 1, "continuous: decay 0.15 vs 0.05, % CV increase")

# The Results prose says every predictor is significant and names the three
# largest |coefficients|; print both so a re-run that changes either is caught.
for (m in list(discrete = md, continuous = mc)) {
  ct <- summary(m)$coefficients[-1, , drop = FALSE]
  if (any(ct[, 4] >= 0.05))
    warning("Not all predictors significant at 0.05: ",
            paste(rownames(ct)[ct[, 4] >= 0.05], collapse = ", "))
}
cat("\nPredictors ranked by |coefficient| (Results prose names the top three):\n")
cat("  discrete:  ", paste(names(sort(abs(cd[-1]), decreasing = TRUE)), collapse = " > "), "\n")
cat("  continuous:", paste(names(sort(abs(cc[-1]), decreasing = TRUE)), collapse = " > "), "\n\n")

addm("continuousHexPctFiveToTen",    abs(pct_log(b_hex_c, fold(ex_hex_c[[1]]))), 1, "continuous: 5->10 km aggregation, % CV reduction")
addm("continuousHexPctTenToFifteen", abs(pct_log(b_hex_c, fold(ex_hex_c[[2]]))), 1, "continuous: 10->15 km aggregation, % CV reduction")
addm("continuousTransectsPctHundredToTwoFifty", abs(pct_log(b_eff_c, fold(ex_transects[[1]]))), 1, "continuous: 100->250 transects, % CV reduction")
addm("continuousWhalesPctTwoFiftyToFiveHundred", abs(pct_log(b_whales_c, fold(ex_whales_c[[1]]))), 1, "continuous: 250->500 whales, % CV reduction")
addm("continuousWhalesPctTwoFiftyToSevenFifty", abs(pct_log(b_whales_c, fold(ex_whales_c[[2]]))), 1, "continuous: 250->750 whales, % CV reduction")

# ---- target-CV(N) effort: samples / transects to reach CV(N) = 0.2 ----------
# CV(N)^2 = CV(P)^2 + CV(s)^2, and empirically CV(P) = k / sqrt(effort), so the
# effort needed is k^2 / (target^2 - cv_s^2). k is estimated per currency as
# median(cv_obs * sqrt(effort)) over the simulated design points (the logic
# behind Fig. fig:targetCV / sheddingRateThoughtExperiment.R).
target_cvN   <- 0.2
disc_pts_eff <- sd_df |> group_by(tot_samples) |>
  summarise(cv_obs = mean(cv_obs), .groups = "drop")
cont_pts_eff <- sc_df |> mutate(ntr = round(n_transects / 5) * 5) |>
  group_by(ntr) |> summarise(cv_obs = mean(cv_obs), .groups = "drop")
k_disc  <- median(disc_pts_eff$cv_obs * sqrt(disc_pts_eff$tot_samples))
k_cont  <- median(cont_pts_eff$cv_obs * sqrt(cont_pts_eff$ntr))
eff_req <- function(k, cv_s) k^2 / (target_cvN^2 - cv_s^2)
addm("targetDiscreteSamplesCVsFive",       eff_req(k_disc, 0.05), 0, "discrete samples to reach CV(N)=0.2 at CV(s)=0.05")
addm("targetContinuousTransectsCVsFive",   eff_req(k_cont, 0.05), 0, "continuous transects to reach CV(N)=0.2 at CV(s)=0.05")
addm("targetDiscreteSamplesCVsFifteen",    eff_req(k_disc, 0.15), 0, "discrete samples to reach CV(N)=0.2 at CV(s)=0.15")
addm("targetContinuousTransectsCVsFifteen", eff_req(k_cont, 0.15), 0, "continuous transects to reach CV(N)=0.2 at CV(s)=0.15")

# ---- CV(P) <= 0.2 effort thresholds (2000 whales, phi = 10) ----------------
# Smallest survey effort at which (a) the MEAN CV of estimated particle
# abundance drops to <= target_cvN, and (b) EVERY simulated scenario at that
# effort and above has CV < target_cvN (i.e. the max over nuisance scenarios).
# Effort is defined exactly as in Fig. CVResults (plotFigure4.R): discrete =
# n_lines * n_samples; continuous = realised transect count collapsed to its
# modal design value (stochastic placement yields e.g. 92/93 -> 92). Continuous
# sampling is surface-only. Averaged/maxed over all remaining nuisance
# parameters (aggregation scale, depth, decay, particles/whale, iterations),
# consistent with the "across simulated scenarios" wording in the Discussion.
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
cv_thresh_mean   <- function(df) df$effort[which(df$mean_cv <= target_cvN)[1]]
cv_thresh_allmax <- function(df) {   # smallest E s.t. all effort >= E have max < target
  ok   <- df$max_cv < target_cvN
  cand <- df$effort[vapply(seq_along(df$effort),
                           function(i) all(ok[df$effort >= df$effort[i]]),
                           logical(1))]
  if (length(cand)) min(cand) else NA_real_
}

disc_cv_by_effort <- summary_discrete |>
  filter(is.finite(cv_obs), n_whales == 2000, phi == 10) |>
  mutate(effort = n_lines * n_samples) |>
  group_by(effort) |>
  summarise(mean_cv = mean(cv_obs), max_cv = max(cv_obs), .groups = "drop") |>
  arrange(effort)
cont_cv_by_effort <- summary_continuous |>
  filter(is.finite(cv_obs), n_whales == 2000, phi == 10, depth_bin == 0) |>
  mutate(effort = collapse_to_mode(n_transects)) |>
  group_by(effort) |>
  summarise(mean_cv = mean(cv_obs), max_cv = max(cv_obs), .groups = "drop") |>
  arrange(effort)

disc_mean_thr <- cv_thresh_mean(disc_cv_by_effort)
cont_mean_thr <- cv_thresh_mean(cont_cv_by_effort)
disc_max_thr  <- cv_thresh_allmax(disc_cv_by_effort)
cont_max_thr  <- cv_thresh_allmax(cont_cv_by_effort)
continuous_transect_km <- 50   # each continuous transect segment is 50 km

addm("thresholdDiscreteSamplesMeanCV",     disc_mean_thr, 0, "discrete samples for mean CV(P)<=0.2 (2000 whales, phi=10)")
addm("thresholdContinuousTransectsMeanCV", cont_mean_thr, 0, "continuous transects for mean CV(P)<=0.2 (2000 whales, phi=10)")
addm("thresholdDiscreteSamplesMaxCV",      disc_max_thr,  0, "discrete samples above which all scenarios have CV(P)<0.2 (2000 whales, phi=10)")
addm("thresholdContinuousTransectsMaxCV",  cont_max_thr,  0, "continuous transects above which all scenarios have CV(P)<0.2 (2000 whales, phi=10)")
addm("thresholdContinuousKmMeanCV", cont_mean_thr * continuous_transect_km, 0, "continuous trackline (km) for mean CV(P)<=0.2 (2000 whales, phi=10)", big.mark = ",")
addm("thresholdContinuousKmMaxCV",  cont_max_thr  * continuous_transect_km, 0, "continuous trackline (km) above which all scenarios have CV(P)<0.2 (2000 whales, phi=10)", big.mark = ",")

# ============================== B5: counts & group sizes =====================

if (file.exists("ProcessedData/BpGS.RData")) {
  load("ProcessedData/BpGS.RData")
  modeGS <- as.numeric(names(sort(table(BpGS), decreasing = TRUE))[1])
  addm("meanGroupSize", mean(BpGS), 1, "mean observed fin whale group size")
  addm("minGroupSize",  min(BpGS),  0, "min observed group size")
  addm("maxGroupSize",  max(BpGS),  0, "max observed group size")
  addm("modeGroupSize", modeGS,     0, "modal observed group size")
  addm("nGroupsObserved", length(BpGS), 0, "number of fin whale groups observed (CalCurCEAS 2018)")
}

# Movement-model groups: all simulated groups (hourly locations) vs those that
# completed the 96 h and were passed to particle tracking (BpLocs).
hr_csvs <- c("ProcessedData/FinWhaleLocsPerHr_1-500.csv",
             "ProcessedData/FinWhaleLocsPerHr_501-750.csv")
if (all(file.exists(hr_csvs)) && file.exists("ProcessedData/BpLocs_1-729.RData")) {
  ids_sim <- unique(unlist(lapply(hr_csvs, function(f) read.csv(f)$ID)))
  load("ProcessedData/BpLocs_1-729.RData")
  ids_ok  <- unique(BpLocs$ID)
  addm("nGroupsSimulated",  length(ids_sim), 0, "whale groups simulated by the movement model")
  addm("nGroupsComplete",   length(ids_ok),  0, "groups that completed 96 h (BpLocs)")
  addm("nGroupsIncomplete", length(setdiff(ids_sim, ids_ok)), 0, "groups that did not complete 96 h (dropped)")
}

# distinct scenario / result counts from the summaries. A "population scenario"
# is a unique combination of number of whales, particles per whale, and decay
# rate (aggregation, depth, etc. are survey/processing parameters, not
# population parameters).
pop_keys <- c("n_whales", "parts_per_release", "decay_constant")
addm("nPopulationScenarios", nrow(distinct(sd_df[pop_keys])), 0, "distinct population scenarios (whales x parts x decay)")
addm("nDiscreteResults",   nrow(sd_df), 0, "discrete result rows (summary)")
addm("nContinuousResults", nrow(sc_df), 0, "continuous result rows (summary)")

# ============================== B4: visual line-transect =====================

if (file.exists("Results/visualSurvey_results.rds")) {
  vs <- readRDS("Results/visualSurvey_results.rds")
  vs_ref <- vs |> filter(n_whales == 750)                 # representative population
  lo <- vs_ref |> slice_min(line_length_km, n = 1)
  hi <- vs_ref |> slice_max(line_length_km, n = 1)
  addm("visualLineLengthMin", min(vs_ref$line_length_km), 0, "min total visual line length (km)", big.mark = ",")
  addm("visualLineLengthMax", max(vs_ref$line_length_km), 0, "max total visual line length (km)", big.mark = ",")
  addm("visualCVAtMinLength", lo$cv_median, 2, "visual CV at min line length (n_whales=750)")
  addm("visualCVAtMaxLength", hi$cv_median, 2, "visual CV at max line length (n_whales=750)")

  # Discussion: visual CV at the same total effort as the continuous eDNA
  # CV(P) <= 0.2 thresholds, for the same population (2000 whales). Visual
  # line lengths are the same transect counts x 50 km, so this is normally an
  # exact match; log-log interpolation covers any gap.
  vs_2k <- vs |> filter(n_whales == 2000) |> arrange(line_length_km)
  vis_cv_at <- function(km) exp(approx(log(vs_2k$line_length_km),
                                       log(vs_2k$cv_median), xout = log(km))$y)
  addm("visualCVAtContKmMeanCV", vis_cv_at(cont_mean_thr * continuous_transect_km), 2,
       "visual CV (2000 whales) at the continuous mean-CV(P)<=0.2 trackline")
  addm("visualCVAtContKmMaxCV",  vis_cv_at(cont_max_thr  * continuous_transect_km), 2,
       "visual CV (2000 whales) at the continuous all-scenarios-CV(P)<0.2 trackline")
  addm("visualKmTargetCV", vs_2k$line_length_km[which(vs_2k$cv_median <= target_cvN)[1]], 0,
       "shortest visual line length (km) with CV <= 0.2 (2000 whales)", big.mark = ",")
}

# total continuous trackline range (n_transects x 50 km) actually simulated
addm("continuousLineLengthMin", min(sc_df$n_transects) * 50, 0, "min continuous total trackline (km)", big.mark = ",")
addm("continuousLineLengthMax", max(sc_df$n_transects) * 50, 0, "max continuous total trackline (km)", big.mark = ",")
addm("continuousTransectsMin", min(sc_df$n_transects), 0, "min number of continuous transects")
addm("continuousTransectsMax", max(sc_df$n_transects), 0, "max number of continuous transects")

# ============================== B3: Fig 2 correlations ======================
# Set do_figure2_corr <- TRUE to (re)generate Results/Figure2_correlations.csv
# via plotFigure2.R (slow; needs the store/ProcessedData). Otherwise
# the existing CSV is just read. The study area is ~500 km cross-shore, so the
# NxN grids give cell widths of ~500/n km; n = 50 / 10 / 5 correspond to cells
# on the order of 10 / 50 / 100 km, the resolutions cited in the text.
if (do_figure2_corr) {
  message("Regenerating Fig 2 correlations (slow) ...")
  tryCatch(source("Scripts/plotFigure2.R"),
           error = function(e) message("  Fig 2 failed: ", conditionMessage(e)))
}

corr_csv <- "Results/Figure2_correlations.csv"
if (file.exists(corr_csv)) {
  cor_tbl <- read.csv(corr_csv)
  pick <- function(label) cor_tbl$cor_NW_PP[cor_tbl$n_label == label]
  addm("corrTenKm",     pick("50x50"), 2, "Fig 2a: whales~particles correlation, ~10 km cells (50x50)")
  addm("corrFiftyKm",   pick("10x10"), 2, "Fig 2a: whales~particles correlation, ~50 km cells (10x10)")
  addm("corrHundredKm", pick("5x5"),   2, "Fig 2a: whales~particles correlation, ~100 km cells (5x5)")

  # Grid geometry quoted in the Fig 2 caption, Methods and Results: number of
  # clipped cells, mean clipped-cell area, and the approximate cell dimensions
  # (study-area bbox / n, exactly as in the plotFigure2.R strip labels).
  load("ProcessedData/study_area.RData")
  bb  <- sf::st_bbox(study_area)
  xkm <- as.numeric(bb["xmax"] - bb["xmin"]) / 1000
  ykm <- as.numeric(bb["ymax"] - bb["ymin"]) / 1000
  grid_words <- c(`2` = "Two", `5` = "Five", `10` = "Ten", `50` = "Fifty", `100` = "Hundred")
  for (n in as.integer(names(grid_words))) {
    w   <- grid_words[[as.character(n)]]
    row <- cor_tbl[cor_tbl$n_label == paste0(n, "x", n), ]
    addm(paste0("gridNCells", w),  row$n_cells,       0, sprintf("Fig 2: number of clipped cells, %dx%d", n, n), big.mark = ",")
    addm(paste0("gridArea", w),    row$mean_cell_km2, 0, sprintf("Fig 2: mean clipped-cell area (km2), %dx%d", n, n), big.mark = ",")
    addm(paste0("gridWidth", w),   xkm / n,           0, sprintf("Fig 2: approx cell width (km), %dx%d", n, n))
    addm(paste0("gridHeight", w),  ykm / n,           0, sprintf("Fig 2: approx cell height (km), %dx%d", n, n))
  }
}

# ============================== WRITE MACRO FILE =============================

hdr <- c(
  "% results_values.tex - AUTO-GENERATED by Scripts/regenerateResults.R",
  "% Do not edit by hand; re-run the script after a pipeline re-run.",
  paste0("% decay rates used: ", paste(decay_keep, collapse = ", ")),
  "% Add \\input{results_values.tex} to the preamble and use the \\macros below.",
  "%",
  "% macro -> meaning:")
hdr <- c(hdr, vapply(names(macros),
                     function(n) sprintf("%%   \\%s = %s   (%s)", n, macros[[n]], mapping[[n]]),
                     character(1)))
body <- vapply(names(macros),
               function(n) sprintf("\\newcommand{\\%s}{%s}", n, macros[[n]]),
               character(1))
writeLines(c(hdr, "", body), out_tex)
cat(sprintf("Wrote %d macros to %s\n", length(macros), out_tex))

# ============================== A: FIGURES ===================================

if (make_figures) {
  fig_scripts <- c("Scripts/plotFigure4.R",
                   "Scripts/sheddingRateThoughtExperiment.R")
  for (s in fig_scripts) {
    message("Sourcing ", s, " ...")
    tryCatch(source(s, local = new.env()),
             error = function(e) message("  FAILED: ", conditionMessage(e)))
  }
  # SI visual: re-plot from cache only (do NOT re-run the dsims sweep)
  message("Sourcing Scripts/simVisualSurveys.R (RERUN_SIMS=FALSE) ...")
  tryCatch(source("Scripts/simVisualSurveys.R",
                  local = list2env(list(RERUN_SIMS = FALSE))),
           error = function(e) message("  FAILED: ", conditionMessage(e)))
}

cat("\nDone.\n")
cat("Store-dependent figures NOT regenerated here (need the _targets store):\n")
cat("  Fig 1 (plotFigure1.R), Fig 2 (plotFigure2.R).\n")
cat("  SI continuous-survey example: plotFigureSI_ContinuousSurvey.R (standalone).\n")
cat("Run those after targets::tar_make() has built the store.\n")
