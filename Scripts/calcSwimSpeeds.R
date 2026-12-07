# Fin whale horizontal speeds from the tag dive records, to check the 5 m/s
# maximum speed assumed in the movement model (Reviewer 1, L146).
#
# The tag data (Joy et al. 2022 pseudotracks, 26 tags) are summarised to one row
# per dive, with one position (X, Y; UTM km) at the start of each dive. There
# are no positions within dives or surface intervals, so speed is computed as
# the straight-line distance between consecutive dive-start positions divided
# by the time between consecutive dive starts. This is a net speed over a full
# dive cycle (dive + following surface interval) and is therefore a lower bound
# on swimming speed along the actual path.
#
# Note: in fin.time.depth.dives, horiz.disp in row k is the distance from the
# PREVIOUS dive start to dive k's start (row 1 duplicates row 2), so it is not
# used here. The movement model does not use horiz.disp either: it proposes its
# own step and rejects proposals faster than 5 m/s over the selected dive's
# surface.t + dive.dur.
#
# Inputs live in the BpMovement project (not in this repository). Set the
# BPM_DATA environment variable to its Data/ folder if it is not at the default
# location below. Run from the project root.

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

BPM_DATA <- Sys.getenv("BPM_DATA",
                       "MovementModel/Data")
load(file.path(BPM_DATA, "Bp_Dive_Stats.RData"))   # Fin.dive.stats: list of 26 tags

MAX_SPEED <- 5   # m/s, assumed maximum in the movement model

# ── 1. Sampling structure ────────────────────────────────────────────────────
dives <- bind_rows(lapply(seq_along(Fin.dive.stats), function(i)
  Fin.dive.stats[[i]] |> mutate(tag = i)))
per_tag <- dives |> group_by(tag) |>
  summarise(n = n(), span_h = (max(end) - min(start)) / 3600, .groups = "drop")
cat(sprintf("Tags: %d | dives (= positions): %d\n", n_distinct(dives$tag), nrow(dives)))
cat(sprintf("Positions per tag: median %d (range %d-%d); record length per tag: median %.1f h (range %.1f-%.1f h)\n",
            median(per_tag$n), min(per_tag$n), max(per_tag$n),
            median(per_tag$span_h), min(per_tag$span_h), max(per_tag$span_h)))

# ── 2. Speeds between consecutive dive-start positions ───────────────────────
steps <- dives |> group_by(tag) |> arrange(start, .by_group = TRUE) |>
  mutate(dt_s   = lead(start) - start,
         dist_m = 1000 * sqrt((lead(X) - X)^2 + (lead(Y) - Y)^2),
         speed  = dist_m / dt_s) |>
  ungroup() |> filter(!is.na(speed))

probs <- c(0, .25, .5, .75, .9, .95, .99, 1)
cat("\nInterval between consecutive positions (min):\n")
print(round(quantile(steps$dt_s / 60, probs), 1))
cat("\nHorizontal displacement between consecutive dive starts (km):\n")
print(round(quantile(steps$dist_m / 1000, probs), 2))
cat(sprintf("Mean displacement %.2f km\n", mean(steps$dist_m) / 1000))
cat("\nNet speed between consecutive positions (m/s):\n")
print(round(quantile(steps$speed, probs), 2))
cat(sprintf("Mean %.2f m/s | n intervals %d | n > %g m/s: %d (%.2f%%)\n",
            mean(steps$speed), nrow(steps), MAX_SPEED,
            sum(steps$speed > MAX_SPEED), 100 * mean(steps$speed > MAX_SPEED)))
cat("\nIntervals faster than the model maximum:\n")
print(steps |> filter(speed > MAX_SPEED) |> arrange(desc(speed)) |>
        transmute(tag, dive = num, dt_s, dist_m = round(dist_m), speed = round(speed, 2)),
      row.names = FALSE)

summary_tbl <- data.frame(
  statistic = c("n_tags", "n_intervals", "interval_median_min",
                "speed_median", "speed_mean", "speed_p95", "speed_p99", "speed_max",
                "n_over_5ms", "pct_over_5ms",
                "disp_mean_km", "disp_max_km"),
  value = c(n_distinct(steps$tag), nrow(steps), median(steps$dt_s) / 60,
            median(steps$speed), mean(steps$speed),
            quantile(steps$speed, .95), quantile(steps$speed, .99), max(steps$speed),
            sum(steps$speed > MAX_SPEED), 100 * mean(steps$speed > MAX_SPEED),
            mean(steps$dist_m) / 1000, max(steps$dist_m) / 1000))
write.csv(summary_tbl, "./Results/BpSwimSpeed_summary.csv", row.names = FALSE)

# ── 3. Histogram ─────────────────────────────────────────────────────────────
p <- ggplot(steps, aes(speed)) +
  geom_histogram(binwidth = 0.1, boundary = 0, fill = "grey40", colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = MAX_SPEED, linetype = "dashed", colour = "firebrick") +
  annotate("text", x = MAX_SPEED, y = Inf, label = "5 m/s model maximum",
           hjust = 1.05, vjust = 1.5, colour = "firebrick", size = 3.5) +
  geom_vline(xintercept = median(steps$speed), linetype = "dotted") +
  annotate("text", x = median(steps$speed), y = Inf,
           label = sprintf("median %.2f m/s", median(steps$speed)),
           hjust = -0.05, vjust = 3, size = 3.5) +
  scale_x_continuous(breaks = 0:8, limits = c(0, max(5.5, max(steps$speed) + 0.1))) +
  labs(title = "Fin whale net horizontal speed between consecutive dive starts",
       subtitle = sprintf("%d dive cycles from %d tags (Joy et al. 2022 pseudotracks)",
                          nrow(steps), n_distinct(steps$tag)),
       x = "Speed (m/s)", y = "Number of dive cycles") +
  theme_minimal()
ggsave("./Figures/BpSwimSpeedHistogram.png", p, width = 8, height = 4.5, dpi = 130)
cat("\nSaved: Figures/BpSwimSpeedHistogram.png, Results/BpSwimSpeed_summary.csv\n")
