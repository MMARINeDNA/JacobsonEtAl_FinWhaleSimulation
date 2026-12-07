
calcDensity <- function(stations_sampled){
	
	# calculate estimated density and CVs
  
  if (unique(stations_sampled$type) == "discrete"){
	
	stations_summary <- stations_sampled %>%
	  group_by(n_whales, parts_per_release, depth_bin, decay_constant,
	           hex_cellsize, n_hex, iter_hexgrid, n_lines, n_samples,
	           tot_samples, spacing, total_pp, frac_surveyed,
	           phi, surv_area_km2, iter_surveylocs) %>%
	  summarize(pperwhale = unique(total_pp)/unique(n_whales),
	            tot_obs = sum(pp_obs),
	            n_zeroes = sum(pp_obs == 0),
	            # k number of points
	            k = unique(tot_samples),
	            # mu_obs is the per-station mean count. cv_obs is the
	            # relative SE of the mean, sd_obs / mu_obs, which is
	            # mathematically equal to the CV of the population-total
	            # estimate N * mean(pp_obs) -- the headline summary.
	            mu_obs = tot_obs / k,
	            est_particles = tot_obs * (1/unique(frac_surveyed)),
	            est_whales    = est_particles / pperwhale,
	            var_obs = (1/(k*(k-1))) * sum((pp_obs - 1/k * tot_obs)^2),
	            sd_obs = sqrt(var_obs),
	            cv_obs = sd_obs/mu_obs) }
  
  else {
    # for continuous case
    stations_summary <- stations_sampled %>%
      group_by(n_whales, parts_per_release, depth_bin, decay_constant, 
               hex_cellsize, n_hex, iter_hexgrid,
               n_lines, n_transects, transects_per_lat, transect_length_m,
               tot_samples, total_pp, frac_surveyed,
               phi, surv_area_km2, iter_surveylocs) %>%
      summarize(pperwhale = unique(total_pp)/unique(n_whales),
                tot_obs = sum(pp_obs),
                n_zeroes = sum(pp_obs == 0),
                # k number of points
                k = unique(tot_samples),
                # See discrete branch above for the cv_obs / mu_obs rationale.
                mu_obs = tot_obs / k,
                est_particles = tot_obs * (1/unique(frac_surveyed)),
                est_whales    = est_particles / pperwhale,
                var_obs = (1/(k*(k-1))) * sum((pp_obs - 1/k * tot_obs)^2),
                sd_obs = sqrt(var_obs),
                cv_obs = sd_obs/mu_obs)

  }

  # Drop the geometry column. dplyr's summarise on an sf object unions
  # the per-station geometries within each group, producing a giant
  # MULTIPOINT per row that nothing downstream uses (plot scripts read
  # scalar columns only). On the full sweep this MULTIPOINT overhead
  # is ~60% of the on-disk summary file.
  stations_summary <- sf::st_drop_geometry(stations_summary)

  return(stations_summary)

} # end function

# code to convert to density, with CIs, eventually?

    # with conversion to density

# #     dvals <- vector()
    # cvs <- vector()

    # for (i in 1:length(sample_list)){
      # dvals[i] <- (sum(sample_list[[i]])*(1/frac_surveyed))/(survey_area_km * pperwhale)
      # cvs[i] <- sd(sample_list[[i]]*(nrow(pphex_sampled_50))/(survey_area_km * pperwhale))/dvals[i]
    # }


    # idf <- data.frame("NSamples" = n_samples*n_lines,
                      # "Est" = dvals*survey_area_km,
                      # "CVs" = dvals)

    # density_df <- idf
    # #density_df <- rbind.data.frame(density_df, idf)


  # ggplot(density_df) +
    # geom_hline(yintercept = 500, color = "red") +
    # geom_boxplot(aes(x=NSamples, y = Est, group = NSamples))+
    # theme_bw()
  
  
# est <- exp(mean_log)
# lci <- exp(mean_log - (1.96*sd_log))
# uci <- exp(mean_log + (1.96*sd_log))

# results_df <- data.frame("Est" = est, "LCI" = lci, "UCI" = uci, "Rep" = 1:100)

# ggplot(results_df) +
  # geom_point(aes(x=Rep, y = Est))


# mutate(bigC = exp((abs(qt(ci_width, .data$df)) *
                     # sqrt(log(1 + .data$Abundance_CV^2)))))
# }

# # actually calculate the CIs
# res <- res %>%
  # mutate(LCI = if_else(.data$Abundance_CV==0,
                       # .data$Abundance, .data$Abundance / .data$bigC),
         # UCI = if_else(.data$Abundance_CV==0,
                       # .data$Abundance, .data$Abundance * .data$bigC)) %>%
	

