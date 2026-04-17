source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")

packages <- c("terra", "yaml", "dplyr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)
out_cs <- resolve_path(root_dir, paths_cfg$outputs$phase3_cs_ready)
ensure_directories(list(out_rasters, out_tables, out_cs))

merge_infrastructure <- function(wind_raw, power_raw, merge_rule, cap_value = NULL) {
  if (merge_rule == "max") {
    return(max(wind_raw, power_raw, na.rm = TRUE))
  }
  if (merge_rule == "additive_capped") {
    return(terra::clamp(wind_raw + power_raw, lower = 0, upper = cap_value, values = TRUE))
  }
  stop("Unsupported infra merge rule: ", merge_rule)
}

final_scale <- scenario_cfg$global$final_scale
final_rescale_bounds <- scenario_cfg$global$final_rescale_bounds
manifest_rows <- list()

for (natural_profile in scenario_cfg$global$primary_natural_profiles) {
  natural_raw <- terra::rast(file.path(out_rasters, paste0("R_natural_raw_", natural_profile, ".tif")))

  for (wind_profile in scenario_cfg$global$primary_wind_scenarios) {
    wind_raw <- terra::rast(file.path(out_rasters, paste0("R_wind_raw_", wind_profile, ".tif")))

    for (power_profile in scenario_cfg$global$primary_powerline_scenarios) {
      power_raw <- terra::rast(file.path(out_rasters, paste0("R_powerline_raw_", power_profile, ".tif")))

      infra_raw <- merge_infrastructure(
        wind_raw = wind_raw,
        power_raw = power_raw,
        merge_rule = scenario_cfg$composite_rules$infra_merge,
        cap_value = scenario_cfg$composite_rules$additive_capped_cap_raw
      )
      infra_raw <- terra::clamp(
        infra_raw,
        lower = scenario_cfg$global$infra_raw_bounds[1],
        upper = scenario_cfg$global$infra_raw_bounds[2],
        values = TRUE
      )

      composite_raw <- natural_raw + infra_raw
      composite_raw <- terra::clamp(
        composite_raw,
        lower = scenario_cfg$global$composite_raw_bounds[1],
        upper = scenario_cfg$global$composite_raw_bounds[2],
        values = TRUE
      )
      names(composite_raw) <- paste0("R_composite_raw_", natural_profile, "_", wind_profile, "_", power_profile)

      composite_final <- rescale_with_theoretical_bounds(
        composite_raw,
        from_bounds = final_rescale_bounds,
        to_bounds = final_scale
      )
      names(composite_final) <- paste0("R_composite_", natural_profile, "_", wind_profile, "_", power_profile)

      raw_file <- file.path(out_rasters, paste0("R_composite_raw_", natural_profile, "_", wind_profile, "_", power_profile, ".tif"))
      tif_file <- file.path(out_rasters, paste0("R_composite_", natural_profile, "_", wind_profile, "_", power_profile, ".tif"))
      asc_file <- file.path(out_cs, paste0("R_composite_", natural_profile, "_", wind_profile, "_", power_profile, ".asc"))

      delete_file_if_exists(raw_file)
      delete_file_if_exists(tif_file)
      delete_file_if_exists(asc_file)
      terra::writeRaster(composite_raw, raw_file, overwrite = TRUE)
      terra::writeRaster(composite_final, tif_file, overwrite = TRUE)
      write_ascii_raster(composite_final, asc_file)

      raw_stats <- summarize_raster(composite_raw)
      final_stats <- summarize_raster(composite_final)
      manifest_rows[[paste(natural_profile, wind_profile, power_profile, sep = "_")]] <- data.frame(
        natural_profile = natural_profile,
        wind_profile = wind_profile,
        powerline_profile = power_profile,
        infra_merge_rule = scenario_cfg$composite_rules$infra_merge,
        infra_merge_alt = scenario_cfg$composite_rules$infra_merge_alt,
        assembly_rule = scenario_cfg$composite_rules$assembly,
        final_rescale_bounds = paste(final_rescale_bounds, collapse = "|"),
        raw_min = raw_stats$min,
        raw_max = raw_stats$max,
        final_min = final_stats$min,
        final_max = final_stats$max,
        final_mean = final_stats$mean,
        na_fraction = final_stats$na_fraction,
        file_path = tif_file,
        ascii_path = asc_file
      )
    }
  }
}

write.csv(dplyr::bind_rows(manifest_rows), file.path(out_tables, "composite_resistance_manifest.csv"), row.names = FALSE)
cat("Composite resistance surfaces complete.\n")
