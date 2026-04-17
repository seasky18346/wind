source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")
source("scripts/R/utils_resistance.R")

packages <- c("terra", "sf", "yaml", "dplyr", "purrr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)
out_cs <- resolve_path(root_dir, paths_cfg$outputs$phase3_cs_ready)
ensure_directories(list(out_rasters, out_tables, out_cs))

single_factor_scale <- scenario_cfg$global$single_factor_scale
final_scale <- scenario_cfg$global$final_scale
final_rescale_bounds <- scenario_cfg$global$final_rescale_bounds

layers <- list(
  elevation = terra::rast(resolve_path(root_dir, scenario_cfg$layer_sources$dem)),
  slope = terra::rast(resolve_path(root_dir, scenario_cfg$layer_sources$slope)),
  landcover = terra::rast(resolve_path(root_dir, scenario_cfg$layer_sources$landcover)),
  distance_to_water = terra::rast(resolve_path(root_dir, scenario_cfg$layer_sources$distance_to_water))
)
assert_same_geometry(layers)

build_single_factor_surface <- function(r, response_cfg) {
  if (response_cfg$type == "lookup") {
    build_lookup_surface(r, response_cfg$values)
  } else if (response_cfg$type == "linear") {
    build_linear_surface(r, from = response_cfg$from, to = response_cfg$to)
  } else if (response_cfg$type == "exponential") {
    build_exponential_surface(r, from = response_cfg$from, to = response_cfg$to, shape = response_cfg$shape)
  } else if (response_cfg$type == "threshold") {
    build_threshold_surface(r, breaks = response_cfg$breaks, values = response_cfg$values)
  } else {
    stop("Unsupported response function type: ", response_cfg$type)
  }
}

apply_barrier <- function(base_surface, elevation_raster, barrier_cfg) {
  apply_barrier_override(base_surface, elevation_raster, barrier_cfg)
}

rescale_final_surface <- function(r) {
  rescale_with_theoretical_bounds(
    r,
    from_bounds = final_rescale_bounds,
    to_bounds = final_scale
  )
}

manifest_rows <- list()

for (profile_name in scenario_cfg$global$primary_natural_profiles) {
  profile_cfg <- scenario_cfg$natural_profiles[[profile_name]]
  barrier_cfg <- scenario_cfg$barrier_rules[[profile_cfg$barrier]]

  score_elevation <- build_single_factor_surface(
    layers$elevation,
    scenario_cfg$response_functions[[profile_cfg$response$elevation]]
  )
  score_slope <- build_single_factor_surface(
    layers$slope,
    scenario_cfg$response_functions[[profile_cfg$response$slope]]
  )
  score_landcover <- build_single_factor_surface(
    layers$landcover,
    scenario_cfg$response_functions[[profile_cfg$response$landcover]]
  )
  score_water <- build_single_factor_surface(
    layers$distance_to_water,
    scenario_cfg$response_functions[[profile_cfg$response$distance_to_water]]
  )

  natural_raw <- weighted_resistance_sum(
    layers = list(score_elevation, score_slope, score_landcover, score_water),
    weights = c(
      profile_cfg$weights$elevation,
      profile_cfg$weights$slope,
      profile_cfg$weights$landcover,
      profile_cfg$weights$distance_to_water
    ),
    min_value = scenario_cfg$global$natural_raw_bounds[1],
    max_value = scenario_cfg$global$natural_raw_bounds[2]
  )
  natural_raw <- apply_barrier(natural_raw, layers$elevation, barrier_cfg)
  names(natural_raw) <- paste0("R_natural_raw_", profile_name)

  natural_final <- rescale_final_surface(natural_raw)
  names(natural_final) <- paste0("R_natural_", profile_name)

  raw_path <- file.path(out_rasters, paste0("R_natural_raw_", profile_name, ".tif"))
  tif_path <- file.path(out_rasters, paste0("R_natural_", profile_name, ".tif"))
  asc_path <- file.path(out_cs, paste0("R_natural_", profile_name, ".asc"))

  terra::writeRaster(natural_raw, raw_path, overwrite = TRUE)
  terra::writeRaster(natural_final, tif_path, overwrite = TRUE)
  write_ascii_raster(natural_final, asc_path)

  raw_stats <- summarize_raster(natural_raw)
  final_stats <- summarize_raster(natural_final)
  manifest_rows[[profile_name]] <- data.frame(
    scenario_type = "natural",
    profile = profile_name,
    response_elevation = profile_cfg$response$elevation,
    response_slope = profile_cfg$response$slope,
    response_landcover = profile_cfg$response$landcover,
    response_distance_to_water = profile_cfg$response$distance_to_water,
    weights_name = profile_cfg$weights_name,
    barrier = profile_cfg$barrier,
    raw_min = raw_stats$min,
    raw_max = raw_stats$max,
    final_min = final_stats$min,
    final_max = final_stats$max,
    final_mean = final_stats$mean,
    na_fraction = final_stats$na_fraction,
    file_path = tif_path,
    ascii_path = asc_path
  )
}

write.csv(dplyr::bind_rows(manifest_rows), file.path(out_tables, "natural_resistance_manifest.csv"), row.names = FALSE)
cat("Natural resistance surfaces complete.\n")
