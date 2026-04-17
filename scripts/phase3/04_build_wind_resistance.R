source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")
source("scripts/R/utils_resistance.R")

packages <- c("terra", "sf", "yaml", "dplyr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)
out_vectors <- resolve_path(root_dir, paths_cfg$outputs$phase3_vectors)
ensure_directories(list(out_rasters, out_tables, out_vectors))

extract_truncate_km <- function(x) {
  if (is.null(x$truncate_km)) NA_real_ else as.numeric(x$truncate_km)
}

build_candidate_template <- function(output_template, boundary_sf, buffer_km) {
  candidate_sf <- sf::st_buffer(boundary_sf, buffer_km * 1000)
  terra::extend(output_template, terra::ext(terra::vect(candidate_sf)), snap = "out")
}

mask_to_output_domain <- function(r, output_template) {
  terra::mask(terra::crop(r, output_template), output_template)
}

output_template <- terra::rast(resolve_path(root_dir, scenario_cfg$layer_sources$dem))
analysis_crs <- scenario_cfg$global$analysis_crs_wkt
boundary <- sf::st_read(resolve_path(root_dir, scenario_cfg$layer_sources$boundary), quiet = TRUE) |>
  sf::st_transform(analysis_crs)
wind_sf <- sf::st_read(file.path(out_vectors, "windfarms_clean.gpkg"), quiet = TRUE)

if (nrow(wind_sf) == 0) {
  stop("No cleaned wind farms available for resistance surface construction.")
}

run_exploratory <- identical(Sys.getenv("RUN_EXPLORATORY_WIND", unset = "0"), "1")
max_truncate_km <- max(
  unlist(lapply(scenario_cfg$wind_scenarios, extract_truncate_km), use.names = FALSE),
  na.rm = TRUE
)
candidate_template <- build_candidate_template(output_template, boundary, max_truncate_km)

build_wind_surface_primary <- function(candidate_template, output_template, features, scenario_cfg_item) {
  out <- candidate_template
  terra::values(out) <- 0

  if (scenario_cfg_item$intensity_mode == "constant") {
    class_map <- setNames(rep("constant", nrow(features)), features$wind_id)
    rmax_map <- list(constant = scenario_cfg_item$rmax_raw)
  } else {
    class_map <- as.character(features$capacity_class)
    names(class_map) <- features$wind_id
    rmax_map <- scenario_cfg_item$rmax_raw
  }

  unique_classes <- unique(unname(class_map))
  for (class_name in unique_classes) {
    class_features <- features[unname(class_map) == class_name, ]
    pres <- terra::rasterize(terra::vect(class_features), candidate_template, field = 1, background = NA)
    pres_sum <- terra::global(pres, "sum", na.rm = TRUE)[1, 1]
    if (is.na(pres_sum) || pres_sum == 0) {
      next
    }
    dist_r <- terra::distance(pres)
    local <- build_piecewise_decay(
      distance_raster = dist_r,
      core_km = scenario_cfg_item$core_km,
      truncate_km = scenario_cfg_item$truncate_km,
      tail_fraction_at_truncate = scenario_cfg_item$tail_fraction_at_truncate,
      rmax_raw = rmax_map[[class_name]]
    )
    out <- max(out, local, na.rm = TRUE)
  }

  mask_to_output_domain(out, output_template)
}

build_wind_surface_allometric <- function(candidate_template, output_template, features, scenario_cfg_item) {
  out <- candidate_template
  terra::values(out) <- 0

  for (idx in seq_len(nrow(features))) {
    feature <- features[idx, ]
    pres <- terra::rasterize(terra::vect(feature), candidate_template, field = 1, background = NA)
    pres_sum <- terra::global(pres, "sum", na.rm = TRUE)[1, 1]
    if (is.na(pres_sum) || pres_sum == 0) {
      next
    }
    class_name <- as.character(feature$capacity_class[[1]])
    truncate_km <- scenario_cfg_item$truncate_km
    if (!is.na(feature$capacity_mw)) {
      scaled_extent_km <- scenario_cfg_item$core_km * (feature$capacity_mw^scenario_cfg_item$alpha)
      truncate_km <- min(scaled_extent_km, scenario_cfg_item$max_extent_km)
    }
    dist_r <- terra::distance(pres)
    local <- build_piecewise_decay(
      distance_raster = dist_r,
      core_km = scenario_cfg_item$core_km,
      truncate_km = truncate_km,
      tail_fraction_at_truncate = scenario_cfg_item$tail_fraction_at_truncate,
      rmax_raw = scenario_cfg_item$rmax_raw[[class_name]]
    )
    out <- max(out, local, na.rm = TRUE)
  }

  mask_to_output_domain(out, output_template)
}

manifest_rows <- list()
wind_profiles <- scenario_cfg$global$primary_wind_scenarios
if (run_exploratory) {
  wind_profiles <- unique(c(wind_profiles, scenario_cfg$global$exploratory_wind_scenarios))
}

for (profile_name in wind_profiles) {
  profile_cfg <- scenario_cfg$wind_scenarios[[profile_name]]
  if (is.null(profile_cfg) || identical(profile_cfg$execute, FALSE)) {
    next
  }

  wind_raw <- if (identical(profile_name, "W4_allometric_extent")) {
    build_wind_surface_allometric(candidate_template, output_template, wind_sf, profile_cfg)
  } else {
    build_wind_surface_primary(candidate_template, output_template, wind_sf, profile_cfg)
  }
  wind_raw <- terra::clamp(
    wind_raw,
    lower = scenario_cfg$global$infra_raw_bounds[1],
    upper = scenario_cfg$global$infra_raw_bounds[2],
    values = TRUE
  )
  names(wind_raw) <- paste0("R_wind_raw_", profile_name)

  out_file <- file.path(out_rasters, paste0("R_wind_raw_", profile_name, ".tif"))
  terra::writeRaster(wind_raw, out_file, overwrite = TRUE)

  stats <- summarize_raster(wind_raw)
  manifest_rows[[profile_name]] <- data.frame(
    scenario_type = "wind",
    profile = profile_name,
    candidate_buffer_km = max_truncate_km,
    core_km = profile_cfg$core_km,
    truncate_km = profile_cfg$truncate_km,
    tail_fraction_at_truncate = profile_cfg$tail_fraction_at_truncate,
    candidate_features = nrow(wind_sf),
    output_domain_features = sum(wind_sf$in_output_domain, na.rm = TRUE),
    min = stats$min,
    max = stats$max,
    mean = stats$mean,
    na_fraction = stats$na_fraction,
    file_path = out_file
  )
}

write.csv(dplyr::bind_rows(manifest_rows), file.path(out_tables, "wind_resistance_manifest.csv"), row.names = FALSE)
cat("Wind resistance surfaces complete.\n")
