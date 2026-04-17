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
powerline_sf <- sf::st_read(resolve_path(root_dir, scenario_cfg$layer_sources$powerline_shp), quiet = TRUE) |>
  sf::st_transform(analysis_crs)
laea_prj_template <- replace_extension(resolve_path(root_dir, scenario_cfg$layer_sources$nodes), ".prj")

power_col <- if ("power" %in% names(powerline_sf)) "power" else NULL
type_col <- if ("type" %in% names(powerline_sf)) "type" else NULL
if (is.null(power_col) || is.null(type_col)) {
  stop("Powerline source must include 'power' and 'type' fields.")
}

max_truncate_km <- max(
  unlist(lapply(scenario_cfg$powerline_scenarios, extract_truncate_km), use.names = FALSE),
  na.rm = TRUE
)
candidate_domain <- sf::st_buffer(boundary, max_truncate_km * 1000)
candidate_template <- build_candidate_template(output_template, boundary, max_truncate_km)

clean_lines <- powerline_sf |>
  dplyr::mutate(
    power_clean = tolower(trimws(as.character(.data[[power_col]]))),
    type_clean = tolower(trimws(as.character(.data[[type_col]]))),
    geom_empty = sf::st_is_empty(geometry),
    geom_valid = sf::st_is_valid(geometry),
    len_m = as.numeric(sf::st_length(geometry))
  ) |>
  dplyr::filter(power_clean == "line") |>
  dplyr::filter(!geom_empty) |>
  dplyr::filter(geom_valid) |>
  dplyr::filter(!is.na(len_m) & len_m > 0)

candidate_idx <- lengths(sf::st_intersects(clean_lines, candidate_domain)) > 0
output_idx <- lengths(sf::st_intersects(clean_lines, boundary)) > 0
candidate_lines <- clean_lines[candidate_idx, ]

if (nrow(candidate_lines) == 0) {
  stop("No retained powerline segments within the candidate input domain.")
}

candidate_lines_export <- candidate_lines |>
  dplyr::mutate(
    line_id = sprintf("PL%06d", dplyr::row_number()),
    in_output_domain = lengths(sf::st_intersects(candidate_lines, boundary)) > 0
  ) |>
  dplyr::select(
    line_id,
    power_clean,
    type_clean,
    route,
    voltage,
    name,
    name_en,
    name_zh,
    operator,
    in_output_domain,
    geometry
  )

write_arcgis_vector(
  candidate_lines_export,
  gpkg_path = file.path(out_vectors, "powerlines_clean.gpkg"),
  layer_name = "powerlines_clean",
  shp_path = file.path(out_vectors, "powerlines_clean.shp"),
  prj_template = laea_prj_template
)

presence <- terra::rasterize(terra::vect(candidate_lines), candidate_template, field = 1, background = NA)
dist_r <- terra::distance(presence)

screening_audit <- data.frame(
  metric = c(
    "raw_segments",
    "power_line_segments",
    "empty_geometry_excluded",
    "invalid_geometry_excluded",
    "zero_length_excluded",
    "retained_line_segments",
    "candidate_domain_segments",
    "output_domain_segments",
    "candidate_buffer_km"
  ),
  value = c(
    nrow(powerline_sf),
    sum(tolower(trimws(as.character(powerline_sf[[power_col]]))) == "line", na.rm = TRUE),
    sum(sf::st_is_empty(powerline_sf), na.rm = TRUE),
    sum(!sf::st_is_valid(powerline_sf), na.rm = TRUE),
    sum(as.numeric(sf::st_length(powerline_sf)) <= 0, na.rm = TRUE),
    nrow(clean_lines),
    nrow(candidate_lines),
    sum(output_idx, na.rm = TRUE),
    max_truncate_km
  )
)
write.csv(screening_audit, file.path(out_tables, "powerline_screening_audit.csv"), row.names = FALSE)

manifest_rows <- list()
for (profile_name in scenario_cfg$global$primary_powerline_scenarios) {
  profile_cfg <- scenario_cfg$powerline_scenarios[[profile_name]]
  if (identical(profile_cfg$execute, FALSE)) {
    next
  }

  power_raw <- build_piecewise_decay(
    distance_raster = dist_r,
    core_km = profile_cfg$core_km,
    truncate_km = profile_cfg$truncate_km,
    tail_fraction_at_truncate = profile_cfg$tail_fraction_at_truncate,
    rmax_raw = profile_cfg$rmax_raw
  )
  power_raw <- mask_to_output_domain(power_raw, output_template)
  power_raw <- terra::clamp(
    power_raw,
    lower = scenario_cfg$global$infra_raw_bounds[1],
    upper = scenario_cfg$global$infra_raw_bounds[2],
    values = TRUE
  )
  names(power_raw) <- paste0("R_powerline_raw_", profile_name)

  out_file <- file.path(out_rasters, paste0("R_powerline_raw_", profile_name, ".tif"))
  terra::writeRaster(power_raw, out_file, overwrite = TRUE)

  stats <- summarize_raster(power_raw)
  manifest_rows[[profile_name]] <- data.frame(
    scenario_type = "powerline",
    profile = profile_name,
    candidate_buffer_km = max_truncate_km,
    core_km = profile_cfg$core_km,
    truncate_km = profile_cfg$truncate_km,
    tail_fraction_at_truncate = profile_cfg$tail_fraction_at_truncate,
    candidate_segments = nrow(candidate_lines),
    output_domain_segments = sum(output_idx, na.rm = TRUE),
    min = stats$min,
    max = stats$max,
    mean = stats$mean,
    na_fraction = stats$na_fraction,
    file_path = out_file
  )
}

write.csv(dplyr::bind_rows(manifest_rows), file.path(out_tables, "powerline_resistance_manifest.csv"), row.names = FALSE)
cat("Powerline resistance surfaces complete.\n")
