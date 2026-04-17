source("scripts/R/utils_io.R")
source("scripts/R/utils_infra.R")

packages <- c("sf", "yaml", "dplyr", "readxl")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_vectors <- resolve_path(root_dir, paths_cfg$outputs$phase3_vectors)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)
ensure_directories(list(out_vectors, out_tables))

extract_truncate_km <- function(x) {
  if (is.null(x$truncate_km)) NA_real_ else as.numeric(x$truncate_km)
}

max_truncate_km <- max(
  unlist(lapply(scenario_cfg$wind_scenarios, extract_truncate_km), use.names = FALSE),
  na.rm = TRUE
)

analysis_crs <- scenario_cfg$global$analysis_crs_wkt
boundary <- sf::st_read(resolve_path(root_dir, scenario_cfg$layer_sources$boundary), quiet = TRUE) |>
  sf::st_transform(analysis_crs)
laea_prj_template <- replace_extension(resolve_path(root_dir, scenario_cfg$layer_sources$nodes), ".prj")
candidate_domain <- sf::st_buffer(boundary, max_truncate_km * 1000)

xlsx_path <- resolve_path(root_dir, scenario_cfg$layer_sources$wind_gem_xlsx)
sheets_to_read <- c("Data", "Below Threshold")

harmonize_sheet <- function(tbl, sheet_name) {
  names(tbl) <- make.names(names(tbl), unique = TRUE)
  tbl |>
    dplyr::rename_with(~ gsub("^_+|_+$", "", gsub("\\.+", "_", .x))) |>
    dplyr::mutate(source_sheet = sheet_name)
}

count_audit <- function(tbl) {
  tbl |>
    dplyr::mutate(
      Country_Area = dplyr::coalesce(as.character(Country_Area), "Unknown"),
      status = dplyr::coalesce(as.character(status_clean), "Unknown"),
      source_sheet = dplyr::coalesce(as.character(source_sheet), "Unknown")
    ) |>
    dplyr::count(Country_Area, status, source_sheet, name = "n", sort = TRUE)
}

wind_raw_tbl <- dplyr::bind_rows(lapply(sheets_to_read, function(sheet_name) {
  harmonize_sheet(readxl::read_excel(xlsx_path, sheet = sheet_name), sheet_name)
}))

required_names <- c("Project_Name", "Phase_Name", "Capacity_MW", "Installation_Type", "Status", "Latitude", "Longitude")
missing_required <- setdiff(required_names, names(wind_raw_tbl))
if (length(missing_required) > 0) {
  stop("Missing expected GEM columns: ", paste(missing_required, collapse = ", "))
}

wind_filtered_tbl <- wind_raw_tbl |>
  dplyr::mutate(
    status_clean = sanitize_status(Status),
    install_clean = sanitize_installation_type(Installation_Type),
    capacity_mw = suppressWarnings(as.numeric(Capacity_MW)),
    lon = suppressWarnings(as.numeric(Longitude)),
    lat = suppressWarnings(as.numeric(Latitude)),
    capacity_missing = is.na(capacity_mw),
    project_name = as.character(Project_Name),
    phase_name = as.character(Phase_Name)
  ) |>
  dplyr::filter(status_clean %in% c("operating", "construction")) |>
  dplyr::filter(install_clean == "onshore") |>
  dplyr::filter(!is.na(lon), !is.na(lat)) |>
  dplyr::mutate(
    dedupe_key = paste(trimws(project_name), trimws(phase_name), round(lat, 4), round(lon, 4), sep = "|")
  )

wind_sf <- sf::st_as_sf(wind_filtered_tbl, coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  sf::st_transform(analysis_crs)

candidate_idx <- lengths(sf::st_intersects(wind_sf, candidate_domain)) > 0
output_idx <- lengths(sf::st_intersects(wind_sf, boundary)) > 0

candidate_tbl <- sf::st_drop_geometry(wind_sf[candidate_idx, ])
output_tbl <- sf::st_drop_geometry(wind_sf[output_idx, ])

status_rank <- c(operating = 1L, construction = 2L)
candidate_tbl$status_rank <- status_rank[candidate_tbl$status_clean]

wind_clean_tbl <- candidate_tbl |>
  dplyr::arrange(dedupe_key, dplyr::desc(status_rank)) |>
  dplyr::group_by(dedupe_key) |>
  dplyr::summarise(
    Country_Area = dplyr::first(Country_Area),
    project_name = dplyr::first(project_name),
    phase_name = dplyr::first(phase_name),
    status = dplyr::first(status_clean),
    source_sheet = paste(sort(unique(source_sheet)), collapse = ";"),
    capacity_mw = if (all(is.na(capacity_mw))) NA_real_ else sum(capacity_mw, na.rm = TRUE),
    capacity_missing = all(is.na(capacity_mw)),
    lon = mean(lon, na.rm = TRUE),
    lat = mean(lat, na.rm = TRUE),
    .groups = "drop"
  )

capacity_breaks <- scenario_cfg$wind_scenarios$W2_capacity_modulated_intensity$capacity_breaks_mw
wind_clean_tbl$capacity_class <- vapply(wind_clean_tbl$capacity_mw, assign_capacity_class, character(1), breaks = capacity_breaks)
wind_clean_tbl$capacity_class <- coalesce_capacity_class(
  wind_clean_tbl$capacity_class,
  scenario_cfg$wind_scenarios$W2_capacity_modulated_intensity$missing_capacity_class
)

wind_clean <- sf::st_as_sf(wind_clean_tbl, coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  sf::st_transform(analysis_crs)
wind_clean$in_output_domain <- lengths(sf::st_intersects(wind_clean, boundary)) > 0
coords <- sf::st_coordinates(wind_clean)
wind_clean$wind_id <- sprintf("WF%04d", seq_len(nrow(wind_clean)))
wind_clean$x_laea <- coords[, 1]
wind_clean$y_laea <- coords[, 2]

audit_all <- count_audit(wind_filtered_tbl)
audit_candidate <- count_audit(candidate_tbl)
audit_output <- count_audit(output_tbl)

exclusion_log <- data.frame(
  metric = c(
    "records_raw",
    "records_status_type_coord_filtered",
    "candidate_domain_pre_dedup",
    "output_domain_pre_dedup",
    "candidate_domain_post_dedup",
    "output_domain_post_dedup",
    "capacity_missing_post_dedup",
    "candidate_buffer_km"
  ),
  value = c(
    nrow(wind_raw_tbl),
    nrow(wind_filtered_tbl),
    nrow(candidate_tbl),
    nrow(output_tbl),
    nrow(wind_clean),
    sum(wind_clean$in_output_domain, na.rm = TRUE),
    sum(wind_clean$capacity_missing, na.rm = TRUE),
    max_truncate_km
  )
)

write_arcgis_vector(
  wind_clean,
  gpkg_path = file.path(out_vectors, "windfarms_clean.gpkg"),
  layer_name = "windfarms_clean",
  shp_path = file.path(out_vectors, "windfarms_clean.shp"),
  prj_template = laea_prj_template
)
write.csv(sf::st_drop_geometry(wind_clean), file.path(out_tables, "windfarms_clean.csv"), row.names = FALSE)
write.csv(audit_all, file.path(out_tables, "wind_count_audit_all.csv"), row.names = FALSE)
write.csv(audit_candidate, file.path(out_tables, "wind_count_audit_candidate_domain.csv"), row.names = FALSE)
write.csv(audit_output, file.path(out_tables, "wind_count_audit_output_domain.csv"), row.names = FALSE)
write.csv(exclusion_log, file.path(out_tables, "wind_exclusion_log.csv"), row.names = FALSE)
write.csv(exclusion_log, file.path(out_tables, "windfarm_cleaning_log.csv"), row.names = FALSE)

cat("Cleaned GEM wind farms written.\n")
