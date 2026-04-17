source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml", "sf", "terra")
ensure_packages(packages)
sf::sf_use_s2(FALSE)

options(scipen = 999)

read_phase5_prepared_patches <- function(gpkg_path) {
  if (!file.exists(gpkg_path)) {
    stop("Prepared candidate patch geopackage does not exist: ", gpkg_path)
  }
  layer_name <- sf::st_layers(gpkg_path)$name[[1]]
  patches <- sf::st_read(gpkg_path, layer = layer_name, quiet = TRUE)
  assert_required_columns(
    patches,
    c("Patch_ID", "patch_row_id", "area_km2", "centroid_x", "centroid_y"),
    basename(gpkg_path)
  )
  sort_candidate_patches(patches)
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  patches <- read_phase5_prepared_patches(file.path(paths$phase5_vectors, "candidate_patches_prepared.gpkg"))
  batch_summary <- read_successful_phase4_batch_summary(paths$phase4_cs)
  summary_dir <- file.path(paths$phase4_cs, "summary")
  gdb_path <- file.path(paths$phase4_root, "gdb", "phase4_lcp.gdb")
  cache_dir <- file.path(paths$phase5_root, "cache")

  hsm <- terra::rast(paths$hsm)
  baseline_current <- cache_phase5_raster(resolve_run_curmap_path(batch_summary, phase5_cfg$baseline_run), cache_dir)
  composite_current <- cache_phase5_raster(resolve_run_curmap_path(batch_summary, phase5_cfg$composite_run), cache_dir)
  delta_current <- cache_phase5_raster(file.path(summary_dir, "delta_cum_current_MAIN_N1.asc"), cache_dir)
  pinchpoint_p95 <- cache_phase5_raster(file.path(summary_dir, paste0("pinchpoint_", phase5_cfg$composite_run, "_p95.asc")), cache_dir)
  pinchpoint_p99 <- cache_phase5_raster(file.path(summary_dir, paste0("pinchpoint_", phase5_cfg$composite_run, "_p99.asc")), cache_dir)
  assert_raster_alignment(list(
    hsm = hsm,
    baseline_current = baseline_current,
    composite_current = composite_current,
    delta_current = delta_current,
    pinchpoint_p95 = pinchpoint_p95,
    pinchpoint_p99 = pinchpoint_p99
  ))

  composite_sparse_paths <- read_sparse_paths_layer(gdb_path, phase5_cfg$composite_run)
  if (!identical(sf::st_crs(composite_sparse_paths), sf::st_crs(patches))) {
    composite_sparse_paths <- sf::st_transform(composite_sparse_paths, sf::st_crs(patches))
  }

  nodes <- sf::st_read(paths$nodes_input, quiet = TRUE)
  if (!identical(sf::st_crs(nodes), sf::st_crs(patches))) {
    nodes <- sf::st_transform(nodes, sf::st_crs(patches))
  }
  node_points <- if (any(grepl("POLYGON", unique(as.character(sf::st_geometry_type(nodes))), fixed = TRUE))) {
    suppressWarnings(sf::st_centroid(nodes))
  } else {
    nodes
  }

  hsm_values <- extract_patch_value_list(hsm, patches)
  baseline_values <- extract_patch_value_list(baseline_current, patches)
  composite_values <- extract_patch_value_list(composite_current, patches)
  delta_values <- extract_patch_value_list(delta_current, patches)
  p95_values <- extract_patch_value_list(pinchpoint_p95, patches)
  p99_values <- extract_patch_value_list(pinchpoint_p99, patches)

  feature_df <- data.frame(
    Patch_ID = patches[["Patch_ID"]],
    patch_row_id = patches[["patch_row_id"]],
    area_km2 = patches[["area_km2"]],
    centroid_x = patches[["centroid_x"]],
    centroid_y = patches[["centroid_y"]],
    hsm_mean = vapply(hsm_values, safe_mean, numeric(1)),
    hsm_p95 = vapply(hsm_values, safe_quantile, numeric(1), prob = 0.95),
    hsm_max = vapply(hsm_values, safe_max, numeric(1)),
    baseline_current_mean = vapply(baseline_values, safe_mean, numeric(1)),
    composite_current_mean = vapply(composite_values, safe_mean, numeric(1)),
    delta_current_mean = vapply(delta_values, safe_mean, numeric(1)),
    delta_positive_mean = vapply(delta_values, safe_positive_mean, numeric(1)),
    delta_positive_share = vapply(delta_values, safe_positive_share, numeric(1)),
    composite_p95_overlap = vapply(p95_values, safe_binary_overlap_share, numeric(1)),
    composite_p99_overlap = vapply(p99_values, safe_binary_overlap_share, numeric(1)),
    dist_to_composite_sparse_lcp_km = distance_to_union_km(patches, composite_sparse_paths),
    dist_to_nearest_node_km = distance_to_nearest_feature_km(patches, node_points),
    stringsAsFactors = FALSE
  )

  output_path <- file.path(paths$phase5_tables, "candidate_patch_features.csv")
  write.csv(feature_df, output_path, row.names = FALSE, na = "")
  cat("Wrote:", output_path, "\n")
}

main()
