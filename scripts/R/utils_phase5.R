PHASE5_CONFIG_PATH <- "config/phase5_config.yml"

normalize_phase5_string <- function(x, label) {
  value <- trimws(as.character(x %||% ""))
  if (length(value) != 1L || is.na(value) || value == "") {
    stop(label, " must be a non-empty string.")
  }
  value
}

normalize_phase5_number <- function(x, label, min_value = NULL, max_value = NULL, integer = FALSE) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || is.na(value)) {
    stop(label, " must be numeric.")
  }
  if (isTRUE(integer) && !isTRUE(all.equal(value, round(value)))) {
    stop(label, " must be an integer-like numeric value.")
  }
  if (!is.null(min_value) && value < min_value) {
    stop(label, " must be >= ", min_value, ".")
  }
  if (!is.null(max_value) && value > max_value) {
    stop(label, " must be <= ", max_value, ".")
  }
  if (isTRUE(integer)) {
    value <- as.integer(round(value))
  }
  value
}

normalize_phase5_string_vector <- function(x, label, allow_empty = FALSE) {
  values <- trimws(as.character(unlist(x, use.names = FALSE)))
  if (!isTRUE(allow_empty) && length(values) == 0L) {
    stop(label, " must contain at least one value.")
  }
  if (length(values) > 0L && any(values == "" | is.na(values))) {
    stop(label, " contains empty values.")
  }
  unique(values)
}

normalize_phase5_numeric_vector <- function(x, label, length_expected = NULL, min_value = NULL, max_value = NULL) {
  values <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
  if (length(values) == 0L || any(is.na(values))) {
    stop(label, " must be a numeric vector.")
  }
  if (!is.null(length_expected) && length(values) != length_expected) {
    stop(label, " must contain exactly ", length_expected, " values.")
  }
  if (!is.null(min_value) && any(values < min_value)) {
    stop(label, " contains values below ", min_value, ".")
  }
  if (!is.null(max_value) && any(values > max_value)) {
    stop(label, " contains values above ", max_value, ".")
  }
  values
}

normalize_phase5_named_numeric_section <- function(x, label, required_names = NULL, require_sum_one = TRUE) {
  if (is.null(x) || !is.list(x) || length(x) == 0L) {
    stop(label, " must be a named numeric mapping.")
  }
  section_names <- names(x)
  if (is.null(section_names) || any(trimws(section_names) == "")) {
    stop(label, " must have non-empty names.")
  }
  if (!is.null(required_names)) {
    missing <- setdiff(required_names, section_names)
    extra <- setdiff(section_names, required_names)
    if (length(missing) > 0L || length(extra) > 0L) {
      stop(
        label,
        " must contain exactly: ",
        paste(required_names, collapse = ", "),
        "."
      )
    }
    section_names <- required_names
  }
  out <- setNames(numeric(length(section_names)), section_names)
  for (nm in section_names) {
    out[[nm]] <- normalize_phase5_number(x[[nm]], paste0(label, ".", nm), min_value = 0)
  }
  if (isTRUE(require_sum_one) && !isTRUE(all.equal(sum(out), 1, tolerance = 1e-8))) {
    stop(label, " must sum to 1.")
  }
  out
}

assert_required_columns <- function(df, required, label) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0L) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

assert_unique_nonmissing <- function(x, label) {
  values <- x
  if (any(is.na(values)) || any(trimws(as.character(values)) == "")) {
    stop(label, " contains missing or empty values.")
  }
  if (anyDuplicated(values) > 0L) {
    stop(label, " contains duplicated values.")
  }
  invisible(TRUE)
}

read_phase5_config <- function(root_dir = ".", config_path = PHASE5_CONFIG_PATH) {
  config_abs <- resolve_path(root_dir, config_path)
  if (!file.exists(config_abs)) {
    stop("Phase5 config does not exist: ", config_abs)
  }

  raw_cfg <- read_yaml_file(config_abs)
  clip_quantiles <- normalize_phase5_numeric_vector(raw_cfg$clip_quantiles, "clip_quantiles", length_expected = 2L, min_value = 0, max_value = 1)
  if (clip_quantiles[[1]] >= clip_quantiles[[2]]) {
    stop("clip_quantiles must be strictly increasing.")
  }

  out <- list(
    config_path = config_abs,
    baseline_run = normalize_phase5_string(raw_cfg$baseline_run, "baseline_run"),
    composite_run = normalize_phase5_string(raw_cfg$composite_run, "composite_run"),
    robustness_core_runs = normalize_phase5_string_vector(raw_cfg$robustness_core_runs, "robustness_core_runs"),
    robustness_supplemental_runs = normalize_phase5_string_vector(raw_cfg$robustness_supplemental_runs, "robustness_supplemental_runs"),
    min_patch_area_km2 = normalize_phase5_number(raw_cfg$min_patch_area_km2, "min_patch_area_km2", min_value = 0),
    display_top_n_primary = normalize_phase5_number(raw_cfg$display_top_n_primary, "display_top_n_primary", min_value = 1, integer = TRUE),
    display_top_n_secondary = normalize_phase5_number(raw_cfg$display_top_n_secondary, "display_top_n_secondary", min_value = 1, integer = TRUE),
    score_scale = normalize_phase5_number(raw_cfg$score_scale, "score_scale", min_value = 1),
    clip_quantiles = clip_quantiles,
    lcp_proximity_threshold_km = normalize_phase5_number(raw_cfg$lcp_proximity_threshold_km, "lcp_proximity_threshold_km", min_value = 0),
    predictors_to_clip = normalize_phase5_string_vector(raw_cfg$predictors_to_clip, "predictors_to_clip"),
    weights = normalize_phase5_named_numeric_section(
      raw_cfg$weights,
      "weights",
      required_names = c("habitat", "connectivity", "disturbance_response")
    ),
    habitat_components = normalize_phase5_named_numeric_section(
      raw_cfg$habitat_components,
      "habitat_components",
      required_names = c("hsm_mean", "hsm_p95")
    ),
    connectivity_components = normalize_phase5_named_numeric_section(
      raw_cfg$connectivity_components,
      "connectivity_components",
      required_names = c("composite_current_mean", "lcp_nearby_score")
    ),
    disturbance_response_components = normalize_phase5_named_numeric_section(
      raw_cfg$disturbance_response_components,
      "disturbance_response_components",
      required_names = c("delta_positive_mean", "delta_positive_share")
    ),
    robustness_summary_metric = normalize_phase5_string(raw_cfg$robustness_summary_metric, "robustness_summary_metric"),
    robustness_top_quartile_threshold = normalize_phase5_number(raw_cfg$robustness_top_quartile_threshold, "robustness_top_quartile_threshold", min_value = 0, max_value = 1),
    robustness_top_decile_threshold = normalize_phase5_number(raw_cfg$robustness_top_decile_threshold, "robustness_top_decile_threshold", min_value = 0, max_value = 1),
    diagnostic_correlation_method = normalize_phase5_string(raw_cfg$diagnostic_correlation_method, "diagnostic_correlation_method"),
    diagnostic_high_corr_threshold = normalize_phase5_number(raw_cfg$diagnostic_high_corr_threshold, "diagnostic_high_corr_threshold", min_value = 0, max_value = 1)
  )
  if (out$display_top_n_secondary < out$display_top_n_primary) {
    stop("display_top_n_secondary must be >= display_top_n_primary.")
  }
  out
}

resolve_phase5_paths <- function(paths_cfg, root_dir = ".") {
  list(
    root_dir = normalizePath(root_dir, winslash = "/", mustWork = FALSE),
    boundary = resolve_path(root_dir, paths_cfg$inputs$boundary),
    nodes_input = resolve_path(root_dir, paths_cfg$inputs$nodes),
    stopovers_csv = resolve_path(root_dir, paths_cfg$inputs$stopovers_csv),
    hsm = resolve_path(root_dir, paths_cfg$inputs$hsm),
    candidate_pool = resolve_path(root_dir, paths_cfg$inputs$candidate_pool),
    phase3_vectors = resolve_path(root_dir, paths_cfg$outputs$phase3_vectors),
    phase4_root = resolve_path(root_dir, paths_cfg$outputs$phase4_root),
    phase4_lcp = resolve_path(root_dir, paths_cfg$outputs$phase4_lcp),
    phase4_cs = resolve_path(root_dir, paths_cfg$outputs$phase4_cs),
    phase4_network = resolve_path(root_dir, paths_cfg$outputs$phase4_network),
    phase5_root = resolve_path(root_dir, paths_cfg$outputs$phase5_root),
    phase5_tables = resolve_path(root_dir, paths_cfg$outputs$phase5_tables),
    phase5_vectors = resolve_path(root_dir, paths_cfg$outputs$phase5_vectors),
    phase5_figures = resolve_path(root_dir, paths_cfg$outputs$phase5_figures)
  )
}

ensure_phase5_dirs <- function(paths) {
  ensure_directories(c(paths$phase5_root, paths$phase5_tables, paths$phase5_vectors, paths$phase5_figures))
}

read_candidate_pool_layer <- function(candidate_pool_path) {
  if (!file.exists(candidate_pool_path)) {
    stop("Candidate pool does not exist: ", candidate_pool_path)
  }
  layers <- sf::st_layers(candidate_pool_path)$name
  if (length(layers) == 0L) {
    stop("Candidate pool geopackage has no readable layers: ", candidate_pool_path)
  }
  sf::st_read(candidate_pool_path, layer = layers[[1]], quiet = TRUE)
}

write_single_layer_gpkg <- function(x, gpkg_path, layer_name) {
  if (file.exists(gpkg_path)) {
    file.remove(gpkg_path)
  }
  sf::st_write(x, gpkg_path, layer = layer_name, delete_dsn = TRUE, quiet = TRUE)
}

read_successful_phase4_batch_summary <- function(phase4_cs_path) {
  path <- file.path(phase4_cs_path, "circuitscape_batch_summary.csv")
  if (!file.exists(path)) {
    stop("Circuitscape batch summary does not exist: ", path)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  assert_required_columns(df, c("run_id", "cum_curmap_path", "status"), basename(path))
  df$run_id <- trimws(as.character(df$run_id))
  df$cum_curmap_path <- trimws(as.character(df$cum_curmap_path))
  df$status <- trimws(as.character(df$status))
  df[df$status == "success", , drop = FALSE]
}

resolve_run_curmap_path <- function(batch_summary_df, run_id) {
  row <- batch_summary_df[batch_summary_df$run_id == run_id, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("Expected exactly one successful batch summary row for run_id: ", run_id)
  }
  path <- row$cum_curmap_path[[1]]
  if (!file.exists(path)) {
    stop("Cumulative current raster does not exist for ", run_id, ": ", path)
  }
  path
}

read_run_current_raster <- function(batch_summary_df, run_id) {
  terra::rast(resolve_run_curmap_path(batch_summary_df, run_id))
}

cache_phase5_raster <- function(raster_path, cache_dir) {
  ensure_directories(cache_dir)
  ext <- tolower(tools::file_ext(raster_path))
  if (ext %in% c("tif", "tiff")) {
    return(terra::rast(raster_path))
  }

  cache_name <- paste0(tools::file_path_sans_ext(basename(raster_path)), ".tif")
  cache_path <- file.path(cache_dir, cache_name)
  source_info <- file.info(raster_path)
  cache_info <- file.info(cache_path)
  needs_refresh <- !file.exists(cache_path) || is.na(cache_info$mtime) || cache_info$mtime < source_info$mtime

  if (needs_refresh) {
    delete_file_if_exists(cache_path)
    terra::writeRaster(
      terra::rast(raster_path),
      filename = cache_path,
      overwrite = TRUE
    )
  }
  terra::rast(cache_path)
}

assert_raster_alignment <- function(raster_list) {
  if (length(raster_list) < 2L) {
    return(invisible(TRUE))
  }
  ref_name <- names(raster_list)[[1]]
  ref <- raster_list[[1]]
  ref_ext <- as.vector(terra::ext(ref))
  ref_res <- terra::res(ref)
  ref_dim <- c(terra::nrow(ref), terra::ncol(ref))
  ref_crs <- sf::st_crs(terra::crs(ref))

  for (idx in 2:length(raster_list)) {
    cur_name <- names(raster_list)[[idx]]
    cur <- raster_list[[idx]]
    cur_ext <- as.vector(terra::ext(cur))
    cur_res <- terra::res(cur)
    cur_dim <- c(terra::nrow(cur), terra::ncol(cur))
    cur_crs <- sf::st_crs(terra::crs(cur))
    if (!isTRUE(all.equal(ref_ext, cur_ext, tolerance = 1e-8))) {
      stop("Raster extent mismatch between ", ref_name, " and ", cur_name, ".")
    }
    if (!isTRUE(all.equal(ref_res, cur_res, tolerance = 1e-8))) {
      stop("Raster resolution mismatch between ", ref_name, " and ", cur_name, ".")
    }
    if (!identical(ref_dim, cur_dim)) {
      stop("Raster dimensions mismatch between ", ref_name, " and ", cur_name, ".")
    }
    if (!(isTRUE(ref_crs == cur_crs) || identical(ref_crs$wkt, cur_crs$wkt))) {
      stop("Raster CRS mismatch between ", ref_name, " and ", cur_name, ".")
    }
  }
  invisible(TRUE)
}

read_run_paths_layer <- function(gdb_path, run_id) {
  if (!dir.exists(gdb_path)) {
    stop("Phase4 geodatabase does not exist: ", gdb_path)
  }
  layer_name <- paste0("paths_", run_id)
  available_layers <- sf::st_layers(gdb_path)$name
  if (!(layer_name %in% available_layers)) {
    stop("Expected path layer was not found in geodatabase: ", layer_name)
  }
  sf::st_read(gdb_path, layer = layer_name, quiet = TRUE)
}

read_sparse_paths_layer <- function(gdb_path, run_id) {
  paths <- read_run_paths_layer(gdb_path, run_id)
  if (!("lcp_cost" %in% names(paths))) {
    stop("Path layer is missing lcp_cost: ", run_id)
  }
  threshold <- stats::median(paths$lcp_cost, na.rm = TRUE)
  paths[paths$lcp_cost <= threshold, , drop = FALSE]
}

sort_candidate_patches <- function(patches_sf) {
  if (!("patch_row_id" %in% names(patches_sf))) {
    stop("Candidate patches must contain patch_row_id.")
  }
  patches_sf[order(patches_sf[["patch_row_id"]]), , drop = FALSE]
}

extract_patch_value_list <- function(r, patches_sf, exact = FALSE) {
  patches_sf <- sort_candidate_patches(patches_sf)
  extracted <- terra::extract(r, terra::vect(patches_sf), exact = exact)
  value_col <- setdiff(names(extracted), c("ID", "fraction"))
  if (length(value_col) != 1L) {
    stop("Expected exactly one raster value column from terra::extract.")
  }
  split_values <- split(as.numeric(extracted[[value_col]]), extracted$ID)
  out <- vector("list", nrow(patches_sf))
  for (idx in seq_len(nrow(patches_sf))) {
    out[[idx]] <- as.numeric(split_values[[as.character(idx)]])
    if (is.null(out[[idx]])) {
      out[[idx]] <- numeric()
    }
  }
  names(out) <- as.character(patches_sf[["patch_row_id"]])
  out
}

nonmissing_values <- function(x) {
  as.numeric(x[!is.na(x)])
}

safe_mean <- function(x) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  mean(vals)
}

safe_quantile <- function(x, prob) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  as.numeric(stats::quantile(vals, probs = prob, names = FALSE, type = 7))
}

safe_max <- function(x) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  max(vals)
}

safe_positive_mean <- function(x) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  mean(pmax(vals, 0))
}

safe_positive_share <- function(x) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  mean(vals > 0)
}

safe_binary_overlap_share <- function(x) {
  vals <- nonmissing_values(x)
  if (length(vals) == 0L) {
    return(NA_real_)
  }
  mean(vals == 1)
}

distance_to_union_km <- function(source_sf, target_sf) {
  if (nrow(target_sf) == 0L) {
    stop("Target feature set is empty; cannot compute distance.")
  }
  union_geom <- sf::st_union(sf::st_geometry(target_sf))
  as.numeric(sf::st_distance(source_sf, union_geom)) / 1000
}

distance_to_nearest_feature_km <- function(source_sf, target_sf) {
  if (nrow(target_sf) == 0L) {
    stop("Target feature set is empty; cannot compute nearest distance.")
  }
  distance_matrix <- sf::st_distance(source_sf, target_sf)
  apply(as.matrix(distance_matrix), 1, min) / 1000
}

winsorize_vector <- function(x, probs = c(0.01, 0.99)) {
  values <- as.numeric(x)
  non_na <- values[!is.na(values)]
  if (length(non_na) == 0L) {
    return(values)
  }
  bounds <- as.numeric(stats::quantile(non_na, probs = probs, names = FALSE, type = 7))
  values[!is.na(values) & values < bounds[[1]]] <- bounds[[1]]
  values[!is.na(values) & values > bounds[[2]]] <- bounds[[2]]
  values
}

normalize_minmax <- function(x, neutral = 0.5) {
  values <- as.numeric(x)
  non_na <- values[!is.na(values)]
  out <- rep(NA_real_, length(values))
  if (length(non_na) == 0L) {
    return(out)
  }
  bounds <- range(non_na)
  if (isTRUE(all.equal(bounds[[1]], bounds[[2]]))) {
    out[!is.na(values)] <- neutral
    return(out)
  }
  out[!is.na(values)] <- (values[!is.na(values)] - bounds[[1]]) / (bounds[[2]] - bounds[[1]])
  out
}

rank_pct_from_top <- function(x) {
  values <- as.numeric(x)
  out <- rep(NA_real_, length(values))
  non_na_n <- sum(!is.na(values))
  if (non_na_n == 0L) {
    return(out)
  }
  if (non_na_n == 1L) {
    out[!is.na(values)] <- 0
    return(out)
  }
  ranks <- rank(-values, ties.method = "average", na.last = "keep")
  out[!is.na(values)] <- (ranks[!is.na(values)] - 1) / (non_na_n - 1)
  out
}

build_display_group <- function(priority_rank, top_n_primary, top_n_secondary) {
  out <- rep("Other", length(priority_rank))
  out[!is.na(priority_rank) & priority_rank <= top_n_secondary] <- "Top50"
  out[!is.na(priority_rank) & priority_rank <= top_n_primary] <- "Top20"
  out
}
