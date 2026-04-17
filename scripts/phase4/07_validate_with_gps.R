source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("yaml", "sf", "terra")
ensure_packages(packages)

options(scipen = 999)

GPS_GUIDANCE <- paste(
  "Place the private GPS shapefiles under data/raw/gps/",
  "or override private_inputs.gps_points and private_inputs.gps_lines in config/paths.local.yaml."
)

parse_spring_dates <- function(gps_pts) {
  timestamp_raw <- trimws(as.character(gps_pts$timestamp))
  timestamp_dt <- suppressWarnings(as.POSIXct(timestamp_raw, tz = "UTC"))
  event_date <- as.Date(timestamp_dt)

  if ("day" %in% names(gps_pts)) {
    missing_mask <- is.na(event_date)
    if (any(missing_mask)) {
      fallback_day <- as.Date(trimws(as.character(gps_pts$day[missing_mask])), format = "%Y%m%d")
      event_date[missing_mask] <- fallback_day
    }
  }

  if (all(is.na(event_date))) {
    stop(
      "Spring GPS filter returned insufficient points. Check date field parsing. ",
      GPS_GUIDANCE
    )
  }

  event_date
}

guard_spring_points <- function(spring_pts) {
  n_individuals <- length(unique(trimws(as.character(spring_pts$ind_ident))))
  n_points <- nrow(spring_pts)
  cat("Spring GPS guard check:", n_individuals, "individuals,", n_points, "points\n")
  if (n_individuals < 3L || n_points < 30L) {
    stop(
      "Spring GPS filter returned insufficient points. Check date field parsing. ",
      GPS_GUIDANCE
    )
  }
}

read_successful_batch_summary <- function(path) {
  if (!file.exists(path)) {
    stop("Circuitscape batch summary does not exist: ", path)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("run_id", "cum_curmap_path", "status")
  missing <- setdiff(required, names(df))
  if (length(missing) > 0L) {
    stop("circuitscape_batch_summary.csv is missing required columns: ", paste(missing, collapse = ", "))
  }
  df$run_id <- trimws(as.character(df$run_id))
  df$status <- trimws(as.character(df$status))
  df$cum_curmap_path <- trimws(as.character(df$cum_curmap_path))
  df[df$status == "success", , drop = FALSE]
}

read_paths_layer <- function(gdb_path, run_id) {
  layer_name <- paste0("paths_", run_id)
  available_layers <- sf::st_layers(gdb_path)$name
  if (!(layer_name %in% available_layers)) {
    stop("Expected LCP path layer was not found in geodatabase: ", layer_name)
  }
  sf::st_read(gdb_path, layer = layer_name, quiet = TRUE)
}

read_current_raster_for_run <- function(batch_summary, run_id) {
  row <- batch_summary[batch_summary$run_id == run_id, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("Expected exactly one successful batch summary row for run_id: ", run_id)
  }
  path <- row$cum_curmap_path[[1]]
  if (!file.exists(path)) {
    stop("Cumulative current map does not exist for ", run_id, ": ", path)
  }
  terra::rast(path)
}

extract_raster_values <- function(r, pts_sf) {
  vals <- terra::extract(r, terra::vect(pts_sf))
  as.numeric(vals[[2]])
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  registry <- read_phase4_registry(root_dir)
  main_cmp <- registry$comparisons[["MAIN_N1"]]
  if (is.null(main_cmp)) {
    stop("MAIN_N1 comparison is missing from phase4 registry.")
  }

  gps_points_path <- resolve_path(root_dir, paths_cfg$private_inputs$gps_points)
  gps_lines_path <- resolve_path(root_dir, paths_cfg$private_inputs$gps_lines)
  if (!file.exists(gps_points_path)) {
    stop("GPS point shapefile does not exist: ", gps_points_path, ". ", GPS_GUIDANCE)
  }
  if (!file.exists(gps_lines_path)) {
    warning("GPS QA line shapefile does not exist: ", gps_lines_path, ". ", GPS_GUIDANCE, call. = FALSE)
  }

  phase4_root <- resolve_path(root_dir, paths_cfg$outputs$phase4_root)
  phase4_cs <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
  summary_dir <- file.path(phase4_cs, "summary")
  gdb_path <- file.path(phase4_root, "gdb", "phase4_lcp.gdb")
  if (!dir.exists(gdb_path)) {
    stop("Phase4 LCP geodatabase does not exist: ", gdb_path)
  }

  output_dir <- file.path(phase4_root, "gps_validation")
  ensure_directories(output_dir)

  gps_pts <- sf::st_read(gps_points_path, quiet = TRUE)
  gps_pts$event_date <- parse_spring_dates(gps_pts)
  gps_pts$event_month <- as.integer(format(gps_pts$event_date, "%m"))
  spring_pts <- gps_pts[!is.na(gps_pts$event_date) & gps_pts$event_month %in% c(3L, 4L, 5L), , drop = FALSE]
  guard_spring_points(spring_pts)

  baseline_run <- main_cmp$baseline
  target_run <- main_cmp$target

  paths_baseline <- read_paths_layer(gdb_path, baseline_run)
  paths_target <- read_paths_layer(gdb_path, target_run)
  analysis_crs <- sf::st_crs(paths_baseline)
  spring_pts_proj <- sf::st_transform(spring_pts, analysis_crs)

  baseline_union <- sf::st_union(sf::st_geometry(paths_baseline))
  target_union <- sf::st_union(sf::st_geometry(paths_target))

  dist_baseline <- as.numeric(sf::st_distance(spring_pts_proj, baseline_union))
  dist_target <- as.numeric(sf::st_distance(spring_pts_proj, target_union))
  geom_wkt <- sf::st_as_text(sf::st_geometry(spring_pts))

  lcp_distance_df <- data.frame(
    ind_ident = trimws(as.character(spring_pts$ind_ident)),
    date = as.character(spring_pts$event_date),
    geom_wkt = geom_wkt,
    dist_m_N1_CONTROL = dist_baseline,
    dist_m_C1_N1_W1_PLMED = dist_target,
    stringsAsFactors = FALSE
  )
  write.csv(
    lcp_distance_df,
    file = file.path(output_dir, "gps_validation_lcp_distance.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  distance_summary_df <- data.frame(
    run_id = c(baseline_run, target_run),
    mean_dist_m = c(mean(dist_baseline), mean(dist_target)),
    median_dist_m = c(stats::median(dist_baseline), stats::median(dist_target)),
    p25_dist_m = c(as.numeric(stats::quantile(dist_baseline, 0.25, names = FALSE)), as.numeric(stats::quantile(dist_target, 0.25, names = FALSE))),
    p75_dist_m = c(as.numeric(stats::quantile(dist_baseline, 0.75, names = FALSE)), as.numeric(stats::quantile(dist_target, 0.75, names = FALSE))),
    stringsAsFactors = FALSE
  )
  write.csv(
    distance_summary_df,
    file = file.path(output_dir, "gps_validation_lcp_distance_summary.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  buffer_rows <- list()
  for (run_id in c(baseline_run, target_run)) {
    dist_values <- if (identical(run_id, baseline_run)) dist_baseline else dist_target
    for (buffer_km in c(10, 25, 50)) {
      inside_mask <- dist_values <= (buffer_km * 1000)
      buffer_rows[[paste(run_id, buffer_km, sep = "_")]] <- data.frame(
        run_id = run_id,
        buffer_km = buffer_km,
        n_total_spring_pts = nrow(spring_pts_proj),
        n_inside = sum(inside_mask),
        pct_inside = sum(inside_mask) / nrow(spring_pts_proj),
        stringsAsFactors = FALSE
      )
    }
  }
  write.csv(
    do.call(rbind, buffer_rows),
    file = file.path(output_dir, "gps_validation_buffer_overlap.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  pinchpoint_rows <- list()
  for (run_id in c(baseline_run, target_run)) {
    for (level_name in c("p95", "p99")) {
      pinch_path <- file.path(summary_dir, paste0("pinchpoint_", run_id, "_", level_name, ".asc"))
      if (!file.exists(pinch_path)) {
        stop("Pinchpoint raster does not exist for ", run_id, " ", level_name, ": ", pinch_path)
      }
      pinch_r <- terra::rast(pinch_path)
      pinch_values <- extract_raster_values(pinch_r, spring_pts_proj)
      in_mask <- pinch_values == 1
      pinchpoint_rows[[paste(run_id, level_name, sep = "_")]] <- data.frame(
        run_id = run_id,
        pinchpoint_level = level_name,
        n_total_spring_pts = nrow(spring_pts_proj),
        n_in_pinchpoint = sum(in_mask, na.rm = TRUE),
        pct_in_pinchpoint = sum(in_mask, na.rm = TRUE) / nrow(spring_pts_proj),
        stringsAsFactors = FALSE
      )
    }
  }
  write.csv(
    do.call(rbind, pinchpoint_rows),
    file = file.path(output_dir, "gps_validation_pinchpoint.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  batch_summary <- read_successful_batch_summary(file.path(phase4_cs, "circuitscape_batch_summary.csv"))
  baseline_current <- read_current_raster_for_run(batch_summary, baseline_run)
  baseline_values <- extract_raster_values(baseline_current, spring_pts_proj)
  if (any(is.na(baseline_values))) {
    stop("Observed spring GPS points contain NA current values in baseline curmap.")
  }

  hull_geom <- sf::st_convex_hull(sf::st_union(sf::st_geometry(spring_pts_proj)))
  random_domain <- sf::st_buffer(hull_geom, dist = 50000)
  random_domain_vect <- terra::vect(sf::st_as_sf(random_domain))
  baseline_domain <- terra::mask(terra::crop(baseline_current, random_domain_vect), random_domain_vect)
  domain_values <- terra::values(baseline_domain, mat = FALSE)
  domain_values <- as.numeric(domain_values[!is.na(domain_values)])
  if (length(domain_values) < nrow(spring_pts_proj)) {
    stop("Randomization domain contains fewer valid current cells than spring GPS points.")
  }

  set.seed(123)
  perm_means <- replicate(
    999,
    mean(sample(domain_values, size = nrow(spring_pts_proj), replace = FALSE))
  )
  current_randomization_df <- data.frame(
    reference_run_id = baseline_run,
    comparison_target_run_id = target_run,
    n_spring_pts = nrow(spring_pts_proj),
    observed_mean_current = mean(baseline_values),
    random_mean_p50 = as.numeric(stats::quantile(perm_means, 0.50, names = FALSE)),
    random_mean_p025 = as.numeric(stats::quantile(perm_means, 0.025, names = FALSE)),
    random_mean_p975 = as.numeric(stats::quantile(perm_means, 0.975, names = FALSE)),
    p_value = mean(perm_means >= mean(baseline_values)),
    stringsAsFactors = FALSE
  )
  write.csv(
    current_randomization_df,
    file = file.path(output_dir, "gps_validation_current_randomization.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  cat("GPS validation outputs written to", output_dir, "\n")
}

main()
