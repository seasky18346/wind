source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml", "sf", "terra")
ensure_packages(packages)
sf::sf_use_s2(FALSE)

options(scipen = 999)

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  registry <- read_phase4_registry(root_dir)
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  batch_summary <- read_successful_phase4_batch_summary(paths$phase4_cs)
  gdb_path <- file.path(paths$phase4_root, "gdb", "phase4_lcp.gdb")
  summary_dir <- file.path(paths$phase4_cs, "summary")
  delta_path <- file.path(summary_dir, "delta_cum_current_MAIN_N1.asc")
  p95_path <- file.path(summary_dir, paste0("pinchpoint_", phase5_cfg$composite_run, "_p95.asc"))
  p99_path <- file.path(summary_dir, paste0("pinchpoint_", phase5_cfg$composite_run, "_p99.asc"))
  composite_sparse_nodes_path <- file.path(
    paths$phase4_network,
    paste0("network_nodes_sparse_", phase5_cfg$composite_run, ".csv")
  )

  if (!(phase5_cfg$baseline_run %in% registry$run_ids)) {
    stop("phase5 baseline_run is not present in phase4 registry: ", phase5_cfg$baseline_run)
  }
  if (!(phase5_cfg$composite_run %in% registry$run_ids)) {
    stop("phase5 composite_run is not present in phase4 registry: ", phase5_cfg$composite_run)
  }

  checks <- list(
    data.frame(
      item = "candidate_pool",
      path = paths$candidate_pool,
      status = if (file.exists(paths$candidate_pool)) "ok" else "missing",
      details = "candidate_pool_strict.gpkg",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "hsm_raster",
      path = paths$hsm,
      status = if (file.exists(paths$hsm)) "ok" else "missing",
      details = "hsm.tif",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "baseline_curmap",
      path = resolve_run_curmap_path(batch_summary, phase5_cfg$baseline_run),
      status = "ok",
      details = phase5_cfg$baseline_run,
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "composite_curmap",
      path = resolve_run_curmap_path(batch_summary, phase5_cfg$composite_run),
      status = "ok",
      details = phase5_cfg$composite_run,
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "main_delta_curmap",
      path = delta_path,
      status = if (file.exists(delta_path)) "ok" else "missing",
      details = "MAIN_N1 delta current",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "composite_p95",
      path = p95_path,
      status = if (file.exists(p95_path)) "ok" else "missing",
      details = "Composite pinchpoint p95",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "composite_p99",
      path = p99_path,
      status = if (file.exists(p99_path)) "ok" else "missing",
      details = "Composite pinchpoint p99",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "phase4_lcp_gdb",
      path = gdb_path,
      status = if (dir.exists(gdb_path)) "ok" else "missing",
      details = "phase4_lcp.gdb",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "composite_sparse_nodes_csv",
      path = composite_sparse_nodes_path,
      status = if (file.exists(composite_sparse_nodes_path)) "ok" else "missing",
      details = "Sparse network nodes for composite run",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "boundary",
      path = paths$boundary,
      status = if (file.exists(paths$boundary)) "ok" else "missing",
      details = "Boundary for phase5 figures",
      stringsAsFactors = FALSE
    ),
    data.frame(
      item = "nodes_input",
      path = paths$nodes_input,
      status = if (file.exists(paths$nodes_input)) "ok" else "missing",
      details = "Migration node polygons",
      stringsAsFactors = FALSE
    )
  )

  checks[[length(checks) + 1L]] <- tryCatch({
    candidate_pool <- read_candidate_pool_layer(paths$candidate_pool)
    assert_required_columns(candidate_pool, c("Patch_ID"), "candidate_pool_strict.gpkg")
    data.frame(
      item = "candidate_pool_schema",
      path = paths$candidate_pool,
      status = "ok",
      details = paste0("rows=", nrow(candidate_pool), "; Patch_ID present"),
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      item = "candidate_pool_schema",
      path = paths$candidate_pool,
      status = "failed",
      details = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })

  checks[[length(checks) + 1L]] <- tryCatch({
    raster_list <- list(
      hsm = terra::rast(paths$hsm),
      baseline_curmap = read_run_current_raster(batch_summary, phase5_cfg$baseline_run),
      composite_curmap = read_run_current_raster(batch_summary, phase5_cfg$composite_run),
      delta_curmap = terra::rast(delta_path),
      composite_p95 = terra::rast(p95_path),
      composite_p99 = terra::rast(p99_path)
    )
    assert_raster_alignment(raster_list)
    data.frame(
      item = "raster_alignment",
      path = paste(names(raster_list), collapse = ";"),
      status = "ok",
      details = "CRS/extents/resolution aligned",
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      item = "raster_alignment",
      path = paste(c(paths$hsm, delta_path, p95_path, p99_path), collapse = ";"),
      status = "failed",
      details = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })

  checks[[length(checks) + 1L]] <- tryCatch({
    composite_paths <- read_run_paths_layer(gdb_path, phase5_cfg$composite_run)
    data.frame(
      item = "composite_paths_layer",
      path = paste0(gdb_path, "::paths_", phase5_cfg$composite_run),
      status = "ok",
      details = paste0("rows=", nrow(composite_paths)),
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      item = "composite_paths_layer",
      path = paste0(gdb_path, "::paths_", phase5_cfg$composite_run),
      status = "failed",
      details = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })

  robustness_runs <- unique(c(phase5_cfg$robustness_core_runs, phase5_cfg$robustness_supplemental_runs))
  robustness_missing <- setdiff(robustness_runs, batch_summary$run_id)
  checks[[length(checks) + 1L]] <- data.frame(
    item = "robustness_runs_available",
    path = file.path(paths$phase4_cs, "circuitscape_batch_summary.csv"),
    status = if (length(robustness_missing) == 0L) "ok" else "failed",
    details = if (length(robustness_missing) == 0L) {
      paste("All robustness runs available:", paste(robustness_runs, collapse = ", "))
    } else {
      paste("Missing successful runs:", paste(robustness_missing, collapse = ", "))
    },
    stringsAsFactors = FALSE
  )

  check_df <- do.call(rbind, checks)
  output_path <- file.path(paths$phase5_tables, "phase5_input_check.csv")
  write.csv(check_df, output_path, row.names = FALSE, na = "")
  cat("Wrote phase5 input check:", output_path, "\n")

  failed_items <- check_df$item[check_df$status != "ok"]
  if (length(failed_items) > 0L) {
    stop("Phase5 input checks failed for: ", paste(failed_items, collapse = ", "))
  }
}

main()
