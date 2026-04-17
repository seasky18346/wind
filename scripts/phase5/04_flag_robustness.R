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
  sort_candidate_patches(sf::st_read(gpkg_path, layer = layer_name, quiet = TRUE))
}

safe_row_mean <- function(df, cols) {
  if (length(cols) == 0L) {
    return(rep(NA_real_, nrow(df)))
  }
  out <- rowMeans(df[, cols, drop = FALSE], na.rm = TRUE)
  out[is.nan(out)] <- NA_real_
  out
}

safe_row_sum <- function(df, cols) {
  if (length(cols) == 0L) {
    return(rep(NA_real_, nrow(df)))
  }
  rowSums(df[, cols, drop = FALSE], na.rm = TRUE)
}

extract_patch_mean <- function(r, patches_sf) {
  patches_sf <- sort_candidate_patches(patches_sf)
  extracted <- terra::extract(r, terra::vect(patches_sf), fun = mean, na.rm = TRUE)
  value_col <- setdiff(names(extracted), "ID")
  if (length(value_col) != 1L) {
    stop("Expected a single mean value column from terra::extract.")
  }
  out <- rep(NA_real_, nrow(patches_sf))
  out[extracted$ID] <- as.numeric(extracted[[value_col]])
  out
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  patches <- read_phase5_prepared_patches(file.path(paths$phase5_vectors, "candidate_patches_prepared.gpkg"))
  batch_summary <- read_successful_phase4_batch_summary(paths$phase4_cs)
  cache_dir <- file.path(paths$phase5_root, "cache")
  run_ids <- unique(c(phase5_cfg$robustness_core_runs, phase5_cfg$robustness_supplemental_runs))
  missing_runs <- setdiff(run_ids, batch_summary$run_id)
  if (length(missing_runs) > 0L) {
    stop("Configured robustness runs are missing from successful phase4 batch summary: ", paste(missing_runs, collapse = ", "))
  }

  robustness_df <- data.frame(
    Patch_ID = patches[["Patch_ID"]],
    patch_row_id = patches[["patch_row_id"]],
    stringsAsFactors = FALSE
  )

  for (run_id in run_ids) {
    current_raster <- cache_phase5_raster(resolve_run_curmap_path(batch_summary, run_id), cache_dir)
    current_mean <- extract_patch_mean(current_raster, patches)
    rank_pct <- rank_pct_from_top(current_mean)
    robustness_df[[paste0("current_mean__", run_id)]] <- current_mean
    robustness_df[[paste0("rank_pct__", run_id)]] <- rank_pct
    robustness_df[[paste0("top_quartile_hit__", run_id)]] <- rank_pct <= phase5_cfg$robustness_top_quartile_threshold
    robustness_df[[paste0("top_decile_hit__", run_id)]] <- rank_pct <= phase5_cfg$robustness_top_decile_threshold
  }

  core_rank_cols <- paste0("rank_pct__", phase5_cfg$robustness_core_runs)
  supp_rank_cols <- paste0("rank_pct__", phase5_cfg$robustness_supplemental_runs)
  core_q_cols <- paste0("top_quartile_hit__", phase5_cfg$robustness_core_runs)
  supp_q_cols <- paste0("top_quartile_hit__", phase5_cfg$robustness_supplemental_runs)
  core_d_cols <- paste0("top_decile_hit__", phase5_cfg$robustness_core_runs)
  supp_d_cols <- paste0("top_decile_hit__", phase5_cfg$robustness_supplemental_runs)

  robustness_df$core_mean_rank_pct <- safe_row_mean(robustness_df, core_rank_cols)
  robustness_df$supp_mean_rank_pct <- safe_row_mean(robustness_df, supp_rank_cols)
  robustness_df$all_mean_rank_pct <- safe_row_mean(robustness_df, c(core_rank_cols, supp_rank_cols))
  robustness_df$core_top_quartile_hits <- safe_row_sum(robustness_df, core_q_cols)
  robustness_df$supp_top_quartile_hits <- safe_row_sum(robustness_df, supp_q_cols)
  robustness_df$core_top_decile_hits <- safe_row_sum(robustness_df, core_d_cols)
  robustness_df$supp_top_decile_hits <- safe_row_sum(robustness_df, supp_d_cols)
  robustness_df$core_stable_flag <- robustness_df$core_top_quartile_hits >= 3
  robustness_df$supp_stable_flag <- robustness_df$supp_top_quartile_hits >= 2
  robustness_df$overall_robust_flag <- robustness_df$core_stable_flag | robustness_df$supp_stable_flag

  output_path <- file.path(paths$phase5_tables, "candidate_patch_robustness.csv")
  write.csv(robustness_df, output_path, row.names = FALSE, na = "")
  cat("Wrote:", output_path, "\n")
}

main()
