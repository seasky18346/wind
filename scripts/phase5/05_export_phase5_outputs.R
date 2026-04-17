source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml", "sf")
ensure_packages(packages)
sf::sf_use_s2(FALSE)

options(scipen = 999)

read_phase5_prepared_patches <- function(gpkg_path) {
  if (!file.exists(gpkg_path)) {
    stop("Prepared candidate patch geopackage does not exist: ", gpkg_path)
  }
  layer_name <- sf::st_layers(gpkg_path)$name[[1]]
  sf::st_read(gpkg_path, layer = layer_name, quiet = TRUE)
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  patches <- read_phase5_prepared_patches(file.path(paths$phase5_vectors, "candidate_patches_prepared.gpkg"))
  scores <- read.csv(file.path(paths$phase5_tables, "candidate_patch_scores.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  robustness <- read.csv(file.path(paths$phase5_tables, "candidate_patch_robustness.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  features <- read.csv(file.path(paths$phase5_tables, "candidate_patch_features.csv"), stringsAsFactors = FALSE, check.names = FALSE)

  feature_export <- features[, setdiff(names(features), c("area_km2", "centroid_x", "centroid_y")), drop = FALSE]
  score_export <- scores[, setdiff(names(scores), c("area_km2")), drop = FALSE]

  merged <- merge(feature_export, score_export, by = c("Patch_ID", "patch_row_id"), all.x = TRUE, sort = FALSE)
  merged <- merge(merged, robustness, by = c("Patch_ID", "patch_row_id"), all.x = TRUE, sort = FALSE)
  merged <- merged[match(patches[["patch_row_id"]], merged$patch_row_id), , drop = FALSE]

  export_sf <- patches
  export_sf <- merge(export_sf, merged, by = c("Patch_ID", "patch_row_id"), all.x = TRUE, sort = FALSE)
  export_sf <- export_sf[match(patches[["patch_row_id"]], export_sf$patch_row_id), , drop = FALSE]

  gpkg_path <- file.path(paths$phase5_vectors, "candidate_pool_scored.gpkg")
  write_single_layer_gpkg(export_sf, gpkg_path, "candidate_pool_scored")

  score_robust <- merge(
    scores[, c("Patch_ID", "top20_flag", "top50_flag", "priority_score")],
    robustness[, c("Patch_ID", "overall_robust_flag")],
    by = "Patch_ID",
    all = FALSE
  )

  summary_df <- data.frame(
    total_patches = nrow(scores),
    top20_count = sum(scores$top20_flag %in% TRUE, na.rm = TRUE),
    top50_count = sum(scores$top50_flag %in% TRUE, na.rm = TRUE),
    robust_count = sum(robustness$overall_robust_flag %in% TRUE, na.rm = TRUE),
    robust_top20_count = sum(score_robust$top20_flag & score_robust$overall_robust_flag, na.rm = TRUE),
    robust_top50_count = sum(score_robust$top50_flag & score_robust$overall_robust_flag, na.rm = TRUE),
    priority_score_mean = mean(scores$priority_score, na.rm = TRUE),
    priority_score_median = median(scores$priority_score, na.rm = TRUE),
    priority_score_p90 = as.numeric(stats::quantile(scores$priority_score, probs = 0.90, na.rm = TRUE, names = FALSE)),
    priority_score_p95 = as.numeric(stats::quantile(scores$priority_score, probs = 0.95, na.rm = TRUE, names = FALSE)),
    score_scale = phase5_cfg$score_scale,
    stringsAsFactors = FALSE
  )

  summary_path <- file.path(paths$phase5_tables, "candidate_priority_summary.csv")
  write.csv(summary_df, summary_path, row.names = FALSE, na = "")
  cat("Wrote:", gpkg_path, "\n")
  cat("Wrote:", summary_path, "\n")
}

main()
