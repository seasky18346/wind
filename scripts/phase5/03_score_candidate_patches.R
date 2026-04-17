source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml")
ensure_packages(packages)

options(scipen = 999)

score_component <- function(df, component_weights, suffix = "_norm") {
  vars <- names(component_weights)
  missing <- setdiff(paste0(vars, suffix), names(df))
  if (length(missing) > 0L) {
    stop("Missing normalized variables for scoring: ", paste(missing, collapse = ", "))
  }
  score <- rep(0, nrow(df))
  for (var_name in vars) {
    score <- score + component_weights[[var_name]] * df[[paste0(var_name, suffix)]]
  }
  score
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  features_path <- file.path(paths$phase5_tables, "candidate_patch_features.csv")
  if (!file.exists(features_path)) {
    stop("Feature table does not exist: ", features_path)
  }
  features <- read.csv(features_path, stringsAsFactors = FALSE, check.names = FALSE)
  assert_required_columns(
    features,
    c(
      "Patch_ID", "patch_row_id", "area_km2", "hsm_mean", "hsm_p95",
      "composite_current_mean", "delta_positive_mean", "delta_positive_share",
      "dist_to_composite_sparse_lcp_km"
    ),
    basename(features_path)
  )

  features$lcp_nearby_score <- pmax(
    0,
    1 - (as.numeric(features$dist_to_composite_sparse_lcp_km) / phase5_cfg$lcp_proximity_threshold_km)
  )

  score_vars <- c(
    "hsm_mean",
    "hsm_p95",
    "composite_current_mean",
    "lcp_nearby_score",
    "delta_positive_mean",
    "delta_positive_share"
  )

  for (var_name in score_vars) {
    clipped_name <- paste0(var_name, "_clipped")
    if (var_name %in% phase5_cfg$predictors_to_clip) {
      features[[clipped_name]] <- winsorize_vector(features[[var_name]], probs = phase5_cfg$clip_quantiles)
    } else {
      features[[clipped_name]] <- as.numeric(features[[var_name]])
    }
    features[[paste0(var_name, "_norm")]] <- normalize_minmax(features[[clipped_name]])
  }

  required_norm <- paste0(score_vars, "_norm")
  na_counts <- vapply(required_norm, function(col) sum(is.na(features[[col]])), numeric(1))
  if (any(na_counts > 0L)) {
    stop(
      "Main scoring predictors contain NA after normalization: ",
      paste(names(na_counts)[na_counts > 0L], collapse = ", ")
    )
  }

  features$habitat_score <- score_component(features, phase5_cfg$habitat_components)
  features$connectivity_score <- score_component(features, phase5_cfg$connectivity_components)
  features$disturbance_response_score <- score_component(features, phase5_cfg$disturbance_response_components)

  features$contrib_habitat <- phase5_cfg$score_scale * phase5_cfg$weights[["habitat"]] * features$habitat_score
  features$contrib_connectivity <- phase5_cfg$score_scale * phase5_cfg$weights[["connectivity"]] * features$connectivity_score
  features$contrib_disturbance_response <- phase5_cfg$score_scale * phase5_cfg$weights[["disturbance_response"]] * features$disturbance_response_score
  features$priority_score <- features$contrib_habitat + features$contrib_connectivity + features$contrib_disturbance_response

  order_idx <- with(
    features,
    order(-priority_score, -connectivity_score, -habitat_score, -area_km2, Patch_ID, na.last = TRUE)
  )
  features <- features[order_idx, , drop = FALSE]
  features$priority_rank <- seq_len(nrow(features))
  features$display_group <- build_display_group(
    features$priority_rank,
    phase5_cfg$display_top_n_primary,
    phase5_cfg$display_top_n_secondary
  )
  features$top20_flag <- features$priority_rank <= phase5_cfg$display_top_n_primary
  features$top50_flag <- features$priority_rank <= phase5_cfg$display_top_n_secondary

  scores <- features[, c(
    "Patch_ID",
    "patch_row_id",
    "area_km2",
    "habitat_score",
    "connectivity_score",
    "disturbance_response_score",
    "contrib_habitat",
    "contrib_connectivity",
    "contrib_disturbance_response",
    "priority_score",
    "priority_rank",
    "display_group",
    "top20_flag",
    "top50_flag"
  )]

  write.csv(scores, file.path(paths$phase5_tables, "candidate_patch_scores.csv"), row.names = FALSE, na = "")
  write.csv(features, file.path(paths$phase5_tables, "candidate_patch_score_provenance.csv"), row.names = FALSE, na = "")
  write.csv(scores[scores$top20_flag, , drop = FALSE], file.path(paths$phase5_tables, "candidate_patch_top20.csv"), row.names = FALSE, na = "")
  write.csv(scores[scores$top50_flag, , drop = FALSE], file.path(paths$phase5_tables, "candidate_patch_top50.csv"), row.names = FALSE, na = "")
  cat("Wrote phase5 scoring tables\n")
}

main()
