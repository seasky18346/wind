source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml")
ensure_packages(packages)

options(scipen = 999)

pairwise_correlations <- function(df, columns, method = "spearman") {
  out <- list()
  idx <- 1L
  for (i in seq_along(columns)) {
    if (i == length(columns)) {
      next
    }
    for (j in (i + 1L):length(columns)) {
      x <- df[[columns[[i]]]]
      y <- df[[columns[[j]]]]
      keep <- !(is.na(x) | is.na(y))
      rho <- if (sum(keep) >= 3L) suppressWarnings(stats::cor(x[keep], y[keep], method = method)) else NA_real_
      out[[idx]] <- data.frame(
        variable_x = columns[[i]],
        variable_y = columns[[j]],
        method = method,
        n_complete = sum(keep),
        rho = as.numeric(rho),
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  do.call(rbind, out)
}

make_distribution_summary <- function(df, columns) {
  rows <- lapply(columns, function(col) {
    vals <- as.numeric(df[[col]])
    data.frame(
      metric = col,
      n = sum(!is.na(vals)),
      min = min(vals, na.rm = TRUE),
      p25 = as.numeric(stats::quantile(vals, probs = 0.25, na.rm = TRUE, names = FALSE)),
      median = median(vals, na.rm = TRUE),
      mean = mean(vals, na.rm = TRUE),
      p75 = as.numeric(stats::quantile(vals, probs = 0.75, na.rm = TRUE, names = FALSE)),
      p90 = as.numeric(stats::quantile(vals, probs = 0.90, na.rm = TRUE, names = FALSE)),
      max = max(vals, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  scores <- read.csv(file.path(paths$phase5_tables, "candidate_patch_scores.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  provenance <- read.csv(file.path(paths$phase5_tables, "candidate_patch_score_provenance.csv"), stringsAsFactors = FALSE, check.names = FALSE)

  schema_df <- data.frame(
    variable_name = c(
      "hsm_mean", "hsm_p95", "hsm_max",
      "baseline_current_mean", "composite_current_mean", "delta_current_mean",
      "delta_positive_mean", "delta_positive_share",
      "dist_to_composite_sparse_lcp_km", "lcp_nearby_score",
      "dist_to_nearest_node_km", "composite_p95_overlap", "composite_p99_overlap",
      "area_km2"
    ),
    ecological_role = c(
      "Mean habitat suitability within patch",
      "Upper-tail habitat suitability within patch",
      "Maximum habitat suitability within patch",
      "Baseline modeled current intensity",
      "Composite modeled current intensity",
      "Mean delta current over all valid cells",
      "Mean positive delta current contribution",
      "Share of cells with positive delta current",
      "Raw distance to composite sparse LCP",
      "Linear-truncated proximity proxy derived from LCP distance",
      "Context distance to nearest migration node",
      "Share of patch cells inside composite p95 pinchpoint",
      "Share of patch cells inside composite p99 pinchpoint",
      "Patch area context field"
    ),
    used_in_main_score = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    direction = c(
      "higher_better", "higher_better", "higher_better", "higher_better",
      "higher_better", "diagnostic_only", "higher_better", "higher_better",
      "lower_better_before_transform", "higher_better", "diagnostic_only",
      "diagnostic_only", "diagnostic_only", "tie_break_only"
    ),
    transform = c(
      "minmax_normalize",
      "minmax_normalize",
      "none",
      "none",
      "winsorize_1_99_then_minmax",
      "none",
      "winsorize_1_99_then_minmax",
      "minmax_normalize",
      paste0("linear_truncate_at_", phase5_cfg$lcp_proximity_threshold_km, "km"),
      "minmax_normalize",
      "none",
      "none",
      "none",
      "none"
    ),
    clipped = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
    normalized = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )

  predictor_cols <- c(
    "hsm_mean_norm",
    "hsm_p95_norm",
    "composite_current_mean_norm",
    "lcp_nearby_score_norm",
    "delta_positive_mean_norm",
    "delta_positive_share_norm"
  )
  correlation_df <- pairwise_correlations(provenance, columns = predictor_cols, method = phase5_cfg$diagnostic_correlation_method)
  high_corr_df <- correlation_df[!is.na(correlation_df$rho) & abs(correlation_df$rho) >= phase5_cfg$diagnostic_high_corr_threshold, , drop = FALSE]
  distribution_df <- make_distribution_summary(
    scores,
    columns = c(
      "priority_score",
      "habitat_score",
      "connectivity_score",
      "disturbance_response_score",
      "contrib_habitat",
      "contrib_connectivity",
      "contrib_disturbance_response"
    )
  )

  write.csv(schema_df, file.path(paths$phase5_tables, "phase5_scoring_schema.csv"), row.names = FALSE, na = "")
  write.csv(correlation_df, file.path(paths$phase5_tables, "phase5_predictor_correlation.csv"), row.names = FALSE, na = "")
  write.csv(high_corr_df, file.path(paths$phase5_tables, "phase5_high_correlation_flags.csv"), row.names = FALSE, na = "")
  write.csv(distribution_df, file.path(paths$phase5_tables, "phase5_score_distribution_summary.csv"), row.names = FALSE, na = "")
  cat("Wrote phase5 diagnostics tables\n")
}

main()
