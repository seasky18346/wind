source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("yaml")
ensure_packages(packages)

options(scipen = 999)

read_single_row_csv <- function(path, label) {
  if (!file.exists(path)) {
    return(NULL)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0L) {
    warning(label, " is empty: ", path, call. = FALSE)
    return(NULL)
  }
  df[1, , drop = FALSE]
}

read_any_csv <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

compute_lcp_delta_pct <- function(baseline_edges_path, target_edges_path) {
  baseline_edges <- read_any_csv(baseline_edges_path)
  target_edges <- read_any_csv(target_edges_path)
  if (is.null(baseline_edges) || is.null(target_edges)) {
    return(NA_real_)
  }
  merged <- merge(
    baseline_edges[c("pair_id", "lcp_cost")],
    target_edges[c("pair_id", "lcp_cost")],
    by = "pair_id",
    suffixes = c("_baseline", "_target"),
    all = FALSE
  )
  if (nrow(merged) == 0L) {
    return(NA_real_)
  }
  mean(((merged$lcp_cost_target - merged$lcp_cost_baseline) / merged$lcp_cost_baseline) * 100)
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  registry <- read_phase4_registry(root_dir)

  phase4_root <- resolve_path(root_dir, paths_cfg$outputs$phase4_root)
  phase4_cs <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
  phase4_lcp <- resolve_path(root_dir, paths_cfg$outputs$phase4_lcp)
  phase4_network <- resolve_path(root_dir, paths_cfg$outputs$phase4_network)
  summary_dir <- file.path(phase4_cs, "summary")
  tables_dir <- file.path(phase4_root, "tables")
  ensure_directories(tables_dir)

  current_rows <- list()
  sparse_rows <- list()
  for (run_id in registry$run_ids) {
    tier <- registry$runs[[run_id]]$tier
    current_path <- file.path(summary_dir, paste0("current_summary_", run_id, ".csv"))
    current_df <- read_single_row_csv(current_path, paste0("current summary for ", run_id))
    if (!is.null(current_df)) {
      current_rows[[run_id]] <- data.frame(
        run_id = run_id,
        tier = tier,
        cum_current_mean = current_df$mean_valid[[1]],
        cum_current_median = current_df$median_valid[[1]],
        cum_current_p95 = current_df$p95_positive[[1]],
        cum_current_p99 = current_df$p99_positive[[1]],
        active_cell_count = current_df$n_cells_positive[[1]],
        stringsAsFactors = FALSE
      )
    }

    sparse_nodes_path <- file.path(phase4_network, paste0("network_nodes_sparse_", run_id, ".csv"))
    sparse_nodes_df <- read_any_csv(sparse_nodes_path)
    if (!is.null(sparse_nodes_df) && nrow(sparse_nodes_df) > 0L) {
      sparse_rows[[run_id]] <- data.frame(
        run_id = run_id,
        tier = tier,
        node_id = sparse_nodes_df$node_id,
        node_key = sparse_nodes_df$node_key,
        south_rank = sparse_nodes_df$south_rank,
        degree_in = sparse_nodes_df$indegree,
        degree_out = sparse_nodes_df$outdegree,
        betweenness = sparse_nodes_df$betweenness,
        closeness = sparse_nodes_df$closeness_out,
        sparse_filter_warning = sparse_nodes_df$sparse_filter_warning,
        stringsAsFactors = FALSE
      )
    }
  }

  comparison_rows <- list()
  for (comparison_id in registry$comparison_ids) {
    cmp <- registry$comparisons[[comparison_id]]
    comparison_path <- file.path(summary_dir, paste0("comparison_summary_", comparison_id, ".csv"))
    comparison_df <- read_single_row_csv(comparison_path, paste0("comparison summary for ", comparison_id))
    if (is.null(comparison_df)) {
      next
    }

    lcp_cost_delta_pct <- compute_lcp_delta_pct(
      baseline_edges_path = file.path(phase4_lcp, paste0("edges_lcp_", cmp$baseline, ".csv")),
      target_edges_path = file.path(phase4_lcp, paste0("edges_lcp_", cmp$target, ".csv"))
    )

    comparison_rows[[comparison_id]] <- data.frame(
      comparison_id = comparison_id,
      tier = cmp$tier,
      baseline_run = cmp$baseline,
      target_run = cmp$target,
      lcp_cost_delta_pct = lcp_cost_delta_pct,
      current_delta_mean = comparison_df$current_delta_mean[[1]],
      current_delta_pct = comparison_df$current_delta_pct[[1]],
      pinchpoint_p95_area_delta_pct = comparison_df$pinchpoint_p95_area_delta_pct[[1]],
      pinchpoint_p99_area_delta_pct = comparison_df$pinchpoint_p99_area_delta_pct[[1]],
      stringsAsFactors = FALSE
    )
  }

  current_out <- if (length(current_rows) > 0L) do.call(rbind, current_rows) else data.frame()
  comparison_out <- if (length(comparison_rows) > 0L) do.call(rbind, comparison_rows) else data.frame()
  sparse_out <- if (length(sparse_rows) > 0L) do.call(rbind, sparse_rows) else data.frame()

  write.csv(
    current_out,
    file = file.path(tables_dir, "multi_scenario_current_summary.csv"),
    row.names = FALSE,
    quote = TRUE
  )
  write.csv(
    comparison_out,
    file = file.path(tables_dir, "multi_scenario_comparison_summary.csv"),
    row.names = FALSE,
    quote = TRUE
  )
  write.csv(
    sparse_out,
    file = file.path(tables_dir, "multi_scenario_sparse_network.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  sparse_baseline <- sparse_out[sparse_out$run_id == "N1_CONTROL", , drop = FALSE]
  sparse_target <- sparse_out[sparse_out$run_id == "C1_N1_W1_PLMED", , drop = FALSE]
  if (nrow(sparse_baseline) > 0L && nrow(sparse_target) > 0L) {
    merged_sparse <- merge(
      sparse_baseline,
      sparse_target,
      by = "node_id",
      suffixes = c("_baseline", "_target"),
      all = FALSE
    )
    delta_sparse <- data.frame(
      node_id = merged_sparse$node_id,
      node_key = merged_sparse$node_key_baseline,
      south_rank = merged_sparse$south_rank_baseline,
      delta_betweenness = merged_sparse$betweenness_target - merged_sparse$betweenness_baseline,
      delta_closeness = merged_sparse$closeness_target - merged_sparse$closeness_baseline,
      delta_degree_in = merged_sparse$degree_in_target - merged_sparse$degree_in_baseline,
      delta_degree_out = merged_sparse$degree_out_target - merged_sparse$degree_out_baseline,
      stringsAsFactors = FALSE
    )
  } else {
    delta_sparse <- data.frame()
  }
  write.csv(
    delta_sparse,
    file = file.path(tables_dir, "sparse_network_delta_N1.csv"),
    row.names = FALSE,
    quote = TRUE
  )

  cat("Multi-scenario tables written to", tables_dir, "\n")
}

main()
