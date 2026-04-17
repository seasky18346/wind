source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("yaml", "terra")
ensure_packages(packages)

options(scipen = 999)

PINCHPOINT_LEVELS <- c(0.95, 0.99)

parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list(run_id = NULL, comparison_id = NULL, help = FALSE)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("-h", "--help")) {
      out$help <- TRUE
      i <- i + 1L
      next
    }
    if (arg == "--run-id") {
      if (i == length(args)) {
        stop("--run-id requires a value.")
      }
      out$run_id <- args[[i + 1L]]
      i <- i + 2L
      next
    }
    if (arg == "--comparison-id") {
      if (i == length(args)) {
        stop("--comparison-id requires a value.")
      }
      out$comparison_id <- args[[i + 1L]]
      i <- i + 2L
      next
    }
    stop("Unknown argument: ", arg)
  }
  out
}

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "Rscript scripts/phase4/05_summarize_delta_and_pinchpoints.R [--run-id RUN_ID] [--comparison-id COMPARISON_ID]",
      sep = "\n"
    ),
    "\n"
  )
}

assert_required_columns <- function(df, required, label) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

read_batch_summary <- function(path) {
  if (!file.exists(path)) {
    stop("Circuitscape batch summary does not exist. Run 04_run_circuitscape_batch.R first: ", path)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("run_id", "cum_curmap_path", "status")
  assert_required_columns(df, required, "circuitscape_batch_summary.csv")
  df$run_id <- trimws(as.character(df$run_id))
  df$status <- trimws(as.character(df$status))
  df$cum_curmap_path <- trimws(as.character(df$cum_curmap_path))
  df
}

read_cum_curmap <- function(path, run_id) {
  if (!file.exists(path)) {
    stop(run_id, ": cumulative current map does not exist: ", path)
  }
  terra::rast(path)
}

assert_exact_raster_alignment <- function(r1, r2, run_id_1, run_id_2) {
  ext1 <- as.vector(terra::ext(r1))
  ext2 <- as.vector(terra::ext(r2))
  res1 <- terra::res(r1)
  res2 <- terra::res(r2)
  dims1 <- c(terra::nrow(r1), terra::ncol(r1))
  dims2 <- c(terra::nrow(r2), terra::ncol(r2))
  crs1 <- terra::crs(r1)
  crs2 <- terra::crs(r2)

  if (!identical(ext1, ext2)) {
    stop("Raster extents differ between ", run_id_1, " and ", run_id_2, ".")
  }
  if (!identical(res1, res2)) {
    stop("Raster resolutions differ between ", run_id_1, " and ", run_id_2, ".")
  }
  if (!identical(dims1, dims2)) {
    stop("Raster dimensions differ between ", run_id_1, " and ", run_id_2, ".")
  }
  if (!identical(crs1, crs2)) {
    stop("Raster CRS differs between ", run_id_1, " and ", run_id_2, ".")
  }
}

extract_valid_values <- function(r, run_id) {
  values <- terra::values(r, mat = FALSE)
  if (length(values) == 0L) {
    stop(run_id, ": raster contains no cells.")
  }
  values <- as.numeric(values)
  valid_values <- values[!is.na(values)]
  if (length(valid_values) == 0L) {
    stop(run_id, ": raster contains no valid cells.")
  }
  valid_values
}

summarize_current_map <- function(r, run_id) {
  values <- terra::values(r, mat = FALSE)
  values <- as.numeric(values)
  valid_values <- values[!is.na(values)]
  positive_values <- valid_values[valid_values > 0]

  if (length(valid_values) == 0L) {
    stop(run_id, ": raster contains no valid cells.")
  }
  if (length(positive_values) == 0L) {
    stop(run_id, ": raster contains zero positive-current cells; percentile summaries are undefined.")
  }

  data.frame(
    run_id = run_id,
    n_cells_total = length(values),
    n_cells_valid = length(valid_values),
    n_cells_zero = sum(valid_values == 0),
    n_cells_positive = length(positive_values),
    min_valid = min(valid_values),
    max_valid = max(valid_values),
    mean_valid = mean(valid_values),
    median_valid = stats::median(valid_values),
    p90_positive = as.numeric(stats::quantile(positive_values, probs = 0.90, names = FALSE, type = 7)),
    p95_positive = as.numeric(stats::quantile(positive_values, probs = 0.95, names = FALSE, type = 7)),
    p99_positive = as.numeric(stats::quantile(positive_values, probs = 0.99, names = FALSE, type = 7)),
    stringsAsFactors = FALSE
  )
}

build_shared_valid_mask <- function(r1, r2) {
  (!is.na(r1)) & (!is.na(r2))
}

build_delta_raster <- function(r_baseline, r_target) {
  shared_valid <- build_shared_valid_mask(r_baseline, r_target)
  terra::ifel(shared_valid, r_target - r_baseline, NA)
}

build_binary_pinchpoint_raster <- function(r, threshold) {
  valid_mask <- !is.na(r)
  terra::ifel(valid_mask & r >= threshold, 1, terra::ifel(valid_mask, 0, NA))
}

count_binary_cells <- function(r) {
  values <- terra::values(r, mat = FALSE)
  sum(as.numeric(values) == 1, na.rm = TRUE)
}

read_existing_csv <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

merge_rows_by_id <- function(existing_df, new_df, id_col, order_values) {
  if (!is.null(existing_df) && !is.null(new_df)) {
    all_cols <- union(names(existing_df), names(new_df))
    missing_existing <- setdiff(all_cols, names(existing_df))
    missing_new <- setdiff(all_cols, names(new_df))
    for (col_name in missing_existing) {
      existing_df[[col_name]] <- NA
    }
    for (col_name in missing_new) {
      new_df[[col_name]] <- NA
    }
    existing_df <- existing_df[, all_cols, drop = FALSE]
    new_df <- new_df[, all_cols, drop = FALSE]
  }

  if (is.null(existing_df) || nrow(existing_df) == 0L) {
    combined <- new_df
  } else if (is.null(new_df) || nrow(new_df) == 0L) {
    combined <- existing_df
  } else {
    existing_df <- existing_df[!(existing_df[[id_col]] %in% new_df[[id_col]]), , drop = FALSE]
    combined <- rbind(existing_df, new_df)
  }

  combined <- combined[!duplicated(combined[[id_col]]), , drop = FALSE]
  other_ids <- setdiff(combined[[id_col]], order_values)
  combined[[id_col]] <- factor(combined[[id_col]], levels = c(order_values, other_ids))
  combined <- combined[order(combined[[id_col]]), , drop = FALSE]
  combined[[id_col]] <- as.character(combined[[id_col]])
  rownames(combined) <- NULL
  combined
}

write_csv_table <- function(path, df) {
  write.csv(df, file = path, row.names = FALSE, quote = TRUE)
}

main <- function() {
  cli <- parse_cli_args()
  if (isTRUE(cli$help)) {
    print_usage()
    return(invisible(NULL))
  }

  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  registry <- read_phase4_registry(root_dir)
  phase4_cs <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
  summary_dir <- file.path(phase4_cs, "summary")
  ensure_directories(summary_dir)

  batch_summary_path <- file.path(phase4_cs, "circuitscape_batch_summary.csv")
  batch_summary <- read_batch_summary(batch_summary_path)
  batch_summary <- batch_summary[batch_summary$run_id %in% registry$run_ids, , drop = FALSE]
  successful_batch <- batch_summary[batch_summary$status == "success", , drop = FALSE]
  success_run_ids <- registry$run_ids[registry$run_ids %in% successful_batch$run_id]

  explicit_run_request <- !is.null(cli$run_id)
  if (isTRUE(explicit_run_request)) {
    requested_run_id <- normalize_phase4_run_ids(cli$run_id, registry, require_available = TRUE)
    if (!(requested_run_id %in% success_run_ids)) {
      stop("Requested --run-id does not have a successful Circuitscape output: ", requested_run_id)
    }
    selected_run_ids <- requested_run_id
  } else {
    selected_run_ids <- success_run_ids
  }

  if (length(selected_run_ids) == 0L) {
    cat("No successful Circuitscape runs available for summarization.\n")
    return(invisible(NULL))
  }

  if (!is.null(cli$comparison_id)) {
    comparison_ids <- normalize_phase4_comparison_ids(cli$comparison_id, registry, eligible_run_ids = success_run_ids)
  } else {
    comparison_ids <- registry$comparison_ids[vapply(
      registry$comparisons,
      function(x) {
        all(c(x$baseline, x$target) %in% success_run_ids) &&
          all(c(x$baseline, x$target) %in% selected_run_ids)
      },
      logical(1)
    )]
  }

  comparison_run_ids <- unique(unlist(lapply(comparison_ids, function(id) {
    cmp <- registry$comparisons[[id]]
    c(cmp$baseline, cmp$target)
  })))
  run_ids_to_load <- registry$run_ids[registry$run_ids %in% unique(c(selected_run_ids, comparison_run_ids))]

  rasters <- setNames(vector("list", length(run_ids_to_load)), run_ids_to_load)
  summary_rows <- vector("list", length(run_ids_to_load))
  threshold_rows <- vector("list", length(run_ids_to_load))
  pinchpoint_counts <- vector("list", length(run_ids_to_load))
  names(pinchpoint_counts) <- run_ids_to_load

  for (idx in seq_along(run_ids_to_load)) {
    run_id <- run_ids_to_load[[idx]]
    raster_path <- successful_batch$cum_curmap_path[successful_batch$run_id == run_id][[1]]
    r <- read_cum_curmap(raster_path, run_id)
    rasters[[run_id]] <- r

    summary_df <- summarize_current_map(r, run_id)
    summary_rows[[idx]] <- summary_df
    summary_path <- file.path(summary_dir, paste0("current_summary_", run_id, ".csv"))
    write_csv_table(summary_path, summary_df)

    positive_values <- extract_valid_values(r, run_id)
    positive_values <- positive_values[positive_values > 0]
    threshold_row <- data.frame(
      run_id = run_id,
      p95_threshold = as.numeric(stats::quantile(positive_values, probs = 0.95, names = FALSE, type = 7)),
      p99_threshold = as.numeric(stats::quantile(positive_values, probs = 0.99, names = FALSE, type = 7)),
      n_positive_cells = length(positive_values),
      stringsAsFactors = FALSE
    )

    thresholds <- c(
      p95 = threshold_row$p95_threshold[[1]],
      p99 = threshold_row$p99_threshold[[1]]
    )
    counts <- list()
    for (level_name in names(thresholds)) {
      binary_raster <- build_binary_pinchpoint_raster(r, thresholds[[level_name]])
      binary_path <- file.path(summary_dir, paste0("pinchpoint_", run_id, "_", level_name, ".asc"))
      write_ascii_raster(binary_raster, binary_path)
      counts[[level_name]] <- count_binary_cells(binary_raster)
    }

    threshold_row$p95_cell_count <- counts$p95
    threshold_row$p99_cell_count <- counts$p99
    threshold_rows[[idx]] <- threshold_row
    pinchpoint_counts[[run_id]] <- counts
  }

  current_summaries_path <- file.path(summary_dir, "current_summaries_combined.csv")
  current_summaries_combined <- merge_rows_by_id(
    read_existing_csv(current_summaries_path),
    do.call(rbind, summary_rows),
    "run_id",
    registry$run_ids
  )
  write_csv_table(current_summaries_path, current_summaries_combined)

  threshold_path <- file.path(summary_dir, "pinchpoint_thresholds.csv")
  threshold_df <- merge_rows_by_id(
    read_existing_csv(threshold_path),
    do.call(rbind, threshold_rows),
    "run_id",
    registry$run_ids
  )
  write_csv_table(threshold_path, threshold_df)

  if (length(comparison_ids) > 0L) {
    for (comparison_id in comparison_ids) {
      cmp <- registry$comparisons[[comparison_id]]
      baseline_run <- cmp$baseline
      target_run <- cmp$target
      assert_exact_raster_alignment(
        rasters[[baseline_run]],
        rasters[[target_run]],
        baseline_run,
        target_run
      )

      delta_raster <- build_delta_raster(
        r_baseline = rasters[[baseline_run]],
        r_target = rasters[[target_run]]
      )
      delta_path <- file.path(summary_dir, paste0("delta_cum_current_", comparison_id, ".asc"))
      write_ascii_raster(delta_raster, delta_path)

      delta_values <- extract_valid_values(delta_raster, comparison_id)
      baseline_summary <- current_summaries_combined[current_summaries_combined$run_id == baseline_run, , drop = FALSE][1, , drop = FALSE]
      target_summary <- current_summaries_combined[current_summaries_combined$run_id == target_run, , drop = FALSE][1, , drop = FALSE]
      baseline_p95 <- pinchpoint_counts[[baseline_run]]$p95
      target_p95 <- pinchpoint_counts[[target_run]]$p95
      baseline_p99 <- pinchpoint_counts[[baseline_run]]$p99
      target_p99 <- pinchpoint_counts[[target_run]]$p99

      comparison_summary <- data.frame(
        comparison_id = comparison_id,
        tier = cmp$tier,
        baseline_run = baseline_run,
        target_run = target_run,
        shared_valid_cell_count = length(delta_values),
        baseline_mean_valid = baseline_summary$mean_valid[[1]],
        target_mean_valid = target_summary$mean_valid[[1]],
        current_delta_mean = mean(delta_values),
        current_delta_pct = if (isTRUE(all.equal(baseline_summary$mean_valid[[1]], 0))) {
          NA_real_
        } else {
          ((target_summary$mean_valid[[1]] - baseline_summary$mean_valid[[1]]) / abs(baseline_summary$mean_valid[[1]])) * 100
        },
        baseline_p95_cells = baseline_p95,
        target_p95_cells = target_p95,
        pinchpoint_p95_area_delta_pct = if (baseline_p95 == 0) NA_real_ else ((target_p95 - baseline_p95) / baseline_p95) * 100,
        baseline_p99_cells = baseline_p99,
        target_p99_cells = target_p99,
        pinchpoint_p99_area_delta_pct = if (baseline_p99 == 0) NA_real_ else ((target_p99 - baseline_p99) / baseline_p99) * 100,
        stringsAsFactors = FALSE
      )
      comparison_path <- file.path(summary_dir, paste0("comparison_summary_", comparison_id, ".csv"))
      write_csv_table(comparison_path, comparison_summary)
    }
  }

  cat("Current summaries, pinchpoint rasters, and comparison deltas written to", summary_dir, "\n")
}

main()
