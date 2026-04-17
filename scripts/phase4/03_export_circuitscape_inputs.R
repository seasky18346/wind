source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("sf", "yaml")
ensure_packages(packages)

options(scipen = 999)

DEFAULT_SOLVER <- "cg+amg"
REQUIRED_NODE_FIELDS <- c("node_key", "node_id", "south_rank", "centroid_x", "centroid_y")
REQUIRED_EDGE_FIELDS <- c(
  "run_id", "pair_id", "from_node", "to_node",
  "from_key", "to_key", "lat_gap_deg", "lcp_cost", "path_length_m"
)

parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list(run_id = NULL, help = FALSE)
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
    stop("Unknown argument: ", arg)
  }
  out
}

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "Rscript scripts/phase4/03_export_circuitscape_inputs.R [--run-id RUN_ID]",
      sep = "\n"
    ),
    "\n"
  )
}

normalize_run_ids <- function(run_id = NULL, registry) {
  normalize_phase4_run_ids(run_id, registry, require_available = TRUE)
}

assert_required_columns <- function(df, required, label) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

assert_no_missing <- function(x, field_name, label) {
  if (any(is.na(x))) {
    stop(label, " has missing values in field: ", field_name)
  }
}

normalize_numeric_column <- function(x, field_name, label, integer_only = FALSE) {
  out <- suppressWarnings(as.numeric(x))
  assert_no_missing(out, field_name, label)
  if (integer_only && any(abs(out - round(out)) > .Machine$double.eps^0.5)) {
    stop(label, " field ", field_name, " must contain integer-like values only.")
  }
  if (integer_only) {
    out <- as.integer(round(out))
  }
  out
}

read_nodes_lcp_points <- function(gdb_path) {
  layers <- sf::st_layers(gdb_path)$name
  if (!("nodes_lcp_points" %in% layers)) {
    stop("nodes_lcp_points layer was not found in ", gdb_path)
  }

  nodes_sf <- sf::st_read(gdb_path, layer = "nodes_lcp_points", quiet = TRUE)
  geom_type <- unique(as.character(sf::st_geometry_type(nodes_sf)))
  if (!identical(geom_type, "POINT")) {
    stop("nodes_lcp_points must be POINT geometry; found: ", paste(geom_type, collapse = ", "))
  }

  nodes <- sf::st_drop_geometry(nodes_sf)
  assert_required_columns(nodes, REQUIRED_NODE_FIELDS, "nodes_lcp_points")

  nodes$node_key <- normalize_numeric_column(nodes$node_key, "node_key", "nodes_lcp_points", integer_only = TRUE)
  nodes$south_rank <- normalize_numeric_column(nodes$south_rank, "south_rank", "nodes_lcp_points", integer_only = TRUE)
  nodes$node_id <- trimws(as.character(nodes$node_id))
  nodes$centroid_x <- normalize_numeric_column(nodes$centroid_x, "centroid_x", "nodes_lcp_points")
  nodes$centroid_y <- normalize_numeric_column(nodes$centroid_y, "centroid_y", "nodes_lcp_points")

  if (any(nodes$node_id == "")) {
    stop("nodes_lcp_points contains empty node_id values.")
  }
  if (anyDuplicated(nodes$node_key) > 0) {
    stop("nodes_lcp_points contains duplicated node_key values.")
  }
  if (anyDuplicated(nodes$node_id) > 0) {
    stop("nodes_lcp_points contains duplicated node_id values.")
  }
  if (anyDuplicated(nodes$south_rank) > 0) {
    stop("nodes_lcp_points contains duplicated south_rank values.")
  }

  nodes[order(nodes$node_key), REQUIRED_NODE_FIELDS, drop = FALSE]
}

read_edges_lcp <- function(path) {
  if (!file.exists(path)) {
    stop("LCP edge file does not exist: ", path)
  }
  edges <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(edges) == 0) {
    stop("LCP edge file is empty: ", path)
  }
  assert_required_columns(edges, REQUIRED_EDGE_FIELDS, basename(path))

  edges$run_id <- trimws(as.character(edges$run_id))
  edges$pair_id <- trimws(as.character(edges$pair_id))
  edges$from_node <- trimws(as.character(edges$from_node))
  edges$to_node <- trimws(as.character(edges$to_node))
  edges$from_key <- normalize_numeric_column(edges$from_key, "from_key", basename(path), integer_only = TRUE)
  edges$to_key <- normalize_numeric_column(edges$to_key, "to_key", basename(path), integer_only = TRUE)
  edges$lat_gap_deg <- normalize_numeric_column(edges$lat_gap_deg, "lat_gap_deg", basename(path))
  edges$lcp_cost <- normalize_numeric_column(edges$lcp_cost, "lcp_cost", basename(path))
  edges$path_length_m <- normalize_numeric_column(edges$path_length_m, "path_length_m", basename(path))

  if (any(edges$pair_id == "")) {
    stop(basename(path), " contains empty pair_id values.")
  }
  if (anyDuplicated(edges$pair_id) > 0) {
    stop(basename(path), " contains duplicated pair_id values.")
  }
  if (any(edges$lcp_cost <= 0)) {
    stop(basename(path), " contains non-positive lcp_cost values.")
  }
  if (any(edges$path_length_m <= 0)) {
    stop(basename(path), " contains non-positive path_length_m values.")
  }
  if (any(edges$from_key == edges$to_key)) {
    stop(basename(path), " contains self-pairs where from_key == to_key.")
  }

  edges
}

validate_edge_node_mapping <- function(edges, nodes, run_id) {
  node_id_to_key <- setNames(nodes$node_key, nodes$node_id)
  node_key_to_id <- setNames(nodes$node_id, as.character(nodes$node_key))

  from_key_expected <- unname(node_id_to_key[edges$from_node])
  to_key_expected <- unname(node_id_to_key[edges$to_node])
  if (any(is.na(from_key_expected))) {
    stop(run_id, ": from_node values were not found in nodes_lcp_points.")
  }
  if (any(is.na(to_key_expected))) {
    stop(run_id, ": to_node values were not found in nodes_lcp_points.")
  }
  if (!all(from_key_expected == edges$from_key)) {
    stop(run_id, ": from_node/from_key mapping is inconsistent with nodes_lcp_points.")
  }
  if (!all(to_key_expected == edges$to_key)) {
    stop(run_id, ": to_node/to_key mapping is inconsistent with nodes_lcp_points.")
  }

  from_id_expected <- unname(node_key_to_id[as.character(edges$from_key)])
  to_id_expected <- unname(node_key_to_id[as.character(edges$to_key)])
  if (any(is.na(from_id_expected)) || any(is.na(to_id_expected))) {
    stop(run_id, ": one or more edge keys do not exist in nodes_lcp_points.")
  }
  if (!all(from_id_expected == edges$from_node)) {
    stop(run_id, ": from_key does not resolve back to from_node in nodes_lcp_points.")
  }
  if (!all(to_id_expected == edges$to_node)) {
    stop(run_id, ": to_key does not resolve back to to_node in nodes_lcp_points.")
  }

  invisible(TRUE)
}

build_include_pairs <- function(edges, run_id) {
  pairs <- data.frame(
    from_key = pmin(edges$from_key, edges$to_key),
    to_key = pmax(edges$from_key, edges$to_key),
    pair_id = edges$pair_id,
    stringsAsFactors = FALSE
  )

  if (any(pairs$from_key == pairs$to_key)) {
    stop(run_id, ": normalized Circuitscape pairs contain self-pairs.")
  }

  duplicate_mask <- duplicated(paste(pairs$from_key, pairs$to_key, sep = "__"))
  if (any(duplicate_mask)) {
    dup_rows <- pairs[duplicate_mask, , drop = FALSE]
    stop(
      run_id,
      ": normalized Circuitscape include pairs are duplicated after min/max normalization. Offending pair_ids: ",
      paste(dup_rows$pair_id, collapse = ", ")
    )
  }

  pairs <- unique(pairs[c("from_key", "to_key")])
  pairs[order(pairs$from_key, pairs$to_key), , drop = FALSE]
}

write_points_file <- function(nodes, path) {
  points_df <- data.frame(
    node_key = nodes$node_key,
    centroid_x = nodes$centroid_x,
    centroid_y = nodes$centroid_y,
    stringsAsFactors = FALSE
  )
  write.table(
    points_df,
    file = path,
    sep = " ",
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE
  )
}

write_pairs_file <- function(pairs, path) {
  lines <- c(
    "mode include",
    apply(pairs, 1, function(row) paste(row[[1]], row[[2]], sep = " "))
  )
  writeLines(lines, con = path, useBytes = TRUE)
}

build_ini_lines <- function(habitat_file, point_file, pair_file, output_file, solver) {
  c(
    "[Circuitscape mode]",
    "data_type = raster",
    "scenario = pairwise",
    "",
    "[Version]",
    "version = 5.0.0",
    "",
    "[Habitat raster or graph]",
    paste0("habitat_file = ", habitat_file),
    "habitat_map_is_resistances = True",
    "",
    "[Connection scheme for raster habitat data]",
    "connect_four_neighbors_only = False",
    "connect_using_avg_resistances = True",
    "",
    "[Short circuit regions (aka polygons)]",
    "use_polygons = False",
    "polygon_file = None",
    "",
    "[Options for advanced mode]",
    "ground_file_is_resistances = True",
    "source_file = None",
    "remove_src_or_gnd = keepall",
    "ground_file = None",
    "use_unit_currents = False",
    "use_direct_grounds = False",
    "",
    "[Mask file]",
    "use_mask = False",
    "mask_file = None",
    "",
    "[Options for one-to-all and all-to-one modes]",
    "use_variable_source_strengths = False",
    "variable_source_file = None",
    "",
    "[Options for pairwise and one-to-all and all-to-one modes]",
    paste0("included_pairs_file = ", pair_file),
    "use_included_pairs = True",
    paste0("point_file = ", point_file),
    "",
    "[Calculation options]",
    "low_memory_mode = False",
    "parallelize = False",
    "max_parallel = 0",
    paste0("solver = ", solver),
    "print_timings = False",
    "preemptive_memory_release = False",
    "print_rusages = False",
    "",
    "[Output options]",
    "set_null_currents_to_nodata = True",
    "set_focal_node_currents_to_zero = False",
    "set_null_voltages_to_nodata = True",
    "compress_grids = False",
    "write_cur_maps = True",
    "write_cum_cur_map_only = False",
    "write_volt_maps = False",
    "write_max_cur_maps = False",
    "log_transform_maps = False",
    paste0("output_file = ", output_file),
    "",
    "[Options for reclassification of habitat data]",
    "use_reclass_table = False",
    "reclass_file = None",
    "",
    "[Logging Options]",
    "log_level = INFO",
    "log_file = None",
    "profiler_log_file = None",
    "screenprint_log = False"
  )
}

write_ini_file <- function(path, habitat_file, point_file, pair_file, output_file, solver = DEFAULT_SOLVER) {
  writeLines(
    build_ini_lines(
      habitat_file = habitat_file,
      point_file = point_file,
      pair_file = pair_file,
      output_file = output_file,
      solver = solver
    ),
    con = path,
    useBytes = TRUE
  )
}

read_existing_manifest <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c(
    "run_id", "resistance_ascii", "points_path", "pairs_path",
    "ini_path", "output_dir", "node_count", "pair_count", "solver"
  )
  assert_required_columns(df, required, basename(path))
  df$run_id <- trimws(as.character(df$run_id))
  df
}

manifest_row_complete <- function(df, run_id) {
  if (is.null(df) || nrow(df) == 0L || !(run_id %in% df$run_id)) {
    return(FALSE)
  }
  row <- df[df$run_id == run_id, , drop = FALSE][1, , drop = FALSE]
  if (nrow(row) != 1L) {
    return(FALSE)
  }
  required_paths <- c(
    row$resistance_ascii[[1]],
    row$points_path[[1]],
    row$pairs_path[[1]],
    row$ini_path[[1]]
  )
  all(nzchar(required_paths) & file.exists(required_paths))
}

merge_manifest_rows <- function(existing_df, new_df, run_order) {
  if (is.null(existing_df) || nrow(existing_df) == 0L) {
    combined <- new_df
  } else if (is.null(new_df) || nrow(new_df) == 0L) {
    combined <- existing_df
  } else {
    existing_df <- existing_df[!(existing_df$run_id %in% new_df$run_id), , drop = FALSE]
    combined <- rbind(existing_df, new_df)
  }

  combined <- combined[!duplicated(combined$run_id), , drop = FALSE]
  other_runs <- setdiff(combined$run_id, run_order)
  combined$run_id <- factor(combined$run_id, levels = c(run_order, other_runs))
  combined <- combined[order(combined$run_id), , drop = FALSE]
  combined$run_id <- as.character(combined$run_id)
  rownames(combined) <- NULL
  combined
}

write_manifest_file <- function(path, manifest_df) {
  write.csv(manifest_df, file = path, row.names = FALSE, quote = TRUE)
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

  phase4_root <- resolve_path(root_dir, paths_cfg$outputs$phase4_root)
  phase4_lcp <- resolve_path(root_dir, paths_cfg$outputs$phase4_lcp)
  phase4_cs <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
  gdb_path <- resolve_path(phase4_root, "gdb/phase4_lcp.gdb")

  if (!dir.exists(gdb_path)) {
    stop("Phase4 LCP geodatabase does not exist: ", gdb_path)
  }

  explicit_run_request <- !is.null(cli$run_id)
  run_ids <- normalize_run_ids(cli$run_id, registry)
  nodes <- read_nodes_lcp_points(gdb_path)

  ensure_directories(list(
    file.path(phase4_cs, "inputs"),
    file.path(phase4_cs, "outputs")
  ))

  combined_manifest_path <- file.path(phase4_cs, "circuitscape_input_manifest.csv")
  existing_manifest <- read_existing_manifest(combined_manifest_path)

  manifest_rows <- list()
  for (run_id in run_ids) {
    run_spec <- registry$runs[[run_id]]

    if (manifest_row_complete(existing_manifest, run_id)) {
      manifest_rows[[run_id]] <- existing_manifest[existing_manifest$run_id == run_id, , drop = FALSE][1, , drop = FALSE]
      cat("Circuitscape inputs already exported for", run_id, "- skipping\n")
      next
    }

    input_dir <- file.path(phase4_cs, "inputs", run_id)
    output_dir <- file.path(phase4_cs, "outputs", run_id)
    ensure_directories(list(input_dir, output_dir))

    edges_path <- file.path(phase4_lcp, paste0("edges_lcp_", run_id, ".csv"))
    if (!file.exists(edges_path)) {
      message <- paste0("LCP edge file does not exist for ", run_id, ": ", edges_path)
      if (isTRUE(explicit_run_request)) {
        stop(message)
      }
      warning(message, call. = FALSE)
      next
    }

    resistance_ascii <- run_spec$resistance_ascii_abs
    edges <- read_edges_lcp(edges_path)
    if (!all(edges$run_id == run_id)) {
      stop(run_id, ": edges_lcp file contains unexpected run_id values.")
    }
    validate_edge_node_mapping(edges, nodes, run_id)
    pairs <- build_include_pairs(edges, run_id)

    points_path <- file.path(input_dir, paste0("points_", run_id, ".txt"))
    pairs_path <- file.path(input_dir, paste0("pairs_", run_id, ".txt"))
    ini_path <- file.path(input_dir, paste0("config_", run_id, ".ini"))
    manifest_path <- file.path(input_dir, paste0("manifest_", run_id, ".csv"))
    output_file <- normalizePath(file.path(output_dir, paste0(run_id, ".out")), winslash = "/", mustWork = FALSE)

    write_points_file(nodes, points_path)
    write_pairs_file(pairs, pairs_path)
    write_ini_file(
      path = ini_path,
      habitat_file = normalizePath(resistance_ascii, winslash = "/", mustWork = TRUE),
      point_file = normalizePath(points_path, winslash = "/", mustWork = TRUE),
      pair_file = normalizePath(pairs_path, winslash = "/", mustWork = TRUE),
      output_file = output_file,
      solver = DEFAULT_SOLVER
    )

    manifest_row <- data.frame(
      run_id = run_id,
      resistance_ascii = normalizePath(resistance_ascii, winslash = "/", mustWork = TRUE),
      points_path = normalizePath(points_path, winslash = "/", mustWork = TRUE),
      pairs_path = normalizePath(pairs_path, winslash = "/", mustWork = TRUE),
      ini_path = normalizePath(ini_path, winslash = "/", mustWork = TRUE),
      output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE),
      node_count = nrow(nodes),
      pair_count = nrow(pairs),
      solver = DEFAULT_SOLVER,
      stringsAsFactors = FALSE
    )
    write_manifest_file(manifest_path, manifest_row)
    manifest_rows[[run_id]] <- manifest_row

    cat("Exported Circuitscape inputs for", run_id, "\n")
  }

  if (length(manifest_rows) == 0L && is.null(existing_manifest)) {
    stop("No Circuitscape input manifests were available or created.")
  }

  new_manifest <- if (length(manifest_rows) > 0L) do.call(rbind, manifest_rows) else NULL
  combined_manifest <- merge_manifest_rows(existing_manifest, new_manifest, registry$run_ids)
  write_manifest_file(combined_manifest_path, combined_manifest)
  cat("Combined input manifest written to", combined_manifest_path, "\n")
}

main()
