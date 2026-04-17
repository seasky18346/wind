source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("yaml", "sf", "igraph")
ensure_packages(packages)

options(scipen = 999)

REQUIRED_NODE_FIELDS <- c("node_key", "node_id", "south_rank", "centroid_x", "centroid_y")
REQUIRED_EDGE_FIELDS <- c(
  "run_id", "pair_id", "from_node", "to_node",
  "from_key", "to_key", "lat_gap_deg", "lcp_cost", "path_length_m"
)

ANCHOR_RUN_ID <- "N1_CONTROL"
ANCHOR_PAIR_ID <- "1__2"
ANCHOR_LCP_COST <- 9857788.0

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
      "Rscript scripts/phase4/06_build_directed_networks.R [--run-id RUN_ID]",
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
  nodes$node_id <- trimws(as.character(nodes$node_id))
  nodes$south_rank <- normalize_numeric_column(nodes$south_rank, "south_rank", "nodes_lcp_points", integer_only = TRUE)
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

  nodes[order(nodes$node_key), REQUIRED_NODE_FIELDS, drop = FALSE]
}

read_edges_lcp <- function(path, run_id) {
  if (!file.exists(path)) {
    stop("LCP edge file does not exist: ", path)
  }
  edges <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(edges) == 0L) {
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

  if (!all(edges$run_id == run_id)) {
    stop(run_id, ": edge file contains unexpected run_id values.")
  }
  if (any(edges$pair_id == "")) {
    stop(run_id, ": edge file contains empty pair_id values.")
  }
  if (anyDuplicated(edges$pair_id) > 0) {
    stop(run_id, ": edge file contains duplicated pair_id values.")
  }
  if (any(edges$from_key == edges$to_key)) {
    stop(run_id, ": edge file contains self loops.")
  }
  if (any(edges$lcp_cost <= 0)) {
    stop(run_id, ": edge file contains non-positive lcp_cost values.")
  }
  if (any(edges$path_length_m <= 0)) {
    stop(run_id, ": edge file contains non-positive path_length_m values.")
  }

  edges
}

validate_edge_node_mapping <- function(edges, nodes, run_id) {
  node_id_to_key <- setNames(nodes$node_key, nodes$node_id)
  node_key_to_id <- setNames(nodes$node_id, as.character(nodes$node_key))

  from_key_expected <- unname(node_id_to_key[edges$from_node])
  to_key_expected <- unname(node_id_to_key[edges$to_node])
  if (any(is.na(from_key_expected)) || any(is.na(to_key_expected))) {
    stop(run_id, ": one or more edge node_id values are missing from nodes_lcp_points.")
  }
  if (!all(from_key_expected == edges$from_key)) {
    stop(run_id, ": from_node/from_key mapping is inconsistent with nodes_lcp_points.")
  }
  if (!all(to_key_expected == edges$to_key)) {
    stop(run_id, ": to_node/to_key mapping is inconsistent with nodes_lcp_points.")
  }

  from_node_expected <- unname(node_key_to_id[as.character(edges$from_key)])
  to_node_expected <- unname(node_key_to_id[as.character(edges$to_key)])
  if (!all(from_node_expected == edges$from_node)) {
    stop(run_id, ": from_key does not resolve back to from_node.")
  }
  if (!all(to_node_expected == edges$to_node)) {
    stop(run_id, ": to_key does not resolve back to to_node.")
  }
}

build_edge_output <- function(edges) {
  edges_out <- edges
  edges_out$conductance <- 1 / edges_out$lcp_cost
  if (any(!is.finite(edges_out$conductance)) || any(edges_out$conductance <= 0)) {
    stop("Derived conductance contains non-finite or non-positive values.")
  }
  edges_out
}

make_vertex_frame <- function(nodes) {
  data.frame(
    name = as.character(nodes$node_key),
    node_key = nodes$node_key,
    node_id = nodes$node_id,
    south_rank = nodes$south_rank,
    centroid_x = nodes$centroid_x,
    centroid_y = nodes$centroid_y,
    stringsAsFactors = FALSE
  )
}

make_edge_frame_for_igraph <- function(edges_out) {
  data.frame(
    from = as.character(edges_out$from_key),
    to = as.character(edges_out$to_key),
    pair_id = edges_out$pair_id,
    run_id = edges_out$run_id,
    from_node = edges_out$from_node,
    to_node = edges_out$to_node,
    from_key = edges_out$from_key,
    to_key = edges_out$to_key,
    lat_gap_deg = edges_out$lat_gap_deg,
    lcp_cost = edges_out$lcp_cost,
    path_length_m = edges_out$path_length_m,
    conductance = edges_out$conductance,
    stringsAsFactors = FALSE
  )
}

non_finite_to_na <- function(x) {
  x <- as.numeric(x)
  x[!is.finite(x)] <- NA_real_
  x
}

build_node_metrics <- function(graph, nodes) {
  vertices <- make_vertex_frame(nodes)
  vertex_names <- V(graph)$name
  metrics <- data.frame(
    name = vertex_names,
    indegree = as.numeric(igraph::degree(graph, mode = "in", loops = FALSE)),
    outdegree = as.numeric(igraph::degree(graph, mode = "out", loops = FALSE)),
    instrength = as.numeric(igraph::strength(graph, mode = "in", weights = E(graph)$conductance, loops = FALSE)),
    outstrength = as.numeric(igraph::strength(graph, mode = "out", weights = E(graph)$conductance, loops = FALSE)),
    betweenness = as.numeric(igraph::betweenness(graph, directed = TRUE, weights = E(graph)$lcp_cost, normalized = FALSE)),
    closeness_in = non_finite_to_na(igraph::closeness(graph, mode = "in", weights = E(graph)$lcp_cost, normalized = FALSE)),
    closeness_out = non_finite_to_na(igraph::closeness(graph, mode = "out", weights = E(graph)$lcp_cost, normalized = FALSE)),
    stringsAsFactors = FALSE
  )

  merged <- merge(vertices, metrics, by = "name", all.x = TRUE, sort = FALSE)
  merged <- merged[match(vertices$name, merged$name), , drop = FALSE]
  merged$name <- NULL
  merged[order(merged$node_key), , drop = FALSE]
}

build_graph_summary <- function(graph, edges_out, run_id) {
  comps_weak <- igraph::components(graph, mode = "weak")
  comps_strong <- igraph::components(graph, mode = "strong")

  data.frame(
    run_id = run_id,
    n_nodes = igraph::vcount(graph),
    n_edges = igraph::ecount(graph),
    density = as.numeric(igraph::edge_density(graph, loops = FALSE)),
    mean_lcp_cost = mean(edges_out$lcp_cost),
    median_lcp_cost = stats::median(edges_out$lcp_cost),
    n_weak_components = comps_weak$no,
    n_strong_components = comps_strong$no,
    stringsAsFactors = FALSE
  )
}

build_sparse_node_metrics <- function(nodes, run_id, warning_value) {
  data.frame(
    run_id = run_id,
    node_key = nodes$node_key,
    node_id = nodes$node_id,
    south_rank = nodes$south_rank,
    centroid_x = nodes$centroid_x,
    centroid_y = nodes$centroid_y,
    indegree = NA_real_,
    outdegree = NA_real_,
    instrength = NA_real_,
    outstrength = NA_real_,
    betweenness = NA_real_,
    closeness_in = NA_real_,
    closeness_out = NA_real_,
    sparse_filter_warning = warning_value,
    stringsAsFactors = FALSE
  )
}

build_sparse_graph_summary <- function(nodes, edges_out, run_id, sparse_threshold_lcp_cost, warning_value = NA_character_) {
  if (is.na(warning_value)) {
    graph <- igraph::graph_from_data_frame(
      make_edge_frame_for_igraph(edges_out),
      directed = TRUE,
      vertices = make_vertex_frame(nodes)
    )
    summary_df <- build_graph_summary(graph, edges_out, run_id)
  } else {
    summary_df <- data.frame(
      run_id = run_id,
      n_nodes = nrow(nodes),
      n_edges = nrow(edges_out),
      density = NA_real_,
      mean_lcp_cost = NA_real_,
      median_lcp_cost = NA_real_,
      n_weak_components = NA_integer_,
      n_strong_components = NA_integer_,
      stringsAsFactors = FALSE
    )
  }

  summary_df$sparse_threshold_lcp_cost <- sparse_threshold_lcp_cost
  summary_df$sparse_filter_warning <- warning_value
  summary_df
}

assert_anchor_value <- function(edges_out) {
  anchor_rows <- edges_out[edges_out$pair_id == ANCHOR_PAIR_ID, , drop = FALSE]
  if (nrow(anchor_rows) != 1L) {
    stop("Anchor validation failed: pair_id ", ANCHOR_PAIR_ID, " was not found exactly once.")
  }
  if (!isTRUE(all.equal(anchor_rows$lcp_cost[[1]], ANCHOR_LCP_COST, tolerance = 0))) {
    stop(
      "Anchor validation failed for ", ANCHOR_PAIR_ID, ": expected lcp_cost ",
      ANCHOR_LCP_COST, " but found ", anchor_rows$lcp_cost[[1]]
    )
  }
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
  explicit_run_request <- !is.null(cli$run_id)
  run_ids <- normalize_run_ids(cli$run_id, registry)
  phase4_root <- resolve_path(root_dir, paths_cfg$outputs$phase4_root)
  phase4_lcp <- resolve_path(root_dir, paths_cfg$outputs$phase4_lcp)
  phase4_network <- resolve_path(root_dir, paths_cfg$outputs$phase4_network)
  gdb_path <- file.path(phase4_root, "gdb", "phase4_lcp.gdb")

  if (!dir.exists(gdb_path)) {
    stop("Phase4 LCP geodatabase does not exist: ", gdb_path)
  }
  ensure_directories(phase4_network)

  nodes <- read_nodes_lcp_points(gdb_path)

  for (run_id in run_ids) {
    edges_path <- file.path(phase4_lcp, paste0("edges_lcp_", run_id, ".csv"))
    if (!file.exists(edges_path)) {
      message <- paste0("LCP edge file does not exist for ", run_id, ": ", edges_path)
      if (isTRUE(explicit_run_request)) {
        stop(message)
      }
      warning(message, call. = FALSE)
      next
    }

    edges <- read_edges_lcp(edges_path, run_id)
    validate_edge_node_mapping(edges, nodes, run_id)
    edges_out <- build_edge_output(edges)

    if (identical(run_id, ANCHOR_RUN_ID)) {
      assert_anchor_value(edges_out)
    }

    vertices <- make_vertex_frame(nodes)
    edge_frame <- make_edge_frame_for_igraph(edges_out)
    graph <- igraph::graph_from_data_frame(edge_frame, directed = TRUE, vertices = vertices)

    node_metrics <- build_node_metrics(graph, nodes)
    graph_summary <- build_graph_summary(graph, edges_out, run_id)

    sparse_threshold <- stats::median(edges_out$lcp_cost)
    sparse_edges <- edges_out[edges_out$lcp_cost <= sparse_threshold, , drop = FALSE]
    if (nrow(sparse_edges) < 2L) {
      sparse_node_metrics <- build_sparse_node_metrics(nodes, run_id, "insufficient_edges")
      sparse_graph_summary <- build_sparse_graph_summary(
        nodes = nodes,
        edges_out = sparse_edges,
        run_id = run_id,
        sparse_threshold_lcp_cost = sparse_threshold,
        warning_value = "insufficient_edges"
      )
    } else {
      sparse_graph <- igraph::graph_from_data_frame(
        make_edge_frame_for_igraph(sparse_edges),
        directed = TRUE,
        vertices = vertices
      )
      sparse_node_metrics <- build_node_metrics(sparse_graph, nodes)
      sparse_node_metrics$run_id <- run_id
      sparse_node_metrics$sparse_filter_warning <- NA_character_
      sparse_node_metrics <- sparse_node_metrics[
        ,
        c(
          "run_id", "node_key", "node_id", "south_rank", "centroid_x", "centroid_y",
          "indegree", "outdegree", "instrength", "outstrength",
          "betweenness", "closeness_in", "closeness_out", "sparse_filter_warning"
        ),
        drop = FALSE
      ]
      sparse_graph_summary <- build_sparse_graph_summary(
        nodes = nodes,
        edges_out = sparse_edges,
        run_id = run_id,
        sparse_threshold_lcp_cost = sparse_threshold,
        warning_value = NA_character_
      )
    }

    edges_out_path <- file.path(phase4_network, paste0("network_edges_", run_id, ".csv"))
    nodes_out_path <- file.path(phase4_network, paste0("network_nodes_", run_id, ".csv"))
    summary_out_path <- file.path(phase4_network, paste0("network_graph_summary_", run_id, ".csv"))
    sparse_nodes_out_path <- file.path(phase4_network, paste0("network_nodes_sparse_", run_id, ".csv"))
    sparse_summary_out_path <- file.path(phase4_network, paste0("network_graph_summary_sparse_", run_id, ".csv"))

    write.csv(edges_out, file = edges_out_path, row.names = FALSE, quote = TRUE)
    write.csv(node_metrics, file = nodes_out_path, row.names = FALSE, quote = TRUE)
    write.csv(graph_summary, file = summary_out_path, row.names = FALSE, quote = TRUE)
    write.csv(sparse_node_metrics, file = sparse_nodes_out_path, row.names = FALSE, quote = TRUE)
    write.csv(sparse_graph_summary, file = sparse_summary_out_path, row.names = FALSE, quote = TRUE)

    cat("Directed network outputs written for", run_id, "\n")
  }
}

main()
