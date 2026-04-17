source("scripts/R/utils_io.R")

packages <- c(
  "sf", "terra", "ggplot2", "patchwork", "scico", "tidyterra",
  "ggspatial", "dplyr", "ggrepel", "scales", "viridis"
)
ensure_packages(packages)

options(scipen = 999)

RUN_BASELINE <- "N1_CONTROL"
RUN_COMPOSITE <- "C1_N1_W1_PLMED"

paths_cfg <- load_project_paths()
root_dir <- paths_cfg$root_dir
phase3_rasters_dir <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
phase3_vectors_dir <- resolve_path(root_dir, paths_cfg$outputs$phase3_vectors)
phase4_root_dir <- resolve_path(root_dir, paths_cfg$outputs$phase4_root)
phase4_cs_dir <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
phase4_network_dir <- resolve_path(root_dir, paths_cfg$outputs$phase4_network)
phase4_fig_dir <- file.path(phase4_root_dir, "figures")
phase4_gps_validation_dir <- file.path(phase4_root_dir, "gps_validation")
phase4_tables_dir <- file.path(phase4_root_dir, "tables")
phase4_gdb_path <- file.path(phase4_root_dir, "gdb", "phase4_lcp.gdb")
gps_points_path <- resolve_path(root_dir, paths_cfg$private_inputs$gps_points)
fig_dir <- phase4_fig_dir
ensure_directories(list(fig_dir))

message("Figure output directory: ", fig_dir)

theme_sci <- function() {
  ggplot2::theme_minimal(base_size = 11, base_family = "serif") +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#D9D9D9", linewidth = 0.25),
      axis.title = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold", size = 14),
      plot.subtitle = ggplot2::element_text(size = 10, color = "#4D4D4D"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      plot.title.position = "plot"
    )
}

save_png <- function(plot_obj, filename, width, height, dpi = 600) {
  path <- file.path(fig_dir, filename)
  ggplot2::ggsave(
    filename = path,
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi,
    units = "in",
    bg = "white"
  )
  message("Saved: ", path)
}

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

  event_date
}

read_boundary <- function(analysis_crs) {
  boundary <- sf::st_read(resolve_path(root_dir, paths_cfg$inputs$boundary), quiet = TRUE)
  sf::st_transform(boundary, analysis_crs)
}

read_nodes <- function(analysis_crs) {
  nodes <- sf::st_read(file.path(phase3_vectors_dir, "nodes_standard.shp"), quiet = TRUE)
  nodes <- sf::st_set_crs(nodes, analysis_crs)
  sf::st_centroid(nodes)
}

read_spring_gps <- function(analysis_crs) {
  gps_pts <- sf::st_read(gps_points_path, quiet = TRUE)
  if (is.na(sf::st_crs(gps_pts))) {
    gps_pts <- sf::st_set_crs(gps_pts, 4326)
  }
  gps_pts$event_date <- parse_spring_dates(gps_pts)
  gps_pts$event_month <- as.integer(format(gps_pts$event_date, "%m"))
  spring_pts <- gps_pts[!is.na(gps_pts$event_date) & gps_pts$event_month %in% c(3L, 4L, 5L), , drop = FALSE]
  sf::st_transform(spring_pts, analysis_crs)
}

gps_track_df <- function(spring_pts_proj) {
  pts_df <- cbind(sf::st_drop_geometry(spring_pts_proj), sf::st_coordinates(spring_pts_proj))
  pts_df$track_year <- format(spring_pts_proj$event_date, "%Y")
  pts_df$track_id <- paste(trimws(as.character(spring_pts_proj$ind_ident)), pts_df$track_year, sep = "_")
  pts_df <- pts_df[order(pts_df$ind_ident, pts_df$event_date), , drop = FALSE]
  pts_df
}

node_xy_df <- function(nodes) {
  cbind(sf::st_drop_geometry(nodes), sf::st_coordinates(nodes))
}

read_path_layer <- function(run_id) {
  sf::st_read(
    dsn = phase4_gdb_path,
    layer = paste0("paths_", run_id),
    quiet = TRUE
  )
}

read_network_edges <- function(run_id) {
  read.csv(
    file.path(phase4_network_dir, paste0("network_edges_", run_id, ".csv")),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

read_sparse_node_metrics <- function(run_id) {
  read.csv(
    file.path(phase4_network_dir, paste0("network_nodes_sparse_", run_id, ".csv")),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

resolve_delta_raster_path <- function() {
  preferred <- file.path(phase4_cs_dir, "summary", "delta_cum_current_MAIN_N1.asc")
  fallback_path <- file.path(phase4_cs_dir, "summary", "delta_cum_current_C1_N1_W1_PLMED_minus_N1_CONTROL.asc")
  if (file.exists(preferred)) {
    return(preferred)
  }
  if (file.exists(fallback_path)) {
    return(fallback_path)
  }
  stop("Main delta current raster was not found.")
}

quantile_value <- function(r, prob) {
  q <- terra::global(r, fun = quantile, probs = prob, na.rm = TRUE)
  as.numeric(q[1, 1])
}

extract_raster_values <- function(r, pts_sf) {
  vals <- terra::extract(r, terra::vect(pts_sf))
  as.numeric(vals[[2]])
}

sample_background_current <- function(current_raster, spring_pts_proj) {
  observed <- extract_raster_values(current_raster, spring_pts_proj)
  hull_geom <- sf::st_convex_hull(sf::st_union(sf::st_geometry(spring_pts_proj)))
  random_domain <- sf::st_buffer(hull_geom, dist = 50000)
  random_domain_vect <- terra::vect(sf::st_as_sf(random_domain))
  domain_raster <- terra::mask(terra::crop(current_raster, random_domain_vect), random_domain_vect)
  domain_values <- terra::values(domain_raster, mat = FALSE)
  domain_values <- as.numeric(domain_values[!is.na(domain_values)])
  set.seed(123)
  random_sample <- sample(domain_values, size = length(observed), replace = FALSE)
  list(observed = observed, random = random_sample)
}

make_sparse_path_sf <- function(run_id, network_label) {
  paths <- read_path_layer(run_id)
  median_cost <- stats::median(paths$lcp_cost, na.rm = TRUE)
  sparse_paths <- paths[paths$lcp_cost <= median_cost, , drop = FALSE]
  sparse_paths$network_label <- network_label
  sparse_paths
}

build_fig1 <- function(boundary, nodes, spring_pts_proj) {
  gps_df <- gps_track_df(spring_pts_proj)
  nodes_xy <- node_xy_df(nodes)

  ggplot2::ggplot() +
    ggplot2::geom_sf(data = boundary, fill = "#F8F5EF", color = "#9E9E9E", linewidth = 0.35) +
    ggplot2::geom_path(
      data = gps_df,
      ggplot2::aes(X, Y, group = track_id),
      color = "#2B7A9A",
      linewidth = 0.32,
      alpha = 0.55
    ) +
    ggplot2::geom_point(
      data = gps_df,
      ggplot2::aes(X, Y),
      color = "#2B7A9A",
      size = 0.35,
      alpha = 0.18
    ) +
    ggplot2::geom_sf(data = nodes, fill = "#B33C2E", color = "white", shape = 21, size = 3.1, stroke = 0.55) +
    ggrepel::geom_label_repel(
      data = nodes_xy,
      ggplot2::aes(X, Y, label = south_rank),
      size = 3,
      family = "serif",
      label.size = 0.15,
      fill = "white",
      color = "#202020",
      box.padding = 0.2,
      point.padding = 0.15,
      min.segment.length = 0
    ) +
    ggspatial::annotation_scale(location = "bl", width_hint = 0.25) +
    ggspatial::annotation_north_arrow(
      location = "tr",
      which_north = "true",
      style = ggspatial::north_arrow_fancy_orienteering
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    theme_sci() +
    ggplot2::labs(
      title = "Figure 1. Study Area, Migration Nodes, and Spring GPS Tracks",
      subtitle = "Red points indicate standardized migration nodes; blue trajectories summarize independent spring telemetry records.",
      x = NULL,
      y = NULL
    )
}

build_fig2 <- function(boundary, nodes) {
  natural_r <- terra::rast(file.path(phase3_rasters_dir, "R_natural_N1_balanced.tif"))
  composite_r <- terra::rast(file.path(phase3_rasters_dir, "R_composite_N1_balanced_W1_equal_intensity_PL_medium.tif"))

  raster_theme <- theme_sci() +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )

  p_natural <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = natural_r, maxcell = 400000) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "#6E6E6E", linewidth = 0.28) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.3, stroke = 0.25) +
    scico::scale_fill_scico(palette = "batlow", direction = 1, limits = c(1, 100), name = "Resistance") +
    ggplot2::coord_sf(expand = FALSE) +
    raster_theme +
    ggplot2::labs(title = "(a) Natural Baseline Resistance")

  p_composite <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = composite_r, maxcell = 400000) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "#6E6E6E", linewidth = 0.28) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.3, stroke = 0.25) +
    scico::scale_fill_scico(palette = "batlow", direction = 1, limits = c(1, 100), name = "Resistance") +
    ggplot2::coord_sf(expand = FALSE) +
    raster_theme +
    ggplot2::labs(title = "(b) Composite Resistance with Wind and Powerline Disturbance")

  (p_natural + p_composite) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

build_fig3 <- function(boundary, nodes) {
  control_paths <- read_path_layer(RUN_BASELINE)
  composite_paths <- read_path_layer(RUN_COMPOSITE)
  control_sparse <- control_paths[control_paths$lcp_cost <= stats::median(control_paths$lcp_cost, na.rm = TRUE), , drop = FALSE]
  composite_sparse <- composite_paths[composite_paths$lcp_cost <= stats::median(composite_paths$lcp_cost, na.rm = TRUE), , drop = FALSE]

  overlay_paths <- rbind(
    transform(control_sparse, network_label = "Natural baseline"),
    transform(composite_sparse, network_label = "Composite interference")
  )

  line_theme <- theme_sci() +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )

  p_control <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = boundary, fill = "#FBFBFB", color = "#A6A6A6", linewidth = 0.28) +
    ggplot2::geom_sf(data = control_paths, color = "#4C78A8", linewidth = 0.18, alpha = 0.20) +
    ggplot2::geom_sf(data = control_sparse, color = "#1F4E79", linewidth = 0.38, alpha = 0.65) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.25, stroke = 0.25) +
    ggplot2::coord_sf(expand = FALSE) +
    line_theme +
    ggplot2::labs(title = "(a) LCP Network: Natural Baseline")

  p_composite <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = boundary, fill = "#FBFBFB", color = "#A6A6A6", linewidth = 0.28) +
    ggplot2::geom_sf(data = composite_paths, color = "#F58518", linewidth = 0.18, alpha = 0.20) +
    ggplot2::geom_sf(data = composite_sparse, color = "#B85800", linewidth = 0.38, alpha = 0.65) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.25, stroke = 0.25) +
    ggplot2::coord_sf(expand = FALSE) +
    line_theme +
    ggplot2::labs(title = "(b) LCP Network: Composite Interference")

  p_overlay <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = boundary, fill = "#FBFBFB", color = "#A6A6A6", linewidth = 0.28) +
    ggplot2::geom_sf(
      data = overlay_paths,
      ggplot2::aes(color = network_label),
      linewidth = 0.42,
      alpha = 0.60
    ) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.25, stroke = 0.25) +
    ggplot2::scale_color_manual(
      values = c("Natural baseline" = "#4C78A8", "Composite interference" = "#F58518"),
      name = "Lower-cost corridor subset"
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    line_theme +
    ggplot2::labs(title = "(c) Overlay of Lower-cost Corridors")

  (p_control + p_composite + p_overlay) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

build_fig4 <- function(boundary, nodes, analysis_crs) {
  control_r <- terra::rast(file.path(phase4_cs_dir, "outputs", "N1_CONTROL", "N1_CONTROL_cum_curmap.asc"))
  composite_r <- terra::rast(file.path(phase4_cs_dir, "outputs", "C1_N1_W1_PLMED", "C1_N1_W1_PLMED_cum_curmap.asc"))
  delta_r <- terra::rast(resolve_delta_raster_path())

  terra::crs(control_r) <- analysis_crs$wkt
  terra::crs(composite_r) <- analysis_crs$wkt
  terra::crs(delta_r) <- analysis_crs$wkt

  current_cap <- max(quantile_value(control_r, 0.995), quantile_value(composite_r, 0.995), na.rm = TRUE)
  delta_cap <- quantile_value(abs(delta_r), 0.99)

  raster_theme <- theme_sci() +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )

  p_control <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = control_r, maxcell = 400000) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "#7F7F7F", linewidth = 0.28) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.2, stroke = 0.25) +
    viridis::scale_fill_viridis(
      option = "magma",
      trans = "log1p",
      limits = c(0, current_cap),
      oob = scales::squish,
      na.value = "transparent",
      name = "Current density"
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    raster_theme +
    ggplot2::labs(title = "(a) Cumulative Current: Natural Baseline")

  p_composite <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = composite_r, maxcell = 400000) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "#7F7F7F", linewidth = 0.28) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.2, stroke = 0.25) +
    viridis::scale_fill_viridis(
      option = "magma",
      trans = "log1p",
      limits = c(0, current_cap),
      oob = scales::squish,
      na.value = "transparent",
      name = "Current density"
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    raster_theme +
    ggplot2::labs(title = "(b) Cumulative Current: Composite Interference")

  p_delta <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = delta_r, maxcell = 400000) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "#7F7F7F", linewidth = 0.28) +
    ggplot2::geom_sf(data = nodes, fill = "white", color = "#202020", shape = 21, size = 1.2, stroke = 0.25) +
    scico::scale_fill_scico(
      palette = "vik",
      direction = -1,
      limits = c(-delta_cap, delta_cap),
      oob = scales::squish,
      na.value = "transparent",
      name = "Delta current"
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    raster_theme +
    ggplot2::labs(title = "(c) Delta Current: Composite - Natural")

  (p_control + p_composite + p_delta) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(
      legend.position = "bottom",
      legend.key.width = grid::unit(1.6, "cm")
    )
}

build_fig5 <- function(spring_pts_proj) {
  buffer_df <- read.csv(
    file.path(phase4_gps_validation_dir, "gps_validation_buffer_overlap.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  randomization_df <- read.csv(
    file.path(phase4_gps_validation_dir, "gps_validation_current_randomization.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  current_r <- terra::rast(file.path(phase4_cs_dir, "outputs", "N1_CONTROL", "N1_CONTROL_cum_curmap.asc"))
  sampled_current <- sample_background_current(current_r, spring_pts_proj)
  current_box_df <- data.frame(
    sample_group = c(
      rep("GPS observations", length(sampled_current$observed)),
      rep("Matched random background", length(sampled_current$random))
    ),
    current_value = c(sampled_current$observed, sampled_current$random),
    stringsAsFactors = FALSE
  )

  buffer_df$run_label <- ifelse(
    buffer_df$run_id == RUN_BASELINE,
    "Natural baseline",
    "Composite interference"
  )
  buffer_df$buffer_label <- factor(paste0(buffer_df$buffer_km, " km"), levels = c("10 km", "25 km", "50 km"))

  p_buffer <- ggplot2::ggplot(
    buffer_df,
    ggplot2::aes(x = buffer_label, y = pct_inside, fill = run_label)
  ) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.62, color = "white") +
    ggplot2::geom_text(
      ggplot2::aes(label = scales::percent(pct_inside, accuracy = 0.1)),
      position = ggplot2::position_dodge(width = 0.72),
      vjust = -0.35,
      size = 3.1,
      family = "serif"
    ) +
    ggplot2::scale_fill_manual(
      values = c("Natural baseline" = "#4C78A8", "Composite interference" = "#F58518"),
      name = NULL
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.06))
    ) +
    theme_sci() +
    ggplot2::labs(
      title = "(a) GPS Buffer Overlap",
      subtitle = "Proportion of spring GPS points falling within LCP buffers.",
      x = NULL,
      y = "Spring GPS points inside buffer"
    )

  p_current <- ggplot2::ggplot(
    current_box_df,
    ggplot2::aes(x = sample_group, y = current_value, fill = sample_group)
  ) +
    ggplot2::geom_boxplot(width = 0.58, alpha = 0.85, outlier.shape = NA, color = "#333333") +
    ggplot2::geom_jitter(width = 0.14, size = 0.65, alpha = 0.25, color = "#1F1F1F") +
    ggplot2::scale_fill_manual(
      values = c("GPS observations" = "#2B7A9A", "Matched random background" = "#D8B365"),
      guide = "none"
    ) +
    ggplot2::scale_y_continuous(
      trans = scales::pseudo_log_trans(sigma = 0.001),
      labels = scales::label_number(accuracy = 0.01)
    ) +
    theme_sci() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 10, hjust = 1)) +
    ggplot2::labs(
      title = "(b) Current Density at GPS Points",
      subtitle = paste0(
        "Observed mean = ",
        format(round(randomization_df$observed_mean_current[[1]], 3), nsmall = 3),
        "; permutation p = ",
        format(randomization_df$p_value[[1]], scientific = FALSE)
      ),
      x = NULL,
      y = "Current density (pseudo-log scale)"
    )

  p_buffer + p_current
}

build_fig6 <- function(boundary, nodes) {
  sparse_delta <- read.csv(
    file.path(phase4_tables_dir, "sparse_network_delta_N1.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  node_master <- node_xy_df(nodes)
  node_master <- node_master[, c("node_id", "X", "Y"), drop = FALSE]
  node_master$node_id <- as.character(node_master$node_id)
  sparse_delta$node_id <- as.character(sparse_delta$node_id)

  sparse_overlay <- rbind(
    make_sparse_path_sf(RUN_BASELINE, "Natural baseline"),
    make_sparse_path_sf(RUN_COMPOSITE, "Composite interference")
  )

  map_nodes <- dplyr::left_join(sparse_delta, node_master, by = "node_id")
  map_nodes$node_label <- paste0("Node ", map_nodes$south_rank)
  top_nodes <- map_nodes |>
    dplyr::mutate(abs_delta = abs(delta_betweenness)) |>
    dplyr::arrange(dplyr::desc(abs_delta)) |>
    dplyr::slice_head(n = 8)

  p_map <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = boundary, fill = "#FBFBFB", color = "#B3B3B3", linewidth = 0.28) +
    ggplot2::geom_sf(
      data = sparse_overlay,
      ggplot2::aes(color = network_label),
      linewidth = 0.42,
      alpha = 0.55
    ) +
    ggplot2::geom_point(
      data = map_nodes,
      ggplot2::aes(X, Y, size = abs(delta_betweenness), fill = delta_betweenness),
      shape = 21,
      color = "white",
      stroke = 0.3,
      alpha = 0.95
    ) +
    ggrepel::geom_label_repel(
      data = top_nodes,
      ggplot2::aes(X, Y, label = node_label),
      size = 3,
      family = "serif",
      label.size = 0.15,
      fill = "white",
      color = "#202020",
      box.padding = 0.2,
      point.padding = 0.15,
      min.segment.length = 0
    ) +
    ggplot2::scale_color_manual(
      values = c("Natural baseline" = "#4C78A8", "Composite interference" = "#F58518"),
      name = "Sparse paths"
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2C7BB6",
      mid = "white",
      high = "#D7191C",
      midpoint = 0,
      name = "Delta\nbetweenness"
    ) +
    ggplot2::scale_size_continuous(range = c(2, 7), name = "|Delta|\nbetweenness") +
    ggplot2::coord_sf(expand = FALSE) +
    theme_sci() +
    ggplot2::labs(
      title = "(a) Sparse Network Corridors and Node Shifts",
      subtitle = "Node size and fill indicate the change in sparse-network betweenness from natural to composite conditions.",
      x = NULL,
      y = NULL
    )

  p_lollipop_df <- sparse_delta |>
    dplyr::mutate(node_label = paste0("Node ", south_rank)) |>
    dplyr::mutate(abs_delta = abs(delta_betweenness)) |>
    dplyr::arrange(abs_delta, delta_betweenness) |>
    dplyr::slice_tail(n = 10)
  p_lollipop_df$node_label <- factor(p_lollipop_df$node_label, levels = p_lollipop_df$node_label)

  p_lollipop <- ggplot2::ggplot(
    p_lollipop_df,
    ggplot2::aes(x = node_label, y = delta_betweenness, color = delta_betweenness > 0)
  ) +
    ggplot2::geom_hline(yintercept = 0, color = "#A6A6A6", linewidth = 0.35) +
    ggplot2::geom_segment(
      ggplot2::aes(xend = node_label, y = 0, yend = delta_betweenness),
      linewidth = 0.8,
      alpha = 0.85
    ) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_color_manual(
      values = c("TRUE" = "#D7191C", "FALSE" = "#2C7BB6"),
      guide = "none"
    ) +
    ggplot2::coord_flip() +
    theme_sci() +
    ggplot2::labs(
      title = "(b) Largest Betweenness Changes",
      subtitle = "Sparse-network node ranking under composite disturbance relative to the natural baseline.",
      x = NULL,
      y = "Delta betweenness"
    )

  p_map + p_lollipop + patchwork::plot_layout(widths = c(1.35, 1))
}

main <- function() {
  analysis_raster <- terra::rast(file.path(phase4_cs_dir, "outputs", "N1_CONTROL", "N1_CONTROL_cum_curmap.asc"))
  analysis_crs <- sf::st_crs(terra::crs(analysis_raster))

  boundary <- read_boundary(analysis_crs)
  nodes <- read_nodes(analysis_crs)
  spring_pts_proj <- read_spring_gps(analysis_crs)

  message("Building Figure 1...")
  fig1 <- build_fig1(boundary, nodes, spring_pts_proj)
  save_png(fig1, "Fig1_StudyArea_GPS.png", width = 8.5, height = 10)

  message("Building Figure 2...")
  fig2 <- build_fig2(boundary, nodes)
  save_png(fig2, "Fig2_Resistance_Comparison.png", width = 14, height = 7)

  message("Building Figure 3...")
  fig3 <- build_fig3(boundary, nodes)
  save_png(fig3, "Fig3_LCP_Network_Comparison.png", width = 17, height = 6.5)

  message("Building Figure 4...")
  fig4 <- build_fig4(boundary, nodes, analysis_crs)
  save_png(fig4, "Fig4_Current_Comparisons.png", width = 16.5, height = 7)

  message("Building Figure 5...")
  fig5 <- build_fig5(spring_pts_proj)
  save_png(fig5, "Fig5_GPS_Validation.png", width = 13.5, height = 7)

  message("Building Figure 6...")
  fig6 <- build_fig6(boundary, nodes)
  save_png(fig6, "Fig6_Sparse_Network.png", width = 14.5, height = 8)

  message("All requested figures generated in ", fig_dir)
}

main()
