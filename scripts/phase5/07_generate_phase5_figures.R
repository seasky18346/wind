source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml", "sf", "ggplot2", "scico", "ggrepel")
ensure_packages(packages)
sf::sf_use_s2(FALSE)

options(scipen = 999)

theme_phase5 <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(color = "grey88", linewidth = 0.2),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      legend.position = "right",
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "grey30"),
      plot.caption = ggplot2::element_text(color = "grey35", hjust = 0)
    )
}

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  scored_path <- file.path(paths$phase5_vectors, "candidate_pool_scored.gpkg")
  if (!file.exists(scored_path)) {
    stop("Scored candidate pool does not exist: ", scored_path)
  }

  scored <- sf::st_read(scored_path, layer = sf::st_layers(scored_path)$name[[1]], quiet = TRUE)
  boundary <- sf::st_read(paths$boundary, quiet = TRUE)
  if (!identical(sf::st_crs(boundary), sf::st_crs(scored))) {
    boundary <- sf::st_transform(boundary, sf::st_crs(scored))
  }

  gdb_path <- file.path(paths$phase4_root, "gdb", "phase4_lcp.gdb")
  composite_sparse_paths <- read_sparse_paths_layer(gdb_path, phase5_cfg$composite_run)
  if (!identical(sf::st_crs(composite_sparse_paths), sf::st_crs(scored))) {
    composite_sparse_paths <- sf::st_transform(composite_sparse_paths, sf::st_crs(scored))
  }

  top20 <- scored[scored[["display_group"]] == "Top20", , drop = FALSE]
  label_df <- sf::st_drop_geometry(top20)
  label_df$Patch_ID <- as.character(label_df$Patch_ID)
  label_df <- label_df[order(label_df$priority_rank), , drop = FALSE]

  map_plot <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = scored, ggplot2::aes(fill = priority_score), color = NA) +
    ggplot2::geom_sf(data = boundary, fill = NA, color = "grey20", linewidth = 0.3) +
    ggplot2::geom_sf(data = composite_sparse_paths, color = "black", linewidth = 0.25, alpha = 0.7) +
    ggplot2::geom_sf(data = top20, fill = NA, color = "white", linewidth = 0.5) +
    ggrepel::geom_text_repel(
      data = label_df,
      ggplot2::aes(x = centroid_x, y = centroid_y, label = Patch_ID),
      size = 2.7,
      color = "black",
      min.segment.length = 0,
      max.overlaps = 100,
      box.padding = 0.2,
      point.padding = 0.1,
      seed = 42
    ) +
    scico::scale_fill_scico(palette = "lapaz", name = "Priority\nscore") +
    ggplot2::labs(
      title = "Phase 5 Candidate Patch Priority Map",
      subtitle = "Candidate patches ranked within the existing candidate pool; composite sparse LCP overlaid",
      caption = "Top20 is a display grouping only, not an ecological threshold."
    ) +
    ggplot2::coord_sf(expand = FALSE) +
    theme_phase5()

  component_wide <- sf::st_drop_geometry(top20)[, c(
    "Patch_ID",
    "priority_rank",
    "habitat_score",
    "connectivity_score",
    "disturbance_response_score"
  )]
  component_wide$Patch_ID <- paste0("Patch ", component_wide$Patch_ID)
  component_wide <- component_wide[order(component_wide$priority_rank, decreasing = TRUE), , drop = FALSE]
  component_wide$Patch_ID <- factor(component_wide$Patch_ID, levels = component_wide$Patch_ID)
  component_long <- stats::reshape(
    component_wide,
    varying = list(c("habitat_score", "connectivity_score", "disturbance_response_score")),
    v.names = "score",
    timevar = "component",
    times = c("Habitat", "Connectivity", "Disturbance response"),
    direction = "long"
  )
  component_long$component <- factor(component_long$component, levels = c("Habitat", "Connectivity", "Disturbance response"))

  component_plot <- ggplot2::ggplot(component_long, ggplot2::aes(x = Patch_ID, y = score, fill = component)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.65) +
    ggplot2::coord_flip() +
    scico::scale_fill_scico_d(palette = "bamako", begin = 0.2, end = 0.85, name = NULL) +
    ggplot2::labs(
      title = "Phase 5 Score Components for Top20 Display Group",
      subtitle = "Component scores shown for the top-ranked candidate patches only",
      y = "Component score (0-1)",
      caption = "Top20 is a display grouping only, not an ecological threshold."
    ) +
    theme_phase5() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))

  map_path <- file.path(paths$phase5_figures, "Fig_phase5_candidate_priority_map.png")
  component_path <- file.path(paths$phase5_figures, "Fig_phase5_score_components.png")
  ggplot2::ggsave(map_path, plot = map_plot, width = 11, height = 8.5, dpi = 600, bg = "white")
  ggplot2::ggsave(component_path, plot = component_plot, width = 11, height = 8, dpi = 600, bg = "white")

  cat("Wrote:", map_path, "\n")
  cat("Wrote:", component_path, "\n")
}

main()
