source("scripts/R/utils_io.R")

packages <- c("sf", "yaml", "dplyr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
root_dir <- paths_cfg$root_dir

nodes_path <- file.path(resolve_path(root_dir, paths_cfg$outputs$phase3_vectors), "nodes_standard.gpkg")
out_dir <- resolve_path(root_dir, paths_cfg$outputs$phase4_network)
ensure_directories(list(out_dir))

nodes <- sf::st_read(nodes_path, quiet = TRUE) |>
  sf::st_drop_geometry()

pairs <- merge(nodes, nodes, by = NULL, suffixes = c("_from", "_to")) |>
  dplyr::filter(node_id_from != node_id_to) |>
  dplyr::filter(centroid_lat_to > centroid_lat_from) |>
  dplyr::mutate(
    pair_id = paste(node_id_from, node_id_to, sep = "__"),
    lat_gap_deg = centroid_lat_to - centroid_lat_from,
    direction_ok = TRUE
  ) |>
  dplyr::select(pair_id, from_node = node_id_from, to_node = node_id_to, from_lat = centroid_lat_from, to_lat = centroid_lat_to, lat_gap_deg, direction_ok)

write.csv(pairs, file.path(out_dir, "directional_pairs.csv"), row.names = FALSE)

cat("Directional node pairs exported.\n")
