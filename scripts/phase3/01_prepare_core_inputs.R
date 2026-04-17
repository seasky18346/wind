source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")

packages <- c("terra", "sf", "yaml", "dplyr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_vectors <- resolve_path(root_dir, paths_cfg$outputs$phase3_vectors)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)
ensure_directories(list(out_rasters, out_vectors, out_tables))

boundary_path <- resolve_path(root_dir, paths_cfg$inputs$boundary)
nodes_path <- resolve_path(root_dir, paths_cfg$inputs$nodes)
dem_path <- resolve_path(root_dir, paths_cfg$inputs$dem)
slope_path <- resolve_path(root_dir, paths_cfg$inputs$slope)
landcover_path <- resolve_path(root_dir, paths_cfg$inputs$landcover)
water_path <- resolve_path(root_dir, paths_cfg$inputs$distance_to_water)
laea_prj_template <- replace_extension(nodes_path, ".prj")

analysis_crs <- scenario_cfg$global$analysis_crs_wkt
boundary <- sf::st_read(boundary_path, quiet = TRUE) |>
  sf::st_transform(crs = analysis_crs)
boundary_v <- terra::vect(boundary)

template <- terra::rast(dem_path)
template <- terra::crop(template, boundary_v)
template <- terra::mask(template, boundary_v)
names(template) <- "template"

layer_map <- list(
  dem = dem_path,
  slope = slope_path,
  landcover = landcover_path,
  distance_to_water = water_path
)

prepared_layers <- list()
for (nm in names(layer_map)) {
  method <- if (nm == "landcover") "near" else "bilinear"
  r <- terra::rast(layer_map[[nm]])
  r <- align_to_template(r, template, method = method)
  r <- terra::crop(r, boundary_v)
  r <- terra::mask(r, boundary_v)
  names(r) <- nm
  prepared_layers[[nm]] <- r
  terra::writeRaster(
    r,
    filename = file.path(out_rasters, paste0(nm, "_prepared.tif")),
    overwrite = TRUE
  )
}

terra::writeRaster(template, file.path(out_rasters, "template_analysis_grid.tif"), overwrite = TRUE)

nodes <- sf::st_read(nodes_path, quiet = TRUE) |>
  sf::st_transform(crs = analysis_crs)

if (!"Node_ID" %in% names(nodes)) {
  stop("Expected Node_ID field in node source.")
}

centroids <- sf::st_centroid(nodes)
centroids_wgs84 <- sf::st_transform(centroids, 4326)
coords_laea <- sf::st_coordinates(centroids)
coords_lonlat <- sf::st_coordinates(centroids_wgs84)

node_tbl <- nodes |>
  sf::st_drop_geometry() |>
  dplyr::transmute(
    node_id = as.character(Node_ID),
    area_km2 = if ("Area_km2" %in% names(nodes)) as.numeric(Area_km2) else NA_real_
  ) |>
  dplyr::mutate(
    centroid_x = coords_laea[, 1],
    centroid_y = coords_laea[, 2],
    centroid_lon = coords_lonlat[, 1],
    centroid_lat = coords_lonlat[, 2]
  ) |>
  dplyr::arrange(centroid_lat) |>
  dplyr::mutate(south_rank = dplyr::row_number())

nodes_standard <- nodes |>
  dplyr::mutate(node_id = as.character(Node_ID)) |>
  dplyr::left_join(node_tbl, by = "node_id") |>
  dplyr::select(node_id, area_km2, centroid_x, centroid_y, centroid_lon, centroid_lat, south_rank, geometry)

write_arcgis_vector(
  nodes_standard,
  gpkg_path = file.path(out_vectors, "nodes_standard.gpkg"),
  layer_name = "nodes_standard",
  shp_path = file.path(out_vectors, "nodes_standard.shp"),
  prj_template = laea_prj_template
)
write.csv(node_tbl, file.path(out_tables, "nodes_standard.csv"), row.names = FALSE)

cat("Core inputs prepared.\n")
