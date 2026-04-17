source("scripts/R/utils_io.R")
source("scripts/R/utils_phase5.R")

packages <- c("yaml", "sf", "terra")
ensure_packages(packages)
sf::sf_use_s2(FALSE)

options(scipen = 999)

main <- function() {
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  phase5_cfg <- read_phase5_config(root_dir)
  paths <- resolve_phase5_paths(paths_cfg, root_dir)
  ensure_phase5_dirs(paths)

  hsm <- terra::rast(paths$hsm)
  hsm_crs <- sf::st_crs(terra::crs(hsm))
  patches <- read_candidate_pool_layer(paths$candidate_pool)
  assert_required_columns(patches, c("Patch_ID"), "candidate_pool_strict.gpkg")
  assert_unique_nonmissing(patches$Patch_ID, "Patch_ID")

  patches <- sf::st_make_valid(patches)
  if (any(sf::st_is_empty(patches))) {
    stop("Candidate pool contains empty geometries after st_make_valid().")
  }
  if (is.na(sf::st_crs(patches))) {
    stop("Candidate pool CRS is missing.")
  }
  if (!identical(sf::st_crs(patches), hsm_crs)) {
    patches <- sf::st_transform(patches, hsm_crs)
  }

  patches$area_m2 <- as.numeric(sf::st_area(patches))
  patches$area_km2 <- patches$area_m2 / 1e6
  patches <- patches[patches$area_km2 >= phase5_cfg$min_patch_area_km2, , drop = FALSE]
  if (nrow(patches) == 0L) {
    stop("No candidate patches remain after applying min_patch_area_km2 filter.")
  }
  assert_unique_nonmissing(patches$Patch_ID, "Filtered Patch_ID")

  patches$patch_row_id <- seq_len(nrow(patches))
  centroids <- suppressWarnings(sf::st_centroid(patches))
  coords <- sf::st_coordinates(centroids)
  patches$centroid_x <- coords[, "X"]
  patches$centroid_y <- coords[, "Y"]

  gpkg_path <- file.path(paths$phase5_vectors, "candidate_patches_prepared.gpkg")
  csv_path <- file.path(paths$phase5_tables, "candidate_patches_prepared.csv")
  write_single_layer_gpkg(patches, gpkg_path, "candidate_patches_prepared")
  write.csv(sf::st_drop_geometry(patches), csv_path, row.names = FALSE, na = "")

  cat("Prepared candidate patches:", nrow(patches), "\n")
  cat("Wrote:", gpkg_path, "\n")
  cat("Wrote:", csv_path, "\n")
}

main()
