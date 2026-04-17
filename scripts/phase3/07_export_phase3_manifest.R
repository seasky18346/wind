source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")

packages <- c("terra", "yaml", "dplyr")
ensure_packages(packages)

paths_cfg <- load_project_paths()
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_tables <- resolve_path(root_dir, paths_cfg$outputs$phase3_tables)

collect_manifest <- function(pattern, surface_type) {
  files <- list.files(out_rasters, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) {
    return(data.frame())
  }
  dplyr::bind_rows(lapply(files, function(f) {
    r <- terra::rast(f)
    stats <- summarize_raster(r)
    data.frame(
      surface_type = surface_type,
      file_path = f,
      crs = terra::crs(r),
      resolution_m = paste(terra::res(r), collapse = "x"),
      nrow = terra::nrow(r),
      ncol = terra::ncol(r),
      min = stats$min,
      max = stats$max,
      mean = stats$mean,
      na_fraction = stats$na_fraction
    )
  }))
}

manifest <- dplyr::bind_rows(
  collect_manifest("^R_natural_raw_.*\\.tif$", "natural_raw"),
  collect_manifest("^R_natural_[A-Z0-9].*\\.tif$", "natural"),
  collect_manifest("^R_wind_raw_.*\\.tif$", "wind_raw"),
  collect_manifest("^R_powerline_raw_.*\\.tif$", "powerline_raw"),
  collect_manifest("^R_composite_raw_.*\\.tif$", "composite_raw"),
  collect_manifest("^R_composite_[A-Z0-9].*\\.tif$", "composite")
)

write.csv(manifest, file.path(out_tables, "phase3_resistance_manifest.csv"), row.names = FALSE)
yaml::write_yaml(list(records = split(manifest, seq_len(nrow(manifest)))), file.path(out_tables, "phase3_resistance_manifest.yml"))

cat("Phase 3 manifest exported.\n")
