source("scripts/R/utils_io.R")
source("scripts/R/utils_raster.R")

packages <- c("terra", "yaml")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")
root_dir <- paths_cfg$root_dir

out_rasters <- resolve_path(root_dir, paths_cfg$outputs$phase3_rasters)
out_cs <- resolve_path(root_dir, paths_cfg$outputs$phase3_cs_ready)
ensure_directories(list(out_rasters, out_cs))

global_cfg <- scenario_cfg$global

natural_raw <- terra::rast(file.path(out_rasters, "R_natural_raw_N1_balanced.tif"))
wind_raw <- terra::rast(file.path(out_rasters, "R_wind_raw_W1_equal_intensity.tif"))
power_raw <- terra::rast(file.path(out_rasters, "R_powerline_raw_PL_medium.tif"))

assert_same_geometry(list(natural_raw, wind_raw, power_raw))

zero_raster <- natural_raw
zero_values <- rep(0, terra::ncell(zero_raster))
terra::values(zero_raster) <- zero_values

write_single_factor_surface <- function(label, factor_raw, tif_name, asc_name) {
  composite_raw <- natural_raw + factor_raw
  composite_raw <- terra::clamp(
    composite_raw,
    lower = global_cfg$composite_raw_bounds[1],
    upper = global_cfg$composite_raw_bounds[2],
    values = TRUE
  )

  composite_final <- rescale_with_theoretical_bounds(
    composite_raw,
    from_bounds = global_cfg$final_rescale_bounds,
    to_bounds = global_cfg$final_scale
  )
  names(composite_final) <- label

  tif_path <- file.path(out_rasters, tif_name)
  asc_path <- file.path(out_cs, asc_name)
  delete_file_if_exists(tif_path)
  delete_file_if_exists(asc_path)
  terra::writeRaster(composite_final, tif_path, overwrite = TRUE)
  write_ascii_raster(composite_final, asc_path)
  cat("Wrote", label, "to", tif_path, "and", asc_path, "\n")
}

write_single_factor_surface(
  label = "R_composite_N1_balanced_W1_equal_intensity_PL0_none",
  factor_raw = wind_raw + zero_raster,
  tif_name = "R_composite_N1_balanced_W1_equal_intensity_PL0_none.tif",
  asc_name = "R_composite_N1_balanced_W1_equal_intensity_PL0_none.asc"
)

write_single_factor_surface(
  label = "R_composite_N1_balanced_W0_none_PL_medium",
  factor_raw = zero_raster + power_raw,
  tif_name = "R_composite_N1_balanced_W0_none_PL_medium.tif",
  asc_name = "R_composite_N1_balanced_W0_none_PL_medium.asc"
)

cat("Single-factor composite surfaces complete.\n")
