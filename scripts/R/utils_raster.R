align_to_template <- function(r, template, method = "bilinear") {
  if (!terra::compareGeom(r, template, stopOnError = FALSE)) {
    r <- terra::project(r, template, method = method)
  }
  r
}

assert_same_geometry <- function(rasters) {
  if (length(rasters) < 2) {
    return(invisible(TRUE))
  }
  ref <- rasters[[1]]
  for (idx in seq_along(rasters)[-1]) {
    if (!terra::compareGeom(ref, rasters[[idx]], stopOnError = FALSE)) {
      stop("Raster geometry mismatch detected at index ", idx, ".")
    }
  }
  invisible(TRUE)
}

rescale_with_theoretical_bounds <- function(r, from_bounds, to_bounds) {
  from_min <- from_bounds[1]
  from_max <- from_bounds[2]
  to_min <- to_bounds[1]
  to_max <- to_bounds[2]

  r <- terra::clamp(r, lower = from_min, upper = from_max, values = TRUE)
  scaled <- ((r - from_min) / (from_max - from_min)) * (to_max - to_min) + to_min
  terra::clamp(scaled, lower = to_min, upper = to_max, values = TRUE)
}

global_is_na_count <- function(r) {
  x <- terra::app(r, fun = function(v) as.numeric(is.na(v)))
  terra::global(x, "sum", na.rm = TRUE)[1, 1]
}

summarize_raster <- function(r) {
  vals <- terra::global(r, c("min", "max", "mean"), na.rm = TRUE)
  total_cells <- terra::ncell(r)
  na_cells <- global_is_na_count(r)
  data.frame(
    min = vals[1, "min"],
    max = vals[1, "max"],
    mean = vals[1, "mean"],
    na_fraction = na_cells / total_cells
  )
}
