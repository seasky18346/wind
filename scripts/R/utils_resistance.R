build_linear_surface <- function(r, from, to) {
  x <- terra::clamp(r, lower = from[1], upper = from[2], values = TRUE)
  scaled <- ((x - from[1]) / (from[2] - from[1])) * (to[2] - to[1]) + to[1]
  terra::clamp(scaled, lower = to[1], upper = to[2], values = TRUE)
}

build_exponential_surface <- function(r, from, to, shape) {
  x <- terra::clamp(r, lower = from[1], upper = from[2], values = TRUE)
  norm <- (x - from[1]) / (from[2] - from[1])
  transformed <- norm^shape
  scaled <- transformed * (to[2] - to[1]) + to[1]
  terra::clamp(scaled, lower = to[1], upper = to[2], values = TRUE)
}

build_threshold_surface <- function(r, breaks, values) {
  if (length(breaks) != length(values) + 1) {
    stop("Threshold transform requires length(breaks) = length(values) + 1.")
  }
  rcl <- cbind(breaks[-length(breaks)], breaks[-1], values)
  terra::classify(r, rcl = rcl, include.lowest = TRUE, right = FALSE)
}

build_lookup_surface <- function(r, lookup_values) {
  keys <- as.numeric(names(lookup_values))
  vals <- as.numeric(unname(unlist(lookup_values)))
  rcl <- cbind(keys, vals)
  terra::classify(r, rcl = rcl, others = NA)
}

normalize_weights <- function(weight_vec) {
  weight_vec / sum(weight_vec)
}

weighted_resistance_sum <- function(layers, weights, min_value = 1, max_value = 10) {
  stopifnot(length(layers) == length(weights))
  weights <- normalize_weights(weights)
  stacked <- terra::rast(layers)
  out <- sum(stacked * weights)
  terra::clamp(out, lower = min_value, upper = max_value, values = TRUE)
}

apply_barrier_override <- function(base_resistance, elevation_raster, barrier_rule) {
  barrier_mask <- elevation_raster >= barrier_rule$threshold_m
  terra::ifel(barrier_mask, barrier_rule$override_value_raw, base_resistance)
}

beta_from_tail_fraction <- function(core_km, truncate_km, tail_fraction_at_truncate) {
  if (truncate_km <= core_km) {
    stop("truncate_km must be greater than core_km.")
  }
  if (tail_fraction_at_truncate <= 0 || tail_fraction_at_truncate >= 1) {
    stop("tail_fraction_at_truncate must be in the open interval (0, 1).")
  }
  -log(tail_fraction_at_truncate) / ((truncate_km - core_km) * 1000)
}

build_piecewise_decay <- function(distance_raster, core_km, truncate_km, tail_fraction_at_truncate, rmax_raw) {
  core_m <- core_km * 1000
  truncate_m <- truncate_km * 1000
  beta <- beta_from_tail_fraction(core_km, truncate_km, tail_fraction_at_truncate)
  inside_core <- distance_raster <= core_m
  inside_extent <- distance_raster <= truncate_m
  decayed <- rmax_raw * exp(-beta * (distance_raster - core_m))
  candidate <- terra::ifel(inside_core, rmax_raw, decayed)
  terra::ifel(inside_extent, candidate, 0)
}
