assign_capacity_class <- function(capacity_mw, breaks) {
  if (is.na(capacity_mw)) {
    return(NA_character_)
  }
  if (length(breaks) != 2) {
    stop("capacity breaks must contain exactly two thresholds: [10, 100].")
  }
  if (capacity_mw < breaks[1]) {
    return("small")
  }
  if (capacity_mw < breaks[2]) {
    return("medium")
  }
  "large"
}

coalesce_capacity_class <- function(capacity_class, missing_capacity_class) {
  ifelse(is.na(capacity_class) | capacity_class == "", missing_capacity_class, capacity_class)
}

sanitize_status <- function(x) {
  tolower(trimws(as.character(x)))
}

sanitize_installation_type <- function(x) {
  tolower(trimws(as.character(x)))
}
