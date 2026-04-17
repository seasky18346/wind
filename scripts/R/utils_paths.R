`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || identical(x, "@CRAN@")) y else x
}

read_yaml_file <- function(path) {
  yaml::read_yaml(path)
}

merge_config_lists <- function(base, override) {
  if (is.null(base) || length(base) == 0L) {
    return(override)
  }
  if (is.null(override) || length(override) == 0L) {
    return(base)
  }
  if (!is.list(base) || !is.list(override)) {
    return(override)
  }

  out <- base
  for (nm in names(override)) {
    if (!is.null(out[[nm]]) && is.list(out[[nm]]) && is.list(override[[nm]])) {
      out[[nm]] <- merge_config_lists(out[[nm]], override[[nm]])
    } else {
      out[[nm]] <- override[[nm]]
    }
  }
  out
}

find_repo_root <- function(start = ".") {
  candidate <- normalizePath(start, winslash = "/", mustWork = FALSE)
  if (!dir.exists(candidate)) {
    candidate <- dirname(candidate)
  }

  repeat {
    marker <- file.path(candidate, "config", "paths.yaml")
    if (file.exists(marker)) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
    parent <- dirname(candidate)
    if (identical(parent, candidate)) {
      stop("Could not locate repo root containing config/paths.yaml from: ", start)
    }
    candidate <- parent
  }
}

resolve_path <- function(root_dir, path_value) {
  if (is.null(path_value)) {
    stop("Path value is NULL.")
  }
  if (grepl("^[A-Za-z]:/", path_value) || grepl("^[A-Za-z]:\\\\", path_value)) {
    return(normalizePath(path_value, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(root_dir, path_value), winslash = "/", mustWork = FALSE)
}

load_project_paths <- function(start = ".") {
  root_dir <- find_repo_root(start)
  config_path <- file.path(root_dir, "config", "paths.yaml")
  local_override_path <- file.path(root_dir, "config", "paths.local.yaml")

  cfg <- read_yaml_file(config_path)
  if (!is.list(cfg)) {
    stop("config/paths.yaml did not parse to a mapping.")
  }
  if (file.exists(local_override_path)) {
    cfg <- merge_config_lists(cfg, read_yaml_file(local_override_path))
  }

  cfg$root_dir <- root_dir
  cfg$config_dir <- normalizePath(file.path(root_dir, "config"), winslash = "/", mustWork = FALSE)
  cfg$scripts_dir <- normalizePath(file.path(root_dir, "scripts"), winslash = "/", mustWork = FALSE)
  cfg$r_dir <- normalizePath(file.path(root_dir, "scripts", "R"), winslash = "/", mustWork = FALSE)
  cfg
}

load_project_config <- function(paths_cfg, config_name) {
  read_yaml_file(file.path(paths_cfg$config_dir, config_name))
}
