utils_io_path <- tryCatch(
  normalizePath(sys.frames()[[1]]$ofile, winslash = "/", mustWork = TRUE),
  error = function(e) normalizePath("scripts/R/utils_io.R", winslash = "/", mustWork = TRUE)
)
source(file.path(dirname(utils_io_path), "utils_paths.R"))

ensure_packages <- function(packages) {
  missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    install.packages(
      missing_pkgs,
      repos = getOption("repos")[["CRAN"]] %||% "https://cloud.r-project.org"
    )
  }
  invisible(lapply(packages, library, character.only = TRUE))
}

ensure_directories <- function(paths) {
  dir_paths <- unique(unlist(paths, use.names = FALSE))
  for (dir_path in dir_paths) {
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
    }
  }
}

delete_file_if_exists <- function(path_value) {
  for (candidate in c(path_value, paste0(path_value, ".aux.xml"), paste0(path_value, ".ovr"), paste0(path_value, ".xml"))) {
    if (file.exists(candidate)) {
      file.remove(candidate)
    }
  }
}

write_ascii_raster <- function(r, filename) {
  delete_file_if_exists(filename)
  terra::writeRaster(
    r,
    filename = filename,
    filetype = "AAIGrid",
    overwrite = TRUE,
    NAflag = -9999
  )
}

safe_basename <- function(path_value) {
  basename(normalizePath(path_value, winslash = "/", mustWork = FALSE))
}

replace_extension <- function(path_value, new_ext) {
  paste0(tools::file_path_sans_ext(path_value), new_ext)
}

delete_shapefile_set <- function(shp_path) {
  base <- tools::file_path_sans_ext(shp_path)
  for (ext in c(".shp", ".shx", ".dbf", ".prj", ".cpg", ".sbn", ".sbx", ".shp.xml")) {
    candidate <- paste0(base, ext)
    if (file.exists(candidate)) {
      file.remove(candidate)
    }
  }
}

copy_prj_template <- function(prj_template, shp_path) {
  if (!is.null(prj_template) && file.exists(prj_template)) {
    file.copy(prj_template, replace_extension(shp_path, ".prj"), overwrite = TRUE)
  }
}

sanitize_shapefile_names <- function(nms) {
  base_nms <- iconv(nms, from = "", to = "ASCII//TRANSLIT", sub = "")
  base_nms[is.na(base_nms)] <- ""
  base_nms <- gsub("[^A-Za-z0-9_]", "_", base_nms)
  base_nms <- gsub("_+", "_", base_nms)
  base_nms <- gsub("^_+|_+$", "", base_nms)
  base_nms[base_nms == ""] <- paste0("field", seq_len(sum(base_nms == "")))
  base_nms <- ifelse(grepl("^[0-9]", base_nms), paste0("f", base_nms), base_nms)
  base_nms <- substr(base_nms, 1, 10)

  out <- character(length(base_nms))
  used <- character(0)
  for (i in seq_along(base_nms)) {
    candidate <- base_nms[i]
    if (candidate == "") {
      candidate <- paste0("field", i)
    }
    if (!(candidate %in% used)) {
      out[i] <- candidate
      used <- c(used, candidate)
      next
    }
    stem <- substr(candidate, 1, 8)
    j <- 1L
    repeat {
      alt <- paste0(stem, sprintf("%02d", j))
      if (!(alt %in% used)) {
        out[i] <- alt
        used <- c(used, alt)
        break
      }
      j <- j + 1L
    }
  }
  out
}

prepare_shapefile_copy <- function(x) {
  y <- x
  attr_cols <- setdiff(names(y), attr(y, "sf_column"))
  if (length(attr_cols) > 0) {
    names(y)[match(attr_cols, names(y))] <- sanitize_shapefile_names(attr_cols)
  }
  y
}

write_arcgis_vector <- function(x, gpkg_path, layer_name, shp_path = NULL, prj_template = NULL) {
  sf::st_write(x, gpkg_path, layer = layer_name, delete_dsn = TRUE, quiet = TRUE)
  if (!is.null(shp_path)) {
    delete_shapefile_set(shp_path)
    shp_obj <- prepare_shapefile_copy(x)
    sf::st_write(
      shp_obj,
      dsn = dirname(shp_path),
      layer = tools::file_path_sans_ext(basename(shp_path)),
      driver = "ESRI Shapefile",
      delete_layer = TRUE,
      quiet = TRUE,
      layer_options = "ENCODING=UTF-8"
    )
    copy_prj_template(prj_template, shp_path)
  }
}
