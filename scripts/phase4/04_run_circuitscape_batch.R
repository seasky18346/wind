source("scripts/R/utils_io.R")
source("scripts/R/utils_phase4_registry.R")

packages <- c("yaml")
ensure_packages(packages)

options(scipen = 999)

DEFAULT_SOLVER <- "cg+amg"
DEFAULT_JULIA_CHANNEL <- "1.11"
JULIA_EXEC_ARGS <- c("--startup-file=no", "--compiled-modules=no", "--pkgimages=no")

parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list(run_id = NULL, julia_bin = NULL, solver = DEFAULT_SOLVER, help = FALSE)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("-h", "--help")) {
      out$help <- TRUE
      i <- i + 1L
      next
    }
    if (arg == "--run-id") {
      if (i == length(args)) {
        stop("--run-id requires a value.")
      }
      out$run_id <- args[[i + 1L]]
      i <- i + 2L
      next
    }
    if (arg == "--julia-bin") {
      if (i == length(args)) {
        stop("--julia-bin requires a value.")
      }
      out$julia_bin <- args[[i + 1L]]
      i <- i + 2L
      next
    }
    if (arg == "--solver") {
      if (i == length(args)) {
        stop("--solver requires a value.")
      }
      out$solver <- trimws(args[[i + 1L]])
      i <- i + 2L
      next
    }
    stop("Unknown argument: ", arg)
  }
  out
}

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "Rscript scripts/phase4/04_run_circuitscape_batch.R [--run-id RUN_ID] [--julia-bin PATH] [--solver SOLVER]",
      sep = "\n"
    ),
    "\n"
  )
}

normalize_run_ids <- function(run_id = NULL, registry) {
  normalize_phase4_run_ids(run_id, registry, require_available = TRUE)
}

assert_required_columns <- function(df, required, label) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

run_command_capture <- function(command, args = character(), workdir = NULL) {
  stdout_path <- tempfile(fileext = ".stdout.txt")
  stderr_path <- tempfile(fileext = ".stderr.txt")
  on.exit({
    if (file.exists(stdout_path)) {
      file.remove(stdout_path)
    }
    if (file.exists(stderr_path)) {
      file.remove(stderr_path)
    }
  }, add = TRUE)

  status <- suppressWarnings(system2(
    command = command,
    args = args,
    stdout = stdout_path,
    stderr = stderr_path,
    wait = TRUE
  ))
  if (is.null(status)) {
    status <- 0L
  }

  list(
    status = as.integer(status),
    stdout = if (file.exists(stdout_path)) readLines(stdout_path, warn = FALSE, encoding = "UTF-8") else character(),
    stderr = if (file.exists(stderr_path)) readLines(stderr_path, warn = FALSE, encoding = "UTF-8") else character()
  )
}

assert_manifest_integrity <- function(manifest, run_ids) {
  required <- c(
    "run_id", "resistance_ascii", "points_path", "pairs_path",
    "ini_path", "output_dir", "node_count", "pair_count", "solver"
  )
  assert_required_columns(manifest, required, "circuitscape_input_manifest.csv")
  manifest$run_id <- trimws(as.character(manifest$run_id))
  manifest <- manifest[manifest$run_id %in% run_ids, , drop = FALSE]
  if (nrow(manifest) != length(run_ids)) {
    stop("Input manifest does not contain exactly one row for each requested run_id.")
  }
  if (anyDuplicated(manifest$run_id) > 0) {
    stop("Input manifest contains duplicated run_id values.")
  }

  manifest$node_count <- as.integer(manifest$node_count)
  manifest$pair_count <- as.integer(manifest$pair_count)
  if (any(is.na(manifest$node_count)) || any(manifest$node_count != 15L)) {
    stop("Input manifest node_count must equal 15 for all requested runs.")
  }
  if (any(is.na(manifest$pair_count)) || any(manifest$pair_count != 105L)) {
    stop("Input manifest pair_count must equal 105 for all requested runs.")
  }

  for (col_name in c("resistance_ascii", "points_path", "pairs_path", "ini_path", "output_dir")) {
    values <- trimws(as.character(manifest[[col_name]]))
    if (any(values == "")) {
      stop("Input manifest contains empty values in column: ", col_name)
    }
    manifest[[col_name]] <- values
  }

  manifest[match(run_ids, manifest$run_id), , drop = FALSE]
}

verify_input_files <- function(manifest_row) {
  for (path_value in c(
    manifest_row$resistance_ascii,
    manifest_row$points_path,
    manifest_row$pairs_path,
    manifest_row$ini_path
  )) {
    if (!file.exists(path_value)) {
      stop("Required Circuitscape input does not exist: ", path_value)
    }
  }
}

sanitize_solver <- function(solver) {
  solver <- trimws(as.character(solver))
  if (length(solver) != 1L || is.na(solver) || solver == "") {
    stop("Solver must be a non-empty string.")
  }
  solver
}

setup_runtime_paths <- function(runtime_root) {
  runtime_root <- normalizePath(runtime_root, winslash = "/", mustWork = FALSE)
  runtime_env <- file.path(runtime_root, "julia_env")
  runtime_depot <- file.path(runtime_root, "julia_depot")
  ensure_directories(list(runtime_root, runtime_env, runtime_depot))
  list(
    runtime_root = normalizePath(runtime_root, winslash = "/", mustWork = FALSE),
    runtime_env = normalizePath(runtime_env, winslash = "/", mustWork = FALSE),
    runtime_depot = normalizePath(runtime_depot, winslash = "/", mustWork = FALSE)
  )
}

resolve_explicit_julia_bin <- function(julia_bin) {
  if (is.null(julia_bin)) {
    return(NULL)
  }
  normalized <- normalizePath(julia_bin, winslash = "/", mustWork = FALSE)
  if (!file.exists(normalized)) {
    stop("Explicit --julia-bin does not exist: ", normalized)
  }
  normalized
}

probe_julia_binary <- function(julia_bin, channel_args = character()) {
  result <- run_command_capture(
    command = julia_bin,
    args = c(channel_args, JULIA_EXEC_ARGS, "-e", "println(VERSION)")
  )
  result$ok <- identical(result$status, 0L)
  result
}

repair_julia_with_juliaup <- function(juliaup_bin, channel = DEFAULT_JULIA_CHANNEL) {
  add_result <- run_command_capture(juliaup_bin, c("add", channel))
  default_result <- run_command_capture(juliaup_bin, c("default", channel))
  list(add = add_result, default = default_result)
}

discover_julia_binary <- function(explicit_julia_bin = NULL, channel = DEFAULT_JULIA_CHANNEL) {
  channel_args <- if (is.null(explicit_julia_bin)) c(paste0("+", channel)) else character()
  explicit_path <- resolve_explicit_julia_bin(explicit_julia_bin)
  if (!is.null(explicit_path)) {
    probe <- probe_julia_binary(explicit_path, channel_args = character())
    if (!probe$ok) {
      stop(
        "Explicit --julia-bin failed preflight.\n",
        paste(c(probe$stdout, probe$stderr), collapse = "\n")
      )
    }
    return(list(
      julia_bin = explicit_path,
      julia_args = character(),
      repaired = FALSE,
      preflight = probe
    ))
  }

  path_julia <- Sys.which("julia")
  if (nzchar(path_julia)) {
    probe <- probe_julia_binary(path_julia, channel_args = channel_args)
    if (probe$ok) {
      return(list(
        julia_bin = normalizePath(path_julia, winslash = "/", mustWork = FALSE),
        julia_args = channel_args,
        repaired = FALSE,
        preflight = probe
      ))
    }
  } else {
    probe <- NULL
  }

  juliaup_bin <- Sys.which("juliaup")
  if (!nzchar(juliaup_bin)) {
    if (!is.null(probe)) {
      stop(
        "Julia preflight failed and juliaup is not available.\n",
        paste(c(probe$stdout, probe$stderr), collapse = "\n")
      )
    }
    stop("Neither julia nor juliaup is available in PATH.")
  }

  repair <- repair_julia_with_juliaup(juliaup_bin, channel = channel)
  path_julia <- Sys.which("julia")
  if (!nzchar(path_julia)) {
    stop("juliaup repair completed but julia is still not visible in PATH.")
  }
  probe_after <- probe_julia_binary(path_julia, channel_args = channel_args)
  if (!probe_after$ok) {
    stop(
      "Julia preflight still failed after juliaup repair.\n",
      paste(c(repair$add$stdout, repair$add$stderr, repair$default$stdout, repair$default$stderr, probe_after$stdout, probe_after$stderr), collapse = "\n")
    )
  }

  list(
    julia_bin = normalizePath(path_julia, winslash = "/", mustWork = FALSE),
    julia_args = channel_args,
    repaired = TRUE,
    preflight = probe_after,
    repair = repair
  )
}

write_julia_preflight_script <- function() {
  script_path <- tempfile(fileext = ".jl")
  lines <- c(
    "using Pkg",
    "env = ARGS[1]",
    "Pkg.activate(env)",
    "deps = try",
    "    collect(keys(Pkg.project().dependencies))",
    "catch",
    "    String[]",
    "end",
    "if !(\"Circuitscape\" in deps)",
    "    Pkg.add(\"Circuitscape\")",
    "end",
    "Pkg.instantiate()",
    "using LazyArtifacts",
    "using Circuitscape",
    "println(\"CIRCUITSCAPE_OK\")"
  )
  writeLines(lines, con = script_path, useBytes = TRUE)
  script_path
}

ensure_circuitscape_runtime <- function(julia_bin, julia_args, runtime_env) {
  script_path <- write_julia_preflight_script()
  on.exit({
    if (file.exists(script_path)) {
      file.remove(script_path)
    }
  }, add = TRUE)

  result <- run_command_capture(julia_bin, c(julia_args, JULIA_EXEC_ARGS, script_path, runtime_env))
  if (!identical(result$status, 0L) || !any(grepl("CIRCUITSCAPE_OK", c(result$stdout, result$stderr), fixed = TRUE))) {
    stop(
      "Circuitscape runtime bootstrap failed.\n",
      paste(c(result$stdout, result$stderr), collapse = "\n")
    )
  }
  result
}

prepare_runtime_ini <- function(source_ini_path, output_dir, run_id, solver) {
  lines <- readLines(source_ini_path, warn = FALSE, encoding = "UTF-8")
  solver_idx <- grep("^solver\\s*=", lines)
  if (length(solver_idx) != 1L) {
    stop(run_id, ": expected exactly one solver line in INI file.")
  }
  lines[[solver_idx]] <- paste0("solver = ", solver)
  runtime_ini_path <- file.path(output_dir, paste0("config_runtime_", run_id, ".ini"))
  writeLines(lines, con = runtime_ini_path, useBytes = TRUE)
  runtime_ini_path
}

clear_output_directory <- function(output_dir) {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    return(invisible(NULL))
  }
  entries <- list.files(output_dir, full.names = TRUE, recursive = FALSE, all.files = TRUE, no.. = TRUE)
  if (length(entries) > 0) {
    unlink(entries, recursive = TRUE, force = TRUE)
  }
}

write_julia_run_script <- function() {
  script_path <- tempfile(fileext = ".jl")
  lines <- c(
    "using Pkg",
    "env = ARGS[1]",
    "ini_path = ARGS[2]",
    "Pkg.activate(env)",
    "Pkg.instantiate()",
    "using LazyArtifacts",
    "using Circuitscape",
    "Circuitscape.compute(ini_path)",
    "println(\"CIRCUITSCAPE_RUN_OK\")"
  )
  writeLines(lines, con = script_path, useBytes = TRUE)
  script_path
}

locate_cumulative_curmap <- function(output_dir, run_id) {
  files <- list.files(output_dir, pattern = "_cum_curmap\\.asc$", full.names = TRUE)
  if (length(files) != 1L) {
    stop(run_id, ": expected exactly one *_cum_curmap.asc in ", output_dir, " but found ", length(files))
  }
  normalizePath(files[[1]], winslash = "/", mustWork = TRUE)
}

count_per_pair_curmaps <- function(output_dir) {
  files <- list.files(output_dir, pattern = "_curmap_.*\\.asc$", full.names = TRUE)
  files <- files[!grepl("_cum_curmap\\.asc$", files, perl = TRUE)]
  length(files)
}

read_existing_summary <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("run_id", "ini_path", "output_dir", "pair_count", "cum_curmap_path", "per_pair_count", "status")
  assert_required_columns(df, required, basename(path))
  df$run_id <- trimws(as.character(df$run_id))
  df
}

summary_row_complete <- function(existing_df, run_id) {
  if (is.null(existing_df) || nrow(existing_df) == 0L || !(run_id %in% existing_df$run_id)) {
    return(FALSE)
  }
  row <- existing_df[existing_df$run_id == run_id, , drop = FALSE][1, , drop = FALSE]
  identical(trimws(as.character(row$status[[1]])), "success") &&
    nzchar(trimws(as.character(row$cum_curmap_path[[1]]))) &&
    file.exists(trimws(as.character(row$cum_curmap_path[[1]])))
}

merge_summary_rows <- function(existing_df, new_df, run_order) {
  has_existing <- !is.null(existing_df) && nrow(existing_df) > 0L
  has_new <- !is.null(new_df) && nrow(new_df) > 0L

  combined <- if (!has_existing && !has_new) {
    data.frame(stringsAsFactors = FALSE)
  } else if (!has_existing) {
    new_df
  } else if (!has_new) {
    existing_df
  } else {
    existing_df <- existing_df[!(existing_df$run_id %in% new_df$run_id), , drop = FALSE]
    rbind(existing_df, new_df)
  }

  if (nrow(combined) == 0L) {
    return(combined)
  }

  combined <- combined[!duplicated(combined$run_id), , drop = FALSE]
  other_runs <- setdiff(combined$run_id, run_order)
  combined$run_id <- factor(combined$run_id, levels = c(run_order, other_runs))
  combined <- combined[order(combined$run_id), , drop = FALSE]
  combined$run_id <- as.character(combined$run_id)
  rownames(combined) <- NULL
  combined
}

build_summary_row <- function(run_id, ini_path, output_dir, pair_count, cum_curmap_path, per_pair_count, status) {
  data.frame(
    run_id = run_id,
    ini_path = normalizePath(ini_path, winslash = "/", mustWork = TRUE),
    output_dir = normalizePath(output_dir, winslash = "/", mustWork = TRUE),
    pair_count = as.integer(pair_count),
    cum_curmap_path = cum_curmap_path,
    per_pair_count = as.integer(per_pair_count),
    status = status,
    stringsAsFactors = FALSE
  )
}

recover_completed_output_row <- function(manifest_row) {
  run_id <- manifest_row$run_id[[1]]
  output_dir <- normalizePath(manifest_row$output_dir[[1]], winslash = "/", mustWork = FALSE)
  if (!dir.exists(output_dir)) {
    return(NULL)
  }

  cum_curmap_path <- tryCatch(
    locate_cumulative_curmap(output_dir, run_id),
    error = function(e) NULL
  )
  if (is.null(cum_curmap_path)) {
    return(NULL)
  }

  per_pair_count <- count_per_pair_curmaps(output_dir)
  expected_pair_count <- as.integer(manifest_row$pair_count[[1]])
  if (is.na(per_pair_count) || per_pair_count < expected_pair_count) {
    return(NULL)
  }

  stdout_log <- file.path(output_dir, paste0("circuitscape_", run_id, ".stdout.log"))
  if (!file.exists(stdout_log)) {
    return(NULL)
  }
  stdout_lines <- readLines(stdout_log, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl("CIRCUITSCAPE_RUN_OK", stdout_lines, fixed = TRUE))) {
    return(NULL)
  }

  runtime_ini_path <- file.path(output_dir, paste0("config_runtime_", run_id, ".ini"))
  ini_path <- if (file.exists(runtime_ini_path)) runtime_ini_path else manifest_row$ini_path[[1]]
  if (!file.exists(ini_path)) {
    return(NULL)
  }

  build_summary_row(
    run_id = run_id,
    ini_path = ini_path,
    output_dir = output_dir,
    pair_count = expected_pair_count,
    cum_curmap_path = cum_curmap_path,
    per_pair_count = per_pair_count,
    status = "success"
  )
}

run_circuitscape_for_manifest <- function(manifest_row, julia_bin, julia_args, solver, julia_meta_lines, runtime_env, runtime_depot) {
  run_id <- manifest_row$run_id[[1]]
  output_dir <- normalizePath(manifest_row$output_dir[[1]], winslash = "/", mustWork = FALSE)
  clear_output_directory(output_dir)
  ensure_directories(output_dir)

  runtime_ini_path <- prepare_runtime_ini(
    source_ini_path = manifest_row$ini_path[[1]],
    output_dir = output_dir,
    run_id = run_id,
    solver = solver
  )

  stdout_log <- file.path(output_dir, paste0("circuitscape_", run_id, ".stdout.log"))
  stderr_log <- file.path(output_dir, paste0("circuitscape_", run_id, ".stderr.log"))
  stdout_capture <- tempfile(fileext = ".stdout.txt")
  stderr_capture <- tempfile(fileext = ".stderr.txt")
  on.exit({
    if (file.exists(stdout_capture)) {
      file.remove(stdout_capture)
    }
    if (file.exists(stderr_capture)) {
      file.remove(stderr_capture)
    }
  }, add = TRUE)

  run_script <- write_julia_run_script()
  on.exit({
    if (file.exists(run_script)) {
      file.remove(run_script)
    }
  }, add = TRUE)

  status <- suppressWarnings(system2(
    command = julia_bin,
    args = c(julia_args, JULIA_EXEC_ARGS, run_script, runtime_env, runtime_ini_path),
    stdout = stdout_capture,
    stderr = stderr_capture,
    wait = TRUE
  ))
  if (is.null(status)) {
    status <- 0L
  }

  stdout_lines <- if (file.exists(stdout_capture)) readLines(stdout_capture, warn = FALSE, encoding = "UTF-8") else character()
  stderr_lines <- if (file.exists(stderr_capture)) readLines(stderr_capture, warn = FALSE, encoding = "UTF-8") else character()
  writeLines(
    c(
      paste0("run_id=", run_id),
      paste0("julia_bin=", julia_bin),
      paste0("julia_args=", paste(julia_args, collapse = " ")),
      paste0("solver=", solver),
      paste0("julia_runtime_env=", runtime_env),
      paste0("julia_runtime_depot=", runtime_depot),
      julia_meta_lines,
      "",
      stdout_lines
    ),
    con = stdout_log,
    useBytes = TRUE
  )
  writeLines(
    c(
      paste0("run_id=", run_id),
      paste0("julia_bin=", julia_bin),
      paste0("julia_args=", paste(julia_args, collapse = " ")),
      paste0("solver=", solver),
      paste0("julia_runtime_env=", runtime_env),
      paste0("julia_runtime_depot=", runtime_depot),
      "",
      stderr_lines
    ),
    con = stderr_log,
    useBytes = TRUE
  )

  cum_curmap_path <- NA_character_
  per_pair_count <- 0L
  run_status <- "failed"

  if (identical(as.integer(status), 0L)) {
    cum_curmap_path <- locate_cumulative_curmap(output_dir, run_id)
    per_pair_count <- count_per_pair_curmaps(output_dir)
    run_status <- "success"
  }

  build_summary_row(
    run_id = run_id,
    ini_path = runtime_ini_path,
    output_dir = output_dir,
    pair_count = manifest_row$pair_count[[1]],
    cum_curmap_path = cum_curmap_path,
    per_pair_count = per_pair_count,
    status = run_status
  )
}

main <- function() {
  cli <- parse_cli_args()
  if (isTRUE(cli$help)) {
    print_usage()
    return(invisible(NULL))
  }

  solver <- sanitize_solver(cli$solver)
  paths_cfg <- load_project_paths()
  root_dir <- paths_cfg$root_dir
  registry <- read_phase4_registry(root_dir)
  explicit_run_request <- !is.null(cli$run_id)
  run_ids <- normalize_run_ids(cli$run_id, registry)
  phase4_cs <- resolve_path(root_dir, paths_cfg$outputs$phase4_cs)
  runtime_paths <- setup_runtime_paths(resolve_path(root_dir, paths_cfg$runtime$julia_root))
  Sys.setenv(JULIA_DEPOT_PATH = runtime_paths$runtime_depot)
  manifest_path <- file.path(phase4_cs, "circuitscape_input_manifest.csv")
  if (!file.exists(manifest_path)) {
    stop("Circuitscape input manifest does not exist. Run 03_export_circuitscape_inputs.R first: ", manifest_path)
  }

  manifest_raw <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
  manifest_raw$run_id <- trimws(as.character(manifest_raw$run_id))
  missing_manifest_runs <- setdiff(run_ids, manifest_raw$run_id)
  if (length(missing_manifest_runs) > 0L) {
    message <- paste0(
      "Circuitscape input manifest is missing run_id values: ",
      paste(missing_manifest_runs, collapse = ", ")
    )
    if (isTRUE(explicit_run_request)) {
      stop(message)
    }
    warning(message, call. = FALSE)
    run_ids <- setdiff(run_ids, missing_manifest_runs)
  }
  if (length(run_ids) == 0L) {
    cat("No runs with exported Circuitscape inputs are available.\n")
    return(invisible(NULL))
  }

  manifest <- assert_manifest_integrity(manifest_raw, run_ids)
  for (idx in seq_len(nrow(manifest))) {
    verify_input_files(manifest[idx, , drop = FALSE])
  }

  summary_path <- file.path(phase4_cs, "circuitscape_batch_summary.csv")
  existing_summary <- read_existing_summary(summary_path)
  recovered_rows <- lapply(seq_len(nrow(manifest)), function(idx) {
    run_id <- manifest$run_id[[idx]]
    if (summary_row_complete(existing_summary, run_id)) {
      return(NULL)
    }
    recover_completed_output_row(manifest[idx, , drop = FALSE])
  })
  recovered_rows <- recovered_rows[!vapply(recovered_rows, is.null, logical(1))]
  if (length(recovered_rows) > 0L) {
    recovered_df <- do.call(rbind, recovered_rows)
    existing_summary <- merge_summary_rows(existing_summary, recovered_df, registry$run_ids)
    write.csv(existing_summary, file = summary_path, row.names = FALSE, quote = TRUE)
    for (run_id in recovered_df$run_id) {
      cat("Recovered completed Circuitscape output for", run_id, "- skipping recomputation\n")
    }
  }
  pending_mask <- !vapply(manifest$run_id, function(id) summary_row_complete(existing_summary, id), logical(1))
  if (!any(pending_mask)) {
    merged_summary <- merge_summary_rows(existing_summary, NULL, registry$run_ids)
    write.csv(merged_summary, file = summary_path, row.names = FALSE, quote = TRUE)
    for (run_id in manifest$run_id) {
      cat("Circuitscape batch item already completed for", run_id, "- skipping\n")
    }
    cat("Circuitscape batch summary written to", summary_path, "\n")
    return(invisible(NULL))
  }

  julia_info <- discover_julia_binary(cli$julia_bin, channel = DEFAULT_JULIA_CHANNEL)
  cs_bootstrap <- ensure_circuitscape_runtime(julia_info$julia_bin, julia_info$julia_args, runtime_paths$runtime_env)
  julia_meta_lines <- c(
    if (isTRUE(julia_info$repaired)) "julia_runtime_repaired=true" else "julia_runtime_repaired=false",
    paste0("julia_preflight_stdout=", paste(julia_info$preflight$stdout, collapse = " | ")),
    paste0("circuitscape_bootstrap_stdout=", paste(cs_bootstrap$stdout, collapse = " | "))
  )

  summary_rows <- vector("list", nrow(manifest))
  for (idx in seq_len(nrow(manifest))) {
    run_id <- manifest$run_id[[idx]]
    if (summary_row_complete(existing_summary, run_id)) {
      summary_rows[[idx]] <- existing_summary[existing_summary$run_id == run_id, , drop = FALSE][1, , drop = FALSE]
      cat("Circuitscape batch item already completed for", run_id, "- skipping\n")
      next
    }

    summary_rows[[idx]] <- run_circuitscape_for_manifest(
      manifest_row = manifest[idx, , drop = FALSE],
      julia_bin = julia_info$julia_bin,
      julia_args = julia_info$julia_args,
      solver = solver,
      julia_meta_lines = julia_meta_lines,
      runtime_env = runtime_paths$runtime_env,
      runtime_depot = runtime_paths$runtime_depot
    )
    cat("Completed Circuitscape batch item for", run_id, "\n")
  }

  summary_df <- do.call(rbind, summary_rows)
  merged_summary <- merge_summary_rows(existing_summary, summary_df, registry$run_ids)
  write.csv(merged_summary, file = summary_path, row.names = FALSE, quote = TRUE)

  if (!all(summary_df$status == "success")) {
    stop("At least one Circuitscape run failed. See summary: ", summary_path)
  }

  cat("Circuitscape batch summary written to", summary_path, "\n")
}

main()
