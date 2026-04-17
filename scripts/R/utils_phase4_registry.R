PHASE4_RUNS_CONFIG <- "config/phase4_runs.yml"

normalize_registry_string <- function(x, label) {
  value <- trimws(as.character(x %||% ""))
  if (length(value) != 1L || is.na(value) || value == "") {
    stop(label, " must be a non-empty string.")
  }
  value
}

validate_phase4_tier <- function(tier, label) {
  value <- normalize_registry_string(tier, label)
  if (!(value %in% c("core", "supplemental"))) {
    stop(label, " must be one of: core, supplemental.")
  }
  value
}

validate_named_registry_section <- function(x, label) {
  if (is.null(x) || length(x) == 0L) {
    stop(label, " is missing or empty in phase4 registry.")
  }
  nm <- names(x)
  if (is.null(nm) || any(trimws(nm) == "")) {
    stop(label, " must be a named mapping in phase4 registry.")
  }
  trimws(nm)
}

read_phase4_registry <- function(root_dir = ".", config_path = PHASE4_RUNS_CONFIG, validate_paths = TRUE) {
  config_abs <- resolve_path(root_dir, config_path)
  if (!file.exists(config_abs)) {
    stop("Phase4 run registry does not exist: ", config_abs)
  }

  raw_cfg <- read_yaml_file(config_abs)
  run_ids <- validate_named_registry_section(raw_cfg$runs, "runs")
  comparison_ids <- validate_named_registry_section(raw_cfg$comparisons, "comparisons")

  runs <- setNames(vector("list", length(run_ids)), run_ids)
  missing_core <- character()
  missing_supp <- character()

  for (run_id in run_ids) {
    run_cfg <- raw_cfg$runs[[run_id]]
    if (is.null(run_cfg) || !is.list(run_cfg)) {
      stop("runs.", run_id, " must be a mapping.")
    }
    tier <- validate_phase4_tier(run_cfg$tier, paste0("runs.", run_id, ".tier"))
    resistance_ascii <- normalize_registry_string(
      run_cfg$resistance_ascii,
      paste0("runs.", run_id, ".resistance_ascii")
    )
    resistance_ascii_abs <- resolve_path(root_dir, resistance_ascii)
    resistance_exists <- file.exists(resistance_ascii_abs)

    if (!resistance_exists) {
      if (identical(tier, "core")) {
        missing_core <- c(missing_core, paste0(run_id, " -> ", resistance_ascii_abs))
      } else {
        missing_supp <- c(missing_supp, paste0(run_id, " -> ", resistance_ascii_abs))
      }
    }

    runs[[run_id]] <- list(
      run_id = run_id,
      tier = tier,
      resistance_ascii = resistance_ascii,
      resistance_ascii_abs = resistance_ascii_abs,
      resistance_exists = resistance_exists
    )
  }

  comparisons <- setNames(vector("list", length(comparison_ids)), comparison_ids)
  for (comparison_id in comparison_ids) {
    cmp_cfg <- raw_cfg$comparisons[[comparison_id]]
    if (is.null(cmp_cfg) || !is.list(cmp_cfg)) {
      stop("comparisons.", comparison_id, " must be a mapping.")
    }
    tier <- validate_phase4_tier(cmp_cfg$tier, paste0("comparisons.", comparison_id, ".tier"))
    baseline <- normalize_registry_string(cmp_cfg$baseline, paste0("comparisons.", comparison_id, ".baseline"))
    target <- normalize_registry_string(cmp_cfg$target, paste0("comparisons.", comparison_id, ".target"))
    if (!(baseline %in% run_ids)) {
      stop("comparisons.", comparison_id, ".baseline references unknown run_id: ", baseline)
    }
    if (!(target %in% run_ids)) {
      stop("comparisons.", comparison_id, ".target references unknown run_id: ", target)
    }

    comparisons[[comparison_id]] <- list(
      comparison_id = comparison_id,
      tier = tier,
      baseline = baseline,
      target = target
    )
  }

  if (validate_paths) {
    if (length(missing_supp) > 0L) {
      warning(
        "Skipping supplemental runs with missing resistance_ascii:\n",
        paste(missing_supp, collapse = "\n"),
        call. = FALSE
      )
    }
    if (length(missing_core) > 0L) {
      stop(
        "Missing core resistance_ascii paths in phase4 registry:\n",
        paste(missing_core, collapse = "\n")
      )
    }
  }

  available_run_ids <- run_ids[vapply(runs, function(x) isTRUE(x$resistance_exists), logical(1))]
  available_comparison_ids <- comparison_ids[vapply(
    comparisons,
    function(x) all(c(x$baseline, x$target) %in% available_run_ids),
    logical(1)
  )]

  list(
    config_path = config_abs,
    runs = runs,
    comparisons = comparisons,
    run_ids = run_ids,
    comparison_ids = comparison_ids,
    available_run_ids = available_run_ids,
    available_comparison_ids = available_comparison_ids
  )
}

normalize_phase4_run_ids <- function(run_id = NULL, registry, require_available = TRUE) {
  valid_ids <- registry$run_ids
  if (is.null(run_id)) {
    return(if (isTRUE(require_available)) registry$available_run_ids else valid_ids)
  }

  requested <- normalize_registry_string(run_id, "--run-id")
  if (!(requested %in% valid_ids)) {
    stop("Unsupported --run-id: ", requested, ". Valid values: ", paste(valid_ids, collapse = ", "))
  }
  if (isTRUE(require_available) && !isTRUE(registry$runs[[requested]]$resistance_exists)) {
    stop("Requested --run-id does not have an available resistance_ascii: ", requested)
  }
  requested
}

normalize_phase4_comparison_ids <- function(comparison_id = NULL, registry, eligible_run_ids = NULL) {
  valid_ids <- registry$comparison_ids
  if (is.null(eligible_run_ids)) {
    eligible_run_ids <- registry$available_run_ids
  }
  eligible_ids <- valid_ids[vapply(
    registry$comparisons,
    function(x) all(c(x$baseline, x$target) %in% eligible_run_ids),
    logical(1)
  )]

  if (is.null(comparison_id)) {
    return(eligible_ids)
  }

  requested <- normalize_registry_string(comparison_id, "--comparison-id")
  if (!(requested %in% valid_ids)) {
    stop("Unsupported --comparison-id: ", requested, ". Valid values: ", paste(valid_ids, collapse = ", "))
  }
  if (!(requested %in% eligible_ids)) {
    stop("Requested --comparison-id is not currently eligible: ", requested)
  }
  requested
}
