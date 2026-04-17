packages <- c("yaml")
source("scripts/R/utils_io.R")
ensure_packages(packages)

paths_cfg <- load_project_paths()
scenario_cfg <- load_project_config(paths_cfg, "resistance_scenarios.yml")

root_dir <- paths_cfg$root_dir
output_dirs <- lapply(paths_cfg$outputs, function(x) resolve_path(root_dir, x))
ensure_directories(c(
  list(paths_cfg$config_dir),
  list(paths_cfg$r_dir),
  output_dirs
))

cat("Project initialization complete.\n")
cat("Root:", root_dir, "\n")
cat("Primary natural profiles:", paste(scenario_cfg$global$primary_natural_profiles, collapse = ", "), "\n")
