# Achongzhi

Portable research-code repository for the white-naped crane spring migration connectivity workflow.

## Repo Layout

- `config/`: committed configuration, including `paths.yaml`
- `scripts/`: R helpers, active workflow scripts, ArcPy entrypoints, and earlier preparation scripts
- `docs/`: minimal runtime docs
- `data/raw/`: private source inputs, ignored by Git
- `data/processed/`: analysis-ready inputs and supplemental prepared materials, ignored by Git
- `results/`: generated outputs, ignored by Git

## Required Local Data

Place analysis-ready inputs under `data/processed/`:

- `boundary/study_area_boundary.shp`
- `nodes/spring_migration_nodes_laea.shp`
- `nodes/stopover_points.csv`
- `environment/dem_laea.tif`
- `environment/slope_laea.tif`
- `environment/worldcover_laea.tif`
- `environment/distance_to_water.tif`
- `infrastructure/wind/global_wind_power_tracker_feb2026.xlsx`
- `infrastructure/powerlines/study_area_powerlines.shp`
- `candidates/candidate_pool_strict.gpkg`
- `candidates/hsm.tif`

Private GPS validation inputs are expected under `data/raw/gps/`.

If private inputs live elsewhere, copy `config/paths.local.example.yaml` to `config/paths.local.yaml` and override only the keys you need.

## Additional Data Organization

- `data/raw/boundary`, `data/raw/environment`, `data/raw/infrastructure`, `data/raw/telemetry`, and `data/raw/gps` store source-side materials by data type.
- `data/processed/stopovers` and the extra node layers under `data/processed/nodes` are supporting prepared materials, not separate rerun stages.

## Running From Repo Root

All commands should be run from the repository root.

Phase 3:

```powershell
Rscript scripts/phase3/00_init_project.R
Rscript scripts/phase3/01_prepare_core_inputs.R
Rscript scripts/phase3/02_build_natural_resistance.R
Rscript scripts/phase3/03_clean_gem_windfarms.R
Rscript scripts/phase3/04_build_wind_resistance.R
Rscript scripts/phase3/05_build_powerline_resistance.R
Rscript scripts/phase3/06_build_composite_resistance.R
Rscript scripts/phase3/07_export_phase3_manifest.R
```

Phase 4:

```powershell
Rscript scripts/phase4/01_build_directional_pairs.R
python scripts/phase4_arcpy/01_prepare_lcp_workspace.py
Rscript scripts/phase4/03_export_circuitscape_inputs.R
Rscript scripts/phase4/04_run_circuitscape_batch.R
Rscript scripts/phase4/05_summarize_delta_and_pinchpoints.R
Rscript scripts/phase4/06_build_directed_networks.R
Rscript scripts/phase4/07_validate_with_gps.R
Rscript scripts/phase4/08_compile_multi_scenario.R
Rscript scripts/phase4/09_generate_figures.R
```

Phase 5:

```powershell
Rscript scripts/phase5/00_init_phase5.R
Rscript scripts/phase5/01_prepare_candidate_inputs.R
Rscript scripts/phase5/02_extract_candidate_patch_features.R
Rscript scripts/phase5/03_score_candidate_patches.R
Rscript scripts/phase5/04_flag_robustness.R
Rscript scripts/phase5/05_export_phase5_outputs.R
Rscript scripts/phase5/06_phase5_diagnostics.R
Rscript scripts/phase5/07_generate_phase5_figures.R
```

## Git Policy

- Keep `config/paths.yaml` committed
- Keep `config/paths.local.yaml` untracked
- Do not commit `data/raw/`, `data/processed/`, or `results/`
- The supported docs surface is `README.md`, `docs/RUN_ORDER.md`, and `docs/RESEARCH_FRAMEWORK.md`
