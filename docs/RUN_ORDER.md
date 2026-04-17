# Run Order

## Current Status

- `phase3` is stable.
- `phase4` has been completed for the current multi-scenario runs, GPS validation, and figure outputs.
- `phase5` is implemented and runnable on top of `phase4` outputs.

Run all commands from the repository root.

## Phase 3

Re-run `phase3` only when resistance scenarios, core environmental inputs, or infrastructure preprocessing rules change.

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

## Phase 4

Standard order:

1. `scripts/phase4/01_build_directional_pairs.R`
2. ArcGIS Pro / arcpy least-cost workflow
3. `scripts/phase4/03_export_circuitscape_inputs.R`
4. `scripts/phase4/04_run_circuitscape_batch.R`
5. `scripts/phase4/05_summarize_delta_and_pinchpoints.R`
6. `scripts/phase4/06_build_directed_networks.R`
7. `scripts/phase4/07_validate_with_gps.R`
8. `scripts/phase4/08_compile_multi_scenario.R`
9. `scripts/phase4/09_generate_figures.R`

Runtime notes:

- LCP requires `ArcGIS Pro / arcpy`
- Circuitscape requires `Julia 1.11`
- The default Julia runtime root is `results/runtime/julia`
- Recommended Julia flags:

```powershell
--compiled-modules=no --pkgimages=no
```

Private GPS validation inputs are read from `data/raw/gps/` unless overridden in `config/paths.local.yaml`.

Re-run `phase4` when registry settings change, when GPS validation logic changes, or after new `phase3` resistance outputs are generated.

## Phase 5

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

Re-run `phase5` only for changes to candidate inputs, feature extraction, scoring, robustness rules, or figure generation. `phase5` reads `phase4` outputs but does not rewrite them.

## Data Notes

- `data/raw/` is organized by data type: `boundary`, `gps`, `telemetry`, `environment`, and `infrastructure`.
- `data/processed/` contains the canonical workflow inputs plus supplemental stopover and node products.
