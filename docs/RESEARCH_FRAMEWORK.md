# Research Framework

## 1. Project Position

This repository studies spring migration connectivity of the white-naped crane within the focal landscape, with emphasis on how wind farms and powerlines alter corridor structure and network function.

The active workflow is:

- `phase3`: build natural, wind, powerline, and composite resistance surfaces
- `phase4`: run LCP, Circuitscape, delta current, pinchpoint, sparse-network, and GPS validation analyses
- `phase5`: rank candidate patches using already generated connectivity outputs

The repository is a portable code-and-config project. Local `data/` and `results/` are runtime-only and are not part of the GitHub payload.

## 2. Core Questions

Primary analysis questions:

1. What is the baseline spring migration connectivity structure among standardized stopover nodes under natural conditions?
2. How do wind farms and powerlines alter least-cost paths, cumulative current, and pinchpoints?
3. Which nodes and links become more important or more vulnerable when the migration system is represented as a directed network?

`phase5` is an extension layer. It does not replace the main connectivity analysis. It prioritizes patches within an existing candidate pool using habitat support, connectivity contribution, and disturbance-response considerations.

## 3. Inputs And Config Entry Points

Primary inputs:

- `data/processed/boundary/study_area_boundary.shp`
- `data/processed/nodes/spring_migration_nodes_laea.shp`
- `data/processed/nodes/stopover_points.csv`
- `data/processed/environment/dem_laea.tif`
- `data/processed/environment/slope_laea.tif`
- `data/processed/environment/worldcover_laea.tif`
- `data/processed/environment/distance_to_water.tif`
- `data/processed/infrastructure/wind/global_wind_power_tracker_feb2026.xlsx`
- `data/processed/infrastructure/powerlines/study_area_powerlines.shp`
- `data/processed/candidates/candidate_pool_strict.gpkg`
- `data/processed/candidates/hsm.tif`
- private GPS validation inputs under `data/raw/gps/`

Configuration entry points:

- `config/paths.yaml`
- `config/resistance_scenarios.yml`
- `config/phase4_runs.yml`
- `config/phase5_config.yml`

## 4. Data Organization

The `data/` tree is organized by data type rather than by old stage labels:

- `data/raw/boundary`
- `data/raw/gps`
- `data/raw/telemetry`
- `data/raw/environment`
- `data/raw/infrastructure`
- `data/processed/boundary`
- `data/processed/nodes`
- `data/processed/stopovers`
- `data/processed/environment`
- `data/processed/infrastructure`
- `data/processed/candidates`

The default reproducible chain is still `phase3` to `phase5`. Supplemental stopover and node products remain in `data/processed/` only as support materials and provenance for the current workflow inputs.

## 5. Remaining Writing Focus

Still-important manuscript and documentation topics include:

- a precise methods write-up for the stopover and node-generation workflow preserved in `scripts/phase1`
- a clear explanation of the finalized `phase4` multi-scenario design and GPS validation framing
- a strict statement that `phase5` ranks an existing candidate pool and does not redefine the main connectivity results
- provenance notes for core DEM and powerline inputs where needed
