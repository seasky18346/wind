#!/usr/bin/env python
"""Prepare the ArcPy workspace for phase 4 least-cost paths."""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path

import arcpy
import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROJECT_PATHS = "config/paths.yaml"
DEFAULT_SCENARIO_CONFIG = "config/resistance_scenarios.yml"

RAW_NODES_NAME = "nodes_standard_poly"
RAW_PAIRS_NAME = "directional_pairs_raw"
NODES_LCP_NAME = "nodes_lcp_points"
PAIRS_LCP_NAME = "directional_pairs_lcp"

REQUIRED_NODE_FIELDS = ("node_id", "south_rank", "centroid_x", "centroid_y")
REQUIRED_PAIR_FIELDS = (
    "pair_id",
    "from_node",
    "to_node",
    "from_lat",
    "to_lat",
    "lat_gap_deg",
    "direction_ok",
)


def log(message: str) -> None:
    print(message, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare results/phase4/gdb/phase4_lcp.gdb for ArcPy LCP runs."
    )
    parser.add_argument(
        "--project-paths",
        default=DEFAULT_PROJECT_PATHS,
        help="Path to config/paths.yaml.",
    )
    parser.add_argument(
        "--scenario-config",
        default=DEFAULT_SCENARIO_CONFIG,
        help="Path to config/resistance_scenarios.yml.",
    )
    parser.add_argument(
        "--nodes-shapefile",
        default=None,
        help="Optional override for results/phase3/vectors/nodes_standard.shp.",
    )
    parser.add_argument(
        "--pairs-csv",
        default=None,
        help="Optional override for results/phase4/network/directional_pairs.csv.",
    )
    parser.add_argument(
        "--gdb-path",
        default=None,
        help="Optional override for results/phase4/gdb/phase4_lcp.gdb.",
    )
    return parser.parse_args()


def read_yaml(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"YAML file is empty or invalid: {path}")
    return data


def resolve_path(base_dir: Path, value: str) -> Path:
    if not value:
        raise ValueError("Encountered an empty path value.")
    candidate = Path(value)
    if candidate.is_absolute():
        return candidate.resolve()
    return (base_dir / candidate).resolve()


def ensure_path_exists(path: Path, label: str) -> None:
    if not path.exists():
        raise FileNotFoundError(f"{label} does not exist: {path}")


def ensure_directory(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def delete_dataset_if_exists(dataset: str) -> None:
    if arcpy.Exists(dataset):
        arcpy.management.Delete(dataset)


def require_fields(dataset: str, required_fields: tuple[str, ...]) -> None:
    existing = {field.name.lower() for field in arcpy.ListFields(dataset)}
    missing = [field for field in required_fields if field.lower() not in existing]
    if missing:
        raise ValueError(f"Dataset is missing required fields {missing}: {dataset}")


def parse_bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    return text in {"1", "true", "t", "yes", "y"}


def parse_text(value: object, field_name: str) -> str:
    text = str(value).strip()
    if not text:
        raise ValueError(f"Field {field_name} cannot be empty.")
    return text


def parse_int(value: object, field_name: str) -> int:
    if value is None or str(value).strip() == "":
        raise ValueError(f"Field {field_name} cannot be empty.")
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Field {field_name} must be an integer, got {value!r}.") from exc
    return parsed


def parse_float(value: object, field_name: str) -> float:
    if value is None or str(value).strip() == "":
        raise ValueError(f"Field {field_name} cannot be empty.")
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Field {field_name} must be numeric, got {value!r}.") from exc
    return parsed


def create_file_gdb(gdb_path: Path) -> None:
    ensure_directory(gdb_path.parent)
    if gdb_path.exists():
        return
    arcpy.management.CreateFileGDB(str(gdb_path.parent), gdb_path.name)


def build_analysis_spatial_reference(scenario_cfg: dict) -> arcpy.SpatialReference:
    global_cfg = scenario_cfg.get("global", {})
    wkt = global_cfg.get("analysis_crs_wkt")
    if not wkt:
        raise ValueError("global.analysis_crs_wkt is missing from resistance_scenarios.yml")
    spatial_ref = arcpy.SpatialReference()
    spatial_ref.loadFromString(wkt)
    if not spatial_ref or not spatial_ref.name:
        raise ValueError("Failed to build analysis spatial reference from analysis_crs_wkt.")
    return spatial_ref


def copy_raw_nodes(nodes_shapefile: Path, gdb_path: Path) -> str:
    output = os.path.join(str(gdb_path), RAW_NODES_NAME)
    delete_dataset_if_exists(output)
    arcpy.management.CopyFeatures(str(nodes_shapefile), output)
    return output


def create_raw_pairs_table(pairs_csv: Path, gdb_path: Path) -> str:
    output = os.path.join(str(gdb_path), RAW_PAIRS_NAME)
    delete_dataset_if_exists(output)
    arcpy.management.CreateTable(str(gdb_path), RAW_PAIRS_NAME)
    arcpy.management.AddField(output, "pair_id", "TEXT", field_length=64)
    arcpy.management.AddField(output, "from_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "to_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "from_lat", "DOUBLE")
    arcpy.management.AddField(output, "to_lat", "DOUBLE")
    arcpy.management.AddField(output, "lat_gap_deg", "DOUBLE")
    arcpy.management.AddField(output, "direction_ok", "SHORT")

    with pairs_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"CSV has no header row: {pairs_csv}")
        missing = [field for field in REQUIRED_PAIR_FIELDS if field not in reader.fieldnames]
        if missing:
            raise ValueError(f"CSV is missing required fields {missing}: {pairs_csv}")

        row_count = 0
        with arcpy.da.InsertCursor(
            output,
            ["pair_id", "from_node", "to_node", "from_lat", "to_lat", "lat_gap_deg", "direction_ok"],
        ) as cursor:
            for row in reader:
                cursor.insertRow(
                    (
                        parse_text(row["pair_id"], "pair_id"),
                        parse_text(row["from_node"], "from_node"),
                        parse_text(row["to_node"], "to_node"),
                        parse_float(row["from_lat"], "from_lat"),
                        parse_float(row["to_lat"], "to_lat"),
                        parse_float(row["lat_gap_deg"], "lat_gap_deg"),
                        1 if parse_bool(row["direction_ok"]) else 0,
                    )
                )
                row_count += 1

    if row_count == 0:
        raise ValueError(f"CSV does not contain any rows: {pairs_csv}")
    return output


def add_index(dataset: str, field_name: str, index_name: str) -> None:
    existing = {index.name.lower() for index in arcpy.ListIndexes(dataset)}
    if index_name.lower() in existing:
        return
    arcpy.management.AddIndex(dataset, field_name, index_name)


def create_nodes_lcp_points(
    nodes_shapefile: Path, gdb_path: Path, spatial_ref: arcpy.SpatialReference
) -> tuple[str, dict[str, dict[str, object]]]:
    describe = arcpy.Describe(str(nodes_shapefile))
    if getattr(describe, "shapeType", "").lower() != "polygon":
        raise ValueError(f"nodes_standard.shp must be polygon geometry: {nodes_shapefile}")

    require_fields(str(nodes_shapefile), REQUIRED_NODE_FIELDS)

    output = os.path.join(str(gdb_path), NODES_LCP_NAME)
    delete_dataset_if_exists(output)
    arcpy.management.CreateFeatureclass(
        str(gdb_path),
        NODES_LCP_NAME,
        "POINT",
        spatial_reference=spatial_ref,
    )
    arcpy.management.AddField(output, "node_key", "LONG")
    arcpy.management.AddField(output, "node_id", "TEXT", field_length=32)
    arcpy.management.AddField(output, "south_rank", "LONG")
    arcpy.management.AddField(output, "centroid_x", "DOUBLE")
    arcpy.management.AddField(output, "centroid_y", "DOUBLE")

    node_rows: list[dict[str, object]] = []
    node_lookup: dict[str, dict[str, object]] = {}
    seen_node_ids: set[str] = set()
    seen_node_keys: set[int] = set()

    with arcpy.da.SearchCursor(
        str(nodes_shapefile), ["node_id", "south_rank", "centroid_x", "centroid_y"]
    ) as cursor:
        for node_id_value, south_rank_value, centroid_x_value, centroid_y_value in cursor:
            node_id = parse_text(node_id_value, "node_id")
            node_key = parse_int(south_rank_value, "south_rank")
            centroid_x = parse_float(centroid_x_value, "centroid_x")
            centroid_y = parse_float(centroid_y_value, "centroid_y")

            if node_id in seen_node_ids:
                raise ValueError(f"Duplicate node_id detected: {node_id}")
            if node_key in seen_node_keys:
                raise ValueError(f"Duplicate south_rank detected: {node_key}")

            seen_node_ids.add(node_id)
            seen_node_keys.add(node_key)
            record = {
                "node_id": node_id,
                "node_key": node_key,
                "south_rank": node_key,
                "centroid_x": centroid_x,
                "centroid_y": centroid_y,
            }
            node_rows.append(record)
            node_lookup[node_id] = record

    if not node_rows:
        raise ValueError(f"No node rows found in {nodes_shapefile}")

    node_rows.sort(key=lambda row: int(row["node_key"]))

    with arcpy.da.InsertCursor(
        output, ["SHAPE@XY", "node_key", "node_id", "south_rank", "centroid_x", "centroid_y"]
    ) as cursor:
        for row in node_rows:
            cursor.insertRow(
                (
                    (row["centroid_x"], row["centroid_y"]),
                    row["node_key"],
                    row["node_id"],
                    row["south_rank"],
                    row["centroid_x"],
                    row["centroid_y"],
                )
            )

    add_index(output, "node_key", "idx_nodes_key")
    add_index(output, "node_id", "idx_nodes_id")
    return output, node_lookup


def create_directional_pairs_lcp(
    pairs_csv: Path, gdb_path: Path, node_lookup: dict[str, dict[str, object]]
) -> str:
    output = os.path.join(str(gdb_path), PAIRS_LCP_NAME)
    delete_dataset_if_exists(output)
    arcpy.management.CreateTable(str(gdb_path), PAIRS_LCP_NAME)
    arcpy.management.AddField(output, "pair_id", "TEXT", field_length=64)
    arcpy.management.AddField(output, "from_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "to_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "from_key", "LONG")
    arcpy.management.AddField(output, "to_key", "LONG")
    arcpy.management.AddField(output, "from_lat", "DOUBLE")
    arcpy.management.AddField(output, "to_lat", "DOUBLE")
    arcpy.management.AddField(output, "lat_gap_deg", "DOUBLE")
    arcpy.management.AddField(output, "direction_ok", "SHORT")

    rows: list[dict[str, object]] = []
    seen_pair_ids: set[str] = set()
    with pairs_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"CSV has no header row: {pairs_csv}")
        missing = [field for field in REQUIRED_PAIR_FIELDS if field not in reader.fieldnames]
        if missing:
            raise ValueError(f"CSV is missing required fields {missing}: {pairs_csv}")

        for row in reader:
            if not parse_bool(row["direction_ok"]):
                continue

            pair_id = parse_text(row["pair_id"], "pair_id")
            from_node = parse_text(row["from_node"], "from_node")
            to_node = parse_text(row["to_node"], "to_node")
            if pair_id in seen_pair_ids:
                raise ValueError(f"Duplicate pair_id detected: {pair_id}")
            if from_node not in node_lookup:
                raise ValueError(f"from_node {from_node} not found in nodes_standard.shp")
            if to_node not in node_lookup:
                raise ValueError(f"to_node {to_node} not found in nodes_standard.shp")

            seen_pair_ids.add(pair_id)
            rows.append(
                {
                    "pair_id": pair_id,
                    "from_node": from_node,
                    "to_node": to_node,
                    "from_key": int(node_lookup[from_node]["node_key"]),
                    "to_key": int(node_lookup[to_node]["node_key"]),
                    "from_lat": parse_float(row["from_lat"], "from_lat"),
                    "to_lat": parse_float(row["to_lat"], "to_lat"),
                    "lat_gap_deg": parse_float(row["lat_gap_deg"], "lat_gap_deg"),
                    "direction_ok": 1,
                }
            )

    if not rows:
        raise ValueError(f"No direction_ok rows found in {pairs_csv}")

    rows.sort(key=lambda row: (int(row["from_key"]), int(row["to_key"])))

    with arcpy.da.InsertCursor(
        output,
        [
            "pair_id",
            "from_node",
            "to_node",
            "from_key",
            "to_key",
            "from_lat",
            "to_lat",
            "lat_gap_deg",
            "direction_ok",
        ],
    ) as cursor:
        for row in rows:
            cursor.insertRow(
                (
                    row["pair_id"],
                    row["from_node"],
                    row["to_node"],
                    row["from_key"],
                    row["to_key"],
                    row["from_lat"],
                    row["to_lat"],
                    row["lat_gap_deg"],
                    row["direction_ok"],
                )
            )

    add_index(output, "pair_id", "idx_pairs_id")
    add_index(output, "from_key", "idx_pairs_fk")
    add_index(output, "to_key", "idx_pairs_tk")
    add_index(output, "from_node", "idx_pairs_fn")
    add_index(output, "to_node", "idx_pairs_tn")
    return output


def count_rows(dataset: str) -> int:
    return int(arcpy.management.GetCount(dataset).getOutput(0))


def summarize_pairs(pairs_table: str) -> tuple[int, int]:
    unique_from_keys: set[int] = set()
    row_count = 0
    with arcpy.da.SearchCursor(pairs_table, ["from_key"]) as cursor:
        for (from_key,) in cursor:
            row_count += 1
            unique_from_keys.add(int(from_key))
    return row_count, len(unique_from_keys)


def main() -> int:
    args = parse_args()
    arcpy.env.overwriteOutput = True

    project_paths_path = resolve_path(REPO_ROOT, args.project_paths)
    scenario_config_path = resolve_path(REPO_ROOT, args.scenario_config)
    ensure_path_exists(project_paths_path, "Project paths config")
    ensure_path_exists(scenario_config_path, "Scenario config")

    paths_cfg = read_yaml(project_paths_path)
    scenario_cfg = read_yaml(scenario_config_path)

    root_dir = REPO_ROOT
    phase3_vectors_dir = resolve_path(root_dir, str(paths_cfg["outputs"]["phase3_vectors"]))
    phase4_root_dir = resolve_path(root_dir, str(paths_cfg["outputs"]["phase4_root"]))
    phase4_network_dir = resolve_path(root_dir, str(paths_cfg["outputs"]["phase4_network"]))

    nodes_shapefile = (
        resolve_path(root_dir, args.nodes_shapefile)
        if args.nodes_shapefile
        else resolve_path(phase3_vectors_dir, "nodes_standard.shp")
    )
    pairs_csv = (
        resolve_path(root_dir, args.pairs_csv)
        if args.pairs_csv
        else resolve_path(phase4_network_dir, "directional_pairs.csv")
    )
    gdb_path = (
        resolve_path(root_dir, args.gdb_path)
        if args.gdb_path
        else resolve_path(phase4_root_dir, "gdb/phase4_lcp.gdb")
    )

    ensure_path_exists(nodes_shapefile, "nodes_standard.shp")
    ensure_path_exists(pairs_csv, "directional_pairs.csv")
    create_file_gdb(gdb_path)
    spatial_ref = build_analysis_spatial_reference(scenario_cfg)

    log(f"Preparing LCP workspace: {gdb_path}")
    raw_nodes = copy_raw_nodes(nodes_shapefile, gdb_path)
    raw_pairs = create_raw_pairs_table(pairs_csv, gdb_path)
    nodes_lcp, node_lookup = create_nodes_lcp_points(nodes_shapefile, gdb_path, spatial_ref)
    pairs_lcp = create_directional_pairs_lcp(pairs_csv, gdb_path, node_lookup)

    nodes_count = count_rows(nodes_lcp)
    pairs_count, unique_from = summarize_pairs(pairs_lcp)

    log(f"Raw nodes copied to {raw_nodes}")
    log(f"Raw directional pairs copied to {raw_pairs}")
    log(f"Prepared node points: {nodes_lcp} ({nodes_count} rows)")
    log(f"Prepared directional pairs: {pairs_lcp} ({pairs_count} rows)")
    log(f"Unique from_key count: {unique_from}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:  # pragma: no cover - ArcPy CLI entry point
        log(f"ERROR: {exc}")
        raise
