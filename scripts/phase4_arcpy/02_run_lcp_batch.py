#!/usr/bin/env python
"""Run batch least-cost paths for a single resistance raster."""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import arcpy
import yaml
from arcpy.sa import DistanceAccumulation, OptimalPathAsLine


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROJECT_PATHS = "config/paths.yaml"
DEFAULT_NODES_NAME = "nodes_lcp_points"
DEFAULT_PAIRS_NAME = "directional_pairs_lcp"

REQUIRED_NODE_FIELDS = ("node_key", "node_id")
REQUIRED_PAIR_FIELDS = (
    "pair_id",
    "from_node",
    "to_node",
    "from_key",
    "to_key",
    "lat_gap_deg",
    "direction_ok",
)


def log(message: str) -> None:
    print(message, flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run ArcPy LCP batch processing for one resistance raster."
    )
    parser.add_argument("--run-id", required=True, help="Logical run id, e.g. N1_CONTROL.")
    parser.add_argument(
        "--resistance-raster",
        required=True,
        help="Path to the phase3 resistance raster to process.",
    )
    parser.add_argument(
        "--project-paths",
        default=DEFAULT_PROJECT_PATHS,
        help="Path to config/paths.yaml.",
    )
    parser.add_argument(
        "--gdb-path",
        default=None,
        help="Optional override for results/phase4/gdb/phase4_lcp.gdb.",
    )
    parser.add_argument(
        "--nodes-points",
        default=None,
        help="Optional override for nodes_lcp_points. Accepts a dataset name or full path.",
    )
    parser.add_argument(
        "--pairs-table",
        default=None,
        help="Optional override for directional_pairs_lcp. Accepts a table name or full path.",
    )
    parser.add_argument(
        "--keep-intermediates",
        action="store_true",
        help="Keep temporary datasets in scratchGDB.",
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


def require_fields(dataset: str, required_fields: tuple[str, ...]) -> None:
    existing = {field.name.lower() for field in arcpy.ListFields(dataset)}
    missing = [field for field in required_fields if field.lower() not in existing]
    if missing:
        raise ValueError(f"Dataset is missing required fields {missing}: {dataset}")


def parse_text(value: object, field_name: str) -> str:
    text = str(value).strip()
    if not text:
        raise ValueError(f"Field {field_name} cannot be empty.")
    return text


def parse_int(value: object, field_name: str) -> int:
    if value is None or str(value).strip() == "":
        raise ValueError(f"Field {field_name} cannot be empty.")
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Field {field_name} must be an integer, got {value!r}.") from exc


def parse_float(value: object, field_name: str) -> float:
    if value is None or str(value).strip() == "":
        raise ValueError(f"Field {field_name} cannot be empty.")
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Field {field_name} must be numeric, got {value!r}.") from exc


def parse_bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}


def delete_dataset_if_exists(dataset: str) -> None:
    if arcpy.Exists(dataset):
        arcpy.management.Delete(dataset)


def safe_token(value: str, max_length: int = 24) -> str:
    token = re.sub(r"[^A-Za-z0-9_]+", "_", value.strip())
    token = re.sub(r"_+", "_", token).strip("_")
    token = token or "item"
    return token[:max_length]


def resolve_dataset_path(gdb_path: Path, dataset_arg: str | None, default_name: str) -> str:
    if not dataset_arg:
        return os.path.join(str(gdb_path), default_name)
    candidate = Path(dataset_arg)
    if candidate.is_absolute():
        return str(candidate.resolve())
    if ".gdb" in dataset_arg.lower() or os.sep in dataset_arg or "/" in dataset_arg:
        return str(resolve_path(Path.cwd(), dataset_arg))
    return os.path.join(str(gdb_path), dataset_arg)


def checkout_spatial_analyst() -> None:
    status = arcpy.CheckExtension("Spatial")
    if status != "Available":
        raise RuntimeError(f"Spatial Analyst is not available: {status}")
    arcpy.CheckOutExtension("Spatial")


def validate_resistance_raster(raster_path: Path) -> arcpy.SpatialReference:
    ensure_path_exists(raster_path, "Resistance raster")
    desc = arcpy.Describe(str(raster_path))
    if int(getattr(desc, "bandCount", 0)) != 1:
        raise ValueError(f"Resistance raster must be single-band: {raster_path}")

    min_cost = float(arcpy.management.GetRasterProperties(str(raster_path), "MINIMUM").getOutput(0))
    if min_cost <= 0:
        raise ValueError(
            f"Resistance raster must have strictly positive costs. Minimum={min_cost}: {raster_path}"
        )

    spatial_ref = desc.spatialReference
    if not spatial_ref or not spatial_ref.name:
        raise ValueError(f"Resistance raster has no valid spatial reference: {raster_path}")
    return spatial_ref


def configure_environment(raster_path: Path, spatial_ref: arcpy.SpatialReference) -> None:
    arcpy.env.overwriteOutput = True
    arcpy.env.snapRaster = str(raster_path)
    arcpy.env.cellSize = str(raster_path)
    arcpy.env.extent = str(raster_path)
    arcpy.env.outputCoordinateSystem = spatial_ref


def load_node_lookup(nodes_points: str) -> dict[int, dict[str, object]]:
    require_fields(nodes_points, REQUIRED_NODE_FIELDS)
    describe = arcpy.Describe(nodes_points)
    if getattr(describe, "shapeType", "").lower() != "point":
        raise ValueError(f"nodes_lcp_points must be point geometry: {nodes_points}")

    node_lookup: dict[int, dict[str, object]] = {}
    seen_node_ids: set[str] = set()
    with arcpy.da.SearchCursor(nodes_points, ["node_key", "node_id", "SHAPE@XY"]) as cursor:
        for node_key_value, node_id_value, xy in cursor:
            node_key = parse_int(node_key_value, "node_key")
            node_id = parse_text(node_id_value, "node_id")
            if node_key in node_lookup:
                raise ValueError(f"Duplicate node_key detected in {nodes_points}: {node_key}")
            if node_id in seen_node_ids:
                raise ValueError(f"Duplicate node_id detected in {nodes_points}: {node_id}")
            if not xy or len(xy) != 2:
                raise ValueError(f"Node {node_id} has invalid geometry in {nodes_points}")
            node_lookup[node_key] = {"node_id": node_id, "xy": (float(xy[0]), float(xy[1]))}
            seen_node_ids.add(node_id)

    if not node_lookup:
        raise ValueError(f"No node rows found in {nodes_points}")
    return node_lookup


def load_pair_groups(pairs_table: str) -> tuple[dict[int, list[dict[str, object]]], int]:
    require_fields(pairs_table, REQUIRED_PAIR_FIELDS)

    pair_groups: dict[int, list[dict[str, object]]] = defaultdict(list)
    seen_pair_ids: set[str] = set()
    total_pairs = 0
    with arcpy.da.SearchCursor(
        pairs_table,
        ["pair_id", "from_node", "to_node", "from_key", "to_key", "lat_gap_deg", "direction_ok"],
    ) as cursor:
        for row in cursor:
            pair_id = parse_text(row[0], "pair_id")
            if pair_id in seen_pair_ids:
                raise ValueError(f"Duplicate pair_id detected in {pairs_table}: {pair_id}")
            if not parse_bool(row[6]):
                continue

            record = {
                "pair_id": pair_id,
                "from_node": parse_text(row[1], "from_node"),
                "to_node": parse_text(row[2], "to_node"),
                "from_key": parse_int(row[3], "from_key"),
                "to_key": parse_int(row[4], "to_key"),
                "lat_gap_deg": parse_float(row[5], "lat_gap_deg"),
            }
            pair_groups[int(record["from_key"])].append(record)
            seen_pair_ids.add(pair_id)
            total_pairs += 1

    if total_pairs == 0:
        raise ValueError(f"No usable direction_ok rows found in {pairs_table}")

    for from_key, rows in pair_groups.items():
        rows.sort(key=lambda record: int(record["to_key"]))
        dest_keys = [int(record["to_key"]) for record in rows]
        if len(dest_keys) != len(set(dest_keys)):
            raise ValueError(f"Duplicate to_key detected within from_key {from_key}")
    return dict(sorted(pair_groups.items())), total_pairs


def create_temp_point_fc(
    workspace: str,
    name: str,
    spatial_ref: arcpy.SpatialReference,
    rows: list[dict[str, object]],
) -> str:
    output = os.path.join(workspace, name)
    delete_dataset_if_exists(output)
    arcpy.management.CreateFeatureclass(workspace, name, "POINT", spatial_reference=spatial_ref)
    arcpy.management.AddField(output, "node_key", "LONG")
    arcpy.management.AddField(output, "node_id", "TEXT", field_length=32)

    with arcpy.da.InsertCursor(output, ["SHAPE@XY", "node_key", "node_id"]) as cursor:
        for row in rows:
            cursor.insertRow((row["xy"], row["node_key"], row["node_id"]))
    return output


def create_final_paths_fc(gdb_path: Path, run_id: str, spatial_ref: arcpy.SpatialReference) -> str:
    output_name = f"paths_{safe_token(run_id, max_length=40)}"
    output = os.path.join(str(gdb_path), output_name)
    delete_dataset_if_exists(output)
    arcpy.management.CreateFeatureclass(str(gdb_path), output_name, "POLYLINE", spatial_reference=spatial_ref)
    arcpy.management.AddField(output, "run_id", "TEXT", field_length=64)
    arcpy.management.AddField(output, "pair_id", "TEXT", field_length=64)
    arcpy.management.AddField(output, "from_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "to_node", "TEXT", field_length=32)
    arcpy.management.AddField(output, "from_key", "LONG")
    arcpy.management.AddField(output, "to_key", "LONG")
    arcpy.management.AddField(output, "lat_gap_deg", "DOUBLE")
    arcpy.management.AddField(output, "lcp_cost", "DOUBLE")
    arcpy.management.AddField(output, "path_length_m", "DOUBLE")
    return output


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def count_rows(dataset: str) -> int:
    return int(arcpy.management.GetCount(dataset).getOutput(0))


def run_group_lcp(
    run_id: str,
    resistance_raster: Path,
    scratch_workspace: str,
    spatial_ref: arcpy.SpatialReference,
    from_key: int,
    group_records: list[dict[str, object]],
    node_lookup: dict[int, dict[str, object]],
    final_paths_fc: str,
    keep_intermediates: bool,
) -> list[dict[str, object]]:
    token = safe_token(f"{run_id}_{from_key}", max_length=26)
    source_fc = create_temp_point_fc(
        "in_memory",
        f"src_{token}",
        spatial_ref,
        [
            {
                "node_key": from_key,
                "node_id": node_lookup[from_key]["node_id"],
                "xy": node_lookup[from_key]["xy"],
            }
        ],
    )
    destination_rows = []
    for record in group_records:
        to_key = int(record["to_key"])
        if to_key not in node_lookup:
            raise ValueError(f"to_key {to_key} from directional_pairs_lcp is missing in nodes_lcp_points")
        destination_rows.append(
            {
                "node_key": to_key,
                "node_id": node_lookup[to_key]["node_id"],
                "xy": node_lookup[to_key]["xy"],
            }
        )

    destination_fc = create_temp_point_fc("in_memory", f"dst_{token}", spatial_ref, destination_rows)
    dist_path = os.path.join(scratch_workspace, f"da_{token}")
    backdir_path = os.path.join(scratch_workspace, f"bd_{token}")
    path_fc = os.path.join(scratch_workspace, f"path_{token}")

    delete_dataset_if_exists(dist_path)
    delete_dataset_if_exists(backdir_path)
    delete_dataset_if_exists(path_fc)

    log(f"Running DistanceAccumulation for from_key={from_key} with {len(group_records)} destinations")
    dist_raster = DistanceAccumulation(
        source_fc,
        in_cost_raster=str(resistance_raster),
        out_back_direction_raster=backdir_path,
    )
    dist_raster.save(dist_path)

    OptimalPathAsLine(
        destination_fc,
        dist_path,
        backdir_path,
        path_fc,
        "node_key",
        "EACH_ZONE",
        "DESTINATIONS_TO_SOURCES",
    )

    produced_count = count_rows(path_fc)
    expected_count = len(group_records)
    if produced_count != expected_count:
        raise RuntimeError(
            f"from_key {from_key} expected {expected_count} paths but got {produced_count}"
        )

    pair_by_dest = {int(record["to_key"]): record for record in group_records}
    observed_dest_keys: set[int] = set()
    group_results: list[dict[str, object]] = []
    insert_fields = [
        "SHAPE@",
        "run_id",
        "pair_id",
        "from_node",
        "to_node",
        "from_key",
        "to_key",
        "lat_gap_deg",
        "lcp_cost",
        "path_length_m",
    ]
    with arcpy.da.InsertCursor(final_paths_fc, insert_fields) as insert_cursor:
        with arcpy.da.SearchCursor(path_fc, ["SHAPE@", "DestID", "PathCost", "SHAPE@LENGTH"]) as search_cursor:
            for shape, dest_id_value, path_cost_value, shape_length_value in search_cursor:
                dest_key = parse_int(dest_id_value, "DestID")
                if dest_key not in pair_by_dest:
                    raise RuntimeError(
                        f"Path output for from_key {from_key} contains unexpected DestID {dest_key}"
                    )
                if dest_key in observed_dest_keys:
                    raise RuntimeError(
                        f"Path output for from_key {from_key} contains duplicate DestID {dest_key}"
                    )

                record = pair_by_dest[dest_key]
                lcp_cost = parse_float(path_cost_value, "PathCost")
                path_length_m = parse_float(shape_length_value, "SHAPE@LENGTH")
                if lcp_cost <= 0:
                    raise RuntimeError(
                        f"PathCost must be positive for pair {record['pair_id']}, got {lcp_cost}"
                    )
                if path_length_m <= 0:
                    raise RuntimeError(
                        f"Path length must be positive for pair {record['pair_id']}, got {path_length_m}"
                    )

                result = {
                    "run_id": run_id,
                    "pair_id": record["pair_id"],
                    "from_node": record["from_node"],
                    "to_node": record["to_node"],
                    "from_key": int(record["from_key"]),
                    "to_key": int(record["to_key"]),
                    "lat_gap_deg": float(record["lat_gap_deg"]),
                    "lcp_cost": lcp_cost,
                    "path_length_m": path_length_m,
                }
                insert_cursor.insertRow(
                    (
                        shape,
                        result["run_id"],
                        result["pair_id"],
                        result["from_node"],
                        result["to_node"],
                        result["from_key"],
                        result["to_key"],
                        result["lat_gap_deg"],
                        result["lcp_cost"],
                        result["path_length_m"],
                    )
                )
                group_results.append(result)
                observed_dest_keys.add(dest_key)

    if observed_dest_keys != set(pair_by_dest):
        missing_destinations = sorted(set(pair_by_dest) - observed_dest_keys)
        raise RuntimeError(
            f"from_key {from_key} is missing paths for destinations {missing_destinations}"
        )

    if not keep_intermediates:
        for dataset in (source_fc, destination_fc, path_fc, dist_path, backdir_path):
            delete_dataset_if_exists(dataset)
    return sorted(group_results, key=lambda row: int(row["to_key"]))


def main() -> int:
    args = parse_args()
    project_paths_path = resolve_path(REPO_ROOT, args.project_paths)
    ensure_path_exists(project_paths_path, "Project paths config")
    paths_cfg = read_yaml(project_paths_path)

    root_dir = REPO_ROOT
    phase4_root_dir = resolve_path(root_dir, str(paths_cfg["outputs"]["phase4_root"]))
    phase4_lcp_dir = resolve_path(root_dir, str(paths_cfg["outputs"]["phase4_lcp"]))

    gdb_path = (
        resolve_path(root_dir, args.gdb_path)
        if args.gdb_path
        else resolve_path(phase4_root_dir, "gdb/phase4_lcp.gdb")
    )
    resistance_raster = resolve_path(root_dir, args.resistance_raster)
    nodes_points = resolve_dataset_path(gdb_path, args.nodes_points, DEFAULT_NODES_NAME)
    pairs_table = resolve_dataset_path(gdb_path, args.pairs_table, DEFAULT_PAIRS_NAME)

    ensure_path_exists(gdb_path, "Phase4 LCP geodatabase")
    if not arcpy.Exists(nodes_points):
        raise FileNotFoundError(
            f"nodes_lcp_points does not exist: {nodes_points}. Run 01_prepare_lcp_workspace.py first."
        )
    if not arcpy.Exists(pairs_table):
        raise FileNotFoundError(
            f"directional_pairs_lcp does not exist: {pairs_table}. Run 01_prepare_lcp_workspace.py first."
        )

    checkout_spatial_analyst()
    spatial_ref = validate_resistance_raster(resistance_raster)
    configure_environment(resistance_raster, spatial_ref)

    node_lookup = load_node_lookup(nodes_points)
    pair_groups, total_pairs = load_pair_groups(pairs_table)
    for from_key, group_records in pair_groups.items():
        if from_key not in node_lookup:
            raise ValueError(f"from_key {from_key} from pairs table is missing in nodes_lcp_points")
        for record in group_records:
            if int(record["to_key"]) not in node_lookup:
                raise ValueError(
                    f"to_key {record['to_key']} from pairs table is missing in nodes_lcp_points"
                )

    phase4_lcp_dir.mkdir(parents=True, exist_ok=True)
    final_paths_fc = create_final_paths_fc(gdb_path, args.run_id, spatial_ref)
    scratch_workspace = arcpy.env.scratchGDB
    log(f"Using scratchGDB: {scratch_workspace}")
    log(f"Writing final paths to: {final_paths_fc}")

    all_results: list[dict[str, object]] = []
    for from_key, group_records in pair_groups.items():
        group_results = run_group_lcp(
            run_id=args.run_id,
            resistance_raster=resistance_raster,
            scratch_workspace=scratch_workspace,
            spatial_ref=spatial_ref,
            from_key=from_key,
            group_records=group_records,
            node_lookup=node_lookup,
            final_paths_fc=final_paths_fc,
            keep_intermediates=args.keep_intermediates,
        )
        all_results.extend(group_results)

    all_results.sort(key=lambda row: (int(row["from_key"]), int(row["to_key"])))

    final_count = count_rows(final_paths_fc)
    if final_count != total_pairs:
        raise RuntimeError(
            f"Final paths feature class row count mismatch: expected {total_pairs}, got {final_count}"
        )
    if len(all_results) != total_pairs:
        raise RuntimeError(
            f"Internal result count mismatch: expected {total_pairs}, got {len(all_results)}"
        )

    pair_ids = [row["pair_id"] for row in all_results]
    if len(pair_ids) != len(set(pair_ids)):
        raise RuntimeError("Duplicate pair_id detected in batch output.")

    cost_matrix_rows = [
        {
            "run_id": row["run_id"],
            "pair_id": row["pair_id"],
            "from_node": row["from_node"],
            "to_node": row["to_node"],
            "from_key": row["from_key"],
            "to_key": row["to_key"],
            "lat_gap_deg": row["lat_gap_deg"],
            "lcp_cost": row["lcp_cost"],
        }
        for row in all_results
    ]
    edges_rows = list(all_results)

    cost_matrix_path = phase4_lcp_dir / f"lcp_cost_matrix_{args.run_id}.csv"
    edges_path = phase4_lcp_dir / f"edges_lcp_{args.run_id}.csv"
    write_csv(
        cost_matrix_path,
        ["run_id", "pair_id", "from_node", "to_node", "from_key", "to_key", "lat_gap_deg", "lcp_cost"],
        cost_matrix_rows,
    )
    write_csv(
        edges_path,
        [
            "run_id",
            "pair_id",
            "from_node",
            "to_node",
            "from_key",
            "to_key",
            "lat_gap_deg",
            "lcp_cost",
            "path_length_m",
        ],
        edges_rows,
    )

    log(f"Wrote cost matrix CSV: {cost_matrix_path}")
    log(f"Wrote edge CSV: {edges_path}")
    log(f"Completed {args.run_id} with {total_pairs} directed paths.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:  # pragma: no cover - ArcPy CLI entry point
        log(f"ERROR: {exc}")
        raise
