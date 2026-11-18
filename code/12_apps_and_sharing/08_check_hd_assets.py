#!/usr/bin/env python3
"""Validate complete per-tissue Stage 07 assets and publish a Stage 08 manifest.

Image checks cover headers and registration metadata, not visual alignment.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import ctypes
import errno
import hashlib
import json
import math
import os
from pathlib import Path
import re
import struct
import tempfile
import zlib

import numpy as np
from shapely.errors import ShapelyError
from shapely.geometry import shape
import tifffile


APP_DATA = Path("processed-data/12_apps_and_sharing")
MAPPING = Path("raw-data/sample_info/hd_basic_info_split.csv")
CELL_FIELDS = ("key", "sample_id", "array_row", "array_col", "bin_count", "x", "y")
QC_FIELDS = ("key", "sample_id", "status", "detail", "residual_px")
SUMMARY_FIELDS = (
    "sample_id", "total_count", "count", "excluded_count", "max_residual_px", "mpp",
    "width", "height", "pyramid_levels", "lowres_width", "lowres_height", "lowres_scale_factor",
)
IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")
METADATA_TOL = 1e-8
SCALE_TOL = 1e-3
MAX_RESIDUAL = 2.0


def fail(message):
    raise ValueError(message)


def csv_rows(path, fields):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = csv.DictReader(handle, strict=True)
        header = rows.fieldnames or []
        if not set(fields).issubset(header) or len(set(header)) != len(header):
            fail(f"{path} must have unique columns including {', '.join(fields)}")
        for row in rows:
            if None in row or None in row.values():
                fail(f"{path}:{rows.line_num}: malformed CSV row")
            yield row


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_json(path):
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def finite_number(value, label):
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        fail(f"Invalid {label}: {value!r}")
    if isinstance(value, bool) or not math.isfinite(number):
        fail(f"Invalid {label}: {value!r}")
    return number


def manifest_number(value, label):
    if type(value) not in (int, float):
        fail(f"Expected a numeric manifest {label}: {value!r}")
    return finite_number(value, label)


def read_cells(path, samples):
    groups = {sample: {} for sample in samples}
    seen = set()
    for row in csv_rows(path, CELL_FIELDS):
        key, sample = row["key"], row["sample_id"]
        if not key.strip() or key in seen:
            fail(f"Blank or duplicate key in Stage 06 export: {key!r}")
        if sample not in groups:
            fail(f"Unexpected Stage 06 sample: {sample!r}")
        seen.add(key)
        values = tuple(finite_number(row[field], f"{field} for {key}") for field in CELL_FIELDS[2:])
        if values[2] <= 0 or not values[2].is_integer():
            fail(f"Invalid bin_count for {key}")
        groups[sample][key] = values
    missing = [sample for sample, rows in groups.items() if not rows]
    if missing:
        fail(f"Stage 06 export is missing mapped samples: {', '.join(missing)}")
    return groups


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def absolute_path(value, label):
    if not isinstance(value, str) or not Path(value).is_absolute():
        fail(f"Expected an absolute path for {label}: {value!r}")
    return Path(value)


def task_asset(record, field, directory):
    path = absolute_path(record.get(field), field).resolve()
    if not path.is_relative_to(directory.resolve()) or not path.is_file():
        fail(f"{field} must be an existing file in its Stage 07 task directory: {path}")
    return path


def read_task(directory, sample, cells, cells_digest):
    path = directory / "manifest.json"
    if not path.is_file():
        fail(f"Missing per-sample Stage 07 manifest: {path}. Rerun the Stage 07 array; "
             "use a fresh --assets-dir if the existing directory contains legacy flat outputs.")
    manifest = read_json(path)
    if (not isinstance(manifest, dict) or type(manifest.get("schema_version")) is not int
            or manifest["schema_version"] != 1 or manifest.get("check_only") is not False):
        fail(f"Expected a non-check-only version 1 task manifest: {path}")
    records = manifest.get("samples")
    if (not isinstance(records, list) or len(records) != 1 or not isinstance(records[0], dict)
            or records[0].get("sample_id") != sample):
        fail(f"Expected exactly one sample record for {sample} in {path}")
    record = records[0]
    if record.get("geometry_written") is not True or record.get("image_written") is not True:
        fail("Stage 07 task must have written both geometry and images")
    if record.get("error"):
        fail(f"Stage 07 recorded an error: {record['error']}")
    source = absolute_path(manifest.get("cells"), "source cells").resolve()
    # Accept a relocated export only if the task identifies the same bytes.
    fingerprints = [obj["cells_sha256"] for obj in (manifest, record) if "cells_sha256" in obj]
    if (any(not isinstance(value, str) or value.lower() != cells_digest for value in fingerprints)
            or (not fingerprints and source != cells and (not source.is_file() or sha256(source) != cells_digest))):
        fail(f"Stage 07 was not run against the current Stage 06 export: {source}; rerun the task")
    return record


def validate_matching_qc(path, sample, expected, record, max_residual):
    seen, matched, excluded = set(), set(), []
    status_counts = Counter()
    max_inlier = -1.0
    for row in csv_rows(path, QC_FIELDS):
        key = row["key"]
        if row["sample_id"] != sample or key not in expected or key in seen:
            fail(f"Unexpected sample/key or duplicate QC key at {path}: {row['sample_id']}/{key}")
        seen.add(key)
        status = row["status"]
        if not IDENTIFIER.fullmatch(status) or status == "pending":
            fail(f"Missing or unfinished QC status for {key}: {status!r}")
        status_counts[status] += 1
        residual = None
        if row["residual_px"] != "":
            residual = finite_number(row["residual_px"], f"QC residual_px for {key}")
            if residual < 0:
                fail(f"Negative QC residual for {key}")
            if residual <= MAX_RESIDUAL:
                max_inlier = max(max_inlier, residual)
        if status == "matched":
            if residual is None or residual > MAX_RESIDUAL:
                fail(f"Matched key {key} has no residual or exceeds {MAX_RESIDUAL:g} px")
            matched.add(key)
        else:
            excluded.append({field: row[field] for field in QC_FIELDS})
    require_same_keys(seen, expected.keys(), "matching_qc.csv and Stage 06 export")
    if not matched:
        fail("Stage 07 did not match any cells")
    for field, observed in (("count", len(matched)), ("excluded_count", len(excluded))):
        if type(record.get(field)) is not int or record[field] != observed:
            fail(f"Manifest {field} disagrees with matching QC ({observed})")
    if "status_counts" in record and record["status_counts"] != dict(status_counts):
        fail("Manifest status_counts disagree with matching QC")
    # Stage 07 records the maximum affine inlier before polygon exclusions.
    if not math.isclose(max_inlier, max_residual, rel_tol=0, abs_tol=METADATA_TOL):
        fail(f"Manifest max_residual_px ({max_residual}) disagrees with matching QC ({max_inlier})")
    return matched, excluded


def require_same_keys(actual, expected, label):
    if actual != expected:
        missing, extra = expected - actual, actual - expected
        fail(f"Key mismatch between {label}: {len(missing)} missing, {len(extra)} unexpected "
             f"(examples: {min(missing, default='-')}, {min(extra, default='-')})")


def validate_matched_cells(path, sample, expected, matched):
    seen = set()
    for row in csv_rows(path, CELL_FIELDS):
        key = row["key"]
        if row["sample_id"] != sample or key not in matched or key in seen:
            fail(f"Unexpected sample/key or duplicate matched CSV key at {path}: {row['sample_id']}/{key}")
        seen.add(key)
        for field, current in zip(CELL_FIELDS[2:], expected[key]):
            value = finite_number(row[field], f"{field} for {key}")
            tol = 0 if field == "bin_count" else METADATA_TOL
            if abs(value - current) > tol:
                fail(f"Stale matched metadata ({field}) for {key}; rerun the Stage 07 task")
    require_same_keys(seen, matched, "matched cells CSV and matching QC")


def validate_geojson(path, sample, matched):
    data = read_json(path)
    if (not isinstance(data, dict) or data.get("type") != "FeatureCollection"
            or not isinstance(data.get("features"), list) or not data["features"]):
        fail(f"Expected a nonempty GeoJSON FeatureCollection: {path}")
    seen = set()
    for feature in data["features"]:
        if not isinstance(feature, dict) or feature.get("type") != "Feature":
            fail(f"Invalid GeoJSON feature in {path}")
        props, geometry = feature.get("properties"), feature.get("geometry")
        key = props.get("key") if isinstance(props, dict) else None
        if not isinstance(key, str) or props.get("sample_id") != sample or key not in matched or key in seen:
            fail(f"Unexpected sample/key or duplicate GeoJSON key in {path}: {key!r}")
        seen.add(key)
        if not isinstance(geometry, dict) or geometry.get("type") not in ("Polygon", "MultiPolygon"):
            fail(f"Expected a Polygon or MultiPolygon for {key} in {path}")
        try:
            polygon = shape(geometry)
            valid = not polygon.is_empty and polygon.is_valid and np.isfinite(polygon.bounds).all()
        except (ShapelyError, TypeError, ValueError, KeyError) as exc:
            raise ValueError(f"Invalid polygon for {key} in {path}") from exc
        if not valid:
            fail(f"Invalid or empty polygon for {key} in {path}")
    require_same_keys(seen, matched, "GeoJSON and matching QC")


def positive_int(record, field):
    value = record.get(field)
    if type(value) is not int or value <= 0:
        fail(f"Expected positive integer {field}; got {value!r}")
    return value


def validate_registration(record):
    if record.get("y_direction") != "down":
        fail("Manifest y_direction must be 'down'")
    width, height = (positive_int(record, field) for field in ("width", "height"))
    extent = record.get("extent")
    if not isinstance(extent, list) or len(extent) != 4:
        fail("Manifest must have a four-coordinate extent")
    xmin, ymin, xmax, ymax = (manifest_number(value, "extent coordinate") for value in extent)
    if not np.allclose((xmax - xmin, ymax - ymin), (width, height), rtol=0, atol=METADATA_TOL):
        fail("Manifest extent does not agree with image width/height")
    affine = record.get("affine")
    if (not isinstance(affine, list) or len(affine) != 2
            or any(not isinstance(row, list) or len(row) != 3 for row in affine)):
        fail("Expected a 2-by-3 affine matrix")
    matrix = np.asarray([[manifest_number(value, "affine coefficient") for value in row] for row in affine])
    singular = np.linalg.svd(matrix[:, :2], compute_uv=False)
    if not np.allclose(singular, 1, atol=SCALE_TOL, rtol=0):
        fail(f"Affine singular values are not near unit scale: {singular}")
    residual = manifest_number(record.get("max_residual_px"), "max_residual_px")
    if not 0 <= residual <= MAX_RESIDUAL:
        fail(f"max_residual_px must be within [0, {MAX_RESIDUAL:g}]")
    if manifest_number(record.get("mpp"), "mpp") <= 0:
        fail("mpp must be positive")
    return width, height, residual


def tiff_levels(path, width, height):
    with tifffile.TiffFile(path) as tif:
        if not tif.is_ome or len(tif.series) != 1 or len(tif.series[0].levels) < 2:
            fail(f"Expected a single OME-TIFF pyramid with at least two levels: {path}")
        previous = (width, height)
        levels = tif.series[0].levels
        for index, level in enumerate(levels):
            page = level.pages[0]
            size = (page.imagewidth, page.imagelength)
            orientation = page.tags.get("Orientation")
            if not page.is_tiled or (orientation is not None and orientation.value != 1):
                fail(f"Expected tiled, top-left oriented TIFF level {index}: {path}")
            if (index == 0 and size != previous) or (
                index > 0 and (size == previous or any(a > b for a, b in zip(size, previous)))
            ):
                fail(f"Invalid TIFF dimensions at pyramid level {index}: {path}")
            previous = size
        return len(levels)


def png_dimensions(path):
    # Validate the PNG container and dimensions without decoding pixel data.
    with path.open("rb") as handle:
        header = handle.read(33)
        if len(header) != 33 or header[:16] != b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR":
            fail(f"Invalid PNG header: {path}")
        width, height = struct.unpack_from(">II", header, 16)
        crc, = struct.unpack_from(">I", header, 29)
        if not (0 < width < 2**31 and 0 < height < 2**31) or crc != zlib.crc32(header[12:29]):
            fail(f"Invalid PNG IHDR chunk: {path}")
        seen_data = False
        while chunk := handle.read(8):
            if len(chunk) != 8:
                break
            length, kind = struct.unpack(">I4s", chunk)
            checksum = zlib.crc32(kind)
            remaining = length
            while remaining:
                block = handle.read(min(remaining, 64 * 1024))
                if not block:
                    fail(f"Truncated PNG chunk: {path}")
                checksum = zlib.crc32(block, checksum)
                remaining -= len(block)
            if handle.read(4) != struct.pack(">I", checksum):
                fail(f"Missing or corrupt PNG chunk checksum: {path}")
            seen_data |= kind == b"IDAT" and length > 0
            if kind == b"IEND":
                if seen_data and length == 0 and not handle.read(1):
                    return width, height
                break
        fail(f"Incomplete PNG image: {path}")


def validate_sample(directory, sample, cells, cells_digest, expected):
    record = read_task(directory, sample, cells, cells_digest)
    paths = {field: task_asset(record, field, directory) for field in ("cells", "geojson", "image", "lowres")}
    width, height, residual = validate_registration(record)
    matched, excluded = validate_matching_qc(directory / "matching_qc.csv", sample, expected, record, residual)
    validate_matched_cells(paths["cells"], sample, expected, matched)
    validate_geojson(paths["geojson"], sample, matched)
    levels = tiff_levels(paths["image"], width, height)
    low_width, low_height = png_dimensions(paths["lowres"])
    scale = manifest_number(record.get("lowres_scale_factor"), "lowres_scale_factor")
    if not 0 < scale <= 1:
        fail("lowres_scale_factor must be within (0, 1]")
    for axis, full, low in (("width", width, low_width), ("height", height, low_height)):
        field = f"lowres_{axis}"
        if (low > full or abs(low - full * scale) > 1
                or positive_int(record, field) != low):
            fail(f"Lowres PNG {axis} disagrees with the manifest/fullres scale")
    summary = {field: record[field] for field in (
        "sample_id", "count", "excluded_count", "max_residual_px", "mpp", "width", "height", "lowres_scale_factor"
    )}
    summary.update(total_count=len(expected), pyramid_levels=levels,
                   lowres_width=low_width, lowres_height=low_height)
    return record, summary, excluded


def publish(stage, output):
    # On Linux renameat2 avoids the check/rename race even if another run creates
    # an empty output directory after our initial existence check.
    libc = ctypes.CDLL(None, use_errno=True)
    rename = libc.renameat2
    rename.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint]
    rename.restype = ctypes.c_int
    at_fdcwd, rename_noreplace = -100, 1
    if rename(at_fdcwd, os.fsencode(stage), at_fdcwd, os.fsencode(output), rename_noreplace) != 0:
        error = ctypes.get_errno()
        if error not in (errno.EINVAL, errno.EOPNOTSUPP, errno.ENOSYS):
            raise OSError(error, os.strerror(error), str(output))
        # NFS may not support RENAME_NOREPLACE. Reserve the destination with
        # exclusive mkdir and publish the manifest only after its companion files.
        # Readers must use manifest.json as the completion marker on this path.
        output.mkdir()
        moved = []
        try:
            for name in ("asset_summary.csv", "excluded_cells.csv", "manifest.json"):
                (stage / name).rename(output / name)
                moved.append(name)
        except OSError:
            for name in reversed(moved):
                (output / name).rename(stage / name)
            output.rmdir()
            raise
        stage.rmdir()


def run(root, assets_dir, cells, output):
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Output already exists; choose a fresh --output-dir: {output}")
    cells = cells.resolve()
    samples = [row["tissue_id"] for row in csv_rows(root / MAPPING, ("tissue_id",))]
    if not samples or len(set(samples)) != len(samples) or any(not IDENTIFIER.fullmatch(s) for s in samples):
        fail(f"Expected nonempty, unique tissue IDs in {root / MAPPING}")
    cells_digest = sha256(cells)
    groups = read_cells(cells, samples)
    records, summaries, exclusions = [], [], []
    for sample in sorted(samples):
        try:
            record, summary, excluded = validate_sample(assets_dir / sample, sample, cells, cells_digest, groups[sample])
        except (OSError, ValueError, csv.Error, np.linalg.LinAlgError) as exc:
            raise ValueError(f"{sample}: {exc}") from exc
        records.append(record)
        summaries.append(summary)
        exclusions.extend(excluded)
    if sha256(cells) != cells_digest:
        fail("Stage 06 export changed during collection; retry with a stable export")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".hd-collection-", dir=output.parent) as temp:
        stage = Path(temp) / "collection"
        stage.mkdir()
        with (stage / "manifest.json").open("w", encoding="utf-8") as handle:
            json.dump({"schema_version": 1, "check_only": False, "cells": str(cells),
                       "cells_sha256": cells_digest, "samples": records}, handle, indent=2, allow_nan=False)
            handle.write("\n")
        write_csv(stage / "asset_summary.csv", SUMMARY_FIELDS, summaries)
        write_csv(stage / "excluded_cells.csv", QC_FIELDS, exclusions)
        publish(stage, output)
    return summaries


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--assets-dir", type=Path, help="Parent of Stage 07 per-sample task directories")
    parser.add_argument("--cells", type=Path, help="Current Stage 06 cells CSV")
    parser.add_argument("--output-dir", type=Path, help="Fresh Stage 08 output directory (must not exist)")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    assets = args.assets_dir or root / APP_DATA / "07_prep_hd_assets"
    cells = args.cells or root / APP_DATA / "06_export_hd_cells/cells.csv"
    output = args.output_dir or root / APP_DATA / "08_check_hd_assets"
    try:
        summaries = run(root, assets, cells, output)
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(f"Validated {len(summaries)} samples: {sum(row['count'] for row in summaries):,} matched, "
          f"{sum(row['excluded_count'] for row in summaries):,} excluded. Wrote {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
