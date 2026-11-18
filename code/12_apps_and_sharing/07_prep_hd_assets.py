#!/usr/bin/env python3
"""Register Visium HD nuclear outlines and full H&E captures to split SPE coordinates.

Each array task publishes one fresh sample directory atomically. Use --sample
to run a single tissue piece outside SLURM.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
from urllib.parse import quote
from xml.sax.saxutils import escape

import h5py
import numpy as np
from scipy.sparse import load_npz
from shapely.affinity import affine_transform
from shapely.geometry import MultiPolygon, box, mapping
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
import tifffile


CELL_FIELDS = ("key", "sample_id", "array_row", "array_col", "bin_count", "x", "y")
QC_FIELDS = ("key", "sample_id", "status", "detail", "residual_px")
APP_DATA = Path("processed-data/12_apps_and_sharing")
ASSET_STAGE = "07_prep_hd_assets"
SAMPLE_TABLE = Path("raw-data/sample_info/hd_basic_info_split.csv")
BIN2CELL = Path("processed-data/09_HD_cell_level/new_samples2")
LOWRES_LONG_SIDE = 1200
HE_MPP = 0.3
HE_CROP_BUFFER = 150
MAX_RESIDUAL = 2.0
SCALE_TOL = 1e-3
ARRAY_TOL = 1e-6
IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")
CELL_KEY = re.compile(r"([1-9][0-9]*)_(H1-[A-Za-z0-9]+_[A-Za-z0-9]+_[0-9]{4})\Z")


def select_sample(root, override, task_id):
    if override is not None:
        if not IDENTIFIER.fullmatch(override):
            raise ValueError(f"Invalid --sample: {override!r}")
        return override
    if task_id is None:
        return None
    if not re.fullmatch(r"(?:[1-9]|10)", task_id):
        raise ValueError(f"SLURM_ARRAY_TASK_ID must be 1..10, got {task_id!r}")
    with (root / SAMPLE_TABLE).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if "tissue_id" not in (reader.fieldnames or []):
            raise ValueError(f"{SAMPLE_TABLE} must have a tissue_id column")
        samples = [row["tissue_id"] for row in reader]
    if (len(samples) != 10 or len(set(samples)) != 10 or
            not all(IDENTIFIER.fullmatch(sample or "") for sample in samples)):
        raise ValueError(f"{SAMPLE_TABLE} must have ten unique, valid tissue IDs")
    return samples[int(task_id) - 1]


def cells_provenance(cells, stat):
    digest = hashlib.sha256()
    with cells.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"path": str(cells), "size_bytes": stat.st_size,
            "mtime_ns": str(stat.st_mtime_ns), "sha256": digest.hexdigest()}


def file_identity(stat):
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@dataclass
class Match:
    row: dict
    label: int | None = None
    capture: str | None = None
    index: int | None = None
    status: str = "pending"
    detail: str = ""
    residual_px: float | None = None

    def reject(self, status, detail):
        self.status, self.detail = status, detail

    def qc(self):
        return {
            "key": self.row["key"], "sample_id": self.row["sample_id"],
            "status": self.status, "detail": self.detail,
            "residual_px": self.residual_px,
        }


def read_cells(path, sample):
    groups = defaultdict(list)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not set(CELL_FIELDS).issubset(reader.fieldnames or []):
            raise ValueError(f"{path} must have columns {', '.join(CELL_FIELDS)}")
        for row in reader:
            if sample is not None and row["sample_id"] != sample:
                continue
            if not IDENTIFIER.fullmatch(row["sample_id"] or ""):
                raise ValueError(f"Invalid sample_id at CSV line {reader.line_num}")
            match = Match({name: row[name] for name in CELL_FIELDS})
            groups[row["sample_id"]].append(match)
            parsed = CELL_KEY.fullmatch(row["key"] or "")
            if parsed is None:
                match.reject("invalid_key", "Expected <positive label>_<capture ID>")
                continue
            match.label, match.capture = int(parsed[1]), parsed[2]
            piece = re.fullmatch(r"Br([0-9]{4})_[12]", row["sample_id"])
            if piece and not match.capture.endswith("_" + piece[1]):
                match.reject("capture_tissue_mismatch", f"key capture is {match.capture}")
                continue
            try:
                values = np.asarray([float(row[name]) for name in CELL_FIELDS[2:]])
                if not np.isfinite(values).all() or values[2] <= 0 or values[2] % 1:
                    raise ValueError
            except (TypeError, ValueError):
                match.reject("invalid_cell_metadata", "Nonfinite coordinates or invalid bin_count")
    if not groups:
        raise ValueError(f"No cells found in {path} for sample filter {sample!r}")
    key_counts = Counter(m.row["key"] for group in groups.values() for m in group)
    for group in groups.values():
        for m in group:
            if m.status == "pending" and key_counts[m.row["key"]] > 1:
                m.reject("duplicate_key", "Key occurs more than once in selected cells")
        if len({m.capture for m in group if m.status == "pending"}) > 1:
            for m in group:
                if m.status == "pending":
                    m.reject("multiple_captures", "A tissue piece must correspond to one capture")
    return groups


def h5_string(value):
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def primary_indices(obs):
    source = obs["labels_joint_source"]
    if isinstance(source, h5py.Group):
        categories = list(map(h5_string, source["categories"][:]))
        return source["codes"][:] == categories.index("primary")
    return np.asarray([h5_string(v) == "primary" for v in source[:]])


class Capture:
    """Only H5AD metadata are accessed; neither X nor embedded images are read."""

    def __init__(self, root, capture):
        self.capture_id = capture
        base = root / BIN2CELL
        self.aggregate = base / f"{capture}.h5ad"
        self.pre = base / f"{capture}_pre_bin2cell.h5ad"
        self.mask_path = base / "stardist" / f"he_{capture}.npz"
        self.mask_image_path = self.mask_path.with_suffix(".tiff")
        self.raw = root / "raw-data/images/vis-hd" / f"{capture}.tif"
        spatial_path = f"uns/spatial/{capture}"
        with h5py.File(self.aggregate) as handle:
            obs = handle["obs"]
            keys = list(map(h5_string, obs["_index"][:]))
            self.index = {key: i for i, key in enumerate(keys)}
            if len(self.index) != len(keys):
                raise ValueError(f"Duplicate aggregate IDs in {self.aggregate}")
            self.array_row = obs["array_row"][:]
            self.array_col = obs["array_col"][:]
            self.bin_count = obs["bin_count"][:]
            self.primary = primary_indices(obs)
            self.xy = handle["obsm/spatial"][:]
            cropped = handle["obsm/spatial_cropped_150_buffer"][:]
            delta = self.xy - cropped
            self.offset = np.rint(delta[0])
            if not np.allclose(delta, self.offset, atol=1e-5, rtol=0):
                raise ValueError(f"Inconsistent crop offsets in {self.aggregate}")
            scales = handle[f"{spatial_path}/scalefactors"]
            self.scale = float(scales["tissue_0.3_mpp_150_buffer_scalef"][()])
            self.mpp = float(scales["microns_per_pixel"][()])
            if not (self.scale > 0 and np.isclose(self.scale * HE_MPP, self.mpp)):
                raise ValueError(f"Inconsistent mask scale in {self.aggregate}")
            image_path = handle.get(f"{spatial_path}/metadata/source_image_path")
            if image_path is not None and Path(h5_string(image_path[()])).name != self.raw.name:
                raise ValueError(f"Source image name differs from aggregate metadata: {self.raw}")
        with tifffile.TiffFile(self.raw) as tif:
            page = tif.pages[0]
            orientation = page.tags.get("Orientation")
            if orientation is not None and orientation.value != 1:
                raise ValueError(f"Unsupported non-top-left TIFF orientation in {self.raw}")
            self.width, self.height = page.imagewidth, page.imagelength
        self.mask = load_npz(self.mask_path).tocsr()
        if not np.issubdtype(self.mask.dtype, np.integer) or not self.mask.has_canonical_format:
            raise ValueError(f"Expected a canonical integer sparse label mask: {self.mask_path}")
        self.recorded_mask_path = None
        self.mask_path_status = "not_recorded"
        self.mask_geometry = None

    def set_mask_geometry(self, spatial_min, spatial_max):
        """Recover optical mask pixel edges from the original crop and saved resize."""
        if not (np.isfinite(spatial_min).all() and np.isfinite(spatial_max).all()):
            raise ValueError(f"Cannot reconstruct crop from empty or nonfinite spatial coordinates: {self.pre}")
        # bin2cell gets integer extrema (truncation), adds the fullres buffer,
        # then slices the raw image with exclusive stops clipped by NumPy.
        lo = np.maximum(spatial_min.astype(int) - HE_CROP_BUFFER, 0)
        hi = np.minimum(spatial_max.astype(int) + HE_CROP_BUFFER, [self.width, self.height])
        size = hi - lo
        if not np.array_equal(lo, self.offset) or np.any(size <= 0):
            raise ValueError(f"Reconstructed crop disagrees with H5AD: {self.pre}")
        with tifffile.TiffFile(self.mask_image_path) as tif:
            resized = np.array([tif.pages[0].imagewidth, tif.pages[0].imagelength])
        # scaled_he_image passes int(crop_size * nominal_scale) to OpenCV.
        # The resulting optical sampling pitch is generally different per axis.
        if (not np.array_equal(resized, (size * self.scale).astype(int))
                or not np.array_equal(resized, self.mask.shape[::-1])):
            raise ValueError(f"Crop resize dimensions disagree with the saved H&E or label mask: {self.mask_image_path}")
        self.mask_geometry = {
            "source_crop_bounds": [*lo.tolist(), *hi.tolist()],  # exclusive right/bottom slice indices
            "resized_shape_xy": resized.tolist(),
            "fullres_edge_origin_xy": (lo - 0.5).tolist(),
            "fullres_px_per_mask_px_xy": (size / resized).tolist(),
        }

    def match_aggregate(self, matches):
        for m in matches:
            idx = self.index.get(str(m.label))
            if idx is None:
                m.reject("missing_aggregate_id", "Cell ID absent from aggregate obs/_index")
                continue
            m.index = idx
            fields = (("array_row", self.array_row[idx], ARRAY_TOL),
                      ("array_col", self.array_col[idx], ARRAY_TOL),
                      ("bin_count", self.bin_count[idx], 0))
            details = [f"{name}: SPE={m.row[name]}, H5AD={observed}"
                       for name, observed, tolerance in fields
                       if not np.isclose(float(m.row[name]), observed, rtol=0, atol=tolerance)]
            if details:
                m.reject("aggregate_metadata_mismatch", "; ".join(details))
            elif not self.primary[idx]:
                m.reject("not_primary", "Aggregate label is not nuclear (primary)")

    def validate_mask(self, matches):
        """Check every selected cell's pre-aggregation bins against the current mask.

        The H5ADs can record a stale new_samples/ path even after a new run.
        Prove per-label linkage directly: the pre-aggregation bins must recreate
        the aggregate metadata, and mask lookup must reproduce labels_he at the
        original bin positions. Expanded-only bins legitimately return zero.
        """
        matches = [m for m in matches if m.status == "pending"]
        with h5py.File(self.pre) as handle:
            path = handle.get("uns/bin2cell/labels_npz_paths/labels_he")
            if path is not None:
                recorded = Path(h5_string(path[()]))
                self.recorded_mask_path = str(recorded)
                if recorded.resolve() == self.mask_path.resolve():
                    self.mask_path_status = "same_path"
                elif recorded.name == self.mask_path.name:
                    self.mask_path_status = "different_path_bin_validation_required"
                else:
                    self.mask_path_status = "incompatible_path"
                    for m in matches:
                        m.reject("mask_path_mismatch", f"pre-H5AD records {recorded}")
                    return
            if not matches:
                return
            obs = handle["obs"]
            joint = obs["labels_joint"]
            slots = {m.label: i for i, m in enumerate(matches)}
            lookup = np.full(max(slots) + 1, -1, dtype=np.int32)
            for label, slot in slots.items():
                lookup[label] = slot
            n = len(matches)
            totals = np.zeros((8, n), dtype=float)
            spatial = handle["obsm/spatial"]
            spatial_min, spatial_max = np.full(2, np.inf), np.full(2, -np.inf)
            for start in range(0, len(joint), 400_000):
                chunk = slice(start, start + 400_000)
                xy = spatial[chunk]
                spatial_min = np.minimum(spatial_min, xy.min(axis=0))
                spatial_max = np.maximum(spatial_max, xy.max(axis=0))
                labels = joint[chunk]
                keep = (labels > 0) & (labels < lookup.size)
                keep[keep] = lookup[labels[keep]] >= 0
                if not keep.any():
                    continue
                slot = lookup[labels[keep]]
                rows = obs["array_row"][chunk][keep]
                cols = obs["array_col"][chunk][keep]
                he = obs["labels_he"][chunk][keep]
                # Label assignment uses nominal scale and truncation (floor for
                # nonnegative crop coordinates), not optical resize geometry.
                xy = xy[keep]
                pixel = ((xy - self.offset) * self.scale).astype(np.int64)
                x, y = pixel.T
                inside = ((x >= 0) & (x < self.mask.shape[1]) &
                          (y >= 0) & (y < self.mask.shape[0]))
                found = np.zeros_like(he)
                found[inside] = np.asarray(self.mask[y[inside], x[inside]]).ravel()
                disagreement = (~inside) | (found != he) | ((he > 0) & (he != labels[keep]))
                totals[0] += np.bincount(slot, minlength=n)
                for i, weights in enumerate((rows, cols, xy[:, 0], xy[:, 1],
                                             disagreement, he > 0, ~inside), 1):
                    totals[i] += np.bincount(slot, weights, minlength=n)
            self.set_mask_geometry(spatial_min, spatial_max)
        for m, values in zip(matches, totals.T):
            count, row, col, x, y, disagreement, nuclear, outside = values
            i = m.index
            if count != self.bin_count[i] or count == 0 or not np.allclose(
                np.array([row, col, x, y]) / count,
                [self.array_row[i], self.array_col[i], *self.xy[i]],
                atol=ARRAY_TOL, rtol=0,
            ):
                m.reject("pre_aggregate_mismatch",
                         f"pre-H5AD bins={int(count)}, aggregate bins={self.bin_count[i]}; "
                         "expected the same array and spatial centroids")
            elif disagreement or not nuclear:
                m.reject("mask_bins_mismatch", f"disagreeing bins={int(disagreement)}; out of mask={int(outside)}; nuclear bins={int(nuclear)}")


def fit_affine(source, target, max_residual=MAX_RESIDUAL):
    """Fit SPE coordinates from fullres pixel-center coordinates; verify near-isometry."""
    source, target = np.asarray(source, dtype=float), np.asarray(target, dtype=float)
    if (source.shape != target.shape or source.ndim != 2 or source.shape[1] != 2
            or len(source) < 3 or not (np.isfinite(source).all() and np.isfinite(target).all())):
        raise ValueError("Affine fit requires at least three finite coordinate pairs")
    center = source.mean(axis=0)
    design = np.column_stack((source - center, np.ones(len(source))))
    inliers = np.ones(len(source), dtype=bool)
    for _ in range(30):
        beta, _, rank, _ = np.linalg.lstsq(design[inliers], target[inliers], rcond=None)
        if rank != 3:
            raise ValueError("Affine fit requires noncollinear points")
        residuals = np.linalg.norm(design @ beta - target, axis=1)
        errors = residuals[inliers]
        if float(errors.max()) <= max_residual:
            break
        median = np.median(errors)
        mad = np.median(np.abs(errors - median))
        cutoff = max(max_residual, median + 5 * 1.4826 * mad)
        # If a high-leverage outlier skews the initial fit, trim the largest
        # residual when the MAD threshold alone does not remove any point.
        keep = inliers & (residuals <= cutoff)
        if np.array_equal(keep, inliers):
            keep[np.argmax(np.where(inliers, residuals, -1))] = False
        if keep.sum() < max(3, len(source) // 2 + 1):
            raise ValueError("Affine fit does not have a majority consensus within 2 pixels")
        inliers = keep
    else:
        raise ValueError("Affine outlier trimming did not converge")
    matrix = beta[:2].T
    translation = beta[2] - matrix @ center
    singular = np.linalg.svd(matrix, compute_uv=False)
    if not np.allclose(singular, 1, atol=SCALE_TOL, rtol=0):
        raise ValueError(f"Affine fit is not a rotation/reflection: singular values {singular}")
    return matrix, translation, residuals <= max_residual, residuals


def raster_extent(width, height, matrix, translation):
    """Integer enclosing extent of source pixel edges in the SPE frame."""
    corners = np.array([[0, 0], [width, 0], [0, height], [width, height]]) - 0.5
    transformed = corners @ matrix.T + translation
    # Ignore machine precision jitter at exact integer bounds only.
    transformed = np.where(np.abs(transformed - np.rint(transformed)) < 1e-8,
                           np.rint(transformed), transformed)
    lo = np.floor(transformed.min(axis=0)).astype(int)
    hi = np.ceil(transformed.max(axis=0)).astype(int)
    return [*lo.tolist(), *hi.tolist()]


def label_runs(mask, selected):
    """Group contiguous horizontal pixels by sparse label without a dense raster."""
    coo = mask.tocoo(copy=False)
    keep = np.isin(coo.data, list(selected))
    labels, rows, cols = coo.data[keep], coo.row[keep], coo.col[keep]
    if not len(labels):
        return
    order = np.lexsort((cols, rows, labels))
    labels, rows, cols = labels[order], rows[order], cols[order]
    starts = np.r_[0, np.flatnonzero(
        (labels[1:] != labels[:-1]) | (rows[1:] != rows[:-1]) |
        (cols[1:] != cols[:-1] + 1)
    ) + 1]
    ends = np.r_[starts[1:] - 1, len(labels) - 1]
    labels, rows, left, right = labels[starts], rows[starts], cols[starts], cols[ends] + 1
    breaks = np.r_[0, np.flatnonzero(labels[1:] != labels[:-1]) + 1, len(labels)]
    for start, stop in zip(breaks[:-1], breaks[1:]):
        yield int(labels[start]), zip(left[start:stop], rows[start:stop], right[start:stop])


def polygonize_labels(mask, selected, matrix, translation, edge_origin, pixel_pitch):
    """Transform optical mask pixel edges to SPE, retaining holes and islands."""
    projected = matrix * pixel_pitch
    shift = matrix @ edge_origin + translation
    params = [*projected.ravel(), *shift]
    for label, runs in label_runs(mask, selected):
        geometry = unary_union([box(x0, y, x1, y + 1) for x0, y, x1 in runs])
        projected_geometry = affine_transform(geometry, params)
        if projected_geometry.geom_type == "Polygon":
            projected_geometry = orient(projected_geometry)
        elif projected_geometry.geom_type == "MultiPolygon":
            projected_geometry = MultiPolygon([orient(part) for part in projected_geometry.geoms])
        yield label, projected_geometry


def require_pyvips():
    try:
        import pyvips
    except (ImportError, OSError) as exc:
        raise ValueError("Image generation requires pyvips and libvips; use --geometry-only to skip it") from exc
    return pyvips


def raster_center_shift(translation, extent):
    """Convert the SPE origin to integer libvips output pixel-center coordinates."""
    # The source affine already uses integer input centers. An output center q
    # appears in SPE at extent[:2] + q + 0.5, so only shift the output origin.
    return translation - np.asarray(extent[:2]) - 0.5


def orient_image(image, matrix, translation, extent, pyvips, interpolation="bilinear"):
    xmin, ymin, xmax, ymax = extent
    shift = raster_center_shift(translation, extent)
    return image.affine(
        matrix.ravel().tolist(), oarea=[0, 0, xmax - xmin, ymax - ymin],
        odx=float(shift[0]), ody=float(shift[1]),
        interpolate=pyvips.Interpolate.new(interpolation),
        extend="background", background=[65535 if image.format == "ushort" else 255] * image.bands,
    )


def ome_description(sample, width, height, mpp, pixel_format):
    dtype = {"uchar": "uint8", "ushort": "uint16"}.get(pixel_format)
    if dtype is None:
        raise ValueError(f"Unsupported H&E pixel format: {pixel_format}")
    ome = tifffile.OmeXml()
    ome.addimage(dtype, (height, width, 3), (1, 1, 1, height, width, 3),
                 axes="YXS", Name=sample, PhysicalSizeX=mpp, PhysicalSizeY=mpp,
                 PhysicalSizeXUnit="µm", PhysicalSizeYUnit="µm")
    return ome.tostring().encode("ascii", errors="xmlcharrefreplace").decode("ascii")


def write_image(capture, sample, matrix, translation, extent, destination, pyvips):
    # Random access is necessary for rotation/reflection. Tiled TIFF decoding,
    # affine and the pyramid saver are demand-driven; no full image array exists.
    # Explicit TIFF decoding avoids OpenSlide selecting an RGBA loader for SVS-style TIFFs.
    source = pyvips.Image.tiffload(str(capture.raw), page=0, access="random")
    if (source.width, source.height, source.bands) != (capture.width, capture.height, 3):
        raise ValueError(f"Expected a single RGB capture: {capture.raw}")
    image = orient_image(source, matrix, translation, extent, pyvips).copy()
    image.set_type(pyvips.GValue.gstr_type, "image-description",
                   ome_description(sample, image.width, image.height, capture.mpp, image.format))
    image.tiffsave(str(destination), tile=True, tile_width=256, tile_height=256,
                   pyramid=True, subifd=True, compression="deflate", bigtiff=True,
                   properties=False)
    with tifffile.TiffFile(destination) as tif:
        if not tif.is_ome or len(tif.series) != 1 or len(tif.series[0].levels) < 2:
            raise ValueError(f"Output is not an OME-TIFF pyramid: {destination}")
        base = tif.series[0]
        if base.axes != "YXS" or base.shape != (image.height, image.width, 3):
            raise ValueError(f"OME-TIFF base shape/axes mismatch: {base.shape}, {base.axes}")
        if not tif.is_bigtiff or not tif.pages[0].is_tiled:
            raise ValueError(f"Output is not a tiled BigTIFF: {destination}")
        return len(base.levels)


def write_lowres(pyramid, image_levels, extent, destination, pyvips):
    """Downsample the oriented pyramid without changing its SPE extent or y direction."""
    xmin, ymin, xmax, ymax = extent
    width, height = xmax - xmin, ymax - ymin
    scale = LOWRES_LONG_SIDE / max(width, height)
    target_width, target_height = (max(1, round(length * scale)) for length in (width, height))
    # Read the coarsest level at least as large as the preview (or the base if
    # the whole capture is smaller). Resize each axis to the exact target size.
    level = max(0, min(image_levels - 1, int(np.log2(1 / scale))))
    options = {"subifd": level - 1} if level else {}
    image = pyvips.Image.tiffload(str(pyramid), access="sequential", **options)
    image = image.resize(target_width / image.width, vscale=target_height / image.height)
    if (image.width, image.height) != (target_width, target_height):
        raise ValueError(f"Unexpected lowres image dimensions for {pyramid}")
    image.pngsave(str(destination))
    return {"lowres_width": image.width, "lowres_height": image.height,
            "lowres_scale_factor": scale}


def write_overlay(path, extent, cells, record):
    """QC sketch of representative outlines and SPE points in the unshifted frame."""
    xmin, ymin, xmax, ymax = extent
    width, height = xmax - xmin, ymax - ymin
    size = record["lowres_scale_factor"] or min(1.0, LOWRES_LONG_SIDE / max(width, height))
    display_width = record["lowres_width"] or max(1, round(width * size))
    display_height = record["lowres_height"] or max(1, round(height * size))
    background = ""
    if record["lowres"] is not None:
        href = quote(os.path.relpath(record["lowres"], Path(record["overlay"]).parent))
        background = (f'<image href="{href}" x="{xmin}" y="{ymin}" width="{width}" '
                      f'height="{height}" preserveAspectRatio="none"/>')
    with path.open("w", encoding="utf-8") as out:
        out.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{display_width}" '
                  f'height="{display_height}" viewBox="{xmin} {ymin} {width} {height}">\n')
        out.write(background + '\n<g fill="none" stroke="cyan" stroke-width="0.75">\n')
        for match, geometry in cells:
            parts = geometry.geoms if geometry.geom_type == "MultiPolygon" else [geometry]
            for polygon in parts:
                for ring in [polygon.exterior, *polygon.interiors]:
                    points = " ".join(f"{x:.3f},{y:.3f}" for x, y in ring.coords)
                    out.write(f'<polygon vector-effect="non-scaling-stroke" points="{points}">'
                              f'<title>{escape(match.row["key"])}</title></polygon>\n')
        out.write('</g>\n<g fill="magenta">\n')
        for match, _ in cells:
            x, y = float(match.row["x"]), float(match.row["y"])
            out.write(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{2 / size:.3f}"/>\n')
        out.write('</g>\n</svg>\n')


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_boundaries(directory, matches, capture, matrix, translation):
    selected = {m.label: m for m in matches if m.status == "pending"}
    overlay_labels = set(sorted(selected)[::max(1, (len(selected) + 99) // 100)])
    overlay = []
    with (directory / "boundaries.geojson").open("w", encoding="utf-8") as out:
        out.write('{"type":"FeatureCollection","features":[')
        first = True
        for label, geometry in polygonize_labels(
            capture.mask, selected, matrix, translation,
            capture.mask_geometry["fullres_edge_origin_xy"],
            capture.mask_geometry["fullres_px_per_mask_px_xy"],
        ):
            match = selected[label]
            if geometry.is_empty or geometry.geom_type not in ("Polygon", "MultiPolygon") or not geometry.is_valid:
                match.reject("invalid_polygon", "Selected nuclear label is not a valid polygon")
                continue
            if not first:
                out.write(',\n')
            first = False
            json.dump({"type": "Feature", "geometry": mapping(geometry),
                       "properties": {k: match.row[k] for k in ("key", "sample_id")}},
                      out, separators=(",", ":"), allow_nan=False)
            match.status = "matched"
            if label in overlay_labels:
                overlay.append((match, geometry))
        out.write(']}\n')
    for match in selected.values():
        if match.status == "pending":
            match.reject("missing_mask_label", "No pixels for primary cell ID")
    write_csv(directory / "cells.csv", CELL_FIELDS,
              (m.row for m in matches if m.status == "matched"))
    return overlay


def process_sample(sample, matches, capture, directory, final, check_only, pyvips,
                   setup_error=None, overlay_paths=None):
    record = {
        "sample_id": sample,
        "geojson": str(final / "boundaries.geojson"),
        "cells": str(final / "cells.csv"),
        "image": str(final / "he.ome.tif"),
        "lowres": None, "lowres_width": None, "lowres_height": None, "lowres_scale_factor": None,
        "geometry_written": False, "image_written": False,
        "extent": None, "width": None, "height": None, "y_direction": "down",
        "affine": None, "mpp": None, "original_paths": None,
    }
    pending = [m for m in matches if m.status == "pending"]
    if capture is not None:
        record.update(
            capture_id=capture.capture_id,
            mpp=capture.mpp, mask_mpp=HE_MPP, mask_scale=capture.scale,
            mask_offset=capture.offset.tolist(), mask_path_status=capture.mask_path_status,
            mask_geometry=capture.mask_geometry,
            original_paths={"aggregate_h5ad": str(capture.aggregate), "pre_h5ad": str(capture.pre),
                            "he_mask": str(capture.mask_path), "he_crop_image": str(capture.mask_image_path),
                            "raw_image": str(capture.raw),
                            "pre_h5ad_recorded_mask": capture.recorded_mask_path},
        )
    if setup_error is not None:
        record["error"] = setup_error
    if pending:
        try:
            if capture is None:
                raise ValueError(setup_error or "No valid capture found for tissue piece")
            source = capture.xy[[m.index for m in pending]]
            target = np.asarray([[float(m.row["x"]), float(m.row["y"])] for m in pending])
            matrix, translation, inliers, residuals = fit_affine(source, target)
        except ValueError as exc:
            record["error"] = str(exc)
            for m in pending:
                m.reject("affine_fit_failed", str(exc))
        else:
            for m, keep, residual in zip(pending, inliers, residuals):
                m.residual_px = float(residual)
                if not keep:
                    m.reject("affine_outlier", "SPE-to-H5AD registration residual exceeds 2 px")
            extent = raster_extent(capture.width, capture.height, matrix, translation)
            xmin, ymin, xmax, ymax = extent
            record.update(extent=extent, width=xmax - xmin, height=ymax - ymin,
                          affine=np.column_stack((matrix, translation)).tolist(),
                          max_residual_px=float(residuals[inliers].max()))
            if check_only:
                for m in pending:
                    if m.status == "pending":
                        m.status = "matched"
            else:
                directory.mkdir(exist_ok=True)
                overlay = write_boundaries(directory, matches, capture, matrix, translation)
                record["geometry_written"] = True
                if pyvips is not None:
                    pyramid = directory / "he.ome.tif"
                    levels = write_image(capture, sample, matrix, translation, extent, pyramid, pyvips)
                    record.update(write_lowres(pyramid, levels, extent, directory / "lowres.png", pyvips),
                                  lowres=str(final / "lowres.png"))
                    record["image_written"] = True
                overlay_stage, overlay_final = overlay_paths or (directory / "overlay.svg", final / "overlay.svg")
                record["overlay"] = str(overlay_final)
                write_overlay(overlay_stage, extent, overlay, record)
    if not record["geometry_written"] and not check_only:
        # An empty FeatureCollection allows downstream allow-unmatched exports
        # to handle a wholly excluded sample without guessing a transform.
        directory.mkdir(exist_ok=True)
        (directory / "boundaries.geojson").write_text(
            '{"type":"FeatureCollection","features":[]}\n', encoding="utf-8")
        write_csv(directory / "cells.csv", CELL_FIELDS, [])
        record["geometry_written"] = True
    record["count"] = sum(m.status == "matched" for m in matches)
    record["excluded_count"] = len(matches) - record["count"]
    record["status_counts"] = dict(Counter(m.status for m in matches))
    print(f"{sample}: {record['count']} matched, {record['excluded_count']} excluded", file=sys.stderr)
    return record


def run(root, cells, output, sample, check_only, geometry_only, *, flat=False):
    root = root.resolve()
    cells = cells.resolve()
    output = output.absolute()
    if flat and (not sample or not IDENTIFIER.fullmatch(sample)):
        raise ValueError("Flat output requires a single valid sample ID")
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Output already exists; choose a fresh --output-dir or --assets-dir: {output}")
    source_stat = cells.stat()
    groups = read_cells(cells, sample)
    provenance = cells_provenance(cells, source_stat)
    pyvips = None if check_only or geometry_only else require_pyvips()
    by_capture = defaultdict(dict)
    for sample_id, matches in groups.items():
        captures = {m.capture for m in matches if m.status == "pending"}
        by_capture[next(iter(captures), None)][sample_id] = matches
    output.parent.mkdir(parents=True, exist_ok=True)
    # The stage shares a filesystem with output so rename does not copy pyramids.
    with ExitStack() as stack:
        temp = stack.enter_context(tempfile.TemporaryDirectory(prefix=".hd-assets-", dir=output.parent))
        stage = Path(temp) / "assets"
        stage.mkdir()
        overlay_paths = None
        if flat and not check_only:
            plot_parent = root / "plots/12_apps_and_sharing" / ASSET_STAGE
            plot_parent.mkdir(parents=True, exist_ok=True)
            plot_temp = stack.enter_context(tempfile.TemporaryDirectory(prefix=".hd-qc-", dir=plot_parent))
            overlay_paths = (Path(plot_temp) / "overlay.svg", plot_parent / sample / "overlay.svg")
        records = []
        for capture_id, pieces in sorted(by_capture.items(), key=lambda item: item[0] or ""):
            capture = None
            error = None
            if capture_id is not None:
                matches = [m for group in pieces.values() for m in group if m.status == "pending"]
                try:
                    capture = Capture(root, capture_id)
                    capture.match_aggregate(matches)
                    capture.validate_mask(matches)
                except (OSError, KeyError, ValueError) as exc:
                    error = f"{capture_id}: {exc}"
                    for m in matches:
                        if m.status == "pending":
                            m.reject("capture_provenance_failed", error)
            for sample_id, group in pieces.items():
                directory, final = (stage, output) if flat else (stage / sample_id, output / sample_id)
                records.append(process_sample(sample_id, group, capture, directory, final,
                                              check_only, pyvips, error, overlay_paths))
            del capture
        if flat and pyvips is not None and not all(r["count"] and r["image_written"] for r in records):
            reason = records[0].get("error") or "no matched cells"
            raise ValueError(f"{sample}: production assets were not completed ({reason}); use --check-only for diagnostics")
        write_csv(stage / "matching_qc.csv", QC_FIELDS,
                  (m.qc() for group in groups.values() for m in group))
        with (stage / "manifest.json").open("w", encoding="utf-8") as handle:
            json.dump({"schema_version": 1, "check_only": check_only, "cells": str(cells),
                       "cells_sha256": provenance["sha256"], "cells_provenance": provenance,
                       "samples": sorted(records, key=lambda record: record["sample_id"])},
                      handle, indent=2, allow_nan=False)
            handle.write('\n')
        if file_identity(cells.stat()) != file_identity(source_stat):
            raise ValueError(f"Source cells changed during Stage 07: {cells}")
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Output already exists: {output}")
        stage.rename(output)
        if overlay_paths is not None and overlay_paths[0].is_file():
            overlay_stage, overlay_final = overlay_paths
            overlay_final.parent.mkdir(exist_ok=True)
            overlay_stage.replace(overlay_final)
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--cells", type=Path, help="SPE cells CSV; defaults to the R export")
    destination = parser.add_mutually_exclusive_group()
    destination.add_argument("--assets-dir", type=Path, help="Parent directory for per-sample assets")
    destination.add_argument("--output-dir", type=Path, help="Fresh output directory for a standalone pilot")
    parser.add_argument("--sample", help="Limit to one oriented SPE tissue ID, e.g. Br9902_1")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--geometry-only", action="store_true", help="Skip image generation and pyvips")
    mode.add_argument("--check-only", action="store_true", help="Write only diagnostics and transforms")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    cells = args.cells or root / APP_DATA / "06_export_hd_cells/cells.csv"
    try:
        sample = select_sample(root, args.sample, os.environ.get("SLURM_ARRAY_TASK_ID"))
        if args.output_dir is None:
            if sample is None:
                raise ValueError("Set SLURM_ARRAY_TASK_ID or pass --sample (or use --output-dir for a standalone pilot)")
            output = (args.assets_dir or root / APP_DATA / ASSET_STAGE) / sample
        else:
            output = args.output_dir
        records = run(root, cells, output, sample, args.check_only, args.geometry_only,
                      flat=args.output_dir is None)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    return 0 if all(r["count"] > 0 for r in records) else 1


if __name__ == "__main__":
    sys.exit(main())
