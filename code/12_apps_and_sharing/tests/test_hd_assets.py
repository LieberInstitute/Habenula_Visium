"""Run with python -B -m unittest discover -s code/12_apps_and_sharing/tests."""

import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.parse import unquote
import xml.etree.ElementTree as ET

import h5py
import numpy as np
from scipy.sparse import csr_matrix, save_npz
from shapely.geometry import Point
import tifffile


SCRIPT = Path(__file__).resolve().parents[1] / "07_prep_hd_assets.py"
SPEC = importlib.util.spec_from_file_location("prep_hd_assets", SCRIPT)
assets = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = assets
SPEC.loader.exec_module(assets)
# Positron supplies a dedicated scratch directory; standalone test runs use the normal temp directory.
SCRATCH = os.environ.get("PA_SCRATCH_DIR")


class GeometryTests(unittest.TestCase):
    def test_sparse_footprint_keeps_hole_island_and_label(self):
        image = np.zeros((8, 8), dtype=np.int32)
        image[1:4, 1:4] = 17
        image[2, 2] = 11  # Another label fills the hole, but is not selected.
        image[6, 6] = 17
        mask = csr_matrix(image)
        shift = np.array([3, -2])
        edge_origin, pixel_pitch = np.array([4.5, 5.5]), np.array([2, 3])
        result = dict(assets.polygonize_labels(mask, {17, 404}, np.eye(2), shift,
                                               edge_origin, pixel_pitch))
        self.assertEqual(set(result), {17})
        geometry = result[17]
        self.assertEqual(geometry.geom_type, "MultiPolygon")
        self.assertEqual(sum(len(p.interiors) for p in geometry.geoms), 1)
        self.assertEqual(geometry.area, 54)
        self.assertFalse(geometry.covers(Point(12.5, 11)))
        self.assertTrue(geometry.covers(Point(20.5, 23)))

    def test_affine_recovers_reflection_and_rotation_with_rounding(self):
        rng = np.random.default_rng(6847)
        source = rng.uniform(-1000, 1000, (200, 2))
        angle = np.deg2rad(45)
        matrix = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        matrix = np.diag([-1, 1]) @ matrix
        translation = [-100, 200]
        target = np.rint(source @ matrix.T + translation)
        target[[17, 72]] += [40, -110]
        found_matrix, found_shift, keep, residual = assets.fit_affine(source, target)
        np.testing.assert_allclose(found_matrix, matrix, atol=2e-4)
        np.testing.assert_allclose(found_shift, translation, atol=0.1)
        np.testing.assert_array_equal(np.flatnonzero(~keep), [17, 72])
        self.assertLess(residual[keep].max(), 1)
        self.assertLess(np.linalg.det(found_matrix), 0)

    def test_affine_rejects_nonunit_and_collinear_data(self):
        source = np.array([[0, 0], [1, 3], [3, 5], [5, 2]])
        with self.assertRaisesRegex(ValueError, "singular values"):
            assets.fit_affine(source, source * [1.01, 1])
        with self.assertRaisesRegex(ValueError, "noncollinear"):
            assets.fit_affine(source[:, [0, 0]], source)

    def test_raster_extent_retains_negative_spe_origin(self):
        matrix = np.array([[0, -1], [1, 0]])
        self.assertEqual(assets.raster_extent(7, 3, matrix, np.array([-2, 5])), [-5, 4, -1, 12])

    def test_raster_center_registration_for_rotation_and_reflection(self):
        source = np.array([[0, 0], [1, 2], [6, 0], [2, 1]])
        shift = np.array([-2.25, 5.75])
        for expected_matrix in (np.array([[0, -1], [1, 0]]), np.diag([-1, 1])):
            with self.subTest(matrix=expected_matrix):
                target = source @ expected_matrix.T + shift
                matrix, translation, _, _ = assets.fit_affine(source, target)
                extent = assets.raster_extent(7, 3, matrix, translation)
                image_xy = source @ matrix.T + assets.raster_center_shift(translation, extent)
                viewer_xy = image_xy + np.array(extent[:2]) + 0.5
                np.testing.assert_allclose(viewer_xy, target, atol=1e-12)


class WorkflowTests(unittest.TestCase):
    capture_id = "H1-TEST_A1_1234"
    sample_id = "Br1234_1"

    def make_inputs(self, root, image_shape=(10, 11)):
        base = root / assets.BIN2CELL
        (base / "stardist").mkdir(parents=True, exist_ok=True)
        raw = root / "raw-data/images/vis-hd"
        raw.mkdir(parents=True, exist_ok=True)
        tifffile.imwrite(raw / f"{self.capture_id}.tif", np.zeros((*image_shape, 3), dtype=np.uint8),
                         photometric="rgb", tile=(64, 64))
        crop = base / "stardist" / f"he_{self.capture_id}.tiff"
        labels = np.arange(1, 6)
        xy = np.array([[1.25, 1.25], [7.25, 1.25], [3.25, 5.25], [6.25, 6.25], [8.25, 2.25]])
        scale = 0.85  # Resize truncates both axes; small fixture crop is clipped to raw bounds.
        crop_xy = np.minimum(xy.max(axis=0).astype(int) + assets.HE_CROP_BUFFER, image_shape[::-1])
        resized_shape = tuple((crop_xy * scale).astype(int)[::-1])
        tifffile.imwrite(crop, np.zeros((*resized_shape, 3), dtype=np.uint8), photometric="rgb")
        spatial_path = f"uns/spatial/{self.capture_id}/scalefactors"
        with h5py.File(base / f"{self.capture_id}.h5ad", "w") as h5:
            h5["obs/_index"] = [str(n).encode() for n in labels]
            h5["obs/array_row"] = labels * 2.0
            h5["obs/array_col"] = labels * 3.0
            h5["obs/bin_count"] = np.ones(5, dtype=int)
            h5["obs/labels_joint_source/categories"] = [b"primary", b"secondary"]
            h5["obs/labels_joint_source/codes"] = np.zeros(5, dtype=int)
            h5["obsm/spatial"] = xy
            h5["obsm/spatial_cropped_150_buffer"] = xy
            h5[f"{spatial_path}/microns_per_pixel"] = assets.HE_MPP * scale
            h5[f"{spatial_path}/tissue_0.3_mpp_150_buffer_scalef"] = scale
        with h5py.File(base / f"{self.capture_id}_pre_bin2cell.h5ad", "w") as h5:
            h5["obs/array_row"] = labels * 2
            h5["obs/array_col"] = labels * 3
            h5["obs/labels_joint"] = labels
            h5["obs/labels_he"] = labels
            h5["obsm/spatial"] = xy
            h5["uns/bin2cell/labels_npz_paths/labels_he"] = f"/old/stardist/he_{self.capture_id}.npz"
        u, v = (xy * scale).astype(int).T
        # Label 4 is present elsewhere but absent at its pre-aggregation bin.
        u[3] = 0
        mask = csr_matrix((labels, (v, u)), shape=resized_shape)
        save_npz(base / "stardist" / f"he_{self.capture_id}.npz", mask)
        cells = root / "cells.csv"
        rows = [dict(zip(assets.CELL_FIELDS, (f"{n}_{self.capture_id}", self.sample_id,
                    n * 2, n * 3, 1 if n != 5 else 2, 20 - px, py - 4)))
                for n, (px, py) in zip(labels, xy)]
        rows.append(dict(rows[0], key=f"99_{self.capture_id}"))
        assets.write_csv(cells, assets.CELL_FIELDS, rows)
        return cells

    def test_geometry_and_check_modes_report_explicit_exclusions(self):
        with tempfile.TemporaryDirectory(dir=SCRATCH) as path:
            root = Path(path)
            cells = self.make_inputs(root)
            for check in (True, False):
                output = root / ("check" if check else "geometry")
                self.assertEqual(assets.main(["--root", path, "--cells", str(cells),
                                               "--output-dir", str(output), "--sample", self.sample_id,
                                               "--check-only" if check else "--geometry-only"]), 0)
                manifest = json.loads((output / "manifest.json").read_text())
                item = manifest["samples"][0]
                self.assertEqual(item["extent"], [9, -5, 21, 6])
                self.assertEqual(item["mask_geometry"], {
                    "source_crop_bounds": [0, 0, 11, 10], "resized_shape_xy": [9, 8],
                    "fullres_edge_origin_xy": [-0.5, -0.5],
                    "fullres_px_per_mask_px_xy": [11 / 9, 10 / 8],
                })
                self.assertEqual(item["count"], 3)
                self.assertEqual(item["excluded_count"], 3)
                self.assertEqual(item["geometry_written"], not check)
                self.assertFalse(item["image_written"])
                self.assertEqual(item["mask_path_status"], "different_path_bin_validation_required")
                with (output / "matching_qc.csv").open(newline="") as handle:
                    statuses = [row["status"] for row in csv.DictReader(handle)]
                self.assertEqual(statuses, ["matched"] * 3 + [
                    "mask_bins_mismatch", "aggregate_metadata_mismatch", "missing_aggregate_id"])
                if check:
                    self.assertFalse(Path(item["geojson"]).exists())
                else:
                    features = json.loads(Path(item["geojson"]).read_text())["features"]
                    self.assertEqual(len(features), 3)
                    self.assertEqual(features[0]["properties"]["key"], f"1_{self.capture_id}")
                    with Path(item["cells"]).open(newline="") as handle:
                        self.assertEqual(next(csv.DictReader(handle))["x"], "18.75")
                    self.assertTrue(Path(item["overlay"]).is_file())
                with self.assertRaisesRegex(FileExistsError, "fresh --output-dir"):
                    assets.run(root, cells, output, None, check, not check)

    def test_array_tasks_publish_independent_flat_outputs(self):
        with tempfile.TemporaryDirectory(dir=SCRATCH) as path:
            root = Path(path)
            cells = self.make_inputs(root)
            with cells.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            second = WorkflowTests()
            second.sample_id, second.capture_id = "Br9999_2", "H1-TEST_A1_9999"
            with second.make_inputs(root).open(newline="") as handle:
                rows.extend(csv.DictReader(handle))
            cells = root / assets.APP_DATA / "06_export_hd_cells/cells.csv"
            cells.parent.mkdir(parents=True)
            assets.write_csv(cells, assets.CELL_FIELDS, rows)

            samples = [self.sample_id, *(f"Br{i:04d}_1" for i in range(8)), second.sample_id]
            table = root / assets.SAMPLE_TABLE
            table.parent.mkdir(parents=True)
            assets.write_csv(table, ("tissue_id",), ({"tissue_id": sample} for sample in samples))
            self.assertEqual(assets.select_sample(root, second.sample_id, "invalid"), second.sample_id)
            with self.assertRaisesRegex(ValueError, "1..10"):
                assets.select_sample(root, None, "11")

            parent = root / assets.APP_DATA / assets.ASSET_STAGE
            parent.mkdir()
            legacy = parent / "Br0000_1"
            legacy.mkdir()
            marker = legacy / "cells.csv"
            marker.write_text("old data")
            legacy_files = {parent / "manifest.json", parent / "matching_qc.csv"}
            for item in legacy_files:
                item.write_text("legacy shared output")
            command = [sys.executable, "-B", str(SCRIPT), "--root", path, "--geometry-only"]
            with subprocess.Popen(command, env=dict(os.environ, SLURM_ARRAY_TASK_ID="1"),
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE) as first:
                result = subprocess.run(command, env=dict(os.environ, SLURM_ARRAY_TASK_ID="10"),
                                        capture_output=True, timeout=30)
                stdout, stderr = first.communicate(timeout=30)
            self.assertEqual(first.returncode, 0, (stdout, stderr))
            self.assertEqual(result.returncode, 0, result.stderr)

            for sample in (self.sample_id, second.sample_id):
                output = parent / sample
                self.assertEqual({p.name for p in output.iterdir()}, {
                    "manifest.json", "matching_qc.csv", "boundaries.geojson", "cells.csv"})
                manifest = json.loads((output / "manifest.json").read_text())
                self.assertEqual(manifest["cells"], str(cells))
                self.assertEqual(manifest["cells_sha256"], hashlib.sha256(cells.read_bytes()).hexdigest())
                self.assertEqual(manifest["cells_provenance"]["size_bytes"], cells.stat().st_size)
                item, = manifest["samples"]
                self.assertEqual(item["sample_id"], sample)
                self.assertEqual(Path(item["cells"]), output / "cells.csv")
                self.assertEqual(Path(item["overlay"]),
                                 root / "plots/12_apps_and_sharing" / assets.ASSET_STAGE / sample / "overlay.svg")
                self.assertTrue(Path(item["overlay"]).is_file())
                with (output / "matching_qc.csv").open(newline="") as handle:
                    self.assertEqual({row["sample_id"] for row in csv.DictReader(handle)}, {sample})
            for item in legacy_files:
                self.assertEqual(item.read_text(), "legacy shared output")
            result = subprocess.run([*command, "--sample", legacy.name], capture_output=True, timeout=30)
            self.assertEqual(result.returncode, 1)
            self.assertIn(b"Output already exists", result.stderr)
            self.assertEqual(marker.read_text(), "old data")

    def test_flat_failure_leaves_no_sample_or_overlay(self):
        with tempfile.TemporaryDirectory(dir=SCRATCH) as path:
            root = Path(path)
            cells = self.make_inputs(root)
            output = root / "assets" / self.sample_id
            with patch.object(assets, "write_overlay", side_effect=OSError("test write failed")):
                with self.assertRaisesRegex(OSError, "test write failed"):
                    assets.run(root, cells, output, self.sample_id, False, True, flat=True)
            self.assertEqual(list(output.parent.iterdir()), [])
            self.assertEqual(list((root / "plots/12_apps_and_sharing" / assets.ASSET_STAGE).iterdir()), [])


class ImageTests(unittest.TestCase):
    def test_ome_metadata_rgb_axes_and_physical_resolution(self):
        xml = ET.fromstring(assets.ome_description("Br1234_1", 16, 8, 0.25, "uchar"))
        pixels = xml.find(".//{*}Pixels")
        self.assertEqual(pixels.get("SizeX"), "16")
        self.assertEqual(pixels.get("SizeY"), "8")
        self.assertEqual(pixels.get("SizeC"), "3")
        self.assertEqual(pixels.find("{*}Channel").get("SamplesPerPixel"), "3")
        self.assertEqual(pixels.get("PhysicalSizeXUnit"), "µm")

    def test_pyramid_keeps_marker_at_rotated_registered_pixel(self):
        try:
            pyvips = assets.require_pyvips()
        except ValueError as exc:
            self.skipTest(str(exc))
        with tempfile.TemporaryDirectory(dir=SCRATCH) as path:
            raw, output = (Path(path) / name for name in ("raw.tif", "out.ome.tif"))
            height, width = 1503, 2601
            source = np.zeros((height, width, 3), dtype=np.uint8)
            source[24:39, 116:131, :] = [17, 108, 254]
            tifffile.imwrite(raw, source, photometric="rgb", tile=(64, 64))
            capture = SimpleNamespace(raw=raw, width=width, height=height, mpp=0.25)
            # This shift puts the transformed centers on output pixel centers
            # exactly, so the complete clockwise rotation needs no interpolation.
            matrix, shift = np.array([[0, -1], [1, 0]]), np.array([100.5, -199.5])
            extent = assets.raster_extent(width, height, matrix, shift)
            self.assertEqual(extent, [-1402, -200, 101, 2401])
            levels = assets.write_image(capture, "Br1234_1", matrix, shift, extent, output, pyvips)
            self.assertGreater(levels, 1)
            with tifffile.TiffFile(output) as tif:
                observed = tif.series[0].asarray()
            np.testing.assert_array_equal(observed, np.rot90(source, -1, axes=(0, 1)))
            marker_xy = np.array([height - 1 - 31, 123])
            np.testing.assert_array_equal(marker_xy + np.array(extent[:2]) + 0.5,
                                          matrix @ [123, 31] + shift)
            lowres = Path(path) / "lowres.png"
            meta = assets.write_lowres(output, levels, extent, lowres, pyvips)
            self.assertEqual(meta, {"lowres_width": round(1200 * height / width),
                                    "lowres_height": 1200, "lowres_scale_factor": 1200 / width})
            preview = pyvips.Image.pngload(str(lowres))
            self.assertEqual((preview.width, preview.height), (meta["lowres_width"], 1200))
            # Locate the marker using the PNG's y-down pixel edges and the same SPE extent.
            x, y = ((marker_xy + 0.5) * [preview.width / height, preview.height / width]).astype(int)
            self.assertGreater(preview.getpoint(int(x), int(y))[2], 245)
            self.assertEqual(preview.getpoint(int(x), preview.height - 1 - int(y))[2], 0)

    def test_flat_manifest_and_overlay_register_to_the_lowres_asset(self):
        try:
            pyvips = assets.require_pyvips()
        except ValueError as exc:
            self.skipTest(str(exc))
        with tempfile.TemporaryDirectory(dir=SCRATCH) as path:
            root = Path(path)
            fixture = WorkflowTests()
            cells = fixture.make_inputs(root, image_shape=(330, 1410))
            output = root / "custom assets" / fixture.sample_id
            assets.run(root, cells, output, fixture.sample_id, False, False, flat=True)
            self.assertEqual({p.name for p in output.iterdir()}, {
                "manifest.json", "matching_qc.csv", "boundaries.geojson", "cells.csv", "he.ome.tif", "lowres.png"})
            item, = json.loads((output / "manifest.json").read_text())["samples"]
            self.assertEqual(item["y_direction"], "down")
            self.assertEqual(item["lowres_scale_factor"], 1200 / item["width"])
            self.assertEqual((item["lowres_width"], item["lowres_height"]),
                             (1200, round(item["height"] * item["lowres_scale_factor"])))
            lowres = Path(item["lowres"])
            self.assertEqual(lowres, output / "lowres.png")
            image = pyvips.Image.pngload(str(lowres))
            self.assertEqual((image.width, image.height), (item["lowres_width"], item["lowres_height"]))
            overlay = Path(item["overlay"])
            self.assertEqual({p.name for p in overlay.parent.iterdir()}, {"overlay.svg"})
            svg = ET.parse(overlay).getroot()
            xmin, ymin, _, _ = item["extent"]
            width, height = item["width"], item["height"]
            self.assertEqual(svg.get("viewBox"), f"{xmin} {ymin} {width} {height}")
            self.assertEqual((int(svg.get("width")), int(svg.get("height"))), (image.width, image.height))
            thumbnail = svg.find("{*}image")
            self.assertEqual((overlay.parent / unquote(thumbnail.get("href"))).resolve(), lowres)
            self.assertEqual([int(thumbnail.get(k)) for k in ("x", "y", "width", "height")],
                             [xmin, ymin, width, height])


if __name__ == "__main__":
    unittest.main()
