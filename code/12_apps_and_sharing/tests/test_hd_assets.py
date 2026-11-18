"""Run with python -B -m unittest discover -s code/12_apps_and_sharing/tests."""

import csv
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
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

    def make_inputs(self, root):
        base = root / assets.BIN2CELL
        (base / "stardist").mkdir(parents=True)
        raw = root / "raw-data/images/vis-hd"
        raw.mkdir(parents=True)
        tifffile.imwrite(raw / f"{self.capture_id}.tif", np.zeros((10, 11, 3), dtype=np.uint8),
                         photometric="rgb")
        crop = base / "stardist" / f"he_{self.capture_id}.tiff"
        tifffile.imwrite(crop, np.zeros((8, 9, 3), dtype=np.uint8), photometric="rgb")
        labels = np.arange(1, 6)
        xy = np.array([[1.25, 1.25], [7.25, 1.25], [3.25, 5.25], [6.25, 6.25], [8.25, 2.25]])
        scale = 0.85  # Source crop is clipped to the raw bounds; resize truncates both axes.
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
        mask = csr_matrix((labels, (v, u)), shape=(8, 9))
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
            height, width = 300, 520
            source = np.zeros((height, width, 3), dtype=np.uint8)
            source[31, 123, :] = [17, 108, 254]
            tifffile.imwrite(raw, source, photometric="rgb", tile=(64, 64))
            capture = SimpleNamespace(raw=raw, width=width, height=height, mpp=0.25)
            # This shift puts the transformed centers on output pixel centers
            # exactly, so the complete clockwise rotation needs no interpolation.
            matrix, shift = np.array([[0, -1], [1, 0]]), np.array([100.5, -199.5])
            extent = assets.raster_extent(width, height, matrix, shift)
            self.assertEqual(extent, [-199, -200, 101, 320])
            levels = assets.write_image(capture, "Br1234_1", matrix, shift, extent, output, pyvips)
            self.assertGreater(levels, 1)
            with tifffile.TiffFile(output) as tif:
                observed = tif.series[0].asarray()
            np.testing.assert_array_equal(observed, np.rot90(source, -1, axes=(0, 1)))
            marker_xy = np.array([height - 1 - 31, 123])
            np.testing.assert_array_equal(marker_xy + np.array(extent[:2]) + 0.5,
                                          matrix @ [123, 31] + shift)


if __name__ == "__main__":
    unittest.main()
