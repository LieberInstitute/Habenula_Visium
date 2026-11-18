"""Synthetic Stage 08 contract tests; no project assets or pyvips required."""

import csv
import ctypes
import errno
import importlib.util
import json
import os
from pathlib import Path
import struct
import tempfile
import unittest
from unittest import mock
import zlib

import numpy as np
import tifffile


SCRIPT = Path(__file__).resolve().parents[1] / "08_check_hd_assets.py"
SPEC = importlib.util.spec_from_file_location("check_hd_assets", SCRIPT)
collector = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(collector)


def write_json(path, data):
    path.write_text(json.dumps(data), encoding="utf-8")


def write_png(path, width, height):
    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data))

    ihdr = struct.pack(">IIBBBBB", width, height, 8, 0, 0, 0, 0)
    path.write_bytes(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr)
                     + chunk(b"IDAT", zlib.compress(bytes((width + 1) * height))) + chunk(b"IEND", b""))


def write_tiff(path, width, height, *, pyramid=True, tiled=True):
    tile = (16, 16) if tiled else None
    with tifffile.TiffWriter(path, ome=True, bigtiff=True) as tif:
        tif.write(np.zeros((height, width, 3), dtype=np.uint8), photometric="rgb",
                  tile=tile, subifds=1 if pyramid else None)
        if pyramid:
            tif.write(np.zeros((height // 2, width // 2, 3), dtype=np.uint8),
                      photometric="rgb", tile=tile, subfiletype=1)


class CollectionTests(unittest.TestCase):
    samples = ("Br1234_1", "Br1234_2")

    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=os.environ.get("PA_SCRATCH_DIR"))
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.assets = self.root / collector.APP_DATA / "07_prep_hd_assets"
        self.cells = self.root / collector.APP_DATA / "06_export_hd_cells/cells.csv"
        self.output = self.root / collector.APP_DATA / "08_check_hd_assets"
        mapping = self.root / collector.MAPPING
        mapping.parent.mkdir(parents=True)
        mapping.write_text("sample_id,tissue_id\n" + "".join(
            f"H1-TEST_A1_1234,{sample}\n" for sample in reversed(self.samples)), encoding="utf-8")
        self.cells.parent.mkdir(parents=True)
        self.rows = {}
        for sample_index, sample in enumerate(self.samples):
            self.rows[sample] = [dict(key=f"{3 * sample_index + i + 1}_H1-TEST_A1_1234",
                                      sample_id=sample, array_row=i, array_col=i + 1,
                                      bin_count=i + 1, x=i + 3.125, y=i + 4.875) for i in range(3)]
        collector.write_csv(self.cells, collector.CELL_FIELDS,
                            (row for sample in self.samples for row in self.rows[sample]))
        for sample in self.samples:
            self.make_task(sample)
        self.sample = self.samples[0]
        self.task = self.assets / self.sample
        self.manifest_path = self.task / "manifest.json"
        self.qc_path = self.task / "matching_qc.csv"

    def make_task(self, sample):
        directory = self.assets / sample
        directory.mkdir(parents=True)
        rows = self.rows[sample]
        matched = rows[:2]
        collector.write_csv(directory / "cells.csv", collector.CELL_FIELDS, matched)
        features = [
            {"type": "Feature", "properties": {field: row[field] for field in ("key", "sample_id")},
             "geometry": {"type": "Polygon", "coordinates": [[[2, 4], [3, 4], [3, 5], [2, 4]]]}}
            for row in reversed(matched)
        ]
        write_json(directory / "boundaries.geojson", {"type": "FeatureCollection", "features": features})
        write_tiff(directory / "he.ome.tif", 48, 32)
        write_png(directory / "he_lowres.png", 24, 16)
        qc = [dict(key=row["key"], sample_id=sample, status=status, detail=detail, residual_px=residual)
              for row, (status, detail, residual) in zip(rows, (
                  ("matched", "", 0.125), ("matched", "", 0.25), ("affine_outlier", "residual > 2", 3.125)))]
        collector.write_csv(directory / "matching_qc.csv", collector.QC_FIELDS, reversed(qc))
        record = {
            "sample_id": sample, "geojson": str(directory / "boundaries.geojson"),
            "cells": str(directory / "cells.csv"), "image": str(directory / "he.ome.tif"),
            "lowres": str(directory / "he_lowres.png"), "lowres_scale_factor": 0.5,
            "lowres_width": 24, "lowres_height": 16, "image_written": True, "geometry_written": True,
            "width": 48, "height": 32, "extent": [-7, -9, 41, 23], "y_direction": "down",
            "mpp": 0.25, "affine": [[-1, 0, 41], [0, 1, -8]], "max_residual_px": 0.25,
            "count": 2, "excluded_count": 1, "status_counts": {"matched": 2, "affine_outlier": 1},
        }
        write_json(directory / "manifest.json", {"schema_version": 1, "check_only": False,
                                                  "cells": str(self.cells), "samples": [record]})

    def collect(self):
        return collector.run(self.root, self.assets, self.cells, self.output)

    def update_manifest(self, change):
        data = collector.read_json(self.manifest_path)
        change(data)
        write_json(self.manifest_path, data)

    def assert_rejected(self, message):
        with self.assertRaisesRegex(ValueError, message):
            self.collect()
        self.assertFalse(self.output.exists())

    def test_cli_defaults_publish_r_manifest_summary_and_exact_exclusions(self):
        self.assertEqual(collector.main(["--root", str(self.root)]), 0)
        self.assertEqual({p.name for p in self.output.iterdir()},
                         {"manifest.json", "asset_summary.csv", "excluded_cells.csv"})
        manifest = collector.read_json(self.output / "manifest.json")
        self.assertEqual(manifest["schema_version"], 1)
        self.assertIs(manifest["check_only"], False)
        self.assertEqual(manifest["cells"], str(self.cells))
        self.assertEqual(manifest["samples"], [collector.read_json(
            self.assets / sample / "manifest.json")["samples"][0] for sample in self.samples])
        summary = list(collector.csv_rows(self.output / "asset_summary.csv", collector.SUMMARY_FIELDS))
        self.assertEqual([(r["sample_id"], r["count"], r["excluded_count"], r["max_residual_px"], r["mpp"],
                           r["pyramid_levels"], r["lowres_width"], r["lowres_height"]) for r in summary],
                         [(s, "2", "1", "0.25", "0.25", "2", "24", "16") for s in self.samples])
        self.assertEqual(list(collector.csv_rows(self.output / "excluded_cells.csv", collector.QC_FIELDS)),
                         [dict(key=self.rows[s][-1]["key"], sample_id=s, status="affine_outlier",
                               detail="residual > 2", residual_px="3.125") for s in self.samples])
        with self.assertRaises(FileExistsError):
            self.collect()

    def test_rejects_flat_legacy_without_modifying_it(self):
        legacy = self.assets / "manifest.json"
        self.manifest_path.rename(legacy)
        self.assert_rejected("Missing per-sample Stage 07 manifest.*fresh --assets-dir")
        self.assertTrue(legacy.is_file())

    def test_rejects_incomplete_or_wrong_sample_manifests(self):
        original = self.manifest_path.read_bytes()
        for field, value, message in (
            ("check_only", True, "non-check-only"), ("schema_version", True, "version 1"),
            ("samples", [], "exactly one sample"),
        ):
            with self.subTest(field=field):
                self.manifest_path.write_bytes(original)
                self.update_manifest(lambda m: m.update({field: value}))
                self.assert_rejected(message)
        self.manifest_path.write_bytes(original)
        self.update_manifest(lambda m: m["samples"][0].update(sample_id=self.samples[1]))
        self.assert_rejected("exactly one sample")
        self.manifest_path.write_bytes(original)
        self.update_manifest(lambda m: m["samples"][0].update(image_written=False))
        self.assert_rejected("written both geometry and images")

    def test_checks_source_path_content_and_fingerprint(self):
        copy = self.root / "copy.csv"
        copy.write_bytes(self.cells.read_bytes())
        self.update_manifest(lambda m: m.update(cells=str(copy)))
        self.collect()
        bad_output = self.root / "bad"
        copy.write_text("unrelated export\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "current Stage 06 export"):
            collector.run(self.root, self.assets, self.cells, bad_output)
        self.update_manifest(lambda m: m.update(cells_sha256=collector.sha256(self.cells)))
        collector.run(self.root, self.assets, self.cells, self.root / "hashed")
        self.update_manifest(lambda m: m.update(cells=str(self.cells), cells_sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "current Stage 06 export"):
            collector.run(self.root, self.assets, self.cells, bad_output)
        self.assertFalse(bad_output.exists())

    def test_rejects_qc_missing_duplicate_unexpected_keys_and_unfinished_status(self):
        rows = list(collector.csv_rows(self.qc_path, collector.QC_FIELDS))
        for replacement, message in (
            (rows[1:], "Key mismatch.*matching_qc"), (rows + rows[:1], "duplicate QC key"),
            ([dict(rows[0], key="other"), *rows[1:]], "Unexpected sample/key"),
            ([dict(rows[0], sample_id=self.samples[1]), *rows[1:]], "Unexpected sample/key"),
            ([dict(rows[0], status="pending"), *rows[1:]], "unfinished QC status"),
            ([rows[0], dict(rows[1], residual_px="3"), rows[2]], "exceeds 2 px"),
        ):
            with self.subTest(message=message):
                collector.write_csv(self.qc_path, collector.QC_FIELDS, replacement)
                self.assert_rejected(message)

    def test_checks_matched_metadata_and_key_sets(self):
        path = self.task / "cells.csv"
        rows = list(collector.csv_rows(path, collector.CELL_FIELDS))
        collector.write_csv(path, collector.CELL_FIELDS, [dict(rows[0], x=3.12500002), rows[1]])
        self.assert_rejected("Stale matched metadata \\(x\\)")
        collector.write_csv(path, collector.CELL_FIELDS, rows[:1])
        self.assert_rejected("Key mismatch.*matched cells CSV")
        collector.write_csv(path, collector.CELL_FIELDS, [dict(rows[0], x=3.125000001), rows[1]])
        self.collect()

    def test_preserves_exclusion_status_detail_and_optional_residual(self):
        rows = list(collector.csv_rows(self.qc_path, collector.QC_FIELDS))
        collector.write_csv(self.qc_path, collector.QC_FIELDS,
                            [dict(rows[0], status="invalid_polygon", detail="invalid, outline", residual_px="1.5"),
                             *rows[1:]])
        second_qc = self.assets / self.samples[1] / "matching_qc.csv"
        rows = list(collector.csv_rows(second_qc, collector.QC_FIELDS))
        collector.write_csv(second_qc, collector.QC_FIELDS,
                            [dict(rows[0], status="not_primary", detail="secondary", residual_px=""), *rows[1:]])
        for sample, status, residual in ((self.sample, "invalid_polygon", 1.5),
                                         (self.samples[1], "not_primary", 0.25)):
            path = self.assets / sample / "manifest.json"
            data = collector.read_json(path)
            data["samples"][0].update(status_counts={"matched": 2, status: 1}, max_residual_px=residual)
            write_json(path, data)
        self.collect()
        rows = list(collector.csv_rows(self.output / "excluded_cells.csv", collector.QC_FIELDS))
        self.assertEqual([(r["status"], r["detail"], r["residual_px"]) for r in rows],
                         [("invalid_polygon", "invalid, outline", "1.5"), ("not_primary", "secondary", "")])

    def test_rejects_missing_duplicate_or_invalid_geojson_features(self):
        path = self.task / "boundaries.geojson"
        original = collector.read_json(path)
        features = original["features"]
        for replacement, message in (
            ([], "nonempty GeoJSON"), (features[:1], "Key mismatch.*GeoJSON"),
            (features[:1] * 2, "duplicate GeoJSON key"),
            ([dict(features[0], geometry={"type": "Polygon", "coordinates": [
                [[0, 0], [1, 1], [1, 0], [0, 1], [0, 0]]]}), features[1]], "Invalid or empty polygon"),
        ):
            with self.subTest(message=message):
                write_json(path, dict(original, features=replacement))
                self.assert_rejected(message)

    def test_rejects_counts_registration_and_lowres_scale_mismatches(self):
        original = self.manifest_path.read_bytes()
        for field, value, message in (
            ("count", 1, "Manifest count disagrees"), ("excluded_count", 0, "excluded_count disagrees"),
            ("max_residual_px", 2.001, "max_residual_px must be within"),
            ("max_residual_px", 0.1, "max_residual_px .*disagrees"),
            ("y_direction", "up", "y_direction"), ("extent", [0, 0, 47, 32], "extent does not agree"),
            ("extent", ["-7", -9, 41, 23], "numeric manifest extent"),
            ("affine", [[1.1, 0, 0], [0, 1, 0]], "singular values"),
            ("lowres_scale_factor", 0.4, "Lowres PNG width disagrees"),
            ("lowres_width", None, "lowres_width"),
            ("lowres_height", None, "lowres_height"),
        ):
            with self.subTest(field=field, value=value):
                self.manifest_path.write_bytes(original)
                self.update_manifest(lambda m: m["samples"][0].update({field: value}))
                self.assert_rejected(message)

    def test_rejects_invalid_tiff_and_png(self):
        path = self.task / "he.ome.tif"
        write_tiff(path, 48, 32, pyramid=False)
        self.assert_rejected("OME-TIFF pyramid")
        write_tiff(path, 48, 32, tiled=False)
        self.assert_rejected("tiled.*TIFF")
        write_tiff(path, 32, 48)
        self.assert_rejected("Invalid TIFF dimensions")
        write_tiff(path, 48, 32)
        png = self.task / "he_lowres.png"
        png.write_bytes(png.read_bytes()[:33])
        self.assert_rejected("Incomplete PNG")

    def test_atomic_publish_does_not_replace_empty_directory(self):
        stage = self.root / "stage"
        stage.mkdir()
        self.output.mkdir()
        with self.assertRaises(FileExistsError):
            collector.publish(stage, self.output)
        self.assertTrue(stage.is_dir())
        self.assertEqual(list(self.output.iterdir()), [])

    def test_publish_falls_back_when_noreplace_is_unsupported(self):
        for error in (errno.EINVAL, errno.EOPNOTSUPP, errno.ENOSYS):
            with self.subTest(error=error):
                # The mock must allow ctypes function signature attributes.
                rename = mock.Mock(side_effect=lambda *args: (ctypes.set_errno(error), -1)[1])
                with mock.patch.object(collector.ctypes, "CDLL", return_value=mock.Mock(renameat2=rename)):
                    self.collect()
                self.assertEqual({p.name for p in self.output.iterdir()},
                                 {"manifest.json", "asset_summary.csv", "excluded_cells.csv"})
                for path in self.output.iterdir():
                    path.unlink()
                self.output.rmdir()

    def test_fallback_publish_preserves_existing_directory(self):
        stage = self.root / "stage"
        stage.mkdir()
        self.output.mkdir()
        rename = mock.Mock(side_effect=lambda *args: (ctypes.set_errno(errno.EINVAL), -1)[1])
        with mock.patch.object(collector.ctypes, "CDLL", return_value=mock.Mock(renameat2=rename)):
            with self.assertRaises(FileExistsError):
                collector.publish(stage, self.output)
        self.assertTrue(stage.is_dir())
        self.assertEqual(list(self.output.iterdir()), [])

    def test_fallback_publish_rolls_back_incomplete_output(self):
        stage = self.root / "stage"
        stage.mkdir()
        (stage / "asset_summary.csv").write_text("summary", encoding="utf-8")
        rename = mock.Mock(side_effect=lambda *args: (ctypes.set_errno(errno.EINVAL), -1)[1])
        with mock.patch.object(collector.ctypes, "CDLL", return_value=mock.Mock(renameat2=rename)):
            with self.assertRaises(FileNotFoundError):
                collector.publish(stage, self.output)
        self.assertFalse(self.output.exists())
        self.assertEqual((stage / "asset_summary.csv").read_text(encoding="utf-8"), "summary")

    def test_publish_does_not_fall_back_on_permission_error(self):
        stage = self.root / "stage"
        stage.mkdir()
        rename = mock.Mock(side_effect=lambda *args: (ctypes.set_errno(errno.EACCES), -1)[1])
        with mock.patch.object(collector.ctypes, "CDLL", return_value=mock.Mock(renameat2=rename)):
            with self.assertRaises(PermissionError):
                collector.publish(stage, self.output)
        self.assertFalse(self.output.exists())
