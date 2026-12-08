"""Check file selection and run plans with in-memory metadata."""
from __future__ import annotations

import argparse
import contextlib
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from csst_m31.run_options import add_run_options, build_run_plan, positive_int, select_image_paths


class RunOptionChecks(unittest.TestCase):
    def test_default_selection_preserves_complete_images_in_filename_order(self):
        paths = [Path("input/z.fits"), Path("input/a.fits")]
        self.assertEqual(select_image_paths(paths), [paths[1], paths[0]])
        parser = argparse.ArgumentParser()
        add_run_options(parser)
        args = parser.parse_args([])
        self.assertIsNone(args.image)
        self.assertIsNone(args.max_images)
        self.assertFalse(args.plan)
        self.assertFalse(args.skip_plots)

    def test_explicit_selection_is_deduplicated_before_count_limit(self):
        paths = [Path("input/z.fits"), Path("input/a.fits"), Path("input/b.fits")]
        self.assertEqual(
            select_image_paths(paths, ["z.fits", "a.fits", "a.fits"], max_images=1),
            [Path("input/a.fits")],
        )
        self.assertEqual(select_image_paths(paths, ["b.fits"]), [paths[2]])
        self.assertEqual(select_image_paths(paths, max_images=99), sorted(paths))

    def test_typo_or_path_in_selector_gives_a_specific_correction(self):
        paths = [Path("input/a.fits")]
        with self.assertRaisesRegex(ValueError, "not found.*missing.fits.*a.fits"):
            select_image_paths(paths, ["missing.fits"])
        with self.assertRaisesRegex(ValueError, "Set the directory with --data-dir"):
            select_image_paths(paths, ["input/a.fits"])
        with self.assertRaisesRegex(ValueError, "No FITS images found"):
            select_image_paths([])

    def test_limits_reject_zero_negative_or_fractional_values(self):
        parser = argparse.ArgumentParser()
        add_run_options(parser)
        parser.add_argument("--max-detections", type=positive_int, default=300_000)
        for option in ["--max-images", "--max-detections"]:
            for value in ["0", "-2", "2.5"]:
                error = io.StringIO()
                with self.subTest(option=option, value=value), contextlib.redirect_stderr(error):
                    with self.assertRaises(SystemExit) as result:
                        parser.parse_args([option, value])
                    self.assertEqual(result.exception.code, 2)
                    self.assertIn("at least 1", error.getvalue())
        with self.assertRaises(ValueError):
            select_image_paths([Path("a.fits")], max_images=2.5)

    def test_plan_uses_header_dimensions_and_file_sizes_without_reading_pixels(self):
        paths = [Path("input/a.fits"), Path("input/b.fits")]
        with patch.object(Path, "stat", return_value=SimpleNamespace(st_size=1024)), \
             patch.object(Path, "open", side_effect=AssertionError("Pixel read")), \
             patch("builtins.open", side_effect=AssertionError("Pixel read")):
            plan = build_run_plan(paths, max_detections=5, skip_plots=True,
                                  image_shapes={"a.fits": (400, 300), "b.fits": (512, 512)},
                                  discovered_count=4)
        self.assertTrue(plan["is_image_subset"])
        self.assertEqual(plan["selected_image_count"], 2)
        self.assertEqual(plan["selected_input_bytes"], 2048)
        self.assertEqual(plan["max_initial_detections_per_image"], 5)
        self.assertEqual(plan["images"][0]["single_float32_array_bytes"], 480_000)
        self.assertEqual(plan["total_saved_image_array_payload_bytes"], 2_880_000 + 6_291_456)
        self.assertTrue(plan["skip_plots"])
        self.assertEqual(len(plan["saved_image_arrays"]), 6)
        json.dumps(plan, allow_nan=False)

    def test_missing_shapes_leave_array_totals_unknown(self):
        with patch.object(Path, "stat", return_value=SimpleNamespace(st_size=17)):
            plan = build_run_plan([Path("a.fits")], max_detections=300_000, discovered_count=1)
        self.assertFalse(plan["is_image_subset"])
        self.assertIsNone(plan["images"][0]["single_float32_array_bytes"])
        self.assertIsNone(plan["total_saved_image_array_payload_bytes"])
        self.assertIsNone(plan["largest_single_float32_array_bytes"])


if __name__ == "__main__":
    unittest.main()
