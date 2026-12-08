"""Exercise ver04 run selection, input errors and unchanged numerical outputs."""

from pathlib import Path
import datetime
import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/run_0611ver04_pipeline.py"


class UsageChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        supplied = os.environ.get("CSST_TEST_OUTPUT_DIR")
        if supplied:
            cls.work = Path(supplied)
            cls.work.mkdir(parents=True, exist_ok=False)
        else:
            temporary = tempfile.TemporaryDirectory(prefix="csst-usage-")
            cls.addClassCleanup(temporary.cleanup)
            cls.work = Path(temporary.name)
        cls.receipts = []
        cls.input = cls.work / "input"
        result = cls.invoke([ROOT / "tests/make_fixture.py", "--output-dir", cls.input])
        if result.returncode:
            raise RuntimeError(result.stderr)
        # This unselected input makes an accidental all-file run observable.
        (cls.input / "z_broken_17_L0_V01.fits").write_bytes(b"Not a FITS image")

    @classmethod
    def invoke(cls, args):
        command = [sys.executable, *map(str, args)]
        started = datetime.datetime.now().astimezone().isoformat()
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                                text=True, timeout=60)
        cls.receipts.append({"command": command, "started": started,
                             "ended": datetime.datetime.now().astimezone().isoformat(),
                             "returncode": result.returncode,
                             "stdout": result.stdout, "stderr": result.stderr})
        (cls.work / "Commands.json").write_text(json.dumps(cls.receipts, indent=2) + "\n")
        return result

    def run_cli(self, output, *extra, data=None):
        return self.invoke([PIPELINE, "--data-dir", data or self.input,
                            "--output-dir", output, *extra])

    def test_plan_selects_one_image_and_leaves_output_absent(self):
        output = self.work / "planned-only"
        result = self.run_cli(output, "--max-images", "1", "--plan")
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["discovered_image_count"], 2)
        self.assertEqual(plan["selected_image_count"], 1)
        self.assertTrue(plan["is_image_subset"])
        self.assertEqual(plan["images"][0]["filename"], "synthetic_18_L0_V01.fits")
        self.assertEqual(plan["largest_single_float32_array_bytes"], 512 * 512 * 4)
        self.assertEqual(plan["total_saved_image_array_payload_bytes"], 6 * 512 * 512 * 4)
        self.assertFalse(plan["input_checks"]["images"][0]["pixel_scan"])
        self.assertFalse(output.exists())

    def test_unselected_bad_image_is_reported_when_selected(self):
        output = self.work / "bad-input-result"
        result = self.run_cli(output)
        self.assertEqual(result.returncode, 2)
        self.assertIn("z_broken_17_L0_V01.fits", result.stderr)
        self.assertFalse(output.exists())

    def test_missing_and_empty_inputs_fail_before_output(self):
        empty = self.work / "empty"
        empty.mkdir()
        for name, data in (("missing", self.work / "missing"), ("empty", empty)):
            with self.subTest(name=name):
                output = self.work / f"result-{name}"
                result = self.run_cli(output, data=data)
                self.assertEqual(result.returncode, 2)
                self.assertIn("--data-dir", result.stderr)
                self.assertFalse(output.exists())

    def test_invalid_selection_and_limits_fail_before_output(self):
        for index, args in enumerate((("--image", "absent.fits"),
                                      ("--max-images", "0"),
                                      ("--max-detections", "-1"))):
            with self.subTest(args=args):
                output = self.work / f"invalid-{index}"
                result = self.run_cli(output, *args)
                self.assertEqual(result.returncode, 2)
                self.assertFalse(output.exists())

    def test_existing_output_is_unchanged_and_can_still_be_planned(self):
        output = self.work / "existing"
        output.mkdir()
        marker = output / "keep.txt"
        marker.write_text("existing result\n")
        args = ("--image", "synthetic_18_L0_V01.fits")
        result = self.run_cli(output, *args)
        self.assertEqual(result.returncode, 2)
        self.assertIn("already exists", result.stderr)
        self.assertEqual(marker.read_text(), "existing result\n")
        self.assertEqual(sorted(path.name for path in output.iterdir()), ["keep.txt"])
        planned = self.run_cli(output, *args, "--plan")
        self.assertEqual(planned.returncode, 0, planned.stderr)
        json.loads(planned.stdout)
        self.assertEqual(sorted(path.name for path in output.iterdir()), ["keep.txt"])

    def test_nonfinite_pixels_stop_processing_before_chip_outputs(self):
        import numpy as np
        from astropy.io import fits

        data_dir = self.work / "nonfinite-input"
        data_dir.mkdir()
        image = np.ones((32, 32), dtype=np.float32)
        image[10, 10] = np.nan
        path = data_dir / "example_18_L0_V01.fits"
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(image)]).writeto(path)
        path.with_name(path.stem + "_top1000.cat").write_text(
            "# xImage yImage ra_orig dec_orig mag\n"
            "5 5 10.0 41.0 15\n6 6 10.1 41.1 16\n")
        original = path.read_bytes()
        output = self.work / "nonfinite-result"
        checked = self.invoke([ROOT / "scripts/check_inputs.py", "--data-dir", data_dir,
                               "--scan-pixels", "--json"])
        self.assertEqual(checked.returncode, 2, checked.stderr)
        report = json.loads(checked.stdout)
        self.assertEqual(report["images"][0]["nonfinite_pixels"], 1)
        result = self.run_cli(output, data=data_dir)
        self.assertEqual(result.returncode, 2)
        self.assertIn("NaN or Inf", result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(list(output.glob("chip*")), [])
        self.assertFalse((output / "summary_all_chips.json").exists())
        self.assertEqual(path.read_bytes(), original)

    def test_skipping_pngs_keeps_all_numerical_files_identical(self):
        normal, lean = self.work / "normal", self.work / "without-png"
        for output, extra in ((normal, ()), (lean, ("--skip-plots",))):
            result = self.run_cli(output, "--max-images", "1", *extra)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Summary:", result.stdout)
            self.assertEqual(sorted(path.name for path in output.glob("chip*")), ["chip18"])
            summary = json.loads((output / "summary_all_chips.json").read_text())
            self.assertEqual(summary["chips"][0]["detections"], 81)
            self.assertEqual(summary["chips"][0]["joint"]["n_joint_success"], 80)
        self.assertEqual(len(list(normal.rglob("*.png"))), 10)
        self.assertEqual(list(lean.rglob("*.png")), [])
        expected = {path.relative_to(normal) for path in normal.rglob("*")
                    if path.is_file() and path.suffix != ".png" and path.name != "run_plan.json"}
        actual = {path.relative_to(lean) for path in lean.rglob("*")
                  if path.is_file() and path.name != "run_plan.json"}
        self.assertEqual(expected, actual)
        for relative in expected:
            self.assertEqual((normal / relative).read_bytes(),
                             (lean / relative).read_bytes(), str(relative))


if __name__ == "__main__":
    unittest.main(verbosity=2)
