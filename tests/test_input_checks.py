"""Input checks exercised with small constructed FITS images and catalogs."""

from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from csst_m31.input_checks import check_fits_image, check_loaded_image_pixels, check_ver04_inputs


class InputChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        requested = os.environ.get("CSST_INPUT_TEST_DIR")
        cls.base = Path(requested) if requested else Path(tempfile.mkdtemp(prefix="csst-input-checks-"))
        cls.base.mkdir(parents=True, exist_ok=True)

    def setUp(self):
        self.directory = Path(tempfile.mkdtemp(prefix=self._testMethodName + "-", dir=self.base))

    def make_input(self, stem="example_18_L0_V01", *, data=None, hdus=None, reference=None):
        image = self.directory / (stem + ".fits")
        if hdus is None:
            header = fits.Header({"FILTER": "NUV"})
            hdus = [fits.PrimaryHDU(), fits.ImageHDU(np.zeros((64, 80), dtype=np.float32) if data is None else data, header=header)]
        fits.HDUList(hdus).writeto(image)
        if reference is None:
            reference = "# xImage yImage ra_orig dec_orig mag\n" + "".join(
                f"{5 + i % 6 * 10} {5 + i // 6 * 10} {10 + i / 10000} {41 + i / 10000} {20 + i / 100}\n"
                for i in range(36))
        image.with_name(stem + "_top1000.cat").write_text(reference)
        return image

    def codes(self, report):
        return {issue.code for issue in report.issues}

    def test_valid_headers_without_loading_pixels(self):
        image = self.make_input()
        digest = hashlib.sha256(image.read_bytes()).hexdigest()
        def forbid_data(_):
            raise AssertionError("Header checks loaded image pixels")
        with patch.object(fits.ImageHDU, "data", new=property(forbid_data)):
            report = check_ver04_inputs(self.directory)
        self.assertTrue(report.ok, report.to_dict())
        self.assertEqual(report.images[0]["shape"], [64, 80])
        self.assertFalse(report.images[0]["pixel_scan"])
        self.assertEqual(hashlib.sha256(image.read_bytes()).hexdigest(), digest)

    def test_missing_directory_and_empty_selection(self):
        self.assertIn("data_directory", self.codes(check_ver04_inputs(self.directory / "missing")))
        self.assertIn("no_images", self.codes(check_ver04_inputs(self.directory)))
        self.make_input()
        self.assertIn("no_images", self.codes(check_ver04_inputs(self.directory, image_paths=[])))

    def test_selected_file_excludes_unselected_error(self):
        image = self.make_input()
        (self.directory / "invalid_17_L0_V01.fits").write_text("not a FITS file")
        self.assertTrue(check_ver04_inputs(self.directory, image_paths=[image]).ok)
        self.assertFalse(check_ver04_inputs(self.directory).ok)

    def test_wrong_extension_and_dimension(self):
        for index, hdus in enumerate([
            [fits.PrimaryHDU(np.zeros((4, 6)))],
            [fits.PrimaryHDU(), fits.ImageHDU(np.zeros((2, 4, 6)))],
            [fits.PrimaryHDU(), fits.BinTableHDU.from_columns([fits.Column(name="VALUE", format="E", array=[1.0, 2.0])])],
        ]):
            with self.subTest(index=index):
                image = self.make_input(stem=f"case{index}_{index}_L0_V01", hdus=hdus)
                self.assertFalse(check_ver04_inputs(self.directory, image_paths=[image]).ok)

    def test_reference_errors_include_field_and_line(self):
        image = self.make_input(reference="# xImage yImage ra_orig dec_orig mag\n1 2 10 41 20\nwrong 2 10 41 20\n")
        report = check_ver04_inputs(self.directory)
        self.assertFalse(report.ok)
        issue = next(issue for issue in report.issues if issue.code == "reference_numeric_xImage")
        self.assertIn("line 3", issue.message)
        self.assertIn("xImage", issue.message)
        self.assertIn("one-based", issue.hint)
        self.assertEqual(Path(issue.path), image.with_name(image.stem + "_top1000.cat"))

    def test_missing_columns_wrong_row_width_and_single_row(self):
        for index, content in enumerate([
            "# xImage yImage mag\n1 2 20\n2 3 21\n",
            "# xImage yImage ra_orig dec_orig mag\n1 2 10 41 20\n2 3 10 41\n",
            "# xImage yImage ra_orig dec_orig mag\n1 2 10 41 20\n",
            "xImage yImage ra_orig dec_orig mag\n1 2 10 41 20\n2 3 10 41 21\n",
        ]):
            with self.subTest(index=index):
                image = self.make_input(stem=f"catalog{index}_{index}_L0_V01", reference=content)
                self.assertFalse(check_ver04_inputs(self.directory, image_paths=[image]).ok)

    def test_pixel_scan_is_explicit_and_preserves_bytes(self):
        data = np.ones((64, 80), dtype=np.float32)
        data[4, 5] = np.nan
        data[6, 7] = np.inf
        image = self.make_input(data=data)
        before = hashlib.sha256(image.read_bytes()).hexdigest()
        self.assertTrue(check_ver04_inputs(self.directory).ok)
        report = check_ver04_inputs(self.directory, scan_pixels=True)
        self.assertFalse(report.ok)
        self.assertEqual(report.images[0]["nonfinite_pixels"], 2)
        self.assertEqual(report.images[0]["pixels_checked"], 64 * 80)
        self.assertEqual(hashlib.sha256(image.read_bytes()).hexdigest(), before)

    def test_loaded_array_and_float32_overflow(self):
        data = np.ones((64, 80), dtype=np.float64)
        data[4, 5] = 1e100
        before = data.tobytes()
        data.flags.writeable = False
        report = check_loaded_image_pixels(data, "constructed-array")
        self.assertFalse(report.ok)
        self.assertEqual(report.images[0]["nonfinite_pixels"], 1)
        self.assertEqual(data.tobytes(), before)

    def test_truncated_pixels_and_unsigned_scaled_image(self):
        image = self.make_input(data=np.arange(64 * 80, dtype=np.uint16).reshape(64, 80))
        self.assertTrue(check_fits_image(image, scan_pixels=True).ok)
        raw = image.read_bytes()
        with fits.open(image) as hdus:
            required_end = hdus[1].fileinfo()["datLoc"] + 64 * 80 * 2
        truncated = self.directory / "truncated.fits"
        truncated.write_bytes(raw[:required_end - 1])
        self.assertIn("fits_truncated", self.codes(check_fits_image(truncated)))

    def test_colliding_chip_outputs(self):
        self.make_input(stem="first_18_L0_V01")
        self.make_input(stem="second_18_L0_V01")
        self.assertIn("duplicate_chip", self.codes(check_ver04_inputs(self.directory)))

    def test_cli_json_and_exit_status(self):
        self.make_input()
        command = [sys.executable, str(ROOT / "scripts/check_inputs.py"), "--data-dir", str(self.directory), "--json"]
        result = subprocess.run(command, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(json.loads(result.stdout)["ok"])
        result = subprocess.run(command[:-3] + ["--data-dir", str(self.directory / "missing"), "--json"], text=True, capture_output=True)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertFalse(json.loads(result.stdout)["ok"])
        self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
