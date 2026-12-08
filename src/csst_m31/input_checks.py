"""Check ver04 image headers, reference catalogs, and optional pixel values."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterable
import math
import warnings

REFERENCE_COLUMNS = ("xImage", "yImage", "ra_orig", "dec_orig", "mag")


@dataclass(frozen=True)
class InputIssue:
    """A problem with an input file and a suggested next step."""

    severity: str
    code: str
    path: str
    message: str
    hint: str


@dataclass
class InputReport:
    """Results from checking selected input files."""

    scope: str = "FITS headers and reference rows"
    images: list[dict[str, Any]] = field(default_factory=list)
    catalogs: list[dict[str, Any]] = field(default_factory=list)
    issues: list[InputIssue] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not any(issue.severity == "error" for issue in self.issues)

    def to_dict(self) -> dict[str, Any]:
        result = asdict(self)
        result["ok"] = self.ok
        return result

    def extend(self, other: InputReport) -> None:
        self.images.extend(other.images)
        self.catalogs.extend(other.catalogs)
        self.issues.extend(other.issues)


def _issue(report, severity, code, path, message, hint):
    report.issues.append(InputIssue(severity, code, str(path), message, hint))


def _count(number, noun):
    return f"{number} {noun}{'' if number == 1 else 's'}"


def _scan_pixels(shape, read_block):
    import numpy as np

    invalid = checked = 0
    width = min(shape[1], 1_048_576)
    height = min(128, max(1, 1_048_576 // width))
    for y in range(0, shape[0], height):
        for x in range(0, shape[1], width):
            with np.errstate(over="ignore", invalid="ignore"):
                block = np.asarray(read_block(y, min(y + height, shape[0]), x,
                                             min(x + width, shape[1])), dtype=np.float32)
            checked += int(block.size)
            invalid += int(block.size - np.count_nonzero(np.isfinite(block)))
    return checked, invalid


def check_loaded_image_pixels(data, path: str | Path = "<loaded image>") -> InputReport:
    """Check a loaded image in blocks using ver04's float32 representation."""
    report = InputReport(scope="Loaded image pixels")
    shape = tuple(getattr(data, "shape", ()))
    meta = {"path": str(path), "shape": list(shape), "pixel_scan": False,
            "pixels_checked": 0, "nonfinite_pixels": None}
    report.images.append(meta)
    if len(shape) != 2 or any(size <= 0 for size in shape):
        _issue(report, "error", "image_shape", path,
               f"Image shape is {shape}; ver04 requires a nonempty two-dimensional image.",
               "Supply one two-dimensional image in FITS extension 1.")
        return report
    try:
        meta["pixel_scan"] = True
        checked, invalid = _scan_pixels(shape, lambda y0, y1, x0, x1: data[y0:y1, x0:x1])
        meta.update(pixels_checked=checked, nonfinite_pixels=invalid)
        if invalid:
            _issue(report, "error", "nonfinite_pixels", path,
                   f"NaN or Inf after conversion to float32: {_count(invalid, 'pixel')}.",
                   "Review the image calibration and bad-pixel treatment before running ver04.")
    except Exception as exc:
        _issue(report, "error", "pixel_read", path, f"Could not inspect image pixels: {exc}",
               "Supply a readable numeric image with values that fit in float32.")
    return report


def check_fits_image(path: str | Path, *, scan_pixels: bool = False) -> InputReport:
    """Read extension 1 metadata; scan its pixels when requested."""
    path = Path(path)
    report = InputReport(scope="FITS headers and pixels" if scan_pixels else "FITS headers")
    meta = {"path": str(path), "extension": 1, "shape": None, "filter": None,
            "pixel_scan": False, "pixels_checked": 0, "nonfinite_pixels": None}
    report.images.append(meta)
    if not path.is_file():
        _issue(report, "error", "image_missing", path, "The image path does not point to a file.",
               "Check the selected image path and its read permissions.")
        return report
    try:
        from astropy.io import fits
    except ImportError:
        _issue(report, "error", "missing_dependency", path, "Reading FITS headers requires Astropy.",
               "Install the project requirements in the Python environment running this command.")
        return report
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            with fits.open(path, mode="readonly", memmap=False, lazy_load_hdus=True) as hdus:
                try:
                    hdu = hdus[1]
                except (IndexError, KeyError):
                    _issue(report, "error", "fits_extension", path, "FITS extension 1 is missing.",
                           "Prepare an input copy with the two-dimensional image in extension 1.")
                    return report
                if not hdu.is_image:
                    _issue(report, "error", "fits_extension", path,
                           f"Extension 1 is {type(hdu).__name__}; ver04 expects an image.",
                           "Prepare an input copy with the two-dimensional image in extension 1.")
                    return report
                shape = tuple(int(size) for size in hdu.shape)
                meta["shape"] = list(shape)
                if len(shape) != 2 or any(size <= 0 for size in shape):
                    _issue(report, "error", "image_shape", path,
                           f"Extension 1 has shape {shape}; ver04 requires a nonempty two-dimensional image.",
                           "Select an input containing one two-dimensional image in extension 1.")
                    return report
                bitpix = hdu.header.get("BITPIX")
                if bitpix not in (8, 16, 32, 64, -32, -64):
                    _issue(report, "error", "fits_bitpix", path, f"Unsupported image BITPIX: {bitpix!r}.",
                           "Check the FITS image data type and regenerate a readable input copy.")
                    return report
                meta["bitpix"] = int(bitpix)
                for key, default in (("BSCALE", 1), ("BZERO", 0)):
                    if not math.isfinite(float(hdu.header.get(key, default))):
                        _issue(report, "error", "fits_scale", path, f"{key} is not finite.",
                               "Check the image scaling metadata before processing this file.")
                meta["filter"] = str(hdu.header.get("FILTER", "UNKNOWN"))
                if "FILTER" not in hdu.header or not meta["filter"].strip():
                    _issue(report, "warning", "filter_metadata", path,
                           f"FILTER is missing or empty; ver04 will use {meta['filter']!r}.",
                           "Check the filter metadata for this exposure.")
                info = hdu.fileinfo()
                compressed = isinstance(hdu, fits.CompImageHDU) or getattr(info["file"], "compression", None)
                if not compressed:
                    pixel_end = info["datLoc"] + shape[0] * shape[1] * abs(bitpix) // 8
                    if path.stat().st_size < pixel_end:
                        _issue(report, "error", "fits_truncated", path,
                               "The file ends before all pixels declared by extension 1 are present.",
                               "Obtain a complete copy of this FITS file before processing it.")
                        return report
                if scan_pixels and report.ok:
                    checked, invalid = _scan_pixels(shape, lambda y0, y1, x0, x1: hdu.section[y0:y1, x0:x1])
                    meta.update(pixel_scan=True, pixels_checked=checked, nonfinite_pixels=invalid)
                    if invalid:
                        _issue(report, "error", "nonfinite_pixels", path,
                               f"NaN or Inf after conversion to float32: {_count(invalid, 'pixel')}.",
                               "Review the image calibration and bad-pixel treatment before running ver04.")
        except Exception as exc:
            _issue(report, "error", "fits_read", path, f"Could not read the FITS input: {exc}",
                   "Check that this is a complete, readable FITS image.")
        finally:
            if not any(issue.code == "fits_truncated" for issue in report.issues):
                for message in dict.fromkeys(str(item.message) for item in caught):
                    _issue(report, "warning", "fits_warning", path, message,
                           "Review this FITS warning before processing the image.")
    return report


def check_reference_catalog(path: str | Path, *, image_shape=None) -> InputReport:
    """Check the whitespace-delimited reference format used by ver04."""
    path = Path(path)
    report = InputReport(scope="Reference rows")
    meta = {"path": str(path), "columns": [], "rows": None, "finite_magnitudes": 0}
    report.catalogs.append(meta)
    if not path.is_file():
        _issue(report, "error", "reference_missing", path, "The reference catalog path does not point to a file.",
               "Place the image's <image-stem>_top1000.cat beside its FITS file.")
        return report
    counts, examples = Counter(), {}
    def mark(code, line, detail=""):
        counts[code] += 1
        examples.setdefault(code, f"line {line}" + (f": {detail}" if detail else ""))
    try:
        with path.open(encoding="utf-8") as handle:
            first = handle.readline()
            if not first.startswith("#"):
                _issue(report, "error", "reference_header", path,
                       "The first line must start with # followed by whitespace-separated column names.",
                       "Use the reference .cat format described in docs/data-inputs.md.")
                return report
            names = first[1:].strip().split()
            meta["columns"] = names
            missing = [name for name in REFERENCE_COLUMNS if name not in names]
            if missing or len(names) != len(set(names)):
                detail = f"Missing columns: {', '.join(missing)}." if missing else "Column names are repeated."
                _issue(report, "error", "reference_columns", path, detail,
                       "Use unique columns including xImage, yImage, ra_orig, dec_orig, and mag.")
                return report
            indexes = {name: names.index(name) for name in REFERENCE_COLUMNS}
            rows = 0
            for line_number, line in enumerate(handle, start=2):
                parts = line.split("#", 1)[0].split()
                if not parts:
                    continue
                rows += 1
                if len(parts) != len(names):
                    mark("row_width", line_number, f"{len(parts)} values, expected {len(names)}")
                    continue
                values = {}
                for name, index in indexes.items():
                    try:
                        value = float(parts[index])
                    except ValueError:
                        mark(f"numeric_{name}", line_number, repr(parts[index][:60]))
                        continue
                    if not math.isfinite(value):
                        mark(f"finite_{name}", line_number)
                        continue
                    values[name] = value
                if "mag" in values:
                    meta["finite_magnitudes"] += 1
                if "dec_orig" in values and not -90 <= values["dec_orig"] <= 90:
                    mark("declination", line_number)
                if "ra_orig" in values and not 0 <= values["ra_orig"] < 360:
                    mark("ra_wrap", line_number)
                if image_shape and "xImage" in values and "yImage" in values:
                    if not (1 <= values["xImage"] <= image_shape[1] and 1 <= values["yImage"] <= image_shape[0]):
                        mark("image_bounds", line_number)
            meta["rows"] = rows
    except (OSError, UnicodeError) as exc:
        _issue(report, "error", "reference_read", path, f"Could not read the reference catalog: {exc}",
               "Supply a readable UTF-8 reference file with whitespace-separated fields.")
        return report
    for code, count in counts.items():
        example = examples[code]
        if code == "row_width":
            message = f"The number of values differs from the header in {_count(count, 'reference row')} ({example})."
            hint = "Use the same whitespace-separated columns as the header."
        elif code.startswith("numeric_"):
            name = code[8:]
            message = f"{name} contains {_count(count, 'non-numeric value')} ({example})."
            unit = "one-based pixels" if name in ("xImage", "yImage") else "degrees" if name in ("ra_orig", "dec_orig") else "magnitudes"
            hint = f"Check {name} against the source reference catalog and supply numeric values in {unit}."
        elif code.startswith("finite_"):
            name = code[7:]
            message = f"{name} contains NaN or Inf in {_count(count, 'row')} ({example})."
            hint = "Check these missing reference magnitudes; ver04 excludes non-finite magnitudes." if name == "mag" else f"Provide finite numeric {name} coordinates for the WCS fit and reference matching."
        else:
            message = {"declination": f"Declination is outside [-90, 90] degrees in {_count(count, 'row')} ({example}).",
                       "ra_wrap": f"Right ascension is outside [0, 360) degrees in {_count(count, 'row')}; SkyCoord will wrap these values ({example}).",
                       "image_bounds": f"Positions fall outside the image's one-based coordinate range in {_count(count, 'reference row')} ({example})."}[code]
            hint = {"declination": "Supply dec_orig in degrees within [-90, 90].",
                    "ra_wrap": "Check that ra_orig is in degrees, or confirm that wrapping is intended.",
                    "image_bounds": "Check xImage/yImage against the image dimensions using one-based pixels."}[code]
        severity = "warning" if code in ("finite_mag", "ra_wrap", "image_bounds") else "error"
        _issue(report, severity, f"reference_{code}", path, message, hint)
    if meta["rows"] < 2:
        _issue(report, "error", "reference_rows", path, f"The reference catalog has {_count(meta['rows'], 'data row')}; ver04 needs at least two rows.",
               "Supply the full reference catalog for this image.")
    elif round(0.70 * meta["rows"]) < 21:
        _issue(report, "warning", "reference_wcs_count", path,
               "The 70% WCS training split has fewer samples than the degree-5 model's 21 terms.",
               "Use a reference catalog with enough well-distributed sources to constrain the existing WCS model.")
    if meta["finite_magnitudes"] < 25:
        _issue(report, "warning", "reference_magnitude_count", path,
               f"Available finite reference magnitudes: {meta['finite_magnitudes']}. Ver04 needs at least 25 matched finite calibrators for its standard photometric zero point.",
               "Review the available reference magnitudes before interpreting calibrated photometry.")
    return report


def check_ver04_inputs(data_dir: str | Path, *, image_paths: Iterable[str | Path] | None = None,
                       scan_pixels: bool = False) -> InputReport:
    """Check selected images, or *.fits files directly in the input directory."""
    data_dir = Path(data_dir)
    report = InputReport(scope="FITS headers, reference rows, and pixels" if scan_pixels else "FITS headers and reference rows")
    if not data_dir.is_dir():
        _issue(report, "error", "data_directory", data_dir, "The input path does not point to a directory.",
               "Set --data-dir to the directory containing your FITS images and matching reference catalogs.")
        return report
    try:
        paths = [Path(path) for path in image_paths] if image_paths is not None else sorted(data_dir.glob("*.fits"))
    except OSError as exc:
        _issue(report, "error", "data_directory", data_dir, f"Could not list the input directory: {exc}",
               "Check the input directory and its read permissions.")
        return report
    if not paths:
        _issue(report, "error", "no_images", data_dir, "No selected *.fits images were found.",
               "Place FITS images directly in --data-dir, or check the image selection.")
        return report
    chips = {}
    for path in paths:
        tokens = path.stem.split("_")
        chip = tokens[-3] if len(tokens) >= 3 else ""
        if not chip:
            _issue(report, "error", "image_name", path, "The image filename does not contain a chip token in the expected position.",
                   "Use the documented naming pattern, such as example_18_L0_V01.fits.")
        elif chip in chips:
            _issue(report, "error", "duplicate_chip", path,
                   f"This image and {chips[chip]} both write to chip{chip}.",
                   "Run images with the same chip in separate output directories.")
        chips[chip] = str(path)
        image_report = check_fits_image(path, scan_pixels=scan_pixels)
        image_report.images[0]["chip"] = chip
        report.extend(image_report)
        shape = image_report.images[0]["shape"]
        usable_shape = shape if shape and len(shape) == 2 and all(size > 0 for size in shape) else None
        report.extend(check_reference_catalog(path.with_name(f"{path.stem}_top1000.cat"), image_shape=usable_shape))
    return report
