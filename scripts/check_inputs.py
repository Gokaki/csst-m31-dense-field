"""Check FITS images and reference catalogs before running ver04."""

from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from csst_m31.input_checks import check_ver04_inputs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="Directory containing FITS images and their matching reference catalogs.")
    parser.add_argument("--image", action="append", type=Path,
                        help="Select an image path, relative to --data-dir or absolute. Repeat to select more images.")
    parser.add_argument("--scan-pixels", action="store_true",
                        help="Read all selected pixels in blocks and check their float32 values for NaN or Inf.")
    parser.add_argument("--json", action="store_true", help="Print the results as JSON.")
    args = parser.parse_args(argv)
    selected = None if args.image is None else [path if path.is_absolute() else args.data_dir / path for path in args.image]
    report = check_ver04_inputs(args.data_dir, image_paths=selected, scan_pixels=args.scan_pixels)
    if args.json:
        print(json.dumps(report.to_dict(), indent=2, allow_nan=False))
    else:
        print(f"Checked: {report.scope}.")
        for issue in report.issues:
            print(f"{issue.severity.upper()}: {issue.path}: {issue.message}")
            print(f"  {issue.hint}")
        errors = sum(issue.severity == "error" for issue in report.issues)
        print(f"Selected images: {len(report.images)}. Errors: {errors}. Warnings: {len(report.issues) - errors}.")
    return 0 if report.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
