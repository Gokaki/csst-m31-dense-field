"""Inventory FITS images and reference catalogs.

This script inventories raw CSST M31 images and reference catalogs.
It writes CSV/JSON reports under `outputs/reports/` by default.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from csst_m31.metadata import scan_dataset


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Scan CSST M31 images and reference catalogs.")
    parser.add_argument(
        "--image-dir",
        default="data/raw/images",
        help="Directory containing raw FITS images. Default: data/raw/images",
    )
    parser.add_argument(
        "--catalog-dir",
        default="data/raw/reference_catalogs",
        help="Directory containing reference catalogs. Default: data/raw/reference_catalogs",
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/reports",
        help="Directory for inventory reports. Default: outputs/reports",
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    summary = scan_dataset(args.image_dir, args.catalog_dir, args.output_dir)
    print("Input inventory complete.")
    print(f"Images: {summary['n_images']} ({summary['n_image_errors']} errors)")
    print(f"Reference catalogs: {summary['n_reference_catalogs']} ({summary['n_catalog_errors']} errors)")
    print(f"Reports written to: {summary['output_dir']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
