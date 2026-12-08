"""Build an empirical PSF and measure fluxes with fixed-template photometry."""

from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from csst_m31.background import estimate_background
from csst_m31.io import load_fits_image, load_reference_catalog
from csst_m31.metadata import infer_from_filename
from csst_m31.psf import (
    build_empirical_psf,
    calibrate_zero_point,
    corrected_reference_xy,
    run_template_photometry,
    select_psf_stars,
)
from csst_m31.psf_plots import (
    save_photometry_residual_plot,
    save_psf_image,
    save_psf_star_montage,
)


@dataclass
class PSFSummaryRow:
    image: str
    chip: str
    catalog: str
    n_reference: int
    n_psf_candidates: int
    n_psf_cutouts_used: int
    psf_size: int
    psf_fwhm_pixel: float
    zp_psf: float
    ref_phot_rms_mag: float
    n_zp_used: int
    n_detection_photometry: int


def find_catalog_for_chip(catalog_dir: Path, chip: str) -> Path | None:
    matches = sorted(catalog_dir.glob(f"*_{chip}_*_top1000.cat"))
    return matches[0] if matches else None


def find_detection_catalog(detection_dir: Path, image_stem: str) -> Path | None:
    matches = sorted(detection_dir.glob(f"{image_stem}__initial_detections.csv"))
    return matches[0] if matches else None


def write_summary(path: Path, rows: list[PSFSummaryRow]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def run(args: argparse.Namespace) -> list[PSFSummaryRow]:
    image_dir = Path(args.image_dir)
    catalog_dir = Path(args.catalog_dir)
    detection_dir = Path(args.detection_dir)
    out_psf = Path(args.output_psf_dir)
    out_catalog = Path(args.output_catalog_dir)
    out_fig = Path(args.output_figure_dir)
    out_report = Path(args.output_report)
    for directory in [out_psf, out_catalog, out_fig, out_report.parent]:
        directory.mkdir(parents=True, exist_ok=True)

    rows: list[PSFSummaryRow] = []
    for image_path in sorted(image_dir.glob("*.fits")):
        chip = infer_from_filename(image_path, "chip")
        catalog_path = find_catalog_for_chip(catalog_dir, chip)
        if catalog_path is None:
            print(f"{image_path.name}: no reference catalog found")
            continue

        reference = load_reference_catalog(catalog_path)
        if not isinstance(reference, pd.DataFrame):
            reference = reference.to_pandas()
        reference = reference.copy().reset_index(drop=True)
        xy = corrected_reference_xy(reference, pixel_offset=args.pixel_offset)
        reference["x"] = xy[:, 0]
        reference["y"] = xy[:, 1]

        data, _ = load_fits_image(image_path)
        image = np.asarray(data, dtype=np.float32)
        bkg = estimate_background(
            image,
            box_size=args.background_box_size,
            filter_size=args.background_filter_size,
            sigma_clip=args.sigma_clip,
        )

        psf_stars = select_psf_stars(
            reference,
            image.shape,
            pixel_offset=args.pixel_offset,
            max_stars=args.max_psf_stars,
            cutout_size=args.psf_size,
            min_neighbor_distance=args.min_neighbor_distance,
            mag_low_quantile=args.mag_low_quantile,
            mag_high_quantile=args.mag_high_quantile,
        )
        if len(psf_stars) < args.min_psf_stars:
            psf_stars = select_psf_stars(
                reference,
                image.shape,
                pixel_offset=args.pixel_offset,
                max_stars=args.max_psf_stars,
                cutout_size=args.psf_size,
                min_neighbor_distance=max(args.min_neighbor_distance / 2.0, 10.0),
                mag_low_quantile=0.0,
                mag_high_quantile=0.85,
            )

        psf_model, cutouts = build_empirical_psf(bkg.subtracted, psf_stars, cutout_size=args.psf_size)
        stem = image_path.stem
        np.savez_compressed(
            out_psf / f"{stem}__empirical_psf.npz",
            psf=psf_model.data,
            fwhm_pixel=psf_model.fwhm_pixel,
            n_stars=psf_model.n_stars,
            size=psf_model.size,
        )
        psf_stars.to_csv(out_catalog / f"{stem}__psf_stars.csv", index=False)
        save_psf_image(
            psf_model.data,
            out_fig / "psf_models" / f"{stem}__empirical_psf.png",
            f"{stem} empirical PSF, FWHM={psf_model.fwhm_pixel:.2f}px",
        )
        save_psf_star_montage(
            cutouts,
            out_fig / "psf_stars" / f"{stem}__psf_star_montage.png",
            f"{stem} PSF star cutouts",
        )

        ref_phot = run_template_photometry(
            bkg.subtracted,
            bkg.rms,
            psf_model.data,
            reference,
            max_sources=None,
        )
        zp, rms, n_zp, ref_calibrated = calibrate_zero_point(ref_phot, mag_column="mag")
        ref_calibrated.to_csv(out_catalog / f"{stem}__reference_psf_photometry.csv", index=False)
        save_photometry_residual_plot(
            ref_calibrated,
            out_fig / "photometry" / f"{stem}__reference_phot_residuals.png",
            f"{stem} reference PSF photometry, RMS={rms:.3f} mag",
        )

        detection_path = find_detection_catalog(detection_dir, stem)
        n_detection_photometry = 0
        if detection_path is not None and args.max_detection_sources != 0:
            detections = pd.read_csv(detection_path)
            det_phot = run_template_photometry(
                bkg.subtracted,
                bkg.rms,
                psf_model.data,
                detections,
                max_sources=args.max_detection_sources,
            )
            det_phot["mag_psf"] = det_phot["mag_inst_psf"] + zp
            det_phot.to_csv(out_catalog / f"{stem}__detection_psf_photometry.csv", index=False)
            n_detection_photometry = len(det_phot)

        rows.append(
            PSFSummaryRow(
                image=image_path.name,
                chip=chip,
                catalog=catalog_path.name,
                n_reference=len(reference),
                n_psf_candidates=len(psf_stars),
                n_psf_cutouts_used=psf_model.n_stars,
                psf_size=psf_model.size,
                psf_fwhm_pixel=psf_model.fwhm_pixel,
                zp_psf=zp,
                ref_phot_rms_mag=rms,
                n_zp_used=n_zp,
                n_detection_photometry=n_detection_photometry,
            )
        )
        print(
            f"{image_path.name}: PSF stars={psf_model.n_stars}, "
            f"FWHM={psf_model.fwhm_pixel:.2f}px, ref RMS={rms:.3f} mag, "
            f"detections phot={n_detection_photometry}"
        )

    if rows:
        write_summary(out_report, rows)
    print(f"PSF baseline finished for {len(rows)} images.")
    return rows


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build an empirical PSF and measure fixed-template source fluxes.")
    parser.add_argument("--image-dir", default="data/raw/images")
    parser.add_argument("--catalog-dir", default="data/raw/reference_catalogs")
    parser.add_argument("--detection-dir", default="outputs/catalogs/initial_detections")
    parser.add_argument("--output-psf-dir", default="data/interim/psf")
    parser.add_argument("--output-catalog-dir", default="outputs/catalogs/psf_baseline")
    parser.add_argument("--output-figure-dir", default="outputs/figures")
    parser.add_argument("--output-report", default="outputs/reports/psf_baseline_summary.csv")
    parser.add_argument("--pixel-offset", type=float, default=-1.0)
    parser.add_argument("--background-box-size", type=int, default=256)
    parser.add_argument("--background-filter-size", type=int, default=3)
    parser.add_argument("--sigma-clip", type=float, default=3.0)
    parser.add_argument("--psf-size", type=int, default=31)
    parser.add_argument("--max-psf-stars", type=int, default=80)
    parser.add_argument("--min-psf-stars", type=int, default=15)
    parser.add_argument("--min-neighbor-distance", type=float, default=35.0)
    parser.add_argument("--mag-low-quantile", type=float, default=0.0)
    parser.add_argument("--mag-high-quantile", type=float, default=0.25)
    parser.add_argument("--max-detection-sources", type=int, default=50000)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    run(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
