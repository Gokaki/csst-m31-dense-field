"""Compare reference positions with the header WCS and fit a refined WCS."""

from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd
from astropy.wcs import WCS


PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from csst_m31.io import load_reference_catalog, read_fits_header
from csst_m31.metadata import infer_from_filename
from csst_m31.wcs_plots import save_residual_histogram, save_residual_vector_plot
from csst_m31.wcsfit import (
    evaluate_wcs,
    fit_refined_wcs,
    reference_pixel_sky,
    save_wcs_header,
)


@dataclass
class WCSSummaryRow:
    image: str
    chip: str
    catalog: str
    model: str
    n_points: int
    n_used_for_fit: int
    median_sep_mas: float
    rms_sep_mas: float
    p68_sep_mas: float
    p95_sep_mas: float
    median_dra_cosdec_mas: float
    median_ddec_mas: float
    pixel_offset: float
    sip_degree: int | None


def find_catalog_for_chip(catalog_dir: Path, chip: str) -> Path | None:
    matches = sorted(catalog_dir.glob(f"*_{chip}_*_top1000.cat"))
    return matches[0] if matches else None


def write_summary(path: Path, rows: list[WCSSummaryRow]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def add_summary_row(
    rows: list[WCSSummaryRow],
    image_name: str,
    chip: str,
    catalog_name: str,
    model: str,
    stats,
    n_used_for_fit: int,
    pixel_offset: float,
    sip_degree: int | None,
) -> None:
    rows.append(
        WCSSummaryRow(
            image=image_name,
            chip=chip,
            catalog=catalog_name,
            model=model,
            n_points=stats.n_points,
            n_used_for_fit=n_used_for_fit,
            median_sep_mas=stats.median_sep_mas,
            rms_sep_mas=stats.rms_sep_mas,
            p68_sep_mas=stats.p68_sep_mas,
            p95_sep_mas=stats.p95_sep_mas,
            median_dra_cosdec_mas=stats.median_dra_cosdec_mas,
            median_ddec_mas=stats.median_ddec_mas,
            pixel_offset=pixel_offset,
            sip_degree=sip_degree,
        )
    )


def run(args: argparse.Namespace) -> list[WCSSummaryRow]:
    image_dir = Path(args.image_dir)
    catalog_dir = Path(args.catalog_dir)
    out_residual = Path(args.output_residual_dir)
    out_wcs = Path(args.output_wcs_dir)
    out_fig = Path(args.output_figure_dir)
    out_report = Path(args.output_report)
    out_residual.mkdir(parents=True, exist_ok=True)
    out_wcs.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)
    out_report.parent.mkdir(parents=True, exist_ok=True)
    rows: list[WCSSummaryRow] = []

    for image_path in sorted(image_dir.glob("*.fits")):
        chip = infer_from_filename(image_path, "chip")
        catalog_path = find_catalog_for_chip(catalog_dir, chip)
        if catalog_path is None:
            print(f"{image_path.name}: no reference catalog found")
            continue

        reference = load_reference_catalog(catalog_path)
        if not isinstance(reference, pd.DataFrame):
            reference = reference.to_pandas()
        xy, sky = reference_pixel_sky(reference, pixel_offset=args.pixel_offset)

        header = read_fits_header(image_path)
        header_wcs = WCS(header)
        header_residuals, header_stats = evaluate_wcs(header_wcs, xy, sky)
        stem = image_path.stem
        header_residuals.to_csv(out_residual / f"{stem}__header_wcs_residuals.csv", index=False)
        save_residual_vector_plot(
            header_residuals,
            out_fig / "wcs" / f"{stem}__header_wcs_vectors.png",
            f"{stem} header WCS residuals",
        )
        save_residual_histogram(
            header_residuals,
            out_fig / "wcs" / f"{stem}__header_wcs_hist.png",
            f"{stem} header WCS residuals",
        )
        add_summary_row(
            rows,
            image_path.name,
            chip,
            catalog_path.name,
            "header",
            header_stats,
            n_used_for_fit=0,
            pixel_offset=args.pixel_offset,
            sip_degree=None,
        )

        fitted_wcs, keep, fitted_residuals, fitted_stats = fit_refined_wcs(
            xy,
            sky,
            sip_degree=args.sip_degree,
            sigma_clip=args.sigma_clip,
            n_iter=args.n_iter,
        )
        fitted_residuals.to_csv(out_residual / f"{stem}__refined_wcs_residuals.csv", index=False)
        save_wcs_header(fitted_wcs, out_wcs / f"{stem}__refined_wcs.fits")
        save_residual_vector_plot(
            fitted_residuals,
            out_fig / "wcs" / f"{stem}__refined_wcs_vectors.png",
            f"{stem} refined WCS residuals",
        )
        save_residual_histogram(
            fitted_residuals,
            out_fig / "wcs" / f"{stem}__refined_wcs_hist.png",
            f"{stem} refined WCS residuals",
        )
        add_summary_row(
            rows,
            image_path.name,
            chip,
            catalog_path.name,
            "refined",
            fitted_stats,
            n_used_for_fit=int(keep.sum()),
            pixel_offset=args.pixel_offset,
            sip_degree=args.sip_degree,
        )
        print(
            f"{image_path.name}: header rms={header_stats.rms_sep_mas:.3f} mas, "
            f"refined rms={fitted_stats.rms_sep_mas:.3f} mas, used={int(keep.sum())}/{len(keep)}"
        )

    if rows:
        write_summary(out_report, rows)
    print(f"WCS validation finished for {len(rows) // 2} images.")
    return rows


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Compare reference positions with the header WCS and fit a refined WCS.")
    parser.add_argument("--image-dir", default="data/raw/images")
    parser.add_argument("--catalog-dir", default="data/raw/reference_catalogs")
    parser.add_argument("--output-residual-dir", default="outputs/catalogs/wcs_residuals")
    parser.add_argument("--output-wcs-dir", default="data/interim/wcs")
    parser.add_argument("--output-figure-dir", default="outputs/figures")
    parser.add_argument("--output-report", default="outputs/reports/wcs_validation_summary.csv")
    parser.add_argument("--pixel-offset", type=float, default=-1.0)
    parser.add_argument("--sip-degree", type=int, default=2)
    parser.add_argument("--sigma-clip", type=float, default=3.0)
    parser.add_argument("--n-iter", type=int, default=3)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    run(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
