"""Estimate the background and detect bright sources with the modular baseline."""

from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from csst_m31.background import estimate_background
from csst_m31.detection import detect_sources_dao
from csst_m31.io import load_fits_image, load_reference_catalog
from csst_m31.metadata import infer_from_filename
from csst_m31.visualization import save_detection_overlay, save_image_triplet


@dataclass
class BaselineSummaryRow:
    image: str
    chip: str
    catalog: str
    shape: str
    median: float
    p01: float
    p99: float
    bkg_median: float
    rms_median: float
    n_detected: int
    n_reference: int
    n_reference_matched: int
    match_radius_pixel: float
    median_match_distance_pixel: float
    rms_match_distance_pixel: float
    median_dx_pixel: float
    median_dy_pixel: float
    best_reference_offset_x: float
    best_reference_offset_y: float
    best_offset_n_reference_matched: int
    best_offset_median_match_distance_pixel: float
    best_offset_rms_match_distance_pixel: float
    best_offset_median_dx_pixel: float
    best_offset_median_dy_pixel: float


def sample_stats(data: np.ndarray, max_pixels: int = 1_500_000) -> tuple[float, float, float]:
    step = max(1, int(np.sqrt(data.size / max_pixels)))
    sample = np.asarray(data[::step, ::step], dtype=np.float32)
    values = sample[np.isfinite(sample)]
    if values.size == 0:
        return float("nan"), float("nan"), float("nan")
    p01, median, p99 = np.percentile(values, [1.0, 50.0, 99.0])
    return float(median), float(p01), float(p99)


def find_catalog_for_chip(catalog_dir: Path, chip: str) -> Path | None:
    patterns = [
        f"*_{chip}_*_top1000.cat",
        f"*chip{chip}*.cat",
        f"*{chip}*.cat",
    ]
    for pattern in patterns:
        matches = sorted(catalog_dir.glob(pattern))
        if matches:
            return matches[0]
    return None


def match_reference_pixels(
    detections: pd.DataFrame,
    reference: pd.DataFrame,
    radius: float,
) -> dict[str, float | int]:
    if detections.empty or reference.empty:
        return empty_match_metrics(radius)
    required = {"xImage", "yImage"}
    if not required.issubset(reference.columns):
        return empty_match_metrics(radius)

    det_xy = detections[["x", "y"]].to_numpy(dtype=float)
    ref_xy = reference[["xImage", "yImage"]].to_numpy(dtype=float)
    valid = np.isfinite(ref_xy).all(axis=1)
    ref_xy = ref_xy[valid]
    if len(det_xy) == 0 or len(ref_xy) == 0:
        return empty_match_metrics(radius)

    tree = cKDTree(det_xy)
    primary = query_reference_matches(tree, det_xy, ref_xy, radius)
    offset_metrics = []
    for offset_x, offset_y in [(0.0, 0.0), (-1.0, -1.0), (1.0, 1.0)]:
        metrics = query_reference_matches(
            tree,
            det_xy,
            ref_xy + np.array([offset_x, offset_y], dtype=float),
            radius,
        )
        metrics["offset_x"] = offset_x
        metrics["offset_y"] = offset_y
        offset_metrics.append(metrics)

    best = sorted(
        offset_metrics,
        key=lambda item: (
            -int(item["n_reference_matched"]),
            float(item["median_match_distance_pixel"])
            if np.isfinite(float(item["median_match_distance_pixel"]))
            else float("inf"),
        ),
    )[0]
    primary.update(
        {
            "best_reference_offset_x": float(best["offset_x"]),
            "best_reference_offset_y": float(best["offset_y"]),
            "best_offset_n_reference_matched": int(best["n_reference_matched"]),
            "best_offset_median_match_distance_pixel": float(best["median_match_distance_pixel"]),
            "best_offset_rms_match_distance_pixel": float(best["rms_match_distance_pixel"]),
            "best_offset_median_dx_pixel": float(best["median_dx_pixel"]),
            "best_offset_median_dy_pixel": float(best["median_dy_pixel"]),
        }
    )
    return primary


def query_reference_matches(
    tree: cKDTree,
    det_xy: np.ndarray,
    ref_xy: np.ndarray,
    radius: float,
) -> dict[str, float | int]:
    distances, indices = tree.query(ref_xy, distance_upper_bound=radius)
    matched = np.isfinite(distances) & (indices < len(det_xy))
    if not matched.any():
        return empty_match_metrics(radius)

    matched_det = det_xy[indices[matched]]
    matched_ref = ref_xy[matched]
    delta = matched_det - matched_ref
    return {
        "n_reference_matched": int(matched.sum()),
        "match_radius_pixel": float(radius),
        "median_match_distance_pixel": float(np.median(distances[matched])),
        "rms_match_distance_pixel": float(np.sqrt(np.mean(distances[matched] ** 2))),
        "median_dx_pixel": float(np.median(delta[:, 0])),
        "median_dy_pixel": float(np.median(delta[:, 1])),
    }


def empty_match_metrics(radius: float) -> dict[str, float | int]:
    return {
        "n_reference_matched": 0,
        "match_radius_pixel": float(radius),
        "median_match_distance_pixel": float("nan"),
        "rms_match_distance_pixel": float("nan"),
        "median_dx_pixel": float("nan"),
        "median_dy_pixel": float("nan"),
        "best_reference_offset_x": float("nan"),
        "best_reference_offset_y": float("nan"),
        "best_offset_n_reference_matched": 0,
        "best_offset_median_match_distance_pixel": float("nan"),
        "best_offset_rms_match_distance_pixel": float("nan"),
        "best_offset_median_dx_pixel": float("nan"),
        "best_offset_median_dy_pixel": float("nan"),
    }


def write_summary(path: Path, rows: list[BaselineSummaryRow]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def run(args: argparse.Namespace) -> list[BaselineSummaryRow]:
    image_dir = Path(args.image_dir)
    catalog_dir = Path(args.catalog_dir)
    out_catalog = Path(args.output_catalog_dir)
    out_fig = Path(args.output_figure_dir)
    out_report = Path(args.output_report)
    out_catalog.mkdir(parents=True, exist_ok=True)
    out_fig.mkdir(parents=True, exist_ok=True)
    out_report.parent.mkdir(parents=True, exist_ok=True)

    rows: list[BaselineSummaryRow] = []
    image_paths = sorted(image_dir.glob("*.fits"))
    for image_path in image_paths:
        chip = infer_from_filename(image_path, "chip")
        catalog_path = find_catalog_for_chip(catalog_dir, chip) if chip else None
        reference = (
            load_reference_catalog(catalog_path)
            if catalog_path is not None
            else pd.DataFrame(columns=["xImage", "yImage"])
        )
        if not isinstance(reference, pd.DataFrame):
            reference = reference.to_pandas()

        data, _ = load_fits_image(image_path)
        image = np.asarray(data, dtype=np.float32)
        median, p01, p99 = sample_stats(image)

        bkg = estimate_background(
            image,
            box_size=args.background_box_size,
            filter_size=args.background_filter_size,
            sigma_clip=args.sigma_clip,
        )
        detections = detect_sources_dao(
            bkg.normalized,
            fwhm=args.fwhm,
            threshold_sigma=args.threshold_sigma,
            max_sources=args.max_sources,
        )
        detections.insert(0, "image", image_path.name)
        detections.insert(1, "chip", chip)

        stem = image_path.stem
        detections.to_csv(out_catalog / f"{stem}__initial_detections.csv", index=False)
        save_image_triplet(
            image,
            bkg.background,
            bkg.subtracted,
            out_fig / "sample_images" / f"{stem}__background_preview.png",
            title=f"{stem} background baseline",
        )
        save_detection_overlay(
            bkg.subtracted,
            detections,
            out_fig / "detections" / f"{stem}__detections_overlay.png",
            title=f"{stem} detections: {len(detections)}",
        )

        match = match_reference_pixels(detections, reference, args.match_radius_pixel)
        rows.append(
            BaselineSummaryRow(
                image=image_path.name,
                chip=chip,
                catalog=catalog_path.name if catalog_path else "",
                shape="x".join(str(v) for v in image.shape),
                median=median,
                p01=p01,
                p99=p99,
                bkg_median=float(np.nanmedian(bkg.background)),
                rms_median=float(np.nanmedian(bkg.rms)),
                n_detected=len(detections),
                n_reference=len(reference),
                **match,
            )
        )
        print(f"{image_path.name}: {len(detections)} detections, {match['n_reference_matched']} ref matches")

    if rows:
        write_summary(out_report, rows)
    return rows


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Estimate the background and detect bright point-source candidates.")
    parser.add_argument("--image-dir", default="data/raw/images")
    parser.add_argument("--catalog-dir", default="data/raw/reference_catalogs")
    parser.add_argument("--output-catalog-dir", default="outputs/catalogs/initial_detections")
    parser.add_argument("--output-figure-dir", default="outputs/figures")
    parser.add_argument("--output-report", default="outputs/reports/baseline_detection_summary.csv")
    parser.add_argument("--background-box-size", type=int, default=256)
    parser.add_argument("--background-filter-size", type=int, default=3)
    parser.add_argument("--sigma-clip", type=float, default=3.0)
    parser.add_argument("--fwhm", type=float, default=3.0)
    parser.add_argument("--threshold-sigma", type=float, default=8.0)
    parser.add_argument("--max-sources", type=int, default=None)
    parser.add_argument("--match-radius-pixel", type=float, default=3.0)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    rows = run(args)
    print(f"Baseline detection finished for {len(rows)} images.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
