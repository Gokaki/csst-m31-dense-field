"""Crowded-field ver04 pipeline: empirical PSF, joint photometry, residual passes, and quality layers.

Pixels exported as xImage/yImage are one-based. Quality scores are heuristic proxies.
The method and numerical constants are retained from the project source.
"""
#!/usr/bin/env python3

from __future__ import annotations

import argparse

import sys

import csv

import json

import math

from dataclasses import dataclass

from pathlib import Path

import numpy as np

from astropy.io import fits

from astropy.coordinates import SkyCoord

import astropy.units as u

from scipy.ndimage import gaussian_filter

from scipy.ndimage import maximum_filter

from scipy.ndimage import zoom

from scipy.ndimage import map_coordinates

from scipy.optimize import lsq_linear

from scipy.spatial import cKDTree

from PIL import Image

from PIL import ImageDraw

SRC_ROOT = Path(__file__).resolve().parents[1] / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from csst_m31.input_checks import check_ver04_inputs, check_loaded_image_pixels
from csst_m31.run_options import add_run_options, select_image_paths, build_run_plan, positive_int

PEAK_SIGMA = 1.0

DETECTION_SIGMA = 12.0

CHIP_DETECTION_SIGMA = {"12": 12.0, "13": 11.0, "17": 12.0, "18": 10.0}

MAX_FILTER_SIZE = 3

EDGE_MARGIN = 8

MAX_DETECTIONS_PER_CHIP = 300_000

PATCH_RADIUS = 14

PSF_SIZE = 31

NUV_APERTURE_RADIUS = 1.5

DEFAULT_APERTURE_RADIUS = 2.5

SKY_INNER_RADIUS = 5.0

SKY_OUTER_RADIUS = 8.0

BRIGHT_CORE_RADIUS = 3.0

BRIGHT_WING_INNER_RADIUS = 2.5

BRIGHT_WING_OUTER_RADIUS = 8.0

BRIGHT_SKY_INNER_RADIUS = 10.0

BRIGHT_SKY_OUTER_RADIUS = 14.0

MATCH_RADIUS_PIX = 3.5

MIN_ZP_CALIBRATORS = 25

MIN_BRIGHT_ZP_CALIBRATORS = 5

WCS_POLY_ORDER = 5

PREVIEW_SIZE = 1600

MAX_OVERLAY_POINTS = 12_000

POSITION_ROUND_EDGES = (1_500, 6_000, 25_000)

POSITION_MAX_SUBTRACT = 25_000

POSITION_CENTROID_RADIUS = 3.5

POSITION_MAX_OFFSET = 1.25

BACKGROUND_BOX_SIZE = 128

BACKGROUND_SIGMA_CLIP = 3.0

JOINT_FIT_RADIUS = 8

JOINT_GROUP_RADIUS = 10.0

JOINT_MAX_SOURCES = 8

MAX_JOINT_FITS_PER_CHIP = 80_000

RESIDUAL_MAX_NEW_SOURCES = {"12": 3_000, "13": 8_000, "17": 3_000, "18": 12_000}

RESIDUAL_PASS_SIGMA = {"12": 7.0, "13": 6.5, "17": 7.0, "18": 5.5}

RESIDUAL_DUPLICATE_RADIUS = 2.0

@dataclass
class ChipMeasurements:
    x_image: np.ndarray
    y_image: np.ndarray
    peak_smooth: np.ndarray
    peak_adu: np.ndarray
    flux: np.ndarray
    flux_err: np.ndarray
    local_sky: np.ndarray
    is_saturation_like: np.ndarray
    flat_top_pixels: np.ndarray
    photometry_method: np.ndarray
    psf_corr: np.ndarray
    snr: np.ndarray
    nearest_neighbor_px: np.ndarray
    nearest_bright_px: np.ndarray
    edge_distance_px: np.ndarray
    delta_chi2_proxy: np.ndarray
    p_real_proxy: np.ndarray
    reliability_layer: np.ndarray
    position_shift_px: np.ndarray
    position_round: np.ndarray
    background_at_source: np.ndarray
    rms_at_source: np.ndarray
    joint_flux: np.ndarray
    joint_flux_err: np.ndarray
    joint_mag_inst: np.ndarray
    joint_chi2: np.ndarray
    joint_chi2_per_pix: np.ndarray
    joint_npix: np.ndarray
    joint_n_sources: np.ndarray
    joint_condition_number: np.ndarray
    joint_background: np.ndarray
    joint_fit_success: np.ndarray
    joint_fit_failure_reason: np.ndarray
    joint_flux_ratio_to_aperture: np.ndarray
    chi2_H0: np.ndarray
    chi2_H1: np.ndarray
    delta_chi2_source: np.ndarray
    detected_in_residual_pass: np.ndarray
    residual_pass_round: np.ndarray
    residual_snr: np.ndarray
    residual_psf_corr: np.ndarray
    photometry_method_v4: np.ndarray

@dataclass
class PolynomialSkyMap:
    center: SkyCoord
    x_center: float
    y_center: float
    x_scale: float
    y_scale: float
    order: int
    coeff_lon: np.ndarray
    coeff_lat: np.ndarray

    def pixel_to_world(self, x_image: np.ndarray, y_image: np.ndarray) -> SkyCoord:
        x_arr = np.asarray(x_image, dtype=np.float64)
        y_arr = np.asarray(y_image, dtype=np.float64)
        xn = (x_arr - self.x_center) / self.x_scale
        yn = (y_arr - self.y_center) / self.y_scale
        design = polynomial_design(xn, yn, self.order)
        lon = design @ self.coeff_lon
        lat = design @ self.coeff_lat
        offset_frame = self.center.skyoffset_frame()
        return SkyCoord(lon=lon * u.deg, lat=lat * u.deg, frame=offset_frame).icrs

def robust_sigma(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=np.float64).ravel()
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return 1.0
    median = float(np.median(arr))
    mad = float(np.median(np.abs(arr - median)))
    return max(mad / 0.6744897501960817, 1e-6)

def save_array_preview(path: Path, arr: np.ndarray, title: str = "", percentile_low: float = 1.0, percentile_high: float = 99.0) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = np.asarray(arr, dtype=np.float32)
    step_y = max(1, data.shape[0] // PREVIEW_SIZE)
    step_x = max(1, data.shape[1] // PREVIEW_SIZE)
    sample = data[::step_y, ::step_x]
    finite = sample[np.isfinite(sample)]
    if finite.size == 0:
        finite = np.array([0.0, 1.0], dtype=np.float32)
    vmin, vmax = np.percentile(finite, [percentile_low, percentile_high])
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
        vmin, vmax = float(np.nanmin(finite)), float(np.nanmax(finite) + 1e-6)
    norm = np.clip((sample - vmin) / (vmax - vmin), 0.0, 1.0)
    norm[~np.isfinite(norm)] = 0.0
    img = Image.fromarray((norm * 255).astype(np.uint8), mode="L").convert("RGB")
    draw = ImageDraw.Draw(img)
    draw.text((12, 12), f"{title} [{vmin:.3g}, {vmax:.3g}]", fill=(255, 220, 80))
    img.save(path)

def estimate_background_rms_map(data: np.ndarray, box_size: int = BACKGROUND_BOX_SIZE, sigma_clip: float = BACKGROUND_SIGMA_CLIP) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    image = np.asarray(data, dtype=np.float32)
    ny, nx = image.shape
    nby = int(math.ceil(ny / box_size))
    nbx = int(math.ceil(nx / box_size))
    bg_grid = np.full((nby, nbx), np.nan, dtype=np.float32)
    rms_grid = np.full((nby, nbx), np.nan, dtype=np.float32)
    for by in range(nby):
        y0, y1 = by * box_size, min(ny, (by + 1) * box_size)
        for bx in range(nbx):
            x0, x1 = bx * box_size, min(nx, (bx + 1) * box_size)
            vals = image[y0:y1, x0:x1].ravel()
            vals = vals[np.isfinite(vals)]
            if vals.size < 64:
                continue
            keep = np.ones(vals.size, dtype=bool)
            for _ in range(4):
                subset = vals[keep]
                med = float(np.median(subset))
                sig = robust_sigma(subset)
                new_keep = np.abs(vals - med) <= sigma_clip * sig
                if new_keep.sum() == keep.sum():
                    break
                keep = new_keep
            clipped = vals[keep]
            if clipped.size < 32:
                continue
            bg_grid[by, bx] = float(np.median(clipped))
            rms_grid[by, bx] = robust_sigma(clipped)
    bg_finite = bg_grid[np.isfinite(bg_grid)]
    rms_finite = rms_grid[np.isfinite(rms_grid) & (rms_grid > 0)]
    bg_fill = float(np.median(bg_finite)) if bg_finite.size else float(np.median(image[np.isfinite(image)]))
    rms_fill = float(np.median(rms_finite)) if rms_finite.size else robust_sigma(image[::8, ::8])
    bg_grid = np.where(np.isfinite(bg_grid), bg_grid, bg_fill).astype(np.float32)
    rms_grid = np.where(np.isfinite(rms_grid) & (rms_grid > 0), rms_grid, rms_fill).astype(np.float32)
    bg_map = zoom(bg_grid, (ny / bg_grid.shape[0], nx / bg_grid.shape[1]), order=1).astype(np.float32)[:ny, :nx]
    rms_map = zoom(rms_grid, (ny / rms_grid.shape[0], nx / rms_grid.shape[1]), order=1).astype(np.float32)[:ny, :nx]
    rms_map = np.where((rms_map > 0) & np.isfinite(rms_map), rms_map, rms_fill).astype(np.float32)
    normalized = (image - bg_map) / np.clip(rms_map, 1e-6, None)
    normalized[~np.isfinite(normalized)] = 0.0
    return bg_map, rms_map, normalized.astype(np.float32)

def parse_reference_catalog(path: Path) -> np.ndarray:
    with path.open("r", encoding="utf-8") as handle:
        names = handle.readline()[1:].strip().split()
    return np.genfromtxt(path, comments="#", names=names, dtype=None, encoding=None)

def chip_from_path(path: Path) -> str:
    parts = path.stem.split("_")
    return parts[-3]

def load_image(path: Path) -> tuple[np.ndarray, fits.Header]:
    with fits.open(path, memmap=False) as hdul:
        data = np.asarray(hdul[1].data, dtype=np.float32)
        header = hdul[1].header.copy()
    return data, header

def choose_aperture_radius(filter_name: str) -> float:
    name = str(filter_name).upper()
    if name == "NUV":
        return NUV_APERTURE_RADIUS
    return DEFAULT_APERTURE_RADIUS

def polynomial_design(x: np.ndarray, y: np.ndarray, order: int) -> np.ndarray:
    terms: list[np.ndarray] = []
    for total_degree in range(order + 1):
        for x_degree in range(total_degree + 1):
            y_degree = total_degree - x_degree
            terms.append((x**x_degree) * (y**y_degree))
    return np.vstack(terms).T

def fit_wcs_with_validation(ref_cat: np.ndarray, order: int = WCS_POLY_ORDER) -> tuple[PolynomialSkyMap, dict[str, float]]:
    x = np.asarray(ref_cat["xImage"], dtype=np.float64)
    y = np.asarray(ref_cat["yImage"], dtype=np.float64)
    sky = SkyCoord(ref_cat["ra_orig"] * u.deg, ref_cat["dec_orig"] * u.deg, frame="icrs")
    center = SkyCoord(np.median(sky.ra.deg) * u.deg, np.median(sky.dec.deg) * u.deg, frame="icrs")
    offset = sky.transform_to(center.skyoffset_frame())
    lon = np.asarray(offset.lon.deg, dtype=np.float64)
    lat = np.asarray(offset.lat.deg, dtype=np.float64)
    x_center = float(np.median(x))
    y_center = float(np.median(y))
    x_scale = float(max((np.max(x) - np.min(x)) / 2.0, 1.0))
    y_scale = float(max((np.max(y) - np.min(y)) / 2.0, 1.0))
    xn = (x - x_center) / x_scale
    yn = (y - y_center) / y_scale
    rng = np.random.default_rng(20260611)
    order_ids = rng.permutation(len(x))
    n_train = int(round(0.70 * len(x)))
    train = order_ids[:n_train]
    valid = order_ids[n_train:]
    design_train = polynomial_design(xn[train], yn[train], order)
    coeff_lon, *_ = np.linalg.lstsq(design_train, lon[train], rcond=None)
    coeff_lat, *_ = np.linalg.lstsq(design_train, lat[train], rcond=None)
    design_valid = polynomial_design(xn[valid], yn[valid], order)
    pred_lon = design_valid @ coeff_lon
    pred_lat = design_valid @ coeff_lat
    valid_resid_mas = np.hypot((pred_lon - lon[valid]) * np.cos(np.deg2rad(center.dec.deg)), pred_lat - lat[valid]) * 3_600_000.0
    design_all = polynomial_design(xn, yn, order)
    coeff_lon_all, *_ = np.linalg.lstsq(design_all, lon, rcond=None)
    coeff_lat_all, *_ = np.linalg.lstsq(design_all, lat, rcond=None)
    sky_map = PolynomialSkyMap(center, x_center, y_center, x_scale, y_scale, order, coeff_lon_all, coeff_lat_all)
    fitted = sky_map.pixel_to_world(x, y)
    all_resid = fitted.separation(sky).mas
    stats = {
        "wcs_order": float(order),
        "wcs_train_n": float(len(train)),
        "wcs_valid_n": float(len(valid)),
        "wcs_valid_rms_mas": float(np.sqrt(np.mean(valid_resid_mas**2))),
        "wcs_valid_median_mas": float(np.median(valid_resid_mas)),
        "wcs_valid_p95_mas": float(np.percentile(valid_resid_mas, 95)),
        "wcs_all_rms_mas": float(np.sqrt(np.mean(all_resid**2))),
    }
    return sky_map, stats

def build_empirical_psf(data: np.ndarray, ref_cat: np.ndarray, max_stars: int = 120) -> tuple[np.ndarray, dict[str, float]]:
    half = PSF_SIZE // 2
    x0 = np.asarray(ref_cat["xImage"], dtype=np.float64) - 1.0
    y0 = np.asarray(ref_cat["yImage"], dtype=np.float64) - 1.0
    mag = np.asarray(ref_cat["mag"], dtype=np.float64)
    tree = cKDTree(np.column_stack([x0, y0]))
    nn_dist, _ = tree.query(np.column_stack([x0, y0]), k=2)
    edge = np.minimum.reduce([x0, y0, data.shape[1] - 1 - x0, data.shape[0] - 1 - y0])
    good = (edge > half + 8) & (nn_dist[:, 1] > 18.0) & np.isfinite(mag)
    candidate_ids = np.argsort(mag[good])
    good_ids = np.flatnonzero(good)[candidate_ids]
    stamps: list[np.ndarray] = []
    for idx in good_ids:
        cx = int(round(x0[idx]))
        cy = int(round(y0[idx]))
        patch = data[cy - half : cy + half + 1, cx - half : cx + half + 1].astype(np.float32)
        if patch.shape != (PSF_SIZE, PSF_SIZE):
            continue
        flat_pixels = int(np.sum(patch >= 63000.0))
        if flat_pixels > 0:
            continue
        border = np.concatenate([patch[0, :], patch[-1, :], patch[:, 0], patch[:, -1]])
        signal = patch - np.median(border)
        signal = np.clip(signal, 0.0, None)
        total = float(np.sum(signal))
        if total <= 0:
            continue
        stamps.append(signal / total)
        if len(stamps) >= max_stars:
            break
    if len(stamps) < 5:
        yy, xx = np.indices((PSF_SIZE, PSF_SIZE), dtype=np.float32)
        center = (PSF_SIZE - 1) / 2.0
        psf = np.exp(-0.5 * ((xx - center) ** 2 + (yy - center) ** 2) / (1.6**2))
        psf = psf / np.sum(psf)
        return psf.astype(np.float32), {"psf_star_count": float(len(stamps)), "psf_fallback": 1.0}
    psf = np.median(np.stack(stamps, axis=0), axis=0)
    psf = np.clip(psf, 0.0, None)
    psf = psf / np.sum(psf)
    return psf.astype(np.float32), {"psf_star_count": float(len(stamps)), "psf_fallback": 0.0}

def make_preview_uint8(data: np.ndarray, max_size: int = PREVIEW_SIZE) -> tuple[np.ndarray, float]:
    scale = max(1, int(math.ceil(max(data.shape) / max_size)))
    small = np.asarray(data[::scale, ::scale], dtype=np.float32)
    finite = small[np.isfinite(small)]
    lo = float(np.percentile(finite, 1.0))
    hi = float(np.percentile(finite, 99.7))
    if hi <= lo:
        hi = lo + 1.0
    norm = np.clip((small - lo) / (hi - lo), 0.0, 1.0)
    stretched = np.sqrt(norm)
    return (stretched * 255.0).astype(np.uint8), float(scale)

def save_psf_png(psf: np.ndarray, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    arr = psf - np.min(psf)
    arr = arr / max(float(np.max(arr)), 1e-12)
    img = Image.fromarray((arr * 255).astype(np.uint8), mode="L").resize((PSF_SIZE * 12, PSF_SIZE * 12), Image.Resampling.NEAREST)
    img.save(path)

def save_overlay_png(data: np.ndarray, measurements: ChipMeasurements, ref_cat: np.ndarray, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    preview, scale = make_preview_uint8(data)
    img = Image.fromarray(preview, mode="L").convert("RGB")
    draw = ImageDraw.Draw(img)
    ids = np.argsort(measurements.p_real_proxy)[::-1][:MAX_OVERLAY_POINTS]
    for idx in ids:
        px = int(round((measurements.x_image[idx] - 1.0) / scale))
        py = int(round((measurements.y_image[idx] - 1.0) / scale))
        draw.ellipse((px - 1, py - 1, px + 1, py + 1), outline=(0, 255, 255))
    for x_ref, y_ref in zip(ref_cat["xImage"], ref_cat["yImage"], strict=False):
        px = int(round((float(x_ref) - 1.0) / scale))
        py = int(round((float(y_ref) - 1.0) / scale))
        draw.line((px - 4, py, px + 4, py), fill=(255, 80, 80))
        draw.line((px, py - 4, px, py + 4), fill=(255, 80, 80))
    draw.text((12, 12), "cyan: high p_real candidates; red: top1000 refs", fill=(255, 255, 0))
    img.save(path)

def save_density_png(measurements: ChipMeasurements, image_shape: tuple[int, int], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    bins = 512
    hist, _, _ = np.histogram2d(measurements.y_image - 1.0, measurements.x_image - 1.0, bins=bins, range=[[0, image_shape[0]], [0, image_shape[1]]])
    scaled = np.log1p(hist)
    scaled = scaled / max(float(np.max(scaled)), 1e-12)
    img = Image.fromarray((scaled * 255).astype(np.uint8), mode="L").convert("RGB")
    draw = ImageDraw.Draw(img)
    draw.text((10, 10), "candidate density, log scale", fill=(255, 255, 0))
    img.save(path)

def save_scatter_png(x: np.ndarray, y: np.ndarray, xlabel: str, ylabel: str, path: Path, y_abs_limit: float | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    width, height = 900, 620
    img = Image.new("RGB", (width, height), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    left, right, top, bottom = 80, 30, 40, 80
    good = np.isfinite(x) & np.isfinite(y)
    xs = np.asarray(x[good], dtype=np.float64)
    ys = np.asarray(y[good], dtype=np.float64)
    if xs.size == 0:
        draw.text((left, top), "no finite data", fill=(0, 0, 0))
        img.save(path)
        return
    xmin, xmax = float(np.percentile(xs, 1)), float(np.percentile(xs, 99))
    if xmax <= xmin:
        xmax = xmin + 1.0
    if y_abs_limit is None:
        ymin, ymax = float(np.percentile(ys, 1)), float(np.percentile(ys, 99))
    else:
        ymin, ymax = -float(y_abs_limit), float(y_abs_limit)
    if ymax <= ymin:
        ymax = ymin + 1.0
    draw.rectangle((left, top, width - right, height - bottom), outline=(0, 0, 0))
    if xs.size > 25_000:
        rng = np.random.default_rng(20260611)
        keep = rng.choice(xs.size, size=25_000, replace=False)
        xs = xs[keep]
        ys = ys[keep]
    for xval, yval in zip(xs, ys, strict=False):
        px = int(left + (xval - xmin) / (xmax - xmin) * (width - left - right))
        py = int((height - bottom) - (yval - ymin) / (ymax - ymin) * (height - top - bottom))
        if left <= px <= width - right and top <= py <= height - bottom:
            draw.point((px, py), fill=(20, 80, 180))
    if ymin < 0 < ymax:
        py0 = int((height - bottom) - (0.0 - ymin) / (ymax - ymin) * (height - top - bottom))
        draw.line((left, py0, width - right, py0), fill=(220, 80, 80))
    draw.text((left, height - 50), xlabel, fill=(0, 0, 0))
    draw.text((10, top), ylabel, fill=(0, 0, 0))
    draw.text((left, 12), f"x=[{xmin:.3g},{xmax:.3g}]  y=[{ymin:.3g},{ymax:.3g}]  n={np.sum(good)}", fill=(0, 0, 0))
    img.save(path)

def detect_candidates(data: np.ndarray, max_detections: int = MAX_DETECTIONS_PER_CHIP, threshold_sigma: float = DETECTION_SIGMA) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    sky = float(np.median(data[::8, ::8]))
    smoothed = gaussian_filter(data - sky, sigma=PEAK_SIGMA)
    sigma = robust_sigma(smoothed[::8, ::8])
    threshold = threshold_sigma * sigma
    local_max = smoothed == maximum_filter(smoothed, size=MAX_FILTER_SIZE, mode="nearest")
    good = local_max & (smoothed > threshold)
    good[:EDGE_MARGIN, :] = False
    good[-EDGE_MARGIN:, :] = False
    good[:, :EDGE_MARGIN] = False
    good[:, -EDGE_MARGIN:] = False
    yy, xx = np.nonzero(good)
    peaks = smoothed[yy, xx]
    order = np.argsort(peaks)[::-1]
    order = order[:max_detections]
    return xx[order].astype(np.int32), yy[order].astype(np.int32), peaks[order].astype(np.float32), sky, sigma

def detect_candidates_normalized(normalized: np.ndarray, max_detections: int = MAX_DETECTIONS_PER_CHIP, threshold_sigma: float = DETECTION_SIGMA) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    smoothed = gaussian_filter(np.asarray(normalized, dtype=np.float32), sigma=PEAK_SIGMA)
    sigma = robust_sigma(smoothed[::8, ::8])
    threshold = threshold_sigma * sigma
    local_max = smoothed == maximum_filter(smoothed, size=MAX_FILTER_SIZE, mode="nearest")
    good = local_max & (smoothed > threshold)
    good[:EDGE_MARGIN, :] = False
    good[-EDGE_MARGIN:, :] = False
    good[:, :EDGE_MARGIN] = False
    good[:, -EDGE_MARGIN:] = False
    yy, xx = np.nonzero(good)
    peaks = smoothed[yy, xx]
    order = np.argsort(peaks)[::-1][:max_detections]
    return xx[order].astype(np.int32), yy[order].astype(np.int32), peaks[order].astype(np.float32), sigma

def merge_candidate_lists(
    xx_a: np.ndarray,
    yy_a: np.ndarray,
    peaks_a: np.ndarray,
    xx_b: np.ndarray,
    yy_b: np.ndarray,
    peaks_b: np.ndarray,
    max_detections: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if len(xx_b) == 0:
        return xx_a, yy_a, peaks_a
    if len(xx_a) == 0:
        order = np.argsort(peaks_b)[::-1][:max_detections]
        return xx_b[order], yy_b[order], peaks_b[order]
    coords = np.vstack([np.column_stack([xx_a, yy_a]), np.column_stack([xx_b, yy_b])]).astype(np.int32)
    peaks = np.concatenate([peaks_a.astype(np.float32), (0.8 * peaks_b).astype(np.float32)])
    seen: dict[tuple[int, int], float] = {}
    for (x, y), peak in zip(coords, peaks, strict=False):
        key = (int(x), int(y))
        old = seen.get(key)
        if old is None or float(peak) > old:
            seen[key] = float(peak)
    merged = np.array([(x, y, p) for (x, y), p in seen.items()], dtype=np.float64)
    if merged.size == 0:
        return np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.float32)
    order = np.argsort(merged[:, 2])[::-1][:max_detections]
    return merged[order, 0].astype(np.int32), merged[order, 1].astype(np.int32), merged[order, 2].astype(np.float32)

def parabolic_offsets(data: np.ndarray, xx: np.ndarray, yy: np.ndarray, sky: float) -> tuple[np.ndarray, np.ndarray]:
    smoothed = gaussian_filter(data - sky, sigma=PEAK_SIGMA)
    center = smoothed[yy, xx]
    denom_x = smoothed[yy, xx - 1] - 2.0 * center + smoothed[yy, xx + 1]
    denom_y = smoothed[yy - 1, xx] - 2.0 * center + smoothed[yy + 1, xx]
    dx = np.where(np.abs(denom_x) > 1e-6, 0.5 * (smoothed[yy, xx - 1] - smoothed[yy, xx + 1]) / denom_x, 0.0)
    dy = np.where(np.abs(denom_y) > 1e-6, 0.5 * (smoothed[yy - 1, xx] - smoothed[yy + 1, xx]) / denom_y, 0.0)
    return np.clip(dx, -0.75, 0.75), np.clip(dy, -0.75, 0.75)

def centroid_offsets_on_work_image(work_image: np.ndarray, xx: np.ndarray, yy: np.ndarray, is_saturated: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    dx = np.zeros(len(xx), dtype=np.float64)
    dy = np.zeros(len(yy), dtype=np.float64)
    grid = np.arange(-PATCH_RADIUS, PATCH_RADIUS + 1, dtype=np.float32)
    gx, gy = np.meshgrid(grid, grid)
    radius = np.hypot(gx, gy)
    core_mask = radius <= POSITION_CENTROID_RADIUS
    wing_mask = (radius >= BRIGHT_WING_INNER_RADIUS) & (radius <= BRIGHT_WING_OUTER_RADIUS)
    sky_mask = (radius >= SKY_INNER_RADIUS) & (radius <= SKY_OUTER_RADIUS)
    padded = np.pad(work_image, PATCH_RADIUS, mode="reflect")
    for i, (x_pix, y_pix) in enumerate(zip(xx, yy, strict=True)):
        xp = int(x_pix) + PATCH_RADIUS
        yp = int(y_pix) + PATCH_RADIUS
        patch = padded[yp - PATCH_RADIUS : yp + PATCH_RADIUS + 1, xp - PATCH_RADIUS : xp + PATCH_RADIUS + 1].astype(np.float32)
        local_sky = float(np.median(patch[sky_mask]))
        signal = patch - local_sky
        mask = wing_mask if bool(is_saturated[i]) else core_mask
        weights = np.clip(signal[mask], 0.0, None).astype(np.float64)
        total = float(np.sum(weights))
        if total <= 1e-6:
            continue
        x_values = gx[mask].astype(np.float64)
        y_values = gy[mask].astype(np.float64)
        dx[i] = float(np.clip(np.sum(x_values * weights) / total, -POSITION_MAX_OFFSET, POSITION_MAX_OFFSET))
        dy[i] = float(np.clip(np.sum(y_values * weights) / total, -POSITION_MAX_OFFSET, POSITION_MAX_OFFSET))
    return dx, dy

def subtract_position_models(
    work_image: np.ndarray,
    x_image: np.ndarray,
    y_image: np.ndarray,
    total_flux: np.ndarray,
    psf: np.ndarray,
    indices: np.ndarray,
) -> None:
    half = PSF_SIZE // 2
    ny, nx = work_image.shape
    for idx in indices:
        if not np.isfinite(total_flux[idx]) or total_flux[idx] <= 0:
            continue
        cx = int(round(float(x_image[idx]) - 1.0))
        cy = int(round(float(y_image[idx]) - 1.0))
        x0 = max(0, cx - half)
        x1 = min(nx, cx + half + 1)
        y0 = max(0, cy - half)
        y1 = min(ny, cy + half + 1)
        if x1 <= x0 or y1 <= y0:
            continue
        px0 = x0 - (cx - half)
        px1 = px0 + (x1 - x0)
        py0 = y0 - (cy - half)
        py1 = py0 + (y1 - y0)
        work_image[y0:y1, x0:x1] -= float(total_flux[idx]) * psf[py0:py1, px0:px1].astype(np.float32)

def render_psf_patch(psf: np.ndarray, x0_based: float, y0_based: float, x0: int, y0: int, width: int, height: int) -> np.ndarray:
    yy, xx = np.mgrid[y0 : y0 + height, x0 : x0 + width]
    center = (np.array(psf.shape, dtype=float) - 1.0) / 2.0
    coords = np.vstack([(yy.ravel() - y0_based + center[0]), (xx.ravel() - x0_based + center[1])])
    patch = map_coordinates(psf, coords, order=1, mode="constant", cval=0.0)
    return patch.reshape(height, width).astype(np.float32)

def add_scaled_psf(model: np.ndarray, psf: np.ndarray, x0_based: float, y0_based: float, flux: float) -> bool:
    if not np.isfinite(flux) or flux <= 0:
        return False
    half = psf.shape[0] // 2
    cx = int(round(float(x0_based)))
    cy = int(round(float(y0_based)))
    x0, x1 = cx - half, cx + half + 1
    y0, y1 = cy - half, cy + half + 1
    ix0, ix1 = max(0, x0), min(model.shape[1], x1)
    iy0, iy1 = max(0, y0), min(model.shape[0], y1)
    if ix1 <= ix0 or iy1 <= iy0:
        return False
    patch = render_psf_patch(psf, x0_based, y0_based, ix0, iy0, ix1 - ix0, iy1 - iy0)
    model[iy0:iy1, ix0:ix1] += float(flux) * patch
    return True

def fit_local_joint_psf(
    image_sub: np.ndarray,
    rms_map: np.ndarray,
    source_xy: np.ndarray,
    source_flux: np.ndarray,
    psf: np.ndarray,
    target_index: int,
    tree: cKDTree,
    group_radius: float = JOINT_GROUP_RADIUS,
    fit_radius: int = JOINT_FIT_RADIUS,
    max_sources: int = JOINT_MAX_SOURCES,
) -> dict[str, float | int | bool | str]:
    tx, ty = source_xy[target_index]
    if not np.isfinite(tx) or not np.isfinite(ty):
        return {"success": False, "reason": "bad_xy"}
    cx, cy = int(round(tx)), int(round(ty))
    x0, x1 = cx - fit_radius, cx + fit_radius + 1
    y0, y1 = cy - fit_radius, cy + fit_radius + 1
    if x0 < 0 or y0 < 0 or x1 > image_sub.shape[1] or y1 > image_sub.shape[0]:
        return {"success": False, "reason": "edge"}
    idx = tree.query_ball_point([tx, ty], r=group_radius)
    if target_index not in idx:
        idx.append(target_index)
    idx = sorted(set(int(i) for i in idx), key=lambda i: (source_xy[i, 0] - tx) ** 2 + (source_xy[i, 1] - ty) ** 2)
    if len(idx) > max_sources:
        idx = [target_index] + [i for i in idx if i != target_index][: max_sources - 1]
    target_col = idx.index(target_index)
    cutout = np.asarray(image_sub[y0:y1, x0:x1], dtype=np.float64)
    rms_cutout = np.asarray(rms_map[y0:y1, x0:x1], dtype=np.float64)
    columns: list[np.ndarray] = []
    for i in idx:
        sx, sy = source_xy[i]
        columns.append(render_psf_patch(psf, sx, sy, x0, y0, x1 - x0, y1 - y0).ravel().astype(np.float64))
    columns.append(np.ones(cutout.size, dtype=np.float64))
    design = np.vstack(columns).T
    finite = np.isfinite(cutout.ravel()) & np.isfinite(rms_cutout.ravel()) & (rms_cutout.ravel() > 0)
    finite &= np.sum(np.abs(design[:, : len(idx)]), axis=1) > 1e-8
    if int(finite.sum()) < max(20, len(idx) + 2):
        return {"success": False, "reason": "too_few_pixels", "n_sources": len(idx), "npix": int(finite.sum())}
    weights = 1.0 / np.clip(rms_cutout.ravel()[finite], 1e-6, None)
    aw = design[finite] * weights[:, None]
    bw = cutout.ravel()[finite] * weights
    try:
        coeff, *_ = np.linalg.lstsq(aw, bw, rcond=None)
    except Exception:
        return {"success": False, "reason": "lstsq_failed", "n_sources": len(idx), "npix": int(finite.sum())}
    coeff[: len(idx)] = np.clip(coeff[: len(idx)], 0.0, None)
    model = design[finite] @ coeff
    chi2_h1 = float(np.sum(((cutout.ravel()[finite] - model) * weights) ** 2))
    coeff_h0 = coeff.copy()
    coeff_h0[target_col] = 0.0
    model_h0 = design[finite] @ coeff_h0
    chi2_h0 = float(np.sum(((cutout.ravel()[finite] - model_h0) * weights) ** 2))
    try:
        cond = float(np.linalg.cond(aw))
    except Exception:
        cond = float("nan")
    flux_err = float("nan")
    try:
        cov = np.linalg.pinv(aw.T @ aw)
        flux_err = float(np.sqrt(max(cov[target_col, target_col], 0.0)))
    except Exception:
        pass
    flux = float(coeff[target_col])
    return {
        "success": bool(np.isfinite(flux) and flux > 0),
        "reason": "ok" if np.isfinite(flux) and flux > 0 else "non_positive_flux",
        "flux": flux,
        "flux_err": flux_err,
        "mag_inst": -2.5 * np.log10(flux) if flux > 0 else float("nan"),
        "chi2_h0": chi2_h0,
        "chi2_h1": chi2_h1,
        "delta_chi2": chi2_h0 - chi2_h1,
        "chi2_per_pix": chi2_h1 / max(int(finite.sum()) - len(coeff), 1),
        "npix": int(finite.sum()),
        "n_sources": int(len(idx)),
        "condition": cond,
        "background": float(coeff[-1]),
        "flux_ratio": flux / max(float(source_flux[target_index]), 1e-12),
    }

def apply_joint_photometry(
    data: np.ndarray,
    background_map: np.ndarray,
    rms_map: np.ndarray,
    measurements: ChipMeasurements,
    psf: np.ndarray,
    max_fits: int = MAX_JOINT_FITS_PER_CHIP,
    indices: np.ndarray | None = None,
) -> None:
    image_sub = np.asarray(data, dtype=np.float32) - np.asarray(background_map, dtype=np.float32)
    source_xy = np.column_stack([measurements.x_image - 1.0, measurements.y_image - 1.0]).astype(np.float64)
    tree = cKDTree(source_xy)
    if indices is None:
        order = np.argsort(measurements.snr)[::-1]
        order = order[: min(int(max_fits), len(order))]
    else:
        order = np.asarray(indices, dtype=int)
    for idx in order:
        if measurements.is_saturation_like[idx]:
            measurements.joint_fit_failure_reason[idx] = "saturation_like_skip"
            continue
        result = fit_local_joint_psf(image_sub, rms_map, source_xy, measurements.flux, psf, int(idx), tree)
        measurements.joint_fit_success[idx] = bool(result.get("success", False))
        measurements.joint_fit_failure_reason[idx] = str(result.get("reason", "not_fit"))
        measurements.joint_n_sources[idx] = int(result.get("n_sources", 0) or 0)
        measurements.joint_npix[idx] = int(result.get("npix", 0) or 0)
        for field, target in [
            ("flux", measurements.joint_flux),
            ("flux_err", measurements.joint_flux_err),
            ("mag_inst", measurements.joint_mag_inst),
            ("chi2_h0", measurements.chi2_H0),
            ("chi2_h1", measurements.chi2_H1),
            ("delta_chi2", measurements.delta_chi2_source),
            ("chi2_per_pix", measurements.joint_chi2_per_pix),
            ("condition", measurements.joint_condition_number),
            ("background", measurements.joint_background),
            ("flux_ratio", measurements.joint_flux_ratio_to_aperture),
        ]:
            if field in result:
                target[idx] = float(result[field])
        if "chi2_h1" in result:
            measurements.joint_chi2[idx] = float(result["chi2_h1"])
        if measurements.joint_fit_success[idx]:
            measurements.photometry_method_v4[idx] = "joint_psf"

def render_model_image(
    image_shape: tuple[int, int],
    measurements: ChipMeasurements,
    psf: np.ndarray,
    aperture_fraction: float,
    wing_fraction: float,
    include_layers: tuple[str, ...] = ("precision_core", "bright_wing_good", "balanced_good"),
    max_sources: int | None = 80_000,
) -> np.ndarray:
    model = np.zeros(image_shape, dtype=np.float32)
    layer_ok = np.isin(measurements.reliability_layer.astype(str), list(include_layers))
    fallback_total = measurements.flux / np.where(measurements.is_saturation_like, max(wing_fraction, 1e-6), max(aperture_fraction, 1e-6))
    model_flux = np.where(measurements.joint_fit_success & np.isfinite(measurements.joint_flux) & (measurements.joint_flux > 0), measurements.joint_flux, fallback_total)
    use = np.flatnonzero(layer_ok & np.isfinite(model_flux) & (model_flux > 0))
    use = use[np.argsort(model_flux[use])[::-1]]
    if max_sources is not None:
        use = use[: int(max_sources)]
    for idx in use:
        add_scaled_psf(model, psf, float(measurements.x_image[idx] - 1.0), float(measurements.y_image[idx] - 1.0), float(model_flux[idx]))
    return model

def concatenate_measurements(a: ChipMeasurements, b: ChipMeasurements) -> ChipMeasurements:
    values = {}
    for name in a.__dataclass_fields__:  # type: ignore[attr-defined]
        arr_a = getattr(a, name)
        arr_b = getattr(b, name)
        values[name] = np.concatenate([arr_a, arr_b])
    return ChipMeasurements(**values)

def residual_pass_recovery(
    data: np.ndarray,
    background_map: np.ndarray,
    rms_map: np.ndarray,
    measurements: ChipMeasurements,
    psf: np.ndarray,
    filter_name: str,
    chip: str,
    aperture_fraction: float,
    wing_fraction: float,
    max_new: int,
) -> tuple[ChipMeasurements, dict[str, float]]:
    model = render_model_image(data.shape, measurements, psf, aperture_fraction, wing_fraction)
    residual = np.asarray(data, dtype=np.float32) - np.asarray(background_map, dtype=np.float32) - model
    residual_norm = residual / np.clip(rms_map, 1e-6, None)
    residual_norm[~np.isfinite(residual_norm)] = 0.0
    threshold = float(RESIDUAL_PASS_SIGMA.get(chip, 7.0))
    xx, yy, peaks, residual_sigma = detect_candidates_normalized(residual_norm, max_detections=max_new * 4, threshold_sigma=threshold)
    if len(xx) == 0:
        return measurements, {"residual_candidates_raw": 0.0, "residual_candidates_new": 0.0, "residual_sigma": float(residual_sigma), "residual_threshold": threshold}
    old_xy = np.column_stack([measurements.x_image - 1.0, measurements.y_image - 1.0])
    old_tree = cKDTree(old_xy)
    dist, _ = old_tree.query(np.column_stack([xx, yy]), k=1)
    keep = dist >= RESIDUAL_DUPLICATE_RADIUS
    kept = np.flatnonzero(keep)
    kept = kept[np.argsort(peaks[kept])[::-1]][:max_new]
    if len(kept) == 0:
        return measurements, {"residual_candidates_raw": float(len(xx)), "residual_candidates_new": 0.0, "residual_sigma": float(residual_sigma), "residual_threshold": threshold}
    new = measure_candidates(
        data,
        xx[kept],
        yy[kept],
        peaks[kept],
        float(np.median(background_map[::8, ::8])),
        psf,
        filter_name,
        background_map=background_map,
        rms_map=rms_map,
    )
    new.detected_in_residual_pass[:] = True
    new.residual_pass_round[:] = 1
    new.residual_snr[:] = peaks[kept]
    new.residual_psf_corr[:] = new.psf_corr
    combined = concatenate_measurements(measurements, new)
    stats = {
        "residual_candidates_raw": float(len(xx)),
        "residual_candidates_new": float(len(new.x_image)),
        "residual_sigma": float(residual_sigma),
        "residual_threshold": threshold,
        "residual_mean": float(np.mean(residual_norm[np.isfinite(residual_norm)])),
        "residual_rms": robust_sigma(residual_norm[::8, ::8]),
    }
    return combined, stats

def iterative_subtracted_positions(
    data: np.ndarray,
    xx: np.ndarray,
    yy: np.ndarray,
    flux: np.ndarray,
    is_saturated: np.ndarray,
    psf: np.ndarray,
    aperture_fraction: float,
    wing_fraction: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    work_image = data.astype(np.float32, copy=True)
    total_flux = np.asarray(flux, dtype=np.float64) / max(float(aperture_fraction), 1e-6)
    total_flux = np.where(np.asarray(is_saturated, dtype=bool), np.asarray(flux, dtype=np.float64) / max(float(wing_fraction), 1e-6), total_flux)
    x_out = xx.astype(np.float64) + 1.0
    y_out = yy.astype(np.float64) + 1.0
    position_round = np.zeros(len(xx), dtype=np.int16)
    edges = [0, *[edge for edge in POSITION_ROUND_EDGES if edge < len(xx)], len(xx)]
    for round_id in range(len(edges) - 1):
        start = edges[round_id]
        stop = edges[round_id + 1]
        if stop <= start:
            continue
        group = np.arange(start, stop, dtype=int)
        work_sky = float(np.median(work_image[::8, ::8]))
        dx_round, dy_round = parabolic_offsets(work_image, xx[group], yy[group], work_sky)
        x_out[group] = xx[group].astype(np.float64) + dx_round + 1.0
        y_out[group] = yy[group].astype(np.float64) + dy_round + 1.0
        position_round[group] = round_id + 1
        if round_id == len(edges) - 2:
            continue
        subtract_group = group[group < POSITION_MAX_SUBTRACT]
        subtract_position_models(work_image, x_out, y_out, total_flux, psf, subtract_group)
    shift_px = np.hypot(x_out - (xx.astype(np.float64) + 1.0), y_out - (yy.astype(np.float64) + 1.0))
    return x_out, y_out, shift_px, position_round

def measure_candidates(
    data: np.ndarray,
    xx: np.ndarray,
    yy: np.ndarray,
    peaks: np.ndarray,
    sky: float,
    psf: np.ndarray,
    filter_name: str,
    background_map: np.ndarray | None = None,
    rms_map: np.ndarray | None = None,
) -> ChipMeasurements:
    dx, dy = parabolic_offsets(data, xx, yy, sky)
    aperture_radius = choose_aperture_radius(filter_name)
    grid = np.arange(-PATCH_RADIUS, PATCH_RADIUS + 1, dtype=np.float32)
    gx, gy = np.meshgrid(grid, grid)
    radius = np.hypot(gx, gy)
    aperture_mask = radius <= aperture_radius
    sky_mask = (radius >= SKY_INNER_RADIUS) & (radius <= SKY_OUTER_RADIUS)
    core_mask = radius <= BRIGHT_CORE_RADIUS
    wing_mask = (radius >= BRIGHT_WING_INNER_RADIUS) & (radius <= BRIGHT_WING_OUTER_RADIUS)
    bright_sky_mask = (radius >= BRIGHT_SKY_INNER_RADIUS) & (radius <= BRIGHT_SKY_OUTER_RADIUS)
    psf_small = psf[PSF_SIZE // 2 - PATCH_RADIUS : PSF_SIZE // 2 + PATCH_RADIUS + 1, PSF_SIZE // 2 - PATCH_RADIUS : PSF_SIZE // 2 + PATCH_RADIUS + 1]
    psf_vec = psf_small.ravel().astype(np.float64)
    psf_vec = psf_vec - np.mean(psf_vec)
    psf_norm = max(float(np.sqrt(np.sum(psf_vec**2))), 1e-12)
    aperture_psf_fraction = float(np.sum(psf_small[aperture_mask]))
    wing_psf_fraction = max(float(np.sum(psf_small[wing_mask])), 1e-6)
    psf_fit_denom = max(float(np.sum(psf_small**2)), 1e-12)
    padded = np.pad(data, PATCH_RADIUS, mode="reflect")
    saturation_level = float(np.nanmax(data))
    xs: list[float] = []
    ys: list[float] = []
    peak_adus: list[float] = []
    fluxes: list[float] = []
    flux_errs: list[float] = []
    skies: list[float] = []
    saturation_flags: list[bool] = []
    flat_counts: list[int] = []
    methods: list[str] = []
    corrs: list[float] = []
    for i, (x_pix, y_pix, peak) in enumerate(zip(xx, yy, peaks, strict=True)):
        xp = int(x_pix) + PATCH_RADIUS
        yp = int(y_pix) + PATCH_RADIUS
        patch = padded[yp - PATCH_RADIUS : yp + PATCH_RADIUS + 1, xp - PATCH_RADIUS : xp + PATCH_RADIUS + 1].astype(np.float32)
        core_values = patch[core_mask]
        flat_pixels = int(np.sum((core_values >= 0.995 * saturation_level) | (core_values >= 63000.0)))
        is_sat = flat_pixels > 0
        local_sky = float(np.median(patch[bright_sky_mask if is_sat else sky_mask]))
        signal = patch - local_sky
        flux_mask = wing_mask if is_sat else aperture_mask
        if is_sat:
            flux_mask = flux_mask & (patch < saturation_level) & (patch < 63000.0)
        flux = float(np.sum(signal[flux_mask]))
        method = "bright_wing" if is_sat else "aperture"
        if not np.isfinite(flux) or flux <= 0:
            flux = float(max(np.sum(np.clip(signal[flux_mask], 0.0, None)), peak, 1e-6))
            method = "single_fallback"
        local_sigma = robust_sigma(patch[sky_mask])
        flux_err = float(np.sqrt(abs(flux) + max(int(np.sum(flux_mask)), 1) * local_sigma**2))
        patch_vec = signal.ravel().astype(np.float64)
        patch_vec = patch_vec - np.mean(patch_vec)
        patch_norm = max(float(np.sqrt(np.sum(patch_vec**2))), 1e-12)
        corr = float(np.sum(patch_vec * psf_vec) / (patch_norm * psf_norm))
        xs.append(float(x_pix + dx[i] + 1.0))
        ys.append(float(y_pix + dy[i] + 1.0))
        peak_adus.append(float(data[y_pix, x_pix]))
        fluxes.append(flux)
        flux_errs.append(flux_err)
        skies.append(local_sky)
        saturation_flags.append(bool(is_sat))
        flat_counts.append(flat_pixels)
        methods.append(method)
        corrs.append(corr)
    x_image = np.asarray(xs, dtype=np.float64)
    y_image = np.asarray(ys, dtype=np.float64)
    flux_arr = np.asarray(fluxes, dtype=np.float64)
    ferr_arr = np.asarray(flux_errs, dtype=np.float64)
    saturation_arr = np.asarray(saturation_flags, dtype=bool)
    x_iter, y_iter, position_shift_px, position_round = iterative_subtracted_positions(
        data=data,
        xx=xx,
        yy=yy,
        flux=flux_arr,
        is_saturated=saturation_arr,
        psf=psf,
        aperture_fraction=aperture_psf_fraction,
        wing_fraction=wing_psf_fraction,
    )
    x_image = x_iter
    y_image = y_iter
    snr = flux_arr / np.clip(ferr_arr, 1e-9, None)
    det_xy = np.column_stack([x_image, y_image])
    if len(det_xy) >= 2:
        tree = cKDTree(det_xy)
        nn, _ = tree.query(det_xy, k=2)
        nearest_neighbor = nn[:, 1]
    else:
        nearest_neighbor = np.full(len(det_xy), np.nan)
    bright_mask = (snr >= 100.0) | saturation_arr
    if np.sum(bright_mask) >= 1 and len(det_xy) >= 1:
        bright_tree = cKDTree(det_xy[bright_mask])
        nearest_bright, _ = bright_tree.query(det_xy, k=1)
    else:
        nearest_bright = np.full(len(det_xy), np.nan)
    edge_distance = np.minimum.reduce([x_image - 1.0, y_image - 1.0, data.shape[1] - x_image, data.shape[0] - y_image])
    psf_corr = np.asarray(corrs, dtype=np.float64)
    if background_map is None:
        background_at_source = np.asarray(skies, dtype=np.float64)
    else:
        xi = np.clip(np.rint(x_image - 1.0).astype(int), 0, data.shape[1] - 1)
        yi = np.clip(np.rint(y_image - 1.0).astype(int), 0, data.shape[0] - 1)
        background_at_source = np.asarray(background_map[yi, xi], dtype=np.float64)
    if rms_map is None:
        rms_at_source = np.full(len(x_image), robust_sigma(data[::8, ::8]), dtype=np.float64)
    else:
        xi = np.clip(np.rint(x_image - 1.0).astype(int), 0, data.shape[1] - 1)
        yi = np.clip(np.rint(y_image - 1.0).astype(int), 0, data.shape[0] - 1)
        rms_at_source = np.asarray(rms_map[yi, xi], dtype=np.float64)
    delta_chi2_proxy = np.clip(snr, 0.0, None) ** 2 * np.clip(psf_corr, 0.0, 1.0)
    joint_flux = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_flux_err = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_mag_inst = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_chi2 = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_chi2_per_pix = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_npix = np.zeros(len(x_image), dtype=np.int32)
    joint_n_sources = np.zeros(len(x_image), dtype=np.int16)
    joint_condition_number = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_background = np.full(len(x_image), np.nan, dtype=np.float64)
    joint_fit_success = np.zeros(len(x_image), dtype=bool)
    joint_fit_failure_reason = np.full(len(x_image), "not_fit", dtype="U32")
    joint_flux_ratio_to_aperture = np.full(len(x_image), np.nan, dtype=np.float64)
    chi2_H0 = np.full(len(x_image), np.nan, dtype=np.float64)
    chi2_H1 = np.full(len(x_image), np.nan, dtype=np.float64)
    delta_chi2_source = np.full(len(x_image), np.nan, dtype=np.float64)
    detected_in_residual_pass = np.zeros(len(x_image), dtype=bool)
    residual_pass_round = np.zeros(len(x_image), dtype=np.int16)
    residual_snr = np.full(len(x_image), np.nan, dtype=np.float64)
    residual_psf_corr = np.full(len(x_image), np.nan, dtype=np.float64)
    photometry_method_v4 = np.asarray(methods, dtype="U32")
    snr_score = np.clip((np.log10(np.clip(snr, 1e-3, None)) - np.log10(5.0)) / (np.log10(80.0) - np.log10(5.0)), 0.0, 1.0)
    psf_score = np.clip((psf_corr - 0.10) / 0.45, 0.0, 1.0)
    neighbor_score = np.clip((nearest_neighbor - 2.0) / 10.0, 0.0, 1.0)
    edge_score = np.clip(edge_distance / 64.0, 0.0, 1.0)
    p_real_proxy = 0.38 * snr_score + 0.30 * psf_score + 0.20 * neighbor_score + 0.12 * edge_score
    layer = np.full(len(x_image), "reject_or_diagnostic", dtype="U32")
    layer[(saturation_arr) & (snr >= 20.0) & (edge_distance >= 16.0)] = "bright_wing_good"
    precision = (~saturation_arr) & (snr >= 30.0) & (psf_corr >= 0.22) & (nearest_neighbor >= 4.0) & (edge_distance >= 32.0)
    layer[precision] = "precision_core"
    balanced = (~saturation_arr) & ~precision & (snr >= 12.0) & (psf_corr >= 0.15) & (nearest_neighbor >= 2.5) & (edge_distance >= 16.0)
    layer[balanced] = "balanced_good"
    deep = (~saturation_arr) & ~precision & ~balanced & (snr >= 6.0) & (psf_corr >= 0.08) & (edge_distance >= 8.0)
    layer[deep] = "deep_recall"
    watch = (layer == "reject_or_diagnostic") & (snr >= 5.0) & (edge_distance >= 4.0)
    layer[watch] = "watch"
    return ChipMeasurements(
        x_image=x_image,
        y_image=y_image,
        peak_smooth=np.asarray(peaks, dtype=np.float64),
        peak_adu=np.asarray(peak_adus, dtype=np.float64),
        flux=flux_arr,
        flux_err=ferr_arr,
        local_sky=np.asarray(skies, dtype=np.float64),
        is_saturation_like=saturation_arr,
        flat_top_pixels=np.asarray(flat_counts, dtype=np.int32),
        photometry_method=np.asarray(methods, dtype="U24"),
        psf_corr=psf_corr,
        snr=snr,
        nearest_neighbor_px=nearest_neighbor,
        nearest_bright_px=nearest_bright,
        edge_distance_px=edge_distance,
        delta_chi2_proxy=delta_chi2_proxy,
        p_real_proxy=p_real_proxy,
        reliability_layer=layer,
        position_shift_px=position_shift_px,
        position_round=position_round,
        background_at_source=background_at_source,
        rms_at_source=rms_at_source,
        joint_flux=joint_flux,
        joint_flux_err=joint_flux_err,
        joint_mag_inst=joint_mag_inst,
        joint_chi2=joint_chi2,
        joint_chi2_per_pix=joint_chi2_per_pix,
        joint_npix=joint_npix,
        joint_n_sources=joint_n_sources,
        joint_condition_number=joint_condition_number,
        joint_background=joint_background,
        joint_fit_success=joint_fit_success,
        joint_fit_failure_reason=joint_fit_failure_reason,
        joint_flux_ratio_to_aperture=joint_flux_ratio_to_aperture,
        chi2_H0=chi2_H0,
        chi2_H1=chi2_H1,
        delta_chi2_source=delta_chi2_source,
        detected_in_residual_pass=detected_in_residual_pass,
        residual_pass_round=residual_pass_round,
        residual_snr=residual_snr,
        residual_psf_corr=residual_psf_corr,
        photometry_method_v4=photometry_method_v4,
    )

def match_reference(measurements: ChipMeasurements, ref_cat: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    det_xy = np.column_stack([measurements.x_image, measurements.y_image])
    ref_xy = np.column_stack([ref_cat["xImage"], ref_cat["yImage"]]).astype(np.float64)
    tree = cKDTree(det_xy)
    dist, idx = tree.query(ref_xy, distance_upper_bound=MATCH_RADIUS_PIX)
    matched = np.isfinite(dist)
    if not np.any(matched):
        return np.array([], dtype=int), np.array([], dtype=int), np.array([], dtype=float)
    ref_ids = np.flatnonzero(matched)
    det_ids = idx[matched]
    distances = dist[matched]
    best: dict[int, tuple[int, float]] = {}
    for ref_id, det_id, distance in zip(ref_ids, det_ids, distances, strict=True):
        old = best.get(int(det_id))
        if old is None or float(distance) < old[1]:
            best[int(det_id)] = (int(ref_id), float(distance))
    unique_det = np.array(sorted(best.keys()), dtype=int)
    unique_ref = np.array([best[int(det_id)][0] for det_id in unique_det], dtype=int)
    unique_dist = np.array([best[int(det_id)][1] for det_id in unique_det], dtype=float)
    return unique_ref, unique_det, unique_dist

def sigma_clipped_zero_point(ref_mag: np.ndarray, inst_mag: np.ndarray, min_calibrators: int = MIN_ZP_CALIBRATORS) -> tuple[float, float, np.ndarray]:
    zp_values = np.asarray(ref_mag, dtype=np.float64) - np.asarray(inst_mag, dtype=np.float64)
    finite = np.isfinite(zp_values)
    if np.sum(finite) < min_calibrators:
        return float("nan"), float("nan"), finite
    keep = finite.copy()
    for _ in range(5):
        center = float(np.median(zp_values[keep]))
        sigma = robust_sigma(zp_values[keep])
        new_keep = finite & (np.abs(zp_values - center) <= 3.0 * sigma)
        if np.sum(new_keep) == np.sum(keep):
            break
        keep = new_keep
    zp = float(np.median(zp_values[keep]))
    zp_rms = float(np.sqrt(np.mean((zp_values[keep] - zp) ** 2)))
    return zp, zp_rms, keep

def write_catalog(path: Path, chip: str, filter_name: str, measurements: ChipMeasurements, sky: SkyCoord, mag: np.ndarray, mag_err: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "source_id",
        "chip",
        "filter",
        "xImage",
        "yImage",
        "ra_deg",
        "dec_deg",
        "mag",
        "mag_err",
        "flux",
        "flux_err",
        "peak_adu",
        "local_sky",
        "is_saturation_like",
        "flat_top_pixels",
        "photometry_method",
        "snr",
        "psf_corr",
        "nearest_neighbor_px",
        "nearest_bright_px",
        "edge_distance_px",
        "delta_chi2_proxy",
        "p_real_proxy",
        "reliability_layer",
        "position_shift_px",
        "position_round",
        "background_at_source",
        "rms_at_source",
        "joint_flux",
        "joint_flux_err",
        "joint_mag",
        "joint_mag_err",
        "joint_chi2",
        "joint_chi2_per_pix",
        "joint_npix",
        "joint_n_sources",
        "joint_condition_number",
        "joint_background",
        "joint_fit_success",
        "joint_fit_failure_reason",
        "joint_flux_ratio_to_aperture",
        "chi2_H0",
        "chi2_H1",
        "delta_chi2_source",
        "detected_in_residual_pass",
        "residual_pass_round",
        "residual_snr",
        "residual_psf_corr",
        "photometry_method_v4",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for i in range(len(measurements.x_image)):
            writer.writerow(
                {
                    "source_id": f"c{chip}_{i:07d}",
                    "chip": chip,
                    "filter": filter_name,
                    "xImage": f"{measurements.x_image[i]:.4f}",
                    "yImage": f"{measurements.y_image[i]:.4f}",
                    "ra_deg": f"{sky.ra.deg[i]:.9f}",
                    "dec_deg": f"{sky.dec.deg[i]:.9f}",
                    "mag": f"{mag[i]:.5f}",
                    "mag_err": f"{mag_err[i]:.5f}",
                    "flux": f"{measurements.flux[i]:.6g}",
                    "flux_err": f"{measurements.flux_err[i]:.6g}",
                    "peak_adu": f"{measurements.peak_adu[i]:.3f}",
                    "local_sky": f"{measurements.local_sky[i]:.3f}",
                    "is_saturation_like": str(bool(measurements.is_saturation_like[i])),
                    "flat_top_pixels": int(measurements.flat_top_pixels[i]),
                    "photometry_method": str(measurements.photometry_method[i]),
                    "snr": f"{measurements.snr[i]:.5f}",
                    "psf_corr": f"{measurements.psf_corr[i]:.5f}",
                    "nearest_neighbor_px": f"{measurements.nearest_neighbor_px[i]:.5f}",
                    "nearest_bright_px": f"{measurements.nearest_bright_px[i]:.5f}",
                    "edge_distance_px": f"{measurements.edge_distance_px[i]:.5f}",
                    "delta_chi2_proxy": f"{measurements.delta_chi2_proxy[i]:.5f}",
                    "p_real_proxy": f"{measurements.p_real_proxy[i]:.5f}",
                    "reliability_layer": str(measurements.reliability_layer[i]),
                    "position_shift_px": f"{measurements.position_shift_px[i]:.5f}",
                    "position_round": int(measurements.position_round[i]),
                    "background_at_source": f"{measurements.background_at_source[i]:.5f}",
                    "rms_at_source": f"{measurements.rms_at_source[i]:.5f}",
                    "joint_flux": f"{measurements.joint_flux[i]:.6g}",
                    "joint_flux_err": f"{measurements.joint_flux_err[i]:.6g}",
                    "joint_mag": f"{mag[i]:.5f}" if measurements.joint_fit_success[i] else "",
                    "joint_mag_err": f"{mag_err[i]:.5f}" if measurements.joint_fit_success[i] else "",
                    "joint_chi2": f"{measurements.joint_chi2[i]:.6g}",
                    "joint_chi2_per_pix": f"{measurements.joint_chi2_per_pix[i]:.6g}",
                    "joint_npix": int(measurements.joint_npix[i]),
                    "joint_n_sources": int(measurements.joint_n_sources[i]),
                    "joint_condition_number": f"{measurements.joint_condition_number[i]:.6g}",
                    "joint_background": f"{measurements.joint_background[i]:.6g}",
                    "joint_fit_success": str(bool(measurements.joint_fit_success[i])),
                    "joint_fit_failure_reason": str(measurements.joint_fit_failure_reason[i]),
                    "joint_flux_ratio_to_aperture": f"{measurements.joint_flux_ratio_to_aperture[i]:.6g}",
                    "chi2_H0": f"{measurements.chi2_H0[i]:.6g}",
                    "chi2_H1": f"{measurements.chi2_H1[i]:.6g}",
                    "delta_chi2_source": f"{measurements.delta_chi2_source[i]:.6g}",
                    "detected_in_residual_pass": str(bool(measurements.detected_in_residual_pass[i])),
                    "residual_pass_round": int(measurements.residual_pass_round[i]),
                    "residual_snr": f"{measurements.residual_snr[i]:.6g}",
                    "residual_psf_corr": f"{measurements.residual_psf_corr[i]:.6g}",
                    "photometry_method_v4": str(measurements.photometry_method_v4[i]),
                }
            )

def write_reference_diagnostics(path: Path, ref_cat: np.ndarray, ref_idx: np.ndarray, det_idx: np.ndarray, dist: np.ndarray, measurements: ChipMeasurements, mag: np.ndarray, sky: SkyCoord) -> dict[str, float]:
    path.parent.mkdir(parents=True, exist_ok=True)
    ref_sky = SkyCoord(ref_cat["ra_orig"][ref_idx] * u.deg, ref_cat["dec_orig"][ref_idx] * u.deg, frame="icrs")
    det_sky = sky[det_idx]
    sep_mas = det_sky.separation(ref_sky).mas
    mag_resid = mag[det_idx] - np.asarray(ref_cat["mag"][ref_idx], dtype=float)
    mag_finite = np.isfinite(mag_resid)
    sep_finite = np.isfinite(sep_mas)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["ref_index", "det_index", "match_dist_px", "ref_mag", "det_mag", "mag_resid", "sep_mas", "layer", "method", "snr", "psf_corr", "position_shift_px", "position_round"])
        writer.writeheader()
        for r, d, md, mr, sr in zip(ref_idx, det_idx, dist, mag_resid, sep_mas, strict=True):
            writer.writerow(
                {
                    "ref_index": int(r),
                    "det_index": int(d),
                    "match_dist_px": f"{md:.5f}",
                    "ref_mag": f"{float(ref_cat['mag'][r]):.5f}",
                    "det_mag": f"{mag[d]:.5f}",
                    "mag_resid": f"{mr:.5f}",
                    "sep_mas": f"{sr:.5f}",
                    "layer": str(measurements.reliability_layer[d]),
                    "method": str(measurements.photometry_method[d]),
                    "snr": f"{measurements.snr[d]:.5f}",
                    "psf_corr": f"{measurements.psf_corr[d]:.5f}",
                    "position_shift_px": f"{measurements.position_shift_px[d]:.5f}",
                    "position_round": int(measurements.position_round[d]),
                }
            )
    stats = {
        "matched_references": float(len(ref_idx)),
        "top1000_recall_proxy": float(len(ref_idx) / len(ref_cat)),
        "match_rms_px": float(np.sqrt(np.mean(dist**2))) if len(dist) else float("nan"),
        "reference_mag_rms": float(np.sqrt(np.mean(mag_resid[mag_finite] ** 2))) if np.any(mag_finite) else float("nan"),
        "reference_mag_median_abs": float(np.median(np.abs(mag_resid[mag_finite]))) if np.any(mag_finite) else float("nan"),
        "reference_position_rms_mas": float(np.sqrt(np.mean(sep_mas[sep_finite] ** 2))) if np.any(sep_finite) else float("nan"),
        "reference_position_p95_mas": float(np.percentile(sep_mas[sep_finite], 95)) if np.any(sep_finite) else float("nan"),
    }
    return stats

def run_one_chip(fits_path: Path, output_dir: Path, max_detections: int = MAX_DETECTIONS_PER_CHIP, *, write_plots: bool = True) -> dict[str, object]:
    chip = chip_from_path(fits_path)
    ref_path = fits_path.with_name(f"{fits_path.stem}_top1000.cat")
    data, header = load_image(fits_path)
    pixel_report = check_loaded_image_pixels(data, fits_path)
    if not pixel_report.ok:
        raise InputValidationError(format_input_issues(pixel_report))
    ref_cat = parse_reference_catalog(ref_path)
    filter_name = str(header.get("FILTER", "UNKNOWN"))
    chip_dir = output_dir / f"chip{chip}"
    chip_dir.mkdir(parents=True, exist_ok=True)
    sky_map, wcs_stats = fit_wcs_with_validation(ref_cat)
    psf, psf_stats = build_empirical_psf(data, ref_cat)
    np.save(chip_dir / f"chip{chip}_psf.npy", psf)
    if write_plots:
        save_psf_png(psf, chip_dir / f"chip{chip}_psf.png")
    background_map, rms_map, normalized = estimate_background_rms_map(data)
    np.save(chip_dir / f"chip{chip}_background.npy", background_map)
    np.save(chip_dir / f"chip{chip}_rms.npy", rms_map)
    np.save(chip_dir / f"chip{chip}_normalized.npy", normalized)
    if write_plots:
        save_array_preview(chip_dir / f"chip{chip}_background_map.png", background_map, f"chip {chip} background")
        save_array_preview(chip_dir / f"chip{chip}_rms_map.png", rms_map, f"chip {chip} RMS")
        save_array_preview(chip_dir / f"chip{chip}_normalized_preview.png", normalized, f"chip {chip} normalized", 1, 99.7)
    threshold_sigma = CHIP_DETECTION_SIGMA.get(chip, DETECTION_SIGMA)
    xx_old, yy_old, peaks_old, sky_global, smooth_sigma = detect_candidates(data, max_detections=max_detections, threshold_sigma=threshold_sigma)
    xx_norm, yy_norm, peaks_norm, norm_smooth_sigma = detect_candidates_normalized(normalized, max_detections=max_detections, threshold_sigma=threshold_sigma)
    xx, yy, peaks = merge_candidate_lists(xx_old, yy_old, peaks_old, xx_norm, yy_norm, peaks_norm, max_detections=max_detections)
    sky_global = float(np.median(background_map[::8, ::8]))
    measurements = measure_candidates(data, xx, yy, peaks, sky_global, psf, filter_name, background_map=background_map, rms_map=rms_map)
    grid = np.arange(-PATCH_RADIUS, PATCH_RADIUS + 1, dtype=np.float32)
    gx, gy = np.meshgrid(grid, grid)
    radius = np.hypot(gx, gy)
    psf_small = psf[PSF_SIZE // 2 - PATCH_RADIUS : PSF_SIZE // 2 + PATCH_RADIUS + 1, PSF_SIZE // 2 - PATCH_RADIUS : PSF_SIZE // 2 + PATCH_RADIUS + 1]
    aperture_fraction = float(np.sum(psf_small[radius <= choose_aperture_radius(filter_name)]))
    wing_fraction = max(float(np.sum(psf_small[(radius >= BRIGHT_WING_INNER_RADIUS) & (radius <= BRIGHT_WING_OUTER_RADIUS)])), 1e-6)
    apply_joint_photometry(data, background_map, rms_map, measurements, psf, max_fits=MAX_JOINT_FITS_PER_CHIP)
    measurements, residual_pass_stats = residual_pass_recovery(
        data,
        background_map,
        rms_map,
        measurements,
        psf,
        filter_name,
        chip,
        aperture_fraction,
        wing_fraction,
        max_new=int(RESIDUAL_MAX_NEW_SOURCES.get(chip, 3_000)),
    )
    residual_indices = np.flatnonzero(measurements.detected_in_residual_pass)
    if len(residual_indices):
        apply_joint_photometry(data, background_map, rms_map, measurements, psf, max_fits=len(residual_indices), indices=residual_indices)
    ref_idx, det_idx, dist = match_reference(measurements, ref_cat)
    mag_inst = -2.5 * np.log10(np.clip(measurements.flux, 1e-12, None))
    normal_for_zp = det_idx[~measurements.is_saturation_like[det_idx]] if len(det_idx) else np.array([], dtype=int)
    normal_ref_for_zp = ref_idx[~measurements.is_saturation_like[det_idx]] if len(det_idx) else np.array([], dtype=int)
    zp, zp_rms, zp_keep = sigma_clipped_zero_point(ref_cat["mag"][normal_ref_for_zp], mag_inst[normal_for_zp])
    if not np.isfinite(zp):
        zp, zp_rms, zp_keep = sigma_clipped_zero_point(ref_cat["mag"][ref_idx], mag_inst[det_idx])
    bright_zp = zp
    bright_zp_rms = float("nan")
    bright_match = measurements.is_saturation_like[det_idx] if len(det_idx) else np.array([], dtype=bool)
    if np.sum(bright_match) >= MIN_BRIGHT_ZP_CALIBRATORS:
        bright_zp, bright_zp_rms, _ = sigma_clipped_zero_point(ref_cat["mag"][ref_idx[bright_match]], mag_inst[det_idx[bright_match]], min_calibrators=MIN_BRIGHT_ZP_CALIBRATORS)
        if not np.isfinite(bright_zp):
            bright_zp = zp
    mag = mag_inst + zp
    mag[measurements.is_saturation_like] = mag_inst[measurements.is_saturation_like] + bright_zp
    joint_match = measurements.joint_fit_success[det_idx] if len(det_idx) else np.array([], dtype=bool)
    joint_zp = float("nan")
    joint_zp_rms = float("nan")
    if np.sum(joint_match) >= MIN_ZP_CALIBRATORS:
        joint_zp, joint_zp_rms, _ = sigma_clipped_zero_point(ref_cat["mag"][ref_idx[joint_match]], measurements.joint_mag_inst[det_idx[joint_match]])
    if np.isfinite(joint_zp):
        use_joint_mag = measurements.joint_fit_success & np.isfinite(measurements.joint_mag_inst) & (~measurements.is_saturation_like)
        mag[use_joint_mag] = measurements.joint_mag_inst[use_joint_mag] + joint_zp
    mag_err = 2.5 / np.log(10.0) * measurements.flux_err / np.clip(measurements.flux, 1e-12, None)
    joint_err_ok = measurements.joint_fit_success & np.isfinite(measurements.joint_flux_err) & (measurements.joint_flux > 0)
    mag_err[joint_err_ok] = 2.5 / np.log(10.0) * measurements.joint_flux_err[joint_err_ok] / np.clip(measurements.joint_flux[joint_err_ok], 1e-12, None)
    sky = sky_map.pixel_to_world(measurements.x_image, measurements.y_image)
    write_catalog(chip_dir / f"chip{chip}_0611_catalog.csv", chip, filter_name, measurements, sky, mag, mag_err)
    ref_stats = write_reference_diagnostics(chip_dir / f"chip{chip}_reference_diagnostics.csv", ref_cat, ref_idx, det_idx, dist, measurements, mag, sky)
    if write_plots:
        save_overlay_png(data, measurements, ref_cat, chip_dir / f"chip{chip}_overlay_candidates_refs.png")
        save_density_png(measurements, data.shape, chip_dir / f"chip{chip}_candidate_density.png")
    if write_plots and len(ref_idx):
        save_scatter_png(np.asarray(ref_cat["mag"][ref_idx], dtype=float), mag[det_idx] - np.asarray(ref_cat["mag"][ref_idx], dtype=float), "reference mag", "det_mag - ref_mag", chip_dir / f"chip{chip}_mag_residual_vs_refmag.png", y_abs_limit=0.5)
        save_scatter_png(measurements.snr[det_idx], sky[det_idx].separation(SkyCoord(ref_cat["ra_orig"][ref_idx] * u.deg, ref_cat["dec_orig"][ref_idx] * u.deg, frame="icrs")).mas, "matched source SNR", "position residual mas", chip_dir / f"chip{chip}_position_residual_vs_snr.png")
    unique_layers, layer_counts = np.unique(measurements.reliability_layer, return_counts=True)
    unique_methods, method_counts = np.unique(measurements.photometry_method, return_counts=True)
    unique_methods_v4, method_v4_counts = np.unique(measurements.photometry_method_v4, return_counts=True)
    unique_position_rounds, position_round_counts = np.unique(measurements.position_round, return_counts=True)
    final_model = render_model_image(data.shape, measurements, psf, aperture_fraction, wing_fraction)
    final_residual = np.asarray(data, dtype=np.float32) - background_map - final_model
    final_residual_norm = final_residual / np.clip(rms_map, 1e-6, None)
    final_residual_norm[~np.isfinite(final_residual_norm)] = 0.0
    np.save(chip_dir / f"chip{chip}_model_image.npy", final_model)
    np.save(chip_dir / f"chip{chip}_residual_image.npy", final_residual)
    np.save(chip_dir / f"chip{chip}_residual_normalized.npy", final_residual_norm)
    if write_plots:
        save_array_preview(chip_dir / f"chip{chip}_model_preview.png", final_model, f"chip {chip} model", 1, 99.7)
        save_array_preview(chip_dir / f"chip{chip}_residual_preview.png", final_residual_norm, f"chip {chip} residual norm", 1, 99.5)
    neg_x, neg_y, neg_peaks, neg_sigma = detect_candidates_normalized(-final_residual_norm, max_detections=50_000, threshold_sigma=float(RESIDUAL_PASS_SIGMA.get(chip, 7.0)))
    residual_quality_stats = {
        "final_residual_mean": float(np.mean(final_residual_norm[np.isfinite(final_residual_norm)])),
        "final_residual_rms": robust_sigma(final_residual_norm[::8, ::8]),
        "negative_residual_candidates": int(len(neg_x)),
        "negative_residual_sigma": float(neg_sigma),
    }
    summary: dict[str, object] = {
        "chip": chip,
        "filter": filter_name,
        "fits_file": fits_path.name,
        "reference_file": ref_path.name,
        "image_shape": [int(data.shape[0]), int(data.shape[1])],
        "global_sky": float(sky_global),
        "smooth_sigma": float(smooth_sigma),
        "normalized_smooth_sigma": float(norm_smooth_sigma),
        "detection_sigma": float(threshold_sigma),
        "detections_old": int(len(xx_old)),
        "detections_normalized": int(len(xx_norm)),
        "detections": int(len(measurements.x_image)),
        "residual_pass_new_sources": int(np.sum(measurements.detected_in_residual_pass)),
        "saturation_like_detections": int(np.sum(measurements.is_saturation_like)),
        "zeropoint": float(zp),
        "zeropoint_rms": float(zp_rms),
        "joint_zeropoint": float(joint_zp),
        "joint_zeropoint_rms": float(joint_zp_rms),
        "bright_wing_zeropoint": float(bright_zp),
        "bright_wing_zeropoint_rms": float(bright_zp_rms),
        "layer_counts": {str(k): int(v) for k, v in zip(unique_layers, layer_counts, strict=False)},
        "method_counts": {str(k): int(v) for k, v in zip(unique_methods, method_counts, strict=False)},
        "method_v4_counts": {str(k): int(v) for k, v in zip(unique_methods_v4, method_v4_counts, strict=False)},
        "background": {
            "background_median": float(np.median(background_map[::8, ::8])),
            "rms_median": float(np.median(rms_map[::8, ::8])),
            "normalized_sparse_sigma": robust_sigma(normalized[::8, ::8]),
        },
        "joint": {
            "n_joint_success": int(np.sum(measurements.joint_fit_success)),
            "median_joint_chi2_per_pix": float(np.nanmedian(measurements.joint_chi2_per_pix[measurements.joint_fit_success])) if np.any(measurements.joint_fit_success) else float("nan"),
            "median_joint_condition": float(np.nanmedian(measurements.joint_condition_number[measurements.joint_fit_success])) if np.any(measurements.joint_fit_success) else float("nan"),
            "median_delta_chi2": float(np.nanmedian(measurements.delta_chi2_source[measurements.joint_fit_success])) if np.any(measurements.joint_fit_success) else float("nan"),
        },
        "residual_pass": residual_pass_stats,
        "residual_negative_proxy": residual_quality_stats,
        "position_refinement": {
            "mean_shift_px": float(np.mean(measurements.position_shift_px)) if len(measurements.position_shift_px) else float("nan"),
            "median_shift_px": float(np.median(measurements.position_shift_px)) if len(measurements.position_shift_px) else float("nan"),
            "p95_shift_px": float(np.percentile(measurements.position_shift_px, 95)) if len(measurements.position_shift_px) else float("nan"),
            "round_counts": {str(int(k)): int(v) for k, v in zip(unique_position_rounds, position_round_counts, strict=False)},
        },
        "psf": psf_stats,
        "wcs": wcs_stats,
        "reference": ref_stats,
    }
    (chip_dir / f"chip{chip}_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return summary

def export_submission_layers(output_dir: Path) -> dict[str, int]:
    layer_defs = {
        "v3_precision": {"precision_core", "bright_wing_good"},
        "v3_balanced": {"precision_core", "bright_wing_good", "balanced_good"},
        "v3_recall_push": {"precision_core", "bright_wing_good", "balanced_good", "deep_recall"},
    }
    submission_dir = output_dir / "submission"
    submission_dir.mkdir(parents=True, exist_ok=True)
    counts = {name: 0 for name in layer_defs}
    handles = {name: (submission_dir / f"{name}.csv").open("w", newline="", encoding="utf-8") for name in layer_defs}
    writers: dict[str, csv.DictWriter] = {}
    try:
        for catalog_path in sorted(output_dir.glob("chip*/chip*_0611_catalog.csv")):
            with catalog_path.open("r", newline="", encoding="utf-8") as source:
                reader = csv.DictReader(source)
                if not writers:
                    for name, handle in handles.items():
                        writer = csv.DictWriter(handle, fieldnames=reader.fieldnames)
                        writer.writeheader()
                        writers[name] = writer
                for row in reader:
                    layer = row["reliability_layer"]
                    for name, allowed in layer_defs.items():
                        if layer in allowed:
                            writers[name].writerow(row)
                            counts[name] += 1
    finally:
        for handle in handles.values():
            handle.close()
    (submission_dir / "submission_layer_counts.json").write_text(json.dumps(counts, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return counts

class InputValidationError(ValueError):
    """An input problem detected after loading the image pixels."""


def format_input_issues(report) -> str:
    """Describe input problems with the affected path and a suggested action."""
    return "\n".join(
        f"{issue.severity}: {issue.path}: {issue.message} {issue.hint}"
        for issue in report.issues
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Detect and measure sources with the ver04 crowded-field pipeline.")
    parser.add_argument("--data-dir", type=Path, default=Path("Data_Challenge_upload"),
                        help="Directory containing *.fits images and adjacent *_top1000.cat references.")
    parser.add_argument("--output-dir", type=Path, default=Path("0611ver04/outputs_0611ver04"),
                        help="New directory for this run. Choose a different path for each run.")
    parser.add_argument("--max-detections", type=positive_int, default=MAX_DETECTIONS_PER_CHIP,
                        help="Maximum initial candidates per image (default: %(default)s); residual recovery can add sources.")
    add_run_options(parser)
    args = parser.parse_args()
    max_detections = int(args.max_detections)
    if not args.data_dir.is_dir():
        parser.error(f"Input directory is missing or is not a directory: {args.data_dir}. Set --data-dir to your image directory.")
    discovered = sorted(args.data_dir.glob("*.fits"))
    try:
        fits_files = select_image_paths(discovered, image_names=args.image, max_images=args.max_images)
    except ValueError as exc:
        parser.error(str(exc))
    report = check_ver04_inputs(args.data_dir, image_paths=fits_files)
    if not report.ok:
        parser.error(format_input_issues(report))
    shapes = {Path(row["path"]).name: tuple(row["shape"]) for row in report.images if row.get("shape")}
    plan = build_run_plan(fits_files, max_detections=max_detections,
                          skip_plots=args.skip_plots, image_shapes=shapes,
                          discovered_count=len(discovered))
    plan["input_checks"] = report.to_dict()
    plan["output_directory"] = str(args.output_dir)
    if args.plan:
        print(json.dumps(plan, indent=2))
        return
    if args.output_dir.exists():
        parser.error(f"Output directory already exists: {args.output_dir}. Choose a new --output-dir to keep runs separate.")
    try:
        args.output_dir.mkdir(parents=True, exist_ok=False)
    except OSError as exc:
        parser.error(f"Cannot create output directory {args.output_dir}: {exc}. Choose a writable new path.")
    (args.output_dir / "run_plan.json").write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8")
    if report.issues:
        print(format_input_issues(report), file=sys.stderr)
    print(f"Processing {len(fits_files)} of {len(discovered)} images into {args.output_dir}", flush=True)
    summaries: list[dict[str, object]] = []
    for fits_path in fits_files:
        print(f"[0611] start {fits_path.name}", flush=True)

        try:
            summary = run_one_chip(fits_path, args.output_dir, max_detections=max_detections,
                                   write_plots=not args.skip_plots)
        except InputValidationError as exc:
            parser.exit(2, f"{exc}\nProcessing stopped before fitting {fits_path.name}. "
                        f"Keep {args.output_dir} for diagnosis and choose a new output directory after fixing the input.\n")
        except Exception:
            print(f"Processing failed for {fits_path.name}. Partial files remain in {args.output_dir}; after fixing the cause, use a new output directory.", file=sys.stderr)
            raise
        summaries.append(summary)
        print(json.dumps(summary, ensure_ascii=False)[:1200], flush=True)
    submission_counts = export_submission_layers(args.output_dir)
    global_summary = {"chips": summaries, "submission_counts": submission_counts}
    (args.output_dir / "summary_all_chips.json").write_text(json.dumps(global_summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Completed {len(summaries)} images. Summary: {args.output_dir / 'summary_all_chips.json'}", flush=True)

if __name__ == "__main__":
    main()
