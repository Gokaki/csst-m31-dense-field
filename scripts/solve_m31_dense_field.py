#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clip
import astropy.units as u
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree


PEAK_SIGMA = 1.0
THRESHOLD_SIGMA = 12.0
MAX_FILTER_SIZE = 3
EDGE_MARGIN = 8
PATCH_RADIUS = 14
PIXEL_ORIGIN_OFFSET = 1.0
APERTURE_RADII = (1.5, 2.0, 2.5)
ANNULUS_INNER = 5.0
ANNULUS_OUTER = 8.0
SATURATION_CORE_RADIUS = 3.0
SATURATION_WING_INNER = 2.5
SATURATION_WING_OUTER = 8.0
SATURATION_SKY_INNER = 10.0
SATURATION_SKY_OUTER = 14.0
MATCH_RADIUS_PIX = 3.5
MIN_CALIBRATORS = 25
MIN_SATURATED_CALIBRATORS = 5
ASTROMETRY_ORDER = 7
SUBMISSION_LAYER_ORDER = (
    "saturated_wing_good",
    "high_confidence",
    "extended_candidate",
    "relaxed_candidate",
    "single_fallback",
)


@dataclass
class DetectionCatalog:
    x: np.ndarray
    y: np.ndarray
    peak: np.ndarray
    flux: np.ndarray
    flux_err: np.ndarray
    mag_inst: np.ndarray
    sky: np.ndarray
    aperture_radius: float
    is_saturated: np.ndarray
    saturated_pixels: np.ndarray
    photometry_mode: np.ndarray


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

    def pixel_to_world(self, x: np.ndarray, y: np.ndarray) -> SkyCoord:
        design = polynomial_design(
            (np.asarray(x) - self.x_center) / self.x_scale,
            (np.asarray(y) - self.y_center) / self.y_scale,
            self.order,
        )
        lon = design @ self.coeff_lon
        lat = design @ self.coeff_lat
        offset_frame = self.center.skyoffset_frame()
        return SkyCoord(lon=lon * u.deg, lat=lat * u.deg, frame=offset_frame).icrs


def robust_sigma(values: np.ndarray) -> float:
    median = np.median(values)
    mad = np.median(np.abs(values - median))
    return max(mad / 0.6744897501960817, 1e-6)


def parse_reference_catalog(path: Path) -> np.ndarray:
    with path.open() as handle:
        columns = handle.readline()[1:].strip().split()
    return np.genfromtxt(path, comments="#", names=columns, dtype=None, encoding=None)


def load_image(path: Path) -> tuple[np.ndarray, fits.Header]:
    with fits.open(path, memmap=False) as hdul:
        data = hdul[1].data.astype(np.float32)
        header = hdul[1].header.copy()
    return data, header


def detect_candidates(data: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sky = np.median(data)
    smoothed = gaussian_filter(data - sky, sigma=PEAK_SIGMA)
    sigma = robust_sigma(smoothed)
    threshold = THRESHOLD_SIGMA * sigma
    local_max = smoothed == maximum_filter(smoothed, size=MAX_FILTER_SIZE, mode="nearest")
    good = local_max & (smoothed > threshold)
    if EDGE_MARGIN > 0:
        good[:EDGE_MARGIN, :] = False
        good[-EDGE_MARGIN:, :] = False
        good[:, :EDGE_MARGIN] = False
        good[:, -EDGE_MARGIN:] = False
    yy, xx = np.nonzero(good)
    peaks = smoothed[yy, xx]
    order = np.argsort(peaks)[::-1]
    return xx[order].astype(np.int32), yy[order].astype(np.int32), peaks[order]


def parabolic_offsets(smoothed: np.ndarray, xx: np.ndarray, yy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    center = smoothed[yy, xx]
    denom_x = smoothed[yy, xx - 1] - 2.0 * center + smoothed[yy, xx + 1]
    denom_y = smoothed[yy - 1, xx] - 2.0 * center + smoothed[yy + 1, xx]
    dx = np.where(np.abs(denom_x) > 1e-6, 0.5 * (smoothed[yy, xx - 1] - smoothed[yy, xx + 1]) / denom_x, 0.0)
    dy = np.where(np.abs(denom_y) > 1e-6, 0.5 * (smoothed[yy - 1, xx] - smoothed[yy + 1, xx]) / denom_y, 0.0)
    return np.clip(dx, -0.75, 0.75), np.clip(dy, -0.75, 0.75)


def choose_aperture_radius(filter_name: str) -> float:
    # The NUV chips are more severely affected by crowding in this data set.
    if filter_name.upper() == "NUV":
        return 1.5
    return 2.5


def centroid_and_photometry(
    data: np.ndarray,
    xx: np.ndarray,
    yy: np.ndarray,
    peaks: np.ndarray,
    aperture_radius: float,
) -> DetectionCatalog:
    smoothed = gaussian_filter(data - np.median(data), sigma=PEAK_SIGMA)
    dx_peak, dy_peak = parabolic_offsets(smoothed, xx, yy)
    grid = np.arange(-PATCH_RADIUS, PATCH_RADIUS + 1, dtype=np.float32)
    gx, gy = np.meshgrid(grid, grid)
    aperture_mask = (gx * gx + gy * gy) <= aperture_radius * aperture_radius
    radius = np.hypot(gx, gy)
    annulus_mask = (
        (gx * gx + gy * gy) >= ANNULUS_INNER * ANNULUS_INNER
    ) & ((gx * gx + gy * gy) <= ANNULUS_OUTER * ANNULUS_OUTER)
    saturation_core_mask = radius <= SATURATION_CORE_RADIUS
    saturation_wing_mask = (radius >= SATURATION_WING_INNER) & (radius <= SATURATION_WING_OUTER)
    saturation_sky_mask = (radius >= SATURATION_SKY_INNER) & (radius <= SATURATION_SKY_OUTER)
    pad = PATCH_RADIUS
    work = np.pad(data, pad, mode="reflect")
    saturation_level = float(np.nanmax(data))

    x_list: list[float] = []
    y_list: list[float] = []
    peak_list: list[float] = []
    flux_list: list[float] = []
    ferr_list: list[float] = []
    sky_list: list[float] = []
    saturated_list: list[bool] = []
    saturated_pixels_list: list[int] = []
    mode_list: list[str] = []

    for i, (x0, y0, peak) in enumerate(zip(xx, yy, peaks, strict=True)):
        x1 = x0 + pad
        y1 = y0 + pad
        patch = work[y1 - pad : y1 + pad + 1, x1 - pad : x1 + pad + 1]
        saturated_pixels = int((patch[saturation_core_mask] >= saturation_level).sum())
        is_saturated = saturated_pixels > 0
        local_sky = np.median(patch[saturation_sky_mask if is_saturated else annulus_mask])
        signal = patch - local_sky

        if is_saturated:
            good_wing = saturation_wing_mask & (patch < saturation_level) & np.isfinite(signal)
            wing_signal = np.clip(signal, 0.0, None)
            weight_sum = float(wing_signal[good_wing].sum())
            if weight_sum <= 0:
                continue
            dx = float(dx_peak[i])
            dy = float(dy_peak[i])
            flux = float(signal[good_wing].sum())
            flux_pixels = int(good_wing.sum())
            mode = "saturation_wing"
        else:
            dx = float(dx_peak[i])
            dy = float(dy_peak[i])
            flux = float(signal[aperture_mask].sum())
            flux_pixels = int(aperture_mask.sum())
            mode = "aperture"

        if not np.isfinite(local_sky) or not np.isfinite(flux):
            continue
        if flux <= 0:
            if is_saturated:
                positive_flux = float(np.clip(signal[good_wing], 0.0, None).sum())
            else:
                positive_flux = float(np.clip(signal[aperture_mask], 0.0, None).sum())
            flux = max(positive_flux, float(peak), 1e-6)
            mode = "single_fallback"
        flux_err = float(np.sqrt(abs(flux) + flux_pixels * robust_sigma(patch) ** 2))
        if not np.isfinite(flux_err):
            continue
        # Output follows the challenge catalog convention (`xImage`, `yImage`), while numpy
        # indexing is zero-based. The consistent +1 px offset is visible in all four chips.
        x_list.append(float(x0 + dx + PIXEL_ORIGIN_OFFSET))
        y_list.append(float(y0 + dy + PIXEL_ORIGIN_OFFSET))
        peak_list.append(float(peak))
        flux_list.append(flux)
        ferr_list.append(flux_err)
        sky_list.append(float(local_sky))
        saturated_list.append(is_saturated)
        saturated_pixels_list.append(saturated_pixels)
        mode_list.append(mode)

    x = np.asarray(x_list, dtype=np.float64)
    y = np.asarray(y_list, dtype=np.float64)
    peak_arr = np.asarray(peak_list, dtype=np.float64)
    flux_arr = np.asarray(flux_list, dtype=np.float64)
    ferr_arr = np.asarray(ferr_list, dtype=np.float64)
    mag_inst = -2.5 * np.log10(np.clip(flux_arr, 1e-6, None))
    sky_arr = np.asarray(sky_list, dtype=np.float64)
    saturated_arr = np.asarray(saturated_list, dtype=bool)
    saturated_pixels_arr = np.asarray(saturated_pixels_list, dtype=np.int32)
    mode_arr = np.asarray(mode_list, dtype="U16")
    return DetectionCatalog(
        x=x,
        y=y,
        peak=peak_arr,
        flux=flux_arr,
        flux_err=ferr_arr,
        mag_inst=mag_inst,
        sky=sky_arr,
        aperture_radius=aperture_radius,
        is_saturated=saturated_arr,
        saturated_pixels=saturated_pixels_arr,
        photometry_mode=mode_arr,
    )


def match_detections(
    detections: DetectionCatalog,
    ref_cat: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    det_xy = np.column_stack([detections.x, detections.y])
    ref_xy = np.column_stack([ref_cat["xImage"], ref_cat["yImage"]])
    tree = cKDTree(det_xy)
    dist, idx = tree.query(ref_xy, distance_upper_bound=MATCH_RADIUS_PIX)
    matched = np.isfinite(dist)
    if matched.any():
        ref_ids = np.flatnonzero(matched)
        det_ids = idx[matched]
        # Keep the closest reference for each detection to avoid duplicated calibrators.
        best_for_detection: dict[int, tuple[int, float]] = {}
        for rid, did, dd in zip(ref_ids, det_ids, dist[matched], strict=True):
            prev = best_for_detection.get(int(did))
            if prev is None or dd < prev[1]:
                best_for_detection[int(did)] = (int(rid), float(dd))
        det_keep = np.array(sorted(best_for_detection.keys()), dtype=int)
        ref_keep = np.array([best_for_detection[did][0] for did in det_keep], dtype=int)
        dist_keep = np.array([best_for_detection[did][1] for did in det_keep], dtype=np.float64)
        return ref_keep, det_keep, dist_keep
    return np.array([], dtype=int), np.array([], dtype=int), np.array([], dtype=np.float64)


def sigma_clip_zero_point(
    ref_mag: np.ndarray,
    inst_mag: np.ndarray,
    min_calibrators: int = MIN_CALIBRATORS,
) -> tuple[float, float, np.ndarray]:
    zp = ref_mag - inst_mag
    clipped = sigma_clip(zp, sigma=3.0, maxiters=5, masked=True)
    keep = ~clipped.mask
    if keep.sum() < min_calibrators:
        keep = np.isfinite(zp)
    zp_keep = zp[keep]
    return float(np.median(zp_keep)), float(np.std(zp_keep)), keep


def polynomial_design(x: np.ndarray, y: np.ndarray, order: int) -> np.ndarray:
    terms = []
    for total_degree in range(order + 1):
        for x_degree in range(total_degree + 1):
            y_degree = total_degree - x_degree
            terms.append((x**x_degree) * (y**y_degree))
    return np.vstack(terms).T


def fit_polynomial_sky_map(ref_cat: np.ndarray, order: int = ASTROMETRY_ORDER) -> tuple[PolynomialSkyMap, float, int]:
    x = np.asarray(ref_cat["xImage"], dtype=np.float64)
    y = np.asarray(ref_cat["yImage"], dtype=np.float64)
    sky = SkyCoord(ref_cat["ra_orig"] * u.deg, ref_cat["dec_orig"] * u.deg, frame="icrs")
    center = SkyCoord(np.median(sky.ra.deg) * u.deg, np.median(sky.dec.deg) * u.deg, frame="icrs")
    offset = sky.transform_to(center.skyoffset_frame())
    lon = offset.lon.deg
    lat = offset.lat.deg

    x_center = float(np.median(x))
    y_center = float(np.median(y))
    x_scale = float((np.max(x) - np.min(x)) / 2.0)
    y_scale = float((np.max(y) - np.min(y)) / 2.0)
    xn = (x - x_center) / x_scale
    yn = (y - y_center) / y_scale

    keep = np.isfinite(xn) & np.isfinite(yn) & np.isfinite(lon) & np.isfinite(lat)
    for _ in range(4):
        design = polynomial_design(xn[keep], yn[keep], order)
        coeff_lon, *_ = np.linalg.lstsq(design, lon[keep], rcond=None)
        coeff_lat, *_ = np.linalg.lstsq(design, lat[keep], rcond=None)
        pred_lon = polynomial_design(xn, yn, order) @ coeff_lon
        pred_lat = polynomial_design(xn, yn, order) @ coeff_lat
        resid_mas = np.hypot((pred_lon - lon) * np.cos(np.deg2rad(center.dec.deg)), pred_lat - lat) * 3600_000.0
        clipped = sigma_clip(resid_mas, sigma=4.0, maxiters=1, masked=True)
        new_keep = keep & ~clipped.mask
        if new_keep.sum() == keep.sum():
            break
        keep = new_keep

    design = polynomial_design(xn[keep], yn[keep], order)
    coeff_lon, *_ = np.linalg.lstsq(design, lon[keep], rcond=None)
    coeff_lat, *_ = np.linalg.lstsq(design, lat[keep], rcond=None)
    sky_map = PolynomialSkyMap(
        center=center,
        x_center=x_center,
        y_center=y_center,
        x_scale=x_scale,
        y_scale=y_scale,
        order=order,
        coeff_lon=coeff_lon,
        coeff_lat=coeff_lat,
    )
    fitted = sky_map.pixel_to_world(x[keep], y[keep])
    fit_rms_mas = float(np.sqrt(np.mean(fitted.separation(sky[keep]).mas**2)))
    return sky_map, fit_rms_mas, int(keep.sum())


def compute_reliability_metrics(
    detections: DetectionCatalog,
    mag_err: np.ndarray,
    image_shape: tuple[int, int],
) -> dict[str, np.ndarray]:
    xy = np.column_stack([detections.x, detections.y])
    tree = cKDTree(xy)
    neighbor_dist, _ = tree.query(xy, k=2)
    nearest_neighbor = neighbor_dist[:, 1]
    ny, nx = image_shape
    edge_distance = np.minimum.reduce(
        [
            detections.x - 1.0,
            detections.y - 1.0,
            nx - detections.x,
            ny - detections.y,
        ]
    )
    snr = detections.flux / np.clip(detections.flux_err, 1e-9, None)

    snr_score = np.clip((np.log10(np.clip(snr, 1e-3, None)) - np.log10(5.0)) / (np.log10(50.0) - np.log10(5.0)), 0.0, 1.0)
    magerr_score = np.clip((0.35 - mag_err) / 0.35, 0.0, 1.0)
    neighbor_score = np.clip((nearest_neighbor - 2.0) / 10.0, 0.0, 1.0)
    edge_score = np.clip(edge_distance / 32.0, 0.0, 1.0)
    reliability_score = 0.45 * snr_score + 0.25 * magerr_score + 0.20 * neighbor_score + 0.10 * edge_score

    quality_class = np.full(len(snr), "low_confidence", dtype="U24")
    fallback = detections.photometry_mode == "single_fallback"
    saturated_good = detections.is_saturated & (mag_err <= 0.08) & (edge_distance >= 8.0)
    high = (~detections.is_saturated) & ~fallback & (snr >= 12.0) & (mag_err <= 0.12) & (nearest_neighbor >= 3.0) & (edge_distance >= 16.0)
    extended = (~detections.is_saturated) & ~fallback & ~high & (snr >= 7.0) & (mag_err <= 0.20) & (nearest_neighbor >= 2.0) & (edge_distance >= 8.0)
    relaxed = (~detections.is_saturated) & ~fallback & ~high & ~extended & (snr >= 5.0) & (mag_err <= 0.35) & (edge_distance >= 4.0)
    quality_class[saturated_good] = "saturated_wing_good"
    quality_class[high] = "high_confidence"
    quality_class[extended] = "extended_candidate"
    quality_class[relaxed] = "relaxed_candidate"
    quality_class[fallback & (edge_distance >= 4.0)] = "single_fallback"

    return {
        "snr": snr,
        "nearest_neighbor_px": nearest_neighbor,
        "edge_distance_px": edge_distance,
        "reliability_score": reliability_score,
        "quality_class": quality_class,
    }


def layer_mask(quality_class: np.ndarray, layer: str) -> np.ndarray:
    if layer == "high_confidence":
        return np.isin(quality_class, ["saturated_wing_good", "high_confidence"])
    if layer == "extended":
        return np.isin(quality_class, ["saturated_wing_good", "high_confidence", "extended_candidate"])
    if layer == "relaxed":
        return np.isin(quality_class, SUBMISSION_LAYER_ORDER)
    raise ValueError(f"Unknown layer: {layer}")


def write_catalog(path: Path, rows: list[dict[str, float | str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "chip",
        "filter",
        "x",
        "y",
        "ra_deg",
        "dec_deg",
        "mag",
        "mag_err",
        "flux",
        "flux_err",
        "peak",
        "local_sky",
        "aperture_radius",
        "is_saturated",
        "saturated_pixels",
        "photometry_mode",
        "snr",
        "nearest_neighbor_px",
        "edge_distance_px",
        "reliability_score",
        "quality_class",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def export_submission_layers(output_dir: Path) -> dict[str, int]:
    layer_defs = {
        "high_confidence": {"saturated_wing_good", "high_confidence"},
        "extended": {"saturated_wing_good", "high_confidence", "extended_candidate"},
        "relaxed": set(SUBMISSION_LAYER_ORDER),
    }
    submission_dir = output_dir / "submission"
    submission_dir.mkdir(parents=True, exist_ok=True)
    writers: dict[str, csv.DictWriter] = {}
    handles = {}
    counts = {name: 0 for name in layer_defs}
    try:
        for layer in layer_defs:
            handle = (submission_dir / f"{layer}_catalog.csv").open("w", newline="")
            handles[layer] = handle
        for catalog_path in sorted(output_dir.glob("*_detections.csv")):
            with catalog_path.open(newline="") as source:
                reader = csv.DictReader(source)
                if not writers:
                    for layer, handle in handles.items():
                        writer = csv.DictWriter(handle, fieldnames=reader.fieldnames)
                        writer.writeheader()
                        writers[layer] = writer
                for row in reader:
                    quality_class = row["quality_class"]
                    for layer, allowed in layer_defs.items():
                        if quality_class in allowed:
                            writers[layer].writerow(row)
                            counts[layer] += 1
    finally:
        for handle in handles.values():
            handle.close()
    return counts


def solve_one(fits_path: Path, ref_path: Path, out_path: Path) -> dict[str, float | int | str]:
    data, header = load_image(fits_path)
    ref_cat = parse_reference_catalog(ref_path)
    aperture_radius = choose_aperture_radius(header.get("FILTER", ""))
    xx, yy, peaks = detect_candidates(data)
    detections = centroid_and_photometry(data, xx, yy, peaks, aperture_radius)
    ref_idx, det_idx, dist = match_detections(detections, ref_cat)
    if len(ref_idx) < MIN_CALIBRATORS:
        raise RuntimeError(f"{fits_path.name}: matched calibrators too few ({len(ref_idx)})")

    sky_map, sky_map_rms_mas, sky_map_calibrators = fit_polynomial_sky_map(ref_cat)
    matched_is_saturated = detections.is_saturated[det_idx]
    matched_mode = detections.photometry_mode[det_idx]
    normal_match = (~matched_is_saturated) & (matched_mode == "aperture")
    saturated_match = matched_is_saturated & (matched_mode == "saturation_wing")

    zp, zp_rms, normal_keep_local = sigma_clip_zero_point(
        ref_cat["mag"][ref_idx[normal_match]],
        detections.mag_inst[det_idx[normal_match]],
        min_calibrators=MIN_CALIBRATORS,
    )
    saturated_zp = zp
    saturated_zp_rms = float("nan")
    saturated_keep_local = np.array([], dtype=bool)
    if saturated_match.sum() >= MIN_SATURATED_CALIBRATORS:
        saturated_zp, saturated_zp_rms, saturated_keep_local = sigma_clip_zero_point(
            ref_cat["mag"][ref_idx[saturated_match]],
            detections.mag_inst[det_idx[saturated_match]],
            min_calibrators=MIN_SATURATED_CALIBRATORS,
        )

    matched_keep = np.zeros(len(ref_idx), dtype=bool)
    normal_positions = np.flatnonzero(normal_match)
    matched_keep[normal_positions[normal_keep_local]] = True
    saturated_positions = np.flatnonzero(saturated_match)
    if len(saturated_keep_local):
        matched_keep[saturated_positions[saturated_keep_local]] = True

    use_ref_idx = ref_idx[matched_keep]
    use_det_idx = det_idx[matched_keep]

    sky = sky_map.pixel_to_world(detections.x, detections.y)
    mag = detections.mag_inst + zp
    mag[detections.is_saturated] = detections.mag_inst[detections.is_saturated] + saturated_zp
    mag_err = 2.5 / np.log(10.0) * (detections.flux_err / np.clip(detections.flux, 1e-6, None))
    quality = compute_reliability_metrics(detections, mag_err, data.shape)
    quality_class = quality["quality_class"]

    rows: list[dict[str, float | str]] = []
    chip = fits_path.stem.split("_")[-3]
    filt = header.get("FILTER", "")
    for i in range(len(detections.x)):
        rows.append(
            {
                "chip": chip,
                "filter": filt,
                "x": round(float(detections.x[i]), 4),
                "y": round(float(detections.y[i]), 4),
                "ra_deg": round(float(sky.ra.deg[i]), 8),
                "dec_deg": round(float(sky.dec.deg[i]), 8),
                "mag": round(float(mag[i]), 4),
                "mag_err": round(float(mag_err[i]), 4),
                "flux": round(float(detections.flux[i]), 3),
                "flux_err": round(float(detections.flux_err[i]), 3),
                "peak": round(float(detections.peak[i]), 3),
                "local_sky": round(float(detections.sky[i]), 3),
                "aperture_radius": round(float(detections.aperture_radius), 2),
                "is_saturated": str(bool(detections.is_saturated[i])),
                "saturated_pixels": int(detections.saturated_pixels[i]),
                "photometry_mode": str(detections.photometry_mode[i]),
                "snr": round(float(quality["snr"][i]), 4),
                "nearest_neighbor_px": round(float(quality["nearest_neighbor_px"][i]), 4),
                "edge_distance_px": round(float(quality["edge_distance_px"][i]), 4),
                "reliability_score": round(float(quality["reliability_score"][i]), 4),
                "quality_class": str(quality_class[i]),
            }
        )
    write_catalog(out_path, rows)

    # Evaluate matched bright stars against the provided top1000 reference.
    matched_sky = sky_map.pixel_to_world(detections.x[use_det_idx], detections.y[use_det_idx])
    ref_sky = SkyCoord(ref_cat["ra_orig"][use_ref_idx] * u.deg, ref_cat["dec_orig"][use_ref_idx] * u.deg, frame="icrs")
    sky_sep_mas = matched_sky.separation(ref_sky).mas
    mag_resid = mag[use_det_idx] - ref_cat["mag"][use_ref_idx]
    quality_counts = {str(name): int((quality_class == name).sum()) for name in np.unique(quality_class)}
    layer_counts = {layer: int(layer_mask(quality_class, layer).sum()) for layer in ("high_confidence", "extended", "relaxed")}
    layer_recall = {
        layer: float(layer_mask(quality_class, layer)[det_idx].sum() / len(ref_cat))
        for layer in ("high_confidence", "extended", "relaxed")
    }

    return {
        "chip": chip,
        "filter": filt,
        "fits_file": fits_path.name,
        "reference_file": ref_path.name,
        "output_file": out_path.name,
        "detections": int(len(detections.x)),
        "matched_references": int(len(ref_idx)),
        "used_calibrators": int(len(use_ref_idx)),
        "normal_calibrators": int(normal_keep_local.sum()),
        "saturated_calibrators": int(saturated_keep_local.sum()) if len(saturated_keep_local) else 0,
        "astrometry_model_calibrators": int(sky_map_calibrators),
        "aperture_radius": float(aperture_radius),
        "saturated_detections": int(detections.is_saturated.sum()),
        "quality_counts": quality_counts,
        "layer_counts": layer_counts,
        "layer_top1000_recall": layer_recall,
        "match_recall_top1000": float(len(ref_idx) / len(ref_cat)),
        "zp_mag": float(zp),
        "zp_rms_mag": float(zp_rms),
        "saturated_zp_mag": float(saturated_zp),
        "saturated_zp_rms_mag": float(saturated_zp_rms),
        "match_pix_rms": float(np.sqrt(np.mean(dist**2))) if len(dist) else float("nan"),
        "astrometry_model_rms_mas": float(sky_map_rms_mas),
        "astrometry_rms_mas": float(np.sqrt(np.mean(sky_sep_mas**2))) if len(sky_sep_mas) else float("nan"),
        "photometry_rms_mag": float(np.sqrt(np.mean(mag_resid**2))) if len(mag_resid) else float("nan"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Solve the CSST M31 dense-field challenge data.")
    parser.add_argument("--data-dir", type=Path, default=Path("Data_Challenge_upload"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args()

    fits_files = sorted(args.data_dir.glob("*.fits"))
    summaries = []
    for fits_path in fits_files:
        ref_path = args.data_dir / f"{fits_path.stem}_top1000.cat"
        out_path = args.output_dir / f"{fits_path.stem}_detections.csv"
        summary = solve_one(fits_path, ref_path, out_path)
        summaries.append(summary)
        print(json.dumps(summary, ensure_ascii=False))

    summary_path = args.output_dir / "summary.json"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summaries, ensure_ascii=False, indent=2) + "\n")
    submission_counts = export_submission_layers(args.output_dir)
    submission_summary_path = args.output_dir / "submission" / "submission_summary.json"
    submission_summary_path.write_text(json.dumps(submission_counts, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
