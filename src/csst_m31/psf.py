"""Empirical PSF construction and simple template photometry."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.ndimage import center_of_mass, shift
from scipy.spatial import cKDTree


@dataclass
class EmpiricalPSF:
    data: np.ndarray
    size: int
    n_stars: int
    fwhm_pixel: float


def corrected_reference_xy(reference: pd.DataFrame, pixel_offset: float = -1.0) -> np.ndarray:
    """Return corrected reference pixel coordinates."""
    return reference[["xImage", "yImage"]].to_numpy(dtype=float) + pixel_offset


def edge_distance(xy: np.ndarray, image_shape: tuple[int, int]) -> np.ndarray:
    """Distance to closest image edge."""
    height, width = image_shape
    return np.minimum.reduce([xy[:, 0], xy[:, 1], width - 1 - xy[:, 0], height - 1 - xy[:, 1]])


def nearest_neighbor_distance(xy: np.ndarray) -> np.ndarray:
    """Nearest-neighbor distance for each point."""
    if len(xy) < 2:
        return np.full(len(xy), np.inf)
    tree = cKDTree(xy)
    distances, _ = tree.query(xy, k=2)
    return distances[:, 1]


def select_psf_stars(
    reference: pd.DataFrame,
    image_shape: tuple[int, int],
    pixel_offset: float = -1.0,
    max_stars: int = 80,
    cutout_size: int = 31,
    min_neighbor_distance: float = 35.0,
    mag_low_quantile: float = 0.03,
    mag_high_quantile: float = 0.65,
) -> pd.DataFrame:
    """Select bright, reasonably isolated reference stars for PSF construction."""
    xy = corrected_reference_xy(reference, pixel_offset=pixel_offset)
    edge = edge_distance(xy, image_shape)
    nn = nearest_neighbor_distance(xy)

    mask = np.isfinite(xy).all(axis=1)
    mask &= edge > (cutout_size // 2 + 8)
    mask &= nn >= min_neighbor_distance

    if "mag" in reference.columns:
        mag = reference["mag"].to_numpy(dtype=float)
        valid = np.isfinite(mag)
        low, high = np.nanquantile(mag[valid], [mag_low_quantile, mag_high_quantile])
        mask &= valid & (mag >= low) & (mag <= high)

    selected = reference.loc[mask].copy()
    selected["x"] = xy[mask, 0]
    selected["y"] = xy[mask, 1]
    selected["edge_distance"] = edge[mask]
    selected["nearest_neighbor_dist"] = nn[mask]
    if "mag" in selected.columns:
        selected = selected.sort_values(["mag", "nearest_neighbor_dist"], ascending=[True, False])
    else:
        selected = selected.sort_values("nearest_neighbor_dist", ascending=False)
    return selected.head(max_stars).reset_index(drop=True)


def extract_cutout(data: np.ndarray, x: float, y: float, size: int) -> np.ndarray | None:
    """Extract a square cutout around floating pixel coordinates."""
    half = size // 2
    cx = int(round(x))
    cy = int(round(y))
    y0 = cy - half
    y1 = cy + half + 1
    x0 = cx - half
    x1 = cx + half + 1
    if y0 < 0 or x0 < 0 or y1 > data.shape[0] or x1 > data.shape[1]:
        return None
    return np.asarray(data[y0:y1, x0:x1], dtype=np.float32)


def border_median(cutout: np.ndarray, border: int = 3) -> float:
    """Estimate local background from cutout border pixels."""
    if cutout.shape[0] <= 2 * border or cutout.shape[1] <= 2 * border:
        return float(np.nanmedian(cutout))
    border_pixels = np.concatenate(
        [
            cutout[:border, :].ravel(),
            cutout[-border:, :].ravel(),
            cutout[:, :border].ravel(),
            cutout[:, -border:].ravel(),
        ]
    )
    return float(np.nanmedian(border_pixels))


def normalize_star_cutout(cutout: np.ndarray) -> np.ndarray | None:
    """Background subtract, recenter, and normalize a star cutout."""
    image = np.asarray(cutout, dtype=np.float32)
    image = image - border_median(image)
    image[~np.isfinite(image)] = 0.0
    positive = np.clip(image, 0, None)
    flux = float(np.sum(positive))
    if flux <= 0:
        return None

    cy, cx = center_of_mass(positive)
    if not np.isfinite(cx) or not np.isfinite(cy):
        return None
    center = (np.array(image.shape, dtype=float) - 1.0) / 2.0
    shifted = shift(image, shift=(center[0] - cy, center[1] - cx), order=3, mode="nearest")
    shifted = np.clip(shifted, 0, None)
    norm = float(np.sum(shifted))
    if norm <= 0:
        return None
    return shifted / norm


def estimate_fwhm(psf: np.ndarray) -> float:
    """Estimate FWHM from second moments of an empirical PSF."""
    image = np.clip(psf, 0, None)
    total = np.sum(image)
    if total <= 0:
        return float("nan")
    yy, xx = np.indices(image.shape, dtype=float)
    cx = np.sum(xx * image) / total
    cy = np.sum(yy * image) / total
    var_x = np.sum(((xx - cx) ** 2) * image) / total
    var_y = np.sum(((yy - cy) ** 2) * image) / total
    sigma = np.sqrt(max((var_x + var_y) / 2.0, 0.0))
    return float(2.3548 * sigma)


def build_empirical_psf(
    image_subtracted: np.ndarray,
    psf_stars: pd.DataFrame,
    cutout_size: int = 31,
) -> tuple[EmpiricalPSF, list[np.ndarray]]:
    """Build a median-stacked empirical PSF from selected stars."""
    cutouts: list[np.ndarray] = []
    for row in psf_stars.itertuples(index=False):
        cutout = extract_cutout(image_subtracted, float(row.x), float(row.y), cutout_size)
        if cutout is None:
            continue
        normalized = normalize_star_cutout(cutout)
        if normalized is not None:
            cutouts.append(normalized)

    if not cutouts:
        raise ValueError("No valid PSF star cutouts were available.")

    stack = np.median(np.stack(cutouts), axis=0)
    stack = np.clip(stack, 0, None)
    stack /= np.sum(stack)
    fwhm = estimate_fwhm(stack)
    return EmpiricalPSF(data=stack.astype(np.float32), size=cutout_size, n_stars=len(cutouts), fwhm_pixel=fwhm), cutouts


def psf_template_flux(
    image_subtracted: np.ndarray,
    rms_map: np.ndarray,
    psf: np.ndarray,
    x: float,
    y: float,
) -> tuple[float, float, float, float]:
    """Estimate flux with a fixed PSF template at one position."""
    cutout = extract_cutout(image_subtracted, x, y, psf.shape[0])
    rms_cutout = extract_cutout(rms_map, x, y, psf.shape[0])
    if cutout is None or rms_cutout is None:
        return np.nan, np.nan, np.nan, np.nan
    image = cutout - border_median(cutout)
    denom = float(np.sum(psf**2))
    if denom <= 0:
        return np.nan, np.nan, np.nan, np.nan
    flux = float(np.sum(image * psf) / denom)
    local_rms = float(np.nanmedian(rms_cutout))
    flux_err = float(local_rms / np.sqrt(denom)) if local_rms > 0 else np.nan
    snr = flux / flux_err if flux_err and np.isfinite(flux_err) and flux_err > 0 else np.nan
    return flux, flux_err, snr, local_rms


def run_template_photometry(
    image_subtracted: np.ndarray,
    rms_map: np.ndarray,
    psf: np.ndarray,
    positions: pd.DataFrame,
    x_col: str = "x",
    y_col: str = "y",
    max_sources: int | None = None,
) -> pd.DataFrame:
    """Run simple fixed-PSF template photometry over positions."""
    rows = positions if max_sources is None else positions.head(max_sources)
    records = []
    for row in rows.itertuples(index=False):
        data = row._asdict()
        flux, flux_err, snr, local_rms = psf_template_flux(
            image_subtracted,
            rms_map,
            psf,
            float(data[x_col]),
            float(data[y_col]),
        )
        data["flux_psf"] = flux
        data["flux_err"] = flux_err
        data["snr_psf"] = snr
        data["local_rms"] = local_rms
        data["mag_inst_psf"] = -2.5 * np.log10(flux) if flux > 0 else np.nan
        records.append(data)
    return pd.DataFrame.from_records(records)


def calibrate_zero_point(phot_table: pd.DataFrame, mag_column: str = "mag") -> tuple[float, float, int, pd.DataFrame]:
    """Calibrate instrumental PSF magnitude against reference magnitudes."""
    table = phot_table.copy()
    valid = np.isfinite(table["mag_inst_psf"]) & np.isfinite(table[mag_column])
    valid &= table["flux_psf"] > 0
    if valid.sum() == 0:
        table["mag_psf"] = np.nan
        table["phot_residual"] = np.nan
        return np.nan, np.nan, 0, table

    zp_values = table.loc[valid, mag_column] - table.loc[valid, "mag_inst_psf"]
    median = float(np.nanmedian(zp_values))
    scatter = 1.4826 * float(np.nanmedian(np.abs(zp_values - median)))
    if np.isfinite(scatter) and scatter > 0:
        keep = np.abs(zp_values - median) < 3.0 * scatter
    else:
        keep = np.ones(len(zp_values), dtype=bool)
    zp = float(np.nanmedian(zp_values[keep]))
    residual = zp_values[keep] - zp
    rms = float(np.sqrt(np.nanmean(residual**2))) if len(residual) else np.nan
    table["mag_psf"] = table["mag_inst_psf"] + zp
    table["phot_residual"] = table["mag_psf"] - table[mag_column]
    return zp, rms, int(keep.sum()), table

