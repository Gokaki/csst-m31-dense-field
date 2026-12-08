"""WCS validation and refinement helpers."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points


@dataclass
class WCSResidualStats:
    n_points: int
    median_sep_mas: float
    rms_sep_mas: float
    p68_sep_mas: float
    p95_sep_mas: float
    median_dra_cosdec_mas: float
    median_ddec_mas: float


@dataclass
class PolynomialResidualCorrector:
    """2D polynomial corrector for residuals in tangent-plane mas units."""

    degree: int
    x_center: float
    y_center: float
    x_scale: float
    y_scale: float
    terms: list[tuple[int, int]]
    dra_coeff: np.ndarray
    ddec_coeff: np.ndarray

    def design_matrix(self, xy: np.ndarray) -> np.ndarray:
        """Build polynomial design matrix for pixel coordinates."""
        x = (xy[:, 0] - self.x_center) / self.x_scale
        y = (xy[:, 1] - self.y_center) / self.y_scale
        return np.column_stack([(x**i) * (y**j) for i, j in self.terms])

    def predict(self, xy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Predict residual components in mas."""
        matrix = self.design_matrix(xy)
        return matrix @ self.dra_coeff, matrix @ self.ddec_coeff

    def to_dict(self) -> dict[str, Any]:
        """Serialize the corrector to JSON-friendly data."""
        return {
            "degree": self.degree,
            "x_center": self.x_center,
            "y_center": self.y_center,
            "x_scale": self.x_scale,
            "y_scale": self.y_scale,
            "terms": self.terms,
            "dra_coeff": self.dra_coeff.tolist(),
            "ddec_coeff": self.ddec_coeff.tolist(),
        }


def reference_pixel_sky(
    reference: pd.DataFrame,
    pixel_offset: float = -1.0,
    sky_columns: tuple[str, str] = ("ra_orig", "dec_orig"),
) -> tuple[np.ndarray, SkyCoord]:
    """Return corrected reference pixel coordinates and ICRS sky coordinates."""
    required = {"xImage", "yImage", sky_columns[0], sky_columns[1]}
    missing = sorted(required - set(reference.columns))
    if missing:
        raise ValueError(f"Reference catalog is missing columns: {missing}")

    xy = reference[["xImage", "yImage"]].to_numpy(dtype=float)
    xy = xy + pixel_offset
    ra = reference[sky_columns[0]].to_numpy(dtype=float)
    dec = reference[sky_columns[1]].to_numpy(dtype=float)
    valid = np.isfinite(xy).all(axis=1) & np.isfinite(ra) & np.isfinite(dec)
    sky = SkyCoord(ra=ra[valid] * u.deg, dec=dec[valid] * u.deg, frame="icrs")
    return xy[valid], sky


def residual_components_mas(predicted: SkyCoord, reference: SkyCoord) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return separation and tangent-plane residual components in mas."""
    sep_mas = predicted.separation(reference).to_value(u.mas)
    dra = (predicted.ra - reference.ra).wrap_at(180 * u.deg)
    dra_cosdec_mas = (dra * np.cos(reference.dec)).to_value(u.mas)
    ddec_mas = (predicted.dec - reference.dec).to_value(u.mas)
    return sep_mas, dra_cosdec_mas, ddec_mas


def residual_stats(sep_mas: np.ndarray, dra_cosdec_mas: np.ndarray, ddec_mas: np.ndarray) -> WCSResidualStats:
    """Summarize WCS residuals."""
    finite = np.isfinite(sep_mas) & np.isfinite(dra_cosdec_mas) & np.isfinite(ddec_mas)
    sep = sep_mas[finite]
    dra = dra_cosdec_mas[finite]
    ddec = ddec_mas[finite]
    if sep.size == 0:
        return WCSResidualStats(0, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)
    return WCSResidualStats(
        n_points=int(sep.size),
        median_sep_mas=float(np.median(sep)),
        rms_sep_mas=float(np.sqrt(np.mean(sep**2))),
        p68_sep_mas=float(np.percentile(sep, 68)),
        p95_sep_mas=float(np.percentile(sep, 95)),
        median_dra_cosdec_mas=float(np.median(dra)),
        median_ddec_mas=float(np.median(ddec)),
    )


def polynomial_terms(degree: int) -> list[tuple[int, int]]:
    """Return total-degree 2D polynomial terms."""
    return [(i, j) for total in range(degree + 1) for i in range(total + 1) for j in [total - i]]


def evaluate_wcs(wcs: WCS, xy: np.ndarray, reference_sky: SkyCoord) -> tuple[pd.DataFrame, WCSResidualStats]:
    """Evaluate a WCS against reference pixel/sky points."""
    world = wcs.pixel_to_world_values(xy[:, 0], xy[:, 1])
    if isinstance(world, tuple):
        ra, dec = world[:2]
    else:
        ra, dec = world[:, 0], world[:, 1]
    predicted = SkyCoord(ra=np.asarray(ra) * u.deg, dec=np.asarray(dec) * u.deg, frame="icrs")
    sep_mas, dra_cosdec_mas, ddec_mas = residual_components_mas(predicted, reference_sky)
    residuals = pd.DataFrame(
        {
            "x": xy[:, 0],
            "y": xy[:, 1],
            "ra_ref": reference_sky.ra.deg,
            "dec_ref": reference_sky.dec.deg,
            "ra_pred": predicted.ra.deg,
            "dec_pred": predicted.dec.deg,
            "sep_mas": sep_mas,
            "dra_cosdec_mas": dra_cosdec_mas,
            "ddec_mas": ddec_mas,
        }
    )
    return residuals, residual_stats(sep_mas, dra_cosdec_mas, ddec_mas)


def fit_polynomial_residual_corrector(
    residuals: pd.DataFrame,
    degree: int = 2,
) -> PolynomialResidualCorrector:
    """Fit polynomial residual correction from a residual table."""
    xy = residuals[["x", "y"]].to_numpy(dtype=float)
    dra = residuals["dra_cosdec_mas"].to_numpy(dtype=float)
    ddec = residuals["ddec_mas"].to_numpy(dtype=float)
    valid = np.isfinite(xy).all(axis=1) & np.isfinite(dra) & np.isfinite(ddec)
    xy = xy[valid]
    dra = dra[valid]
    ddec = ddec[valid]
    if len(xy) == 0:
        raise ValueError("No valid residuals available for polynomial correction.")

    x_center = float(np.median(xy[:, 0]))
    y_center = float(np.median(xy[:, 1]))
    x_scale = float(max(np.ptp(xy[:, 0]) / 2.0, 1.0))
    y_scale = float(max(np.ptp(xy[:, 1]) / 2.0, 1.0))
    terms = polynomial_terms(degree)
    corrector = PolynomialResidualCorrector(
        degree=degree,
        x_center=x_center,
        y_center=y_center,
        x_scale=x_scale,
        y_scale=y_scale,
        terms=terms,
        dra_coeff=np.zeros(len(terms)),
        ddec_coeff=np.zeros(len(terms)),
    )
    matrix = corrector.design_matrix(xy)
    corrector.dra_coeff = np.linalg.lstsq(matrix, dra, rcond=None)[0]
    corrector.ddec_coeff = np.linalg.lstsq(matrix, ddec, rcond=None)[0]
    return corrector


def evaluate_residual_corrected_wcs(
    wcs: WCS,
    corrector: PolynomialResidualCorrector,
    xy: np.ndarray,
    reference_sky: SkyCoord,
) -> tuple[pd.DataFrame, WCSResidualStats]:
    """Evaluate WCS after subtracting fitted polynomial residuals."""
    residuals, _ = evaluate_wcs(wcs, xy, reference_sky)
    corr_dra, corr_ddec = corrector.predict(xy)
    corrected_dra = residuals["dra_cosdec_mas"].to_numpy(dtype=float) - corr_dra
    corrected_ddec = residuals["ddec_mas"].to_numpy(dtype=float) - corr_ddec
    sep_mas = np.sqrt(corrected_dra**2 + corrected_ddec**2)
    corrected = residuals.copy()
    corrected["dra_cosdec_mas"] = corrected_dra
    corrected["ddec_mas"] = corrected_ddec
    corrected["sep_mas"] = sep_mas
    corrected["poly_corr_dra_mas"] = corr_dra
    corrected["poly_corr_ddec_mas"] = corr_ddec
    return corrected, residual_stats(sep_mas, corrected_dra, corrected_ddec)


def reference_quality_mask(
    reference: pd.DataFrame,
    xy: np.ndarray,
    image_shape: tuple[int, int] | None = None,
    edge_distance: float = 100.0,
    mag_column: str = "mag",
    mag_low_quantile: float = 0.02,
    mag_high_quantile: float = 0.98,
) -> np.ndarray:
    """Build a simple quality mask for WCS reference stars."""
    mask = np.isfinite(xy).all(axis=1)
    if image_shape is not None:
        height, width = image_shape
        edge = np.minimum.reduce([xy[:, 0], xy[:, 1], width - 1 - xy[:, 0], height - 1 - xy[:, 1]])
        mask &= edge >= edge_distance
    if mag_column in reference.columns:
        mag = reference[mag_column].to_numpy(dtype=float)
        valid_mag = np.isfinite(mag)
        if valid_mag.any():
            low, high = np.nanquantile(mag[valid_mag], [mag_low_quantile, mag_high_quantile])
            mask &= valid_mag & (mag >= low) & (mag <= high)
    return mask


def fit_refined_wcs(
    xy: np.ndarray,
    reference_sky: SkyCoord,
    sip_degree: int | None = 2,
    sigma_clip: float = 3.0,
    n_iter: int = 3,
) -> tuple[WCS, np.ndarray, pd.DataFrame, WCSResidualStats]:
    """Fit a refined TAN/SIP WCS with iterative residual clipping."""
    keep = np.ones(len(xy), dtype=bool)
    fitted = None
    residuals = None
    stats = None

    for _ in range(n_iter):
        fitted = fit_wcs_from_points(
            xy=(xy[keep, 0], xy[keep, 1]),
            world_coords=reference_sky[keep],
            projection="TAN",
            sip_degree=sip_degree,
        )
        residuals, stats = evaluate_wcs(fitted, xy, reference_sky)
        sep = residuals["sep_mas"].to_numpy(dtype=float)
        current = sep[keep]
        if current.size < 10:
            break
        median = np.nanmedian(current)
        scatter = 1.4826 * np.nanmedian(np.abs(current - median))
        if not np.isfinite(scatter) or scatter <= 0:
            break
        new_keep = sep < median + sigma_clip * scatter
        if new_keep.sum() == keep.sum():
            keep = new_keep
            break
        keep = new_keep

    if fitted is None or residuals is None or stats is None:
        raise RuntimeError("WCS fitting failed before producing a model.")
    residuals["used_for_fit"] = keep
    final_residuals, final_stats = evaluate_wcs(fitted, xy[keep], reference_sky[keep])
    return fitted, keep, residuals, final_stats


def save_wcs_header(wcs: WCS, output_path: str | Path) -> None:
    """Save a fitted WCS header as a header-only FITS file."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    header = wcs.to_header(relax=True)
    fits.PrimaryHDU(header=header).writeto(output_path, overwrite=True)
