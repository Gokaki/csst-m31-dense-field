"""Background and noise-map estimation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.stats import SigmaClip
from photutils.background import Background2D, MedianBackground


@dataclass
class BackgroundResult:
    background: np.ndarray
    rms: np.ndarray
    subtracted: np.ndarray
    normalized: np.ndarray


def estimate_background(
    data: np.ndarray,
    box_size: int = 256,
    filter_size: int = 3,
    sigma_clip: float = 3.0,
    mask: np.ndarray | None = None,
) -> BackgroundResult:
    """Estimate a 2D background and RMS map with photutils."""
    image = np.asarray(data, dtype=np.float32)
    finite_mask = ~np.isfinite(image)
    if mask is not None:
        finite_mask |= np.asarray(mask, dtype=bool)
    clipped = SigmaClip(sigma=sigma_clip, maxiters=5)
    estimator = MedianBackground()

    bkg = Background2D(
        image,
        box_size=box_size,
        filter_size=filter_size,
        sigma_clip=clipped,
        bkg_estimator=estimator,
        mask=finite_mask,
        exclude_percentile=50.0,
    )

    background = np.asarray(bkg.background, dtype=np.float32)
    rms = np.asarray(bkg.background_rms, dtype=np.float32)
    subtracted = image - background
    safe_rms = np.where((rms > 0) & np.isfinite(rms), rms, np.nanmedian(rms[rms > 0]))
    normalized = subtracted / safe_rms
    normalized[~np.isfinite(normalized)] = 0.0
    return BackgroundResult(background, rms, subtracted, normalized)
