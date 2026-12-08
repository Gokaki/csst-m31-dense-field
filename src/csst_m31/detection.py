"""Initial source detection helpers."""

from __future__ import annotations

import numpy as np
import pandas as pd
from photutils.detection import DAOStarFinder


def detect_sources_dao(
    normalized_image: np.ndarray,
    fwhm: float = 3.0,
    threshold_sigma: float = 8.0,
    max_sources: int | None = None,
) -> pd.DataFrame:
    """Detect bright point-source candidates on a noise-normalized image."""
    image = np.asarray(normalized_image, dtype=np.float32)
    image = np.nan_to_num(image, nan=0.0, posinf=0.0, neginf=0.0)

    finder = DAOStarFinder(threshold=threshold_sigma, fwhm=fwhm)
    table = finder(image)
    if table is None or len(table) == 0:
        return pd.DataFrame(
            columns=[
                "x",
                "y",
                "flux_init",
                "peak",
                "sharpness",
                "roundness1",
                "roundness2",
            ]
        )

    data: dict[str, object] = {}
    source_columns = {
        "id": "id",
        "xcentroid": "x",
        "x_centroid": "x",
        "ycentroid": "y",
        "y_centroid": "y",
        "flux": "flux_init",
        "peak": "peak",
        "sharpness": "sharpness",
        "roundness1": "roundness1",
        "roundness2": "roundness2",
        "npix": "npix",
        "n_pixels": "npix",
        "sky": "sky",
    }
    for source, target in source_columns.items():
        if source in table.colnames:
            data[target] = np.asarray(table[source])

    df = pd.DataFrame(data)
    if "x" not in df.columns or "y" not in df.columns:
        raise ValueError(f"DAOStarFinder output has no centroid columns: {table.colnames}")
    if "flux_init" not in df.columns:
        df["flux_init"] = 0.0
    df = df.sort_values("flux_init", ascending=False).reset_index(drop=True)
    if max_sources is not None:
        df = df.head(max_sources).copy()
    return df
