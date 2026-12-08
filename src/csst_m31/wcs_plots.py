"""WCS diagnostic plots."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def save_residual_vector_plot(
    residuals: pd.DataFrame,
    output_path: str | Path,
    title: str,
    max_points: int = 1000,
) -> None:
    """Save WCS residual vectors across detector coordinates."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    data = residuals.sort_values("sep_mas").tail(max_points)
    fig, axis = plt.subplots(figsize=(8, 7), constrained_layout=True)
    color = np.clip(data["sep_mas"].to_numpy(dtype=float), 0, np.nanpercentile(data["sep_mas"], 95))
    scatter = axis.scatter(data["x"], data["y"], c=color, s=10, cmap="viridis", alpha=0.75)
    axis.quiver(
        data["x"],
        data["y"],
        data["dra_cosdec_mas"],
        data["ddec_mas"],
        angles="xy",
        scale_units="xy",
        scale=None,
        width=0.002,
        alpha=0.5,
        color="tab:red",
    )
    axis.set_title(title)
    axis.set_xlabel("x pixel")
    axis.set_ylabel("y pixel")
    axis.set_aspect("equal", adjustable="box")
    fig.colorbar(scatter, ax=axis, label="separation (mas)")
    fig.savefig(output_path, dpi=170)
    plt.close(fig)


def save_residual_histogram(
    residuals: pd.DataFrame,
    output_path: str | Path,
    title: str,
) -> None:
    """Save histogram of WCS angular residuals."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    sep = residuals["sep_mas"].to_numpy(dtype=float)
    sep = sep[np.isfinite(sep)]
    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    axis.hist(sep, bins=60, color="tab:blue", alpha=0.8)
    axis.set_title(title)
    axis.set_xlabel("separation (mas)")
    axis.set_ylabel("count")
    fig.savefig(output_path, dpi=170)
    plt.close(fig)


def save_residual_scatter_diagnostics(
    residuals: pd.DataFrame,
    output_path: str | Path,
    title: str,
    mag_column: str | None = None,
) -> None:
    """Save residual-vs-position and residual-vs-magnitude diagnostics."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    sep = residuals["sep_mas"].to_numpy(dtype=float)

    axes[0, 0].scatter(residuals["x"], sep, s=8, alpha=0.55)
    axes[0, 0].set_xlabel("x pixel")
    axes[0, 0].set_ylabel("separation (mas)")

    axes[0, 1].scatter(residuals["y"], sep, s=8, alpha=0.55)
    axes[0, 1].set_xlabel("y pixel")
    axes[0, 1].set_ylabel("separation (mas)")

    axes[1, 0].scatter(residuals["dra_cosdec_mas"], residuals["ddec_mas"], s=8, alpha=0.55)
    axes[1, 0].axhline(0, color="0.4", linewidth=0.8)
    axes[1, 0].axvline(0, color="0.4", linewidth=0.8)
    axes[1, 0].set_xlabel("dRA cos(dec) (mas)")
    axes[1, 0].set_ylabel("dDec (mas)")

    if mag_column and mag_column in residuals.columns:
        axes[1, 1].scatter(residuals[mag_column], sep, s=8, alpha=0.55)
        axes[1, 1].set_xlabel(mag_column)
    else:
        axes[1, 1].hist(sep[np.isfinite(sep)], bins=50, color="tab:blue", alpha=0.8)
        axes[1, 1].set_xlabel("separation (mas)")
    axes[1, 1].set_ylabel("separation (mas)" if mag_column and mag_column in residuals.columns else "count")

    fig.suptitle(title)
    fig.savefig(output_path, dpi=170)
    plt.close(fig)


def save_grid_heatmap(
    grid_table: pd.DataFrame,
    output_path: str | Path,
    title: str,
    value_column: str = "rms_sep_mas",
) -> None:
    """Save a heatmap from grid-cell residual statistics."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if grid_table.empty:
        return

    nx = int(grid_table["ix"].max()) + 1
    ny = int(grid_table["iy"].max()) + 1
    values = np.full((ny, nx), np.nan)
    counts = np.zeros((ny, nx), dtype=int)
    for row in grid_table.itertuples(index=False):
        values[int(row.iy), int(row.ix)] = getattr(row, value_column)
        counts[int(row.iy), int(row.ix)] = int(row.n_points)

    fig, axis = plt.subplots(figsize=(8, 7), constrained_layout=True)
    image = axis.imshow(values, origin="lower", cmap="magma")
    for iy in range(ny):
        for ix in range(nx):
            if counts[iy, ix] > 0:
                axis.text(ix, iy, str(counts[iy, ix]), ha="center", va="center", color="white", fontsize=8)
    axis.set_title(title)
    axis.set_xlabel("grid x")
    axis.set_ylabel("grid y")
    fig.colorbar(image, ax=axis, label=value_column)
    fig.savefig(output_path, dpi=170)
    plt.close(fig)
