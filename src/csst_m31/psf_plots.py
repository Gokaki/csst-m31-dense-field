"""PSF diagnostic figures."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def save_psf_image(psf: np.ndarray, output_path: str | Path, title: str) -> None:
    """Save empirical PSF image."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axis = plt.subplots(figsize=(5, 4), constrained_layout=True)
    image = axis.imshow(psf, origin="lower", cmap="viridis")
    axis.set_title(title)
    axis.set_xticks([])
    axis.set_yticks([])
    fig.colorbar(image, ax=axis, label="normalized flux")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def save_psf_star_montage(cutouts: list[np.ndarray], output_path: str | Path, title: str, max_cutouts: int = 36) -> None:
    """Save a montage of normalized PSF star cutouts."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if not cutouts:
        return
    shown = cutouts[:max_cutouts]
    ncols = 6
    nrows = int(np.ceil(len(shown) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2, nrows * 2), constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    for axis, cutout in zip(axes, shown, strict=False):
        axis.imshow(cutout, origin="lower", cmap="gray")
        axis.set_xticks([])
        axis.set_yticks([])
    for axis in axes[len(shown) :]:
        axis.axis("off")
    fig.suptitle(title)
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def save_photometry_residual_plot(table: pd.DataFrame, output_path: str | Path, title: str) -> None:
    """Save reference-star photometric residual diagnostics."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    valid = np.isfinite(table["phot_residual"]) & np.isfinite(table["mag"])
    data = table.loc[valid]
    axes[0].scatter(data["mag"], data["phot_residual"], s=10, alpha=0.6)
    axes[0].axhline(0, color="0.4", linewidth=0.8)
    axes[0].set_xlabel("reference mag")
    axes[0].set_ylabel("PSF mag - reference mag")

    axes[1].hist(data["phot_residual"], bins=50, color="tab:blue", alpha=0.85)
    axes[1].set_xlabel("photometric residual (mag)")
    axes[1].set_ylabel("count")
    fig.suptitle(title)
    fig.savefig(output_path, dpi=170)
    plt.close(fig)


def save_photometry_residual_by_region(
    table: pd.DataFrame,
    output_path: str | Path,
    title: str,
) -> None:
    """Save photometric residuals colored by detector region."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    valid = np.isfinite(table["phot_residual"]) & np.isfinite(table["mag"])
    data = table.loc[valid].copy()

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    if "region_id" in data.columns:
        for region, group in data.groupby("region_id"):
            axes[0].scatter(group["mag"], group["phot_residual"], s=9, alpha=0.55, label=str(region))
        axes[0].legend(title="region", fontsize=8)
    else:
        axes[0].scatter(data["mag"], data["phot_residual"], s=9, alpha=0.55)
    axes[0].axhline(0, color="0.4", linewidth=0.8)
    axes[0].set_xlabel("reference mag")
    axes[0].set_ylabel("PSF mag - reference mag")

    if {"x", "y"}.issubset(data.columns):
        scatter = axes[1].scatter(
            data["x"],
            data["y"],
            c=np.clip(np.abs(data["phot_residual"]), 0, np.nanpercentile(np.abs(data["phot_residual"]), 95)),
            s=10,
            cmap="magma",
            alpha=0.75,
        )
        axes[1].set_xlabel("x pixel")
        axes[1].set_ylabel("y pixel")
        axes[1].set_aspect("equal", adjustable="box")
        fig.colorbar(scatter, ax=axes[1], label="abs residual (mag)")
    else:
        axes[1].hist(data["phot_residual"], bins=50, color="tab:blue", alpha=0.85)
        axes[1].set_xlabel("photometric residual (mag)")
        axes[1].set_ylabel("count")

    fig.suptitle(title)
    fig.savefig(output_path, dpi=170)
    plt.close(fig)


def save_chip_residual_gallery(
    summaries: list[tuple[str, pd.DataFrame]],
    output_path: str | Path,
    title: str,
) -> None:
    """Save a gallery of residual-vs-magnitude plots for multiple chips."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    n = len(summaries)
    if n == 0:
        return
    ncols = 2
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(12, 4.8 * nrows), constrained_layout=True)
    axes = np.atleast_1d(axes).ravel()
    for axis, (label, table) in zip(axes, summaries, strict=False):
        valid = np.isfinite(table["phot_residual"]) & np.isfinite(table["mag"])
        data = table.loc[valid]
        axis.scatter(data["mag"], data["phot_residual"], s=8, alpha=0.5)
        axis.axhline(0, color="0.4", linewidth=0.8)
        rms = np.sqrt(np.nanmean(data["phot_residual"].to_numpy(dtype=float) ** 2)) if len(data) else np.nan
        med = np.nanmedian(np.abs(data["phot_residual"].to_numpy(dtype=float))) if len(data) else np.nan
        axis.set_title(f"{label} RMS={rms:.3f}, median_abs={med:.3f}")
        axis.set_xlabel("reference mag")
        axis.set_ylabel("PSF mag - reference mag")
    for axis in axes[n:]:
        axis.axis("off")
    fig.suptitle(title)
    fig.savefig(output_path, dpi=170)
    plt.close(fig)
