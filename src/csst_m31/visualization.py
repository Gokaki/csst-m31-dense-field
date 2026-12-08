"""Diagnostic figure generation."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def display_sample(data: np.ndarray, max_dim: int = 1800) -> tuple[np.ndarray, int]:
    """Return a strided display sample and the stride used."""
    image = np.asarray(data)
    max_axis = max(image.shape)
    stride = max(1, int(np.ceil(max_axis / max_dim)))
    return image[::stride, ::stride], stride


def robust_limits(data: np.ndarray, low: float = 1.0, high: float = 99.5) -> tuple[float, float]:
    """Compute robust display limits from finite sampled pixels."""
    sample, _ = display_sample(data, max_dim=1600)
    values = sample[np.isfinite(sample)]
    if values.size == 0:
        return 0.0, 1.0
    vmin, vmax = np.percentile(values, [low, high])
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmin == vmax:
        return float(np.nanmin(values)), float(np.nanmax(values))
    return float(vmin), float(vmax)


def save_image_triplet(
    raw: np.ndarray,
    background: np.ndarray,
    subtracted: np.ndarray,
    output_path: str | Path,
    title: str,
) -> None:
    """Save raw/background/background-subtracted preview panels."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    panels = [
        ("raw", raw),
        ("background", background),
        ("subtracted", subtracted),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)
    for axis, (label, image) in zip(axes, panels, strict=True):
        sample, _ = display_sample(image)
        vmin, vmax = robust_limits(image)
        axis.imshow(sample, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axis.set_title(label)
        axis.set_xticks([])
        axis.set_yticks([])
    fig.suptitle(title)
    fig.savefig(output_path, dpi=160)
    plt.close(fig)


def save_detection_overlay(
    image: np.ndarray,
    detections: pd.DataFrame,
    output_path: str | Path,
    title: str,
    max_points: int = 1500,
) -> None:
    """Save source detections over a background-subtracted image."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    sample, stride = display_sample(image)
    vmin, vmax = robust_limits(image)

    fig, axis = plt.subplots(figsize=(8, 8), constrained_layout=True)
    axis.imshow(sample, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
    if not detections.empty:
        points = detections.head(max_points)
        axis.scatter(
            points["x"] / stride,
            points["y"] / stride,
            s=9,
            edgecolors="tab:red",
            facecolors="none",
            linewidths=0.6,
        )
    axis.set_title(title)
    axis.set_xticks([])
    axis.set_yticks([])
    fig.savefig(output_path, dpi=170)
    plt.close(fig)

