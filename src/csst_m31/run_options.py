"""Choose complete images and describe a ver04 run before processing."""

from __future__ import annotations

import argparse
from collections.abc import Iterable, Mapping, Sequence
from operator import index
from pathlib import Path


SAVED_IMAGE_ARRAYS = (
    "background", "rms", "normalized", "model_image",
    "residual_image", "residual_normalized",
)


def _positive_integer(value: object, name: str) -> int:
    try:
        if isinstance(value, bool):
            raise TypeError
        number = int(value) if isinstance(value, str) else index(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be an integer of at least 1; got {value!r}.") from None
    if number < 1:
        raise ValueError(f"{name} must be an integer of at least 1; got {value!r}.")
    return number


def positive_int(value: str) -> int:
    """Parse a command-line integer of at least one."""
    try:
        return _positive_integer(value, "Value")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def add_run_options(parser: argparse.ArgumentParser) -> None:
    """Add file selection, planning and diagnostic-plot options."""
    parser.add_argument(
        "--image", action="append", metavar="FILE",
        help="Process this FITS filename from --data-dir. Repeat to choose several images.",
    )
    parser.add_argument(
        "--max-images", type=positive_int, metavar="N",
        help="Process at most N selected images in filename order.",
    )
    parser.add_argument(
        "--plan", action="store_true",
        help="Check selected inputs and print the run plan, then exit.",
    )
    parser.add_argument(
        "--skip-plots", action="store_true",
        help="Skip PNG diagnostics; keep arrays, catalogs and calculations.",
    )


def select_image_paths(
    image_paths: Iterable[Path],
    image_names: Sequence[str] | None = None,
    max_images: int | None = None,
) -> list[Path]:
    """Select complete images by literal filename, then apply the image count limit."""
    limit = None if max_images is None else _positive_integer(max_images, "--max-images")
    paths = sorted(dict.fromkeys(Path(path) for path in image_paths), key=lambda p: (p.name, str(p)))
    if not paths:
        raise ValueError("No FITS images found. Check --data-dir for .fits files.")
    if isinstance(image_names, str):
        image_names = [image_names]
    names = set(image_names or [])
    for name in names:
        if not name or name in {".", ".."} or "/" in name or "\\" in name:
            raise ValueError(
                f"--image needs a filename; got {name!r}. Set the directory with --data-dir."
            )
    if names:
        available = {path.name for path in paths}
        missing = sorted(names - available)
        if missing:
            examples = ", ".join(sorted(available)[:8])
            if len(available) > 8:
                examples += ", ..."
            raise ValueError(
                f"Image filename not found: {', '.join(missing)}. "
                f"Available filenames: {examples}."
            )
        for name in names:
            if sum(path.name == name for path in paths) > 1:
                raise ValueError(f"More than one input has filename {name!r}. Choose one input directory.")
        paths = [path for path in paths if path.name in names]
    return paths if limit is None else paths[:limit]


def build_run_plan(
    image_paths: Iterable[Path],
    *,
    max_detections: int,
    skip_plots: bool = False,
    image_shapes: Mapping[str, Sequence[int]] | None = None,
    discovered_count: int | None = None,
) -> dict[str, object]:
    """Summarize selected inputs and saved image-array sizes using header shapes.

    ``image_shapes`` maps filenames to ``(ny, nx)``. The caller checks FITS and
    reference inputs before passing the selected paths and header shapes here.
    """
    paths = list(image_paths)
    if not paths:
        raise ValueError("Choose at least one input image for the run plan.")
    limit = _positive_integer(max_detections, "--max-detections")
    if discovered_count is not None:
        discovered_count = _positive_integer(discovered_count, "discovered_count")
        if discovered_count < len(paths):
            raise ValueError("discovered_count must include every selected image.")
    rows: list[dict[str, object]] = []
    payload_sizes: list[int] = []
    array_sizes: list[int] = []
    total_input_bytes = 0
    for item in paths:
        path = Path(item)
        try:
            input_bytes = path.stat().st_size
        except OSError as exc:
            raise ValueError(f"Cannot read selected input {path.name!r}: {exc}. Check the input file.") from exc
        total_input_bytes += input_bytes
        shape = None if image_shapes is None else image_shapes.get(path.name)
        dimensions = None
        array_bytes = None
        payload_bytes = None
        if shape is not None:
            if len(shape) != 2:
                raise ValueError(f"Image shape for {path.name!r} must contain height and width.")
            dimensions = [_positive_integer(axis, f"Image dimensions for {path.name!r}") for axis in shape]
            array_bytes = dimensions[0] * dimensions[1] * 4
            payload_bytes = array_bytes * len(SAVED_IMAGE_ARRAYS)
            array_sizes.append(array_bytes)
            payload_sizes.append(payload_bytes)
        rows.append({
            "filename": path.name,
            "input_bytes": input_bytes,
            "shape": dimensions,
            "single_float32_array_bytes": array_bytes,
            "saved_image_array_payload_bytes": payload_bytes,
        })
    complete_shapes = len(array_sizes) == len(paths)
    return {
        "discovered_image_count": discovered_count,
        "selected_image_count": len(paths),
        "is_image_subset": None if discovered_count is None else len(paths) < discovered_count,
        "images": rows,
        "selected_input_bytes": total_input_bytes,
        "max_initial_detections_per_image": limit,
        "initial_limit_note": "The limit applies to initial candidates. The residual pass can add sources.",
        "skip_plots": bool(skip_plots),
        "saved_image_arrays": list(SAVED_IMAGE_ARRAYS),
        "total_saved_image_array_payload_bytes": sum(payload_sizes) if complete_shapes else None,
        "largest_single_float32_array_bytes": max(array_sizes) if complete_shapes else None,
        "array_size_note": "Array byte counts cover float32 elements. Output also includes PSF arrays, file headers, tables and PNGs.",
        "processing_note": "The pipeline processes one complete image at a time. Peak process memory also includes temporary arrays, source measurements and fitting work.",
        "coverage_note": "Results cover the selected images.",
    }
