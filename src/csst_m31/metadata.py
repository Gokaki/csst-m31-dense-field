"""Inventory image headers and reference catalog metadata."""

from __future__ import annotations

import csv
import json
import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable

from .io import (
    is_catalog_path,
    is_fits_path,
    load_reference_catalog,
    normalized_suffix,
    read_fits_header,
    table_columns,
    table_length,
)


CHIP_KEYS = ("ID_CHIP", "CHIPID", "CHIP_ID", "DETECTOR", "DETID", "CCDID", "CCD_ID")
FILTER_KEYS = ("FILTER", "FILTER1", "FILTER2", "BAND", "FILTERID")
EXPTIME_KEYS = ("EXPTIME", "EXPOSURE", "EXP_TIME", "TEXPTIME")
GAIN_KEYS = ("GAIN", "EGAIN")
RDNOISE_KEYS = ("RDNOISE", "READNOIS", "READNOISE")
UNIT_KEYS = ("BUNIT", "UNIT")
WCS_KEYS = ("CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2", "CD1_1", "CD2_2")

REQUIRED_REFERENCE_COLUMNS = {
    "ID_chip",
    "filter",
    "xImage",
    "yImage",
    "ra_orig",
    "dec_orig",
    "mag",
}


@dataclass
class ImageInventoryRow:
    path: str
    filename: str
    suffix: str
    size_bytes: int
    status: str
    error: str
    hdu_ext: str
    ndim: int | None
    shape: str
    chip: str
    filter: str
    exptime: str
    gain: str
    rdnoise: str
    unit: str
    has_basic_wcs: bool


@dataclass
class HeaderSummaryRow:
    path: str
    filename: str
    key: str
    value: str


@dataclass
class CatalogInventoryRow:
    path: str
    filename: str
    suffix: str
    size_bytes: int
    status: str
    error: str
    n_rows: int | None
    n_columns: int | None
    columns: str
    missing_required_columns: str
    chip_values: str
    filter_values: str


def discover_files(root: str | Path, predicate) -> list[Path]:
    """Discover matching files under a directory."""
    root = Path(root)
    if not root.exists():
        return []
    if root.is_file():
        return [root] if predicate(root) else []
    files = [p for p in root.rglob("*") if p.is_file() and predicate(p)]
    return sorted(files, key=lambda p: str(p).lower())


def header_get(header: Any, keys: Iterable[str], default: str = "") -> str:
    """Read the first available FITS header value from a list of keys."""
    for key in keys:
        try:
            if key in header:
                return str(header[key])
        except Exception:
            continue
    return default


def infer_from_filename(path: str | Path, kind: str) -> str:
    """Infer chip or filter from filename when FITS headers are incomplete."""
    name = Path(path).stem
    if kind == "chip":
        match = re.search(r"(?:chip|ccd|det)[_-]?(\d+)", name, re.IGNORECASE)
        if match:
            return match.group(1)
        match = re.search(r"_(\d{1,3})_L\d", name, re.IGNORECASE)
        return match.group(1) if match else ""
    if kind == "filter":
        match = re.search(r"(?:filter|band)[_-]?([A-Za-z0-9]+)", name, re.IGNORECASE)
        if match:
            return match.group(1)
        for token in re.split(r"[_\-.]+", name):
            if token.lower() in {"u", "g", "r", "i", "z", "y", "nuv", "fuv"}:
                return token
    return ""


def has_basic_wcs(header: Any) -> bool:
    """Return whether a header contains the core WCS keywords."""
    return all(key in header for key in ("CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2"))


def image_shape_from_header(header: Any) -> tuple[int | None, str]:
    """Return image ndim and shape string from FITS NAXIS keywords."""
    try:
        ndim = int(header.get("NAXIS", 0))
    except Exception:
        return None, ""
    axes = []
    for idx in range(1, ndim + 1):
        value = header.get(f"NAXIS{idx}")
        if value is not None:
            axes.append(str(value))
    return ndim, "x".join(reversed(axes))


def summarize_image(path: str | Path) -> tuple[ImageInventoryRow, list[HeaderSummaryRow]]:
    """Create one image inventory row and selected header summary rows."""
    path = Path(path)
    base = {
        "path": str(path),
        "filename": path.name,
        "suffix": normalized_suffix(path),
        "size_bytes": path.stat().st_size if path.exists() else 0,
    }

    try:
        header = read_fits_header(path)
        ndim, shape = image_shape_from_header(header)
        chip = header_get(header, CHIP_KEYS) or infer_from_filename(path, "chip")
        filt = header_get(header, FILTER_KEYS) or infer_from_filename(path, "filter")
        row = ImageInventoryRow(
            **base,
            status="ok",
            error="",
            hdu_ext="first_image",
            ndim=ndim,
            shape=shape,
            chip=chip,
            filter=filt,
            exptime=header_get(header, EXPTIME_KEYS),
            gain=header_get(header, GAIN_KEYS),
            rdnoise=header_get(header, RDNOISE_KEYS),
            unit=header_get(header, UNIT_KEYS),
            has_basic_wcs=has_basic_wcs(header),
        )

        summary = []
        for key in (*CHIP_KEYS, *FILTER_KEYS, *EXPTIME_KEYS, *GAIN_KEYS, *RDNOISE_KEYS, *UNIT_KEYS, *WCS_KEYS):
            if key in header:
                summary.append(
                    HeaderSummaryRow(
                        path=str(path),
                        filename=path.name,
                        key=key,
                        value=str(header[key]),
                    )
                )
        return row, summary
    except Exception as exc:
        row = ImageInventoryRow(
            **base,
            status="error",
            error=str(exc),
            hdu_ext="",
            ndim=None,
            shape="",
            chip=infer_from_filename(path, "chip"),
            filter=infer_from_filename(path, "filter"),
            exptime="",
            gain="",
            rdnoise="",
            unit="",
            has_basic_wcs=False,
        )
        return row, []


def _unique_values(table: Any, candidates: Iterable[str], max_values: int = 20) -> str:
    columns = table_columns(table)
    chosen = next((c for c in candidates if c in columns), None)
    if not chosen:
        return ""
    try:
        values = table[chosen]
        if hasattr(values, "dropna"):
            unique = sorted(str(v) for v in values.dropna().unique())
        else:
            unique = sorted({str(v) for v in values})
        if len(unique) > max_values:
            return ", ".join(unique[:max_values]) + f", ... ({len(unique)} total)"
        return ", ".join(unique)
    except Exception:
        return ""


def summarize_catalog(path: str | Path) -> CatalogInventoryRow:
    """Create one catalog inventory row."""
    path = Path(path)
    base = {
        "path": str(path),
        "filename": path.name,
        "suffix": normalized_suffix(path),
        "size_bytes": path.stat().st_size if path.exists() else 0,
    }
    try:
        table = load_reference_catalog(path)
        columns = table_columns(table)
        missing = sorted(REQUIRED_REFERENCE_COLUMNS - set(columns))
        return CatalogInventoryRow(
            **base,
            status="ok",
            error="",
            n_rows=table_length(table),
            n_columns=len(columns),
            columns=", ".join(columns),
            missing_required_columns=", ".join(missing),
            chip_values=_unique_values(table, ("ID_chip", "id_chip", "chip", "CHIPID", "ID_CHIP")),
            filter_values=_unique_values(table, ("filter", "FILTER", "band", "BAND")),
        )
    except Exception as exc:
        return CatalogInventoryRow(
            **base,
            status="error",
            error=str(exc),
            n_rows=None,
            n_columns=None,
            columns="",
            missing_required_columns=", ".join(sorted(REQUIRED_REFERENCE_COLUMNS)),
            chip_values="",
            filter_values="",
        )


def write_csv(path: str | Path, rows: list[Any]) -> None:
    """Write dataclass rows to CSV."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    dict_rows = [asdict(row) for row in rows]
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(dict_rows[0].keys()))
        writer.writeheader()
        writer.writerows(dict_rows)


def write_json(path: str | Path, payload: dict[str, Any]) -> None:
    """Write JSON with UTF-8 encoding."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def scan_dataset(
    image_dir: str | Path,
    catalog_dir: str | Path,
    output_dir: str | Path = "outputs/reports",
) -> dict[str, Any]:
    """Scan FITS images and reference catalogs, then write inventory reports."""
    image_paths = discover_files(image_dir, is_fits_path)
    catalog_paths = discover_files(catalog_dir, is_catalog_path)

    image_rows: list[ImageInventoryRow] = []
    header_rows: list[HeaderSummaryRow] = []
    for image_path in image_paths:
        row, summary = summarize_image(image_path)
        image_rows.append(row)
        header_rows.extend(summary)

    catalog_rows = [summarize_catalog(path) for path in catalog_paths]

    output_dir = Path(output_dir)
    write_csv(output_dir / "dataset_inventory.csv", image_rows)
    write_csv(output_dir / "header_summary.csv", header_rows)
    write_csv(output_dir / "reference_catalog_inventory.csv", catalog_rows)

    summary = {
        "image_dir": str(image_dir),
        "catalog_dir": str(catalog_dir),
        "output_dir": str(output_dir),
        "n_images": len(image_rows),
        "n_image_errors": sum(1 for row in image_rows if row.status != "ok"),
        "n_reference_catalogs": len(catalog_rows),
        "n_catalog_errors": sum(1 for row in catalog_rows if row.status != "ok"),
        "images_with_basic_wcs": sum(1 for row in image_rows if row.has_basic_wcs),
        "chips_seen": sorted({row.chip for row in image_rows if row.chip}),
        "filters_seen": sorted({row.filter for row in image_rows if row.filter}),
    }
    write_json(output_dir / "phase0_scan_summary.json", summary)
    return summary
