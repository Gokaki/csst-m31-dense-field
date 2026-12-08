"""Input helpers for FITS images and reference catalogs."""

from __future__ import annotations

from pathlib import Path
from typing import Any


FITS_EXTENSIONS = {".fits", ".fit", ".fts", ".fits.gz", ".fit.gz", ".fts.gz"}
CATALOG_EXTENSIONS = {
    ".csv",
    ".tsv",
    ".txt",
    ".dat",
    ".cat",
    ".ecsv",
    ".parquet",
    ".fits",
    ".fit",
    ".fts",
    ".fits.gz",
    ".fit.gz",
    ".fts.gz",
}


class SimpleTable:
    """Small table container used when pandas/astropy are unavailable."""

    def __init__(self, colnames: list[str], rows: list[list[str]]) -> None:
        self.colnames = colnames
        self._rows = rows
        self._columns = {
            name: [row[idx] if idx < len(row) else "" for row in rows]
            for idx, name in enumerate(colnames)
        }

    def __len__(self) -> int:
        return len(self._rows)

    def __getitem__(self, key: str) -> list[str]:
        return self._columns[key]


class SimpleFitsHeader(dict):
    """Minimal FITS header mapping used when astropy is unavailable."""


def normalized_suffix(path: str | Path) -> str:
    """Return a lowercase suffix, keeping compressed FITS suffixes together."""
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    if len(suffixes) >= 2 and suffixes[-1] == ".gz":
        return "".join(suffixes[-2:])
    return p.suffix.lower()


def is_fits_path(path: str | Path) -> bool:
    """Return True if a path looks like a FITS file."""
    return normalized_suffix(path) in FITS_EXTENSIONS


def is_catalog_path(path: str | Path) -> bool:
    """Return True if a path looks like a supported catalog file."""
    return normalized_suffix(path) in CATALOG_EXTENSIONS


def load_fits_image(path: str | Path, ext: int | str | None = None) -> tuple[Any, Any]:
    """Load FITS image data and header with astropy.

    Parameters
    ----------
    path:
        FITS file path.
    ext:
        FITS HDU extension. If omitted, the first image-like HDU is used.
    """
    try:
        from astropy.io import fits
    except ImportError as exc:
        raise RuntimeError(
            "Reading FITS images requires Astropy. Install the project dependencies "
            "with `python -m pip install -r requirements.txt`."
        ) from exc

    path = Path(path)
    with fits.open(path, memmap=False) as hdul:
        if ext is not None:
            hdu = hdul[ext]
        else:
            hdu = None
            for candidate in hdul:
                if getattr(candidate, "data", None) is not None:
                    data = candidate.data
                    if getattr(data, "ndim", 0) >= 2:
                        hdu = candidate
                        break
            if hdu is None:
                raise ValueError(f"No image-like HDU found in {path}")

        return hdu.data, hdu.header.copy()


def read_fits_header(path: str | Path, ext: int | str | None = None) -> Any:
    """Read a FITS header.

    An explicit extension reads its header directly. With ``ext=None``, finding
    the first image-like HDU accesses its data. Use the ver04 input checker for
    header-only checks of that entry point's fixed image extension.
    """
    try:
        from astropy.io import fits
    except ImportError as exc:
        if ext not in (None, 0, "PRIMARY"):
            raise RuntimeError(
                "Reading non-primary FITS headers requires Astropy. Install the project "
                "dependencies with `python -m pip install -r requirements.txt`."
            ) from exc
        return read_fits_header_basic(path)

    path = Path(path)
    with fits.open(path, memmap=False) as hdul:
        if ext is not None:
            return hdul[ext].header.copy()
        for hdu in hdul:
            if getattr(hdu, "data", None) is not None:
                data = hdu.data
                if getattr(data, "ndim", 0) >= 2:
                    return hdu.header.copy()
        return hdul[0].header.copy()


def parse_fits_value(raw_value: str) -> Any:
    """Parse a basic FITS card value."""
    value = raw_value.strip()
    if not value:
        return ""
    if value.startswith("'"):
        end = value.find("'", 1)
        if end >= 1:
            return value[1:end].strip()
        return value.strip("'").strip()
    token = value.split()[0]
    if token == "T":
        return True
    if token == "F":
        return False
    try:
        if any(marker in token.upper() for marker in (".", "E", "D")):
            return float(token.replace("D", "E").replace("d", "e"))
        return int(token)
    except ValueError:
        return token


def read_fits_header_basic(path: str | Path) -> SimpleFitsHeader:
    """Read the primary FITS header using only the Python standard library."""
    header = SimpleFitsHeader()
    path = Path(path)
    with path.open("rb") as handle:
        while True:
            block = handle.read(2880)
            if not block:
                break
            text = block.decode("ascii", errors="replace")
            for idx in range(0, len(text), 80):
                card = text[idx : idx + 80]
                key = card[:8].strip()
                if key == "END":
                    return header
                if not key or key in {"COMMENT", "HISTORY"}:
                    continue
                if len(card) > 10 and card[8] == "=":
                    raw_value = card[10:].split("/", 1)[0]
                    header[key] = parse_fits_value(raw_value)
    return header


def load_reference_catalog(path: str | Path) -> Any:
    """Load a reference catalog with pandas or astropy.

    Supported formats include CSV, TSV, whitespace-separated text, ECSV,
    Parquet, and FITS tables.
    """
    path = Path(path)
    suffix = normalized_suffix(path)

    if suffix in FITS_EXTENSIONS:
        try:
            from astropy.table import Table
        except ImportError as exc:
            raise RuntimeError(
                "Reading FITS catalogs requires Astropy. Install the project dependencies "
                "with `python -m pip install -r requirements.txt`."
            ) from exc
        return Table.read(path)

    try:
        import pandas as pd
    except ImportError as exc:
        if suffix == ".parquet":
            raise RuntimeError(
                "Reading Parquet catalogs requires pandas. Install the project dependencies "
                "with `python -m pip install -r requirements.txt`."
            ) from exc
        return load_text_catalog_basic(path)

    if suffix == ".parquet":
        return pd.read_parquet(path)
    if suffix == ".tsv":
        return pd.read_csv(path, sep="\t")
    if suffix == ".ecsv":
        try:
            from astropy.table import Table
        except ImportError as exc:
            raise RuntimeError(
                "Reading ECSV catalogs requires Astropy. Install the project dependencies "
                "with `python -m pip install -r requirements.txt`."
            ) from exc
        return Table.read(path, format="ascii.ecsv")

    if suffix in {".txt", ".dat", ".cat"}:
        simple = load_text_catalog_basic(path)
        frame = pd.DataFrame(simple._rows, columns=simple.colnames)
        for column in frame.columns:
            try:
                frame[column] = pd.to_numeric(frame[column], errors="raise")
            except (TypeError, ValueError):
                pass
        return frame
    return pd.read_csv(path)


def load_text_catalog_basic(path: str | Path) -> SimpleTable:
    """Read a small CSV/TSV/whitespace catalog without pandas."""
    path = Path(path)
    suffix = normalized_suffix(path)
    colnames: list[str] | None = None
    rows: list[list[str]] = []
    delimiter = "," if suffix == ".csv" else "\t" if suffix == ".tsv" else None

    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                candidate = stripped.lstrip("#").strip()
                if candidate and colnames is None:
                    colnames = candidate.split(delimiter) if delimiter else candidate.split()
                continue
            parts = stripped.split(delimiter) if delimiter else stripped.split()
            if colnames is None:
                colnames = parts
                continue
            rows.append(parts)

    if colnames is None:
        colnames = []
    return SimpleTable([name.strip() for name in colnames], rows)


def table_columns(table: Any) -> list[str]:
    """Return column names for a pandas DataFrame or astropy Table."""
    if hasattr(table, "colnames"):
        return [str(c) for c in table.colnames]
    if hasattr(table, "columns"):
        columns = table.columns
        if isinstance(columns, dict):
            return list(columns.keys())
        return [str(c) for c in columns]
    return []


def table_length(table: Any) -> int | None:
    """Return table length when available."""
    try:
        return len(table)
    except TypeError:
        return None
