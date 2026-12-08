"""Validate a submission CSV using the Python standard library."""
from pathlib import Path
import argparse
import collections
import csv
import hashlib
import json
import math

COLUMNS = ["source_id", "chip", "filter", "xImage", "yImage", "ra", "dec", "mag"]

def validate_catalog(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"Expected columns {COLUMNS}; got {reader.fieldnames}")
        rows = list(reader)
    ids = [row["source_id"] for row in rows]
    if any(not sid for sid in ids) or len(set(ids)) != len(ids):
        raise ValueError("Source IDs must be nonempty and unique.")
    for row in rows:
        values = {col: float(row[col]) for col in COLUMNS if col not in {"source_id", "filter"}}
        if not all(math.isfinite(value) for value in values.values()):
            raise ValueError("Non-finite numeric value.")
        if not 0 <= values["ra"] < 360 or not -90 <= values["dec"] <= 90:
            raise ValueError("Sky coordinate outside its allowed range.")
        if not values["chip"].is_integer() or not row["filter"]:
            raise ValueError("Invalid chip or empty filter.")
        if values["xImage"] < 1 or values["yImage"] < 1:
            raise ValueError("Image coordinates must follow the one-based catalog convention.")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    checksum_path = path.with_suffix(".sha256")
    checksum_matches = None
    if checksum_path.exists():
        checksum_matches = digest == checksum_path.read_text().split()[0]
        if not checksum_matches:
            raise ValueError("Catalog bytes differ from the retained checksum.")
    return {"entries":len(rows), "unique_source_ids":len(set(ids)), "counts_by_chip":dict(collections.Counter(row["chip"] for row in rows)), "counts_by_filter":dict(collections.Counter(row["filter"] for row in rows)), "sha256":digest, "checksum_matches":checksum_matches, "counting_unit":"catalog entries; cross-filter records have not been deduplicated into unique stars"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog",type=Path)
    parser.add_argument("--expected-rows",type=int)
    args = parser.parse_args()
    summary = validate_catalog(args.catalog)
    if args.expected_rows is not None and summary["entries"] != args.expected_rows:
        parser.error(f"Expected {args.expected_rows} rows; found {summary['entries']}.")
    print(json.dumps(summary,indent=2))

if __name__ == "__main__":
    main()
