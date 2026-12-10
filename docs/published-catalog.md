# Published catalog

Open [final_submission_score_optimized_v04.csv](../final_submission_score_optimized_v04.csv) for the saved project result. It contains 557 entries with distinct source IDs: 310 NUV and 247 u records. A star observed in different filters can have separate entries.

| Column | Meaning |
| --- | --- |
| `source_id` | Identifier assigned by the export |
| `chip` | Detector chip identifier |
| `filter` | NUV or u |
| `xImage`, `yImage` | One-based image-pixel coordinates |
| `ra`, `dec` | ICRS right ascension and declination in degrees |
| `mag` | Calibrated magnitude in the stated filter |

The file is the original published final selection. Its SHA256 is `859f8b5b0a5c9b0f964d1565cd05879b6c64239d80e0980408d5dffc212ec5b3`, matching the historical catalog identity in [source-origins.json](source-origins.json). That record uses the earlier local path `catalogs/final_submission_score_optimized_v04.csv`; the public file is at the repository root.

The final selection keeps the quality layers and magnitude, PSF-correlation and neighbor-distance cuts documented in [methods](methods.md). Its celestial coordinates use the later WCS v02 calibration. The synthetic ver04 example produces a separate measurement table and diagnostic exports.

From the repository root, check the saved table and reproduce the overview:

```bash
python scripts/validate_catalog.py final_submission_score_optimized_v04.csv --expected-rows 557
python scripts/plot_retained_catalog.py --output runs/catalog-overview.png
```

The overview shows sky positions by filter and the magnitude distribution. Right ascension increases to the left. Choose a new output path when generating another figure.
