# Local verification

Local verification date: 2026-12-07. Runtime: Python 3.14; exact direct dependency versions are recorded in `requirements.txt`.

The numerical suite passed checks of background estimation, DAO centroids against injected positions, empirical PSF normalization and zero point, WCS fitting on held-out positions, polynomial/local residual calculations, ver04 detection and a joint fit of overlapping PSF templates, and final selection boundaries. A separate local check verified the historical catalog's checksum and schema.

The 512 × 512 fixture has 81 known Gaussian sources. Command-line runs completed for modular detection, PSF photometry, WCS validation, the complete ver04 pipeline and the earlier standalone solver. The modular detector found 81 sources; after the reference-minus-one coordinate adjustment, its reference match RMS was about 0.00652 pixels. The PSF baseline used 21 stamps and its reference calibration RMS was about 0.00633 mag on this constructed field.

The full ver04 run produced 81 detections, 80 successful joint fits and one saturation-like classification; no new residual-pass sources were accepted. That classification exposes the historical maximum-relative threshold described in the method notes.

Local exporter checks used both a newly generated candidate table with synthetic reference/WCS inputs and a historical diagnostic table with already calibrated coordinates. Reapplying selection to the historical table produced 557 records with matching source IDs and filters, and exact numeric equality in every submission column under the recorded pandas version. Its WCS and photometry came from the saved diagnostic table. The historical CSV remained byte-for-byte unchanged.

The published catalog has 557 rows with unique source IDs and finite numeric fields: 310 NUV and 247 u entries. Its checksum and field definitions are in [published catalog](published-catalog.md). To count individual stars across filters, match their sky positions.

For scientific evaluation on a new crowded field, run artificial-star completeness and contamination checks and compare against independent positions and magnitudes. The checks above used the generated scene and saved tables.

## Usage checks, 2026-12-08

The same 512 × 512 fixture was processed before and after the input and run-option changes. All 25 original output files, including numerical arrays, tables, summaries and PNGs, were byte-identical. A run with `--skip-plots` omitted its 10 PNGs and retained identical numerical files. The pipeline still returned 81 detections and 80 successful joint fits.

Command-line checks verified that missing or empty input directories, invalid selections and non-positive limits fail before creating outputs. An existing output directory remained unchanged. Planning selected one valid image without reading a second malformed input or creating the planned output directory. The plan reported 1,048,576 bytes per float32 image array and 6,291,456 bytes of elements across the six saved full-image arrays.

The input checker was exercised with constructed FITS and reference files, including missing HDUs, incomplete image data, malformed reference rows and non-finite pixel values. The resource-option tests cover literal file selection, positive limits and array-size calculations. Run the usage tests with:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_usage_cli.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_input_checks.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_run_options.py -v
```

The image-count option changes the number of complete images processed. The initial detection limit has a different effect: on the fixture, setting it to 5 allowed the residual stage to add 76 sources, returning 81 rows in total.

## Example and figure checks, 2026-12-10

A fresh Python 3.14 environment installed the dependencies in `requirements.txt` and passed `pip check`. The README example again produced 81 detections and 80 successful joint fits. The usage, input, resource and selected numerical tests passed.

The updated scatter plots add ticks and units while retaining the original percentile limits and sampling. All 15 non-PNG outputs from the example were byte-identical before and after the plotting change. The published catalog retained its checksum and 557 rows. Its overview uses shared magnitude bins for NUV and u.
