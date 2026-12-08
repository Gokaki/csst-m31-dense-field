# Local verification

Local verification date: 2026-12-07. Runtime: Python 3.14; exact direct dependency versions are recorded in `requirements.txt`.

The numerical suite passed all tests. It exercises background estimation, DAO centroids against injected positions, empirical PSF normalization and zero point, WCS fitting on held-out positions, polynomial/local residual calculations, ver04 peak detection and a joint fit of overlapping PSF templates, final selection boundaries, and the retained catalog checksum/schema.

The separate 512 x 512 fixture has 81 known Gaussian sources. Actual command-line runs completed for modular detection, PSF photometry, WCS validation, the complete ver04 pipeline, and the earlier standalone solver. The modular detector found 81 sources; after the reference-minus-one coordinate adjustment its reference match RMS was about 0.00652 pixels. The PSF baseline used 21 stamps and its reference calibration RMS was about 0.00633 mag on this constructed field. These describe this test scene only.

The full ver04 run produced 81 detections, 80 successful joint fits and one saturation-like classification; no new residual-pass sources were accepted. That classification exposes the historical maximum-relative threshold described in the method notes.

The final exporter was run both from a newly generated candidate table with synthetic reference/WCS inputs and from the retained scientific diagnostic table's already calibrated coordinates. Re-exporting the retained diagnostic produced 557 records with matching source IDs and filters, and exact numeric equality in every submission column when parsed with the verified pandas version. The retained CSV was kept byte-for-byte unchanged. This check reapplies the final selection/export; it does not recompute its scientific WCS or raw-image photometry.

The retained final file has 557 rows and unique source IDs, finite numeric fields, and 310 NUV plus 247 u records. Its SHA256 sidecar verifies byte identity. A new cross-filter astronomical association would be needed to count unique stars.

Complete challenge-image processing, fresh artificial-star completeness/contamination estimates and hidden-truth evaluation were not run in this preparation. Historical estimates and helper surrogate scores are not an official score or ranking. Private verification records keep source hashes, conversion details, commands, output summaries and source/candidate comparisons separately from the candidate.
