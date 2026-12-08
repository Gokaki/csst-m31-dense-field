# Data inputs

Challenge images, reference catalogs, original artificial-star products and intermediate scientific arrays are supplied locally. They are not copied into this candidate.

## Ver04 and the standalone solver

Place each image and its reference catalog together in an authorized input directory:

```text
input/
  example_18_L0_V01.fits
  example_18_L0_V01_top1000.cat
```

The image is read from FITS extension 1. Its header supplies `FILTER`. The filename must retain the chip as the third token from the end when split on underscores. Reference text starts with a `#` line containing whitespace-separated column names. Required columns for the complete ver04 path include `xImage`, `yImage`, `ra_orig`, `dec_orig` and `mag`. The challenge reference format can contain additional columns.

`xImage/yImage` are one-based. NumPy image indices and the modular detector's `x/y` are zero-based. The final WCS v02 application subtracts one before evaluating its model. Sky coordinates are in degrees and local residual calculations use milliarcseconds.

## Modular stages

`run_baseline_detection.py`, `run_psf_baseline.py` and `run_wcs_validation.py` accept separate `--image-dir` and `--catalog-dir` arguments. Reference filenames must match `*_<chip>_*_top1000.cat`. The FITS loader selects the first image-like HDU by default. WCS validation also needs usable image-header WCS keywords.

The PSF stage consumes the detection CSVs from the detection stage. Pass `--detection-dir` explicitly when choosing a new output location. Supply all output paths explicitly to retain previous runs.

## Final selection and WCS v02

The raw final-selection path expects `chip*/chip*_0611_catalog.csv`, the ver04 outputs containing `source_id`, `chip`, `filter`, `xImage`, `yImage`, `mag`, `reliability_layer`, `psf_corr` and `nearest_neighbor_px`. It also requires reference catalogs and the saved per-chip `wcs_v02_best_by_chip.json`.

Each WCS configuration entry is keyed by chip as a string and contains `quality_mode`, `degree`, `model`, `knn_k`, `knn_power`, `rms_mas` and `p95_mas`. These describe the historically selected model and its validation proxies. Keep the configuration from the corresponding evaluation; a new model search is a new experiment.

To perform that search on supplied references, use `scripts/wcs_local_correction_v02.py --catalog-dir ... --chips 12,13,17,18 --out-dir ... --fig-dir ... --report ...`. It writes the model grid, chosen configuration and validation residuals. Interleaved K-fold validation is implemented in that script; spatial generalization requires an additional spatially separated evaluation.

A retained calibrated diagnostic CSV may instead enter via `--calibrated-input`. That path requires `ra_v02/dec_v02`; it does not substitute reference positions for detections.

## Historical configuration file

`configs/original_research_defaults.yaml` is retained from the modular branch. Its background box size, PSF size and proposed quality limits record that branch's planning. The scripts shown here use their own command-line defaults; they do not load this YAML automatically. Actual run arguments and ver04 constants are described in the method notes.

Supply the per-chip WCS configuration produced by your corresponding local model-selection run. The historical evaluation used degree 6 and local corrections for all four chips, with chip-specific quality masks and neighbor settings. Its diagnostic `knn_radius` fields used the Python JSON `NaN` spelling; Python's `json` reader accepts it, and the application does not use that field. The historical configuration is not bundled with this source package. Model-selection metrics describe validation against the supplied reference catalogs.
