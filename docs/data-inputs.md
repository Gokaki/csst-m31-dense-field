# Data inputs

Use the generated fixture for a first run, or supply images and reference catalogs that you are authorized to process. Challenge images, fitted calibration settings and original intermediate arrays are supplied separately from the processing source.

## Ver04 and the standalone solver

Place each image and its reference catalog together in an authorized input directory:

```text
input/
  example_18_L0_V01.fits
  example_18_L0_V01_top1000.cat
```

The image is read from FITS extension 1. Its header supplies `FILTER`. The filename must retain the chip as the third token from the end when split on underscores. Reference text starts with a `#` line containing whitespace-separated column names. Required columns for the complete ver04 path include `xImage`, `yImage`, `ra_orig`, `dec_orig` and `mag`. The challenge reference format can contain additional columns.

Place the image files directly in the input directory, with the `.fits` suffix. For ver04, select one image per chip in each run: filenames mapping to the same `chip<name>` output directory are rejected. Use separate runs for additional exposures of the same chip.

`xImage/yImage` are one-based. NumPy image indices and the modular detector's `x/y` are zero-based. The final WCS v02 application subtracts one before evaluating its model. Sky coordinates are in degrees and local residual calculations use milliarcseconds.

## Check the inputs before fitting

```bash
python scripts/check_inputs.py --data-dir /path/to/inputs
python scripts/check_inputs.py --data-dir /path/to/inputs --image example_18_L0_V01.fits --scan-pixels --json
```

The default check reads FITS extension 1 metadata and the reference rows. It reports missing files, unsuitable image dimensions, truncated uncompressed image data, missing columns and invalid reference values, with the affected file and a suggested action. It checks the selected files; other images in the directory can be handled in a later run.

Use `--scan-pixels` to read the selected pixels in blocks and count NaN or Inf values, including values that overflow when converted to ver04's float32 representation. Normal processing performs the same value check on its loaded image before fitting. Prepare a calibrated input copy with documented bad-pixel treatment when this check fails.

The standalone checker returns exit status 2 for errors. Warnings identify conditions to review, such as sparse references, missing filter metadata or reference positions outside the image. The existing PSF fallback, reference selection and calibration thresholds still apply during processing. Evaluate the fit diagnostics against your reference data after the run.

Use the pipeline's `--plan` to inspect the selected images, header shapes and array sizes. Run into a new output directory after resolving any errors. If computation fails partway through, retain the partial directory for diagnosis and choose a new destination for the next run.

## Modular stages

`run_baseline_detection.py`, `run_psf_baseline.py` and `run_wcs_validation.py` accept separate `--image-dir` and `--catalog-dir` arguments. Reference filenames must match `*_<chip>_*_top1000.cat`. The FITS loader selects the first image-like HDU by default. WCS validation also needs usable image-header WCS keywords.

The PSF stage consumes the detection CSVs from the detection stage. Pass `--detection-dir` explicitly when choosing a new output location. Give each stage explicit output paths for a new run.

## Final selection and WCS v02

The raw final-selection path expects `chip*/chip*_0611_catalog.csv`, the ver04 outputs containing `source_id`, `chip`, `filter`, `xImage`, `yImage`, `mag`, `reliability_layer`, `psf_corr` and `nearest_neighbor_px`. It also requires reference catalogs and the saved per-chip `wcs_v02_best_by_chip.json`.

Each WCS configuration entry is keyed by chip as a string and contains `quality_mode`, `degree`, `model`, `knn_k`, `knn_power`, `rms_mas` and `p95_mas`. These describe the selected model and its validation metrics. Keep the configuration with its corresponding evaluation.

To perform that search on supplied references, use `scripts/wcs_local_correction_v02.py --catalog-dir ... --chips 12,13,17,18 --out-dir ... --fig-dir ... --report ...`. It writes the model grid, chosen configuration and validation residuals. Interleaved K-fold validation is implemented in that script; spatial generalization requires an additional spatially separated evaluation.

A calibrated diagnostic CSV may instead enter via `--calibrated-input`. Supply measured positions already calibrated into `ra_v02/dec_v02`.

Use the per-chip WCS configuration from your corresponding model-selection run. The historical evaluation used degree 6 and local corrections for all four chips, with chip-specific quality masks and neighbor settings. Its diagnostic `knn_radius` fields used the Python JSON `NaN` spelling; Python's `json` reader accepts it, and the application leaves that field unused. Model-selection metrics describe validation against the supplied reference catalogs.

## Historical configuration file

`configs/original_research_defaults.yaml` records the earlier modular branch's background box size, PSF size and proposed quality limits. The scripts use their own command-line defaults. Change the relevant CLI options when running them; editing this historical YAML alone leaves their behavior unchanged. Actual run arguments and ver04 constants are described in the method notes.

