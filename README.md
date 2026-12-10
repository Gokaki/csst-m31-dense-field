# CSST crowded-field source detection and calibration

Detect overlapping stars, measure their brightness and calibrate image positions onto the sky in simulated CSST images of M31. The processing combines background and noise maps, an empirical point spread function (PSF), local joint photometry and residual-source detection. Bright-star wings and pixel-coordinate conventions affect the final selection.

## Inspect the published catalog

The [published catalog](final_submission_score_optimized_v04.csv) contains 557 entries: 310 in NUV and 247 in u. Positions are one-based image pixels and ICRS sky coordinates in degrees; `mag` is the calibrated magnitude in the recorded filter. Entries in different filters are counted separately. See [catalog fields and provenance](docs/published-catalog.md) to inspect or validate the saved result.

![Sky positions and calibrated magnitudes of the published catalog](assets/catalog-overview.png)

## Prepare the environment and run an example

Local checks use Python 3.14 and the versions in [requirements.txt](requirements.txt). From the repository root, create an environment and install those dependencies. On macOS or Linux:

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Generate a 512 × 512 image with 81 known Gaussian sources. Check the selected inputs and run size, then process them into a new directory:

```bash
python tests/make_fixture.py --output-dir runs/check-01/input
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04 --plan
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04
```

The plan checks FITS headers and reference tables and prints JSON. The processing run checks the loaded pixels before fitting, then writes its input selection and options to `run_plan.json`. Choose a new output directory for each run; existing directories are refused to keep earlier chip results out of the export.

On this fixture, the complete ver04 run produces 81 detections and 80 successful joint fits. The brightest source receives the historical saturation-like classification described in the [method notes](docs/methods.md). Use these counts to check the example, then inspect the outputs:

| File under the run directory | What to inspect |
| --- | --- |
| `summary_all_chips.json` | Completed chips, detection counts, calibration diagnostics and export counts |
| `chip18/chip18_0611_catalog.csv` | Positions, photometry methods, fit diagnostics and quality layers |
| `chip18/chip18_reference_diagnostics.csv` | Comparisons with the supplied reference stars |
| `chip18/chip18_psf.npy` and `chip18/chip18_*image.npy` | The PSF, fitted model and residual arrays |
| `chip18/*.png` | Candidate overlays, background/noise maps and fit comparisons |
| `submission/*.csv` | Exports of the quality layers defined by ver04 |

A successful run prints the summary path. If processing fails, keep the partial files for diagnosis, fix the reported cause and rerun with a new output directory.

For a first visual check, open `chip18/chip18_overlay_candidates_refs.png` to compare detections with reference positions, then `chip18/chip18_mag_residual_vs_refmag.png` and `chip18/chip18_position_residual_vs_snr.png` for calibration diagnostics. Position residuals are in milliarcseconds and magnitude differences are in mag. These comparisons use the supplied calibration references. The generated Gaussian scene exercises the program; crowded-field recovery is evaluated with the artificial-star procedure in the method notes.

![Magnitude residuals from the generated 81-source example](assets/synthetic-photometry.png)

## Choose the work to run

Start with one image from your input directory:

```bash
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --plan
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --skip-plots
```

| Option | Effect |
| --- | --- |
| `--image NAME.fits` | Select an exact filename in the input directory. Repeat the option to select several images. |
| `--max-images N` | Process the first N selected filenames in sorted order. Each selected image still uses the full-image method. |
| `--plan` | Check headers and reference tables, print the selected files and array sizes, then exit before creating outputs. |
| `--skip-plots` | Skip PNG diagnostics while keeping the measurements, NPY arrays, residual calculations and summaries. |
| `--max-detections N` | Limit initial candidates per image. Residual recovery can add sources afterwards, so the final catalog may contain more than N rows. |

For example, add `--image synthetic_18_L0_V01.fits` to select the generated chip-18 image. Ver04 takes its chip identifier from the filename; use `--image` for chip selection. Omit `--skip-plots` when you want the diagnostic PNGs listed above.

The plan estimates the bytes occupied by float32 values in one image array and in the six saved full-image arrays. Fitting, temporary arrays, trees, tables and the PSF use additional memory or disk space. Selecting fewer images reduces total work; a full-size selected image still needs its working arrays. Changing the initial candidate limit also changes which sources enter measurement.

## Supply your own inputs

Ver04 reads `*.fits` directly inside `--data-dir`, using image extension 1 and an adjacent `<image-stem>_top1000.cat`. The reference table supplies pixel positions, sky coordinates and magnitudes. See [data inputs](docs/data-inputs.md) for the filename, header and coordinate conventions, and the standalone input-check command.

Challenge FITS images, supplied reference catalogs and fitted challenge WCS settings must be provided separately. The synthetic example supplies its own generated image and references. Calibration and source quality on another field should be evaluated using suitable reference stars and artificial-star tests.

## Processing entry points

| Entry | Use |
| --- | --- |
| [ver04 pipeline](scripts/run_0611ver04_pipeline.py) | Complete background, empirical PSF, peak detection, bright-wing handling, joint photometry, residual detection, calibration and quality-layer path |
| [selector and exporter](scripts/build_score_optimized_submission.py) | Apply the historical quality cuts and export compatible measurements with caller-supplied WCS calibration |
| [WCS comparison](scripts/wcs_local_correction_v02.py) and [application](scripts/apply_wcs_v02_to_recommended_catalogs.py) | Compare polynomial sky models and local residual corrections, then apply a selected model |
| [modular detection](scripts/run_baseline_detection.py), [PSF](scripts/run_psf_baseline.py) and [WCS](scripts/run_wcs_validation.py) | Run the earlier stages separately to examine one method |
| [early standalone solver](scripts/solve_m31_dense_field.py) | Run the earlier aperture/bright-wing approach |

The modular scripts run individual stages; ver04 runs the complete processing path. Check the [method notes](docs/methods.md) and input requirements when moving between them. `configs/original_research_defaults.yaml` belongs to the earlier modular branch; ver04 uses its own constants and command-line options.

The later selection/export path requires a compatible diagnostic table and calibration for its input field. Its historical cuts are:

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10.0
```

Alternatively, `--calibrated-input` accepts a diagnostic CSV already containing `ra_v02` and `dec_v02` and reapplies selection and schema conversion.

## Check the methods

Run the synthetic numerical tests:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_pipeline.py \
  -k background -k empirical -k held_out -k polynomial -k joint_fit -k selection -v
```

These checks cover background estimation, detection, empirical PSF normalization and calibration, held-out WCS positions, local residual correction, joint fitting and selection boundaries. [Verification](docs/verification.md) records the tested inputs and results. The unfiltered suite also checks the historical catalog identity when that artifact is available locally.

## Contributions and reuse

I planned the analysis workflow to turn the crowded-field images into a catalog of stellar positions and magnitudes. I divided the work with teammates, compared evaluation methods and submission options, and checked the catalogs before preparing the final submission and notes. AI helped me write and check code and organise the documentation. Team members contributed to the processing modules and diagnostics. [Contributions](docs/contributions.md) and [source provenance](docs/source-provenance.md) describe this work; [reuse](docs/reuse.md) covers contributor permissions and data scope.
