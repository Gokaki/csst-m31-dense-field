# CSST crowded-field source detection and calibration

This project studies how to detect overlapping stars, measure their brightness and calibrate their image positions onto the sky in crowded, simulated CSST images of M31. Bright-star wings, pixel-coordinate conventions and the balance between recall and measurement accuracy shaped the processing and selection choices.

This public source edition contains processing methods and a synthetic fixture. The original challenge catalog, its checksum, its overview image and its fitted WCS configuration are not supplied. This source edition does not change the existing public catalog repository.

## Follow the synthetic workflow

This repository is for a reader comparing crowded-field detection and calibration methods, or adapting the processing source to independently authorized inputs. A detected peak is only a candidate: overlapping profiles, bright-star structure and coordinate errors can change whether its measurement is usable.

| Step | Input and action | Output to inspect |
| --- | --- | --- |
| Understand the stages | Read the [method notes](docs/methods.md) and the source entry points below | Background/RMS treatment, empirical PSF, joint fitting, residual passes and quality layers |
| Generate a known input | Run `tests/make_fixture.py` in a fresh run directory | A generated image and reference material with known positions, brightnesses and WCS |
| Exercise the processing | Run the ver04 entry point on that fixture | Candidate measurements, fit diagnostics, residual-stage results and exports |
| Check individual methods | Run the selected synthetic tests below | Checks of detection, photometry, WCS, residual correction, joint fitting and selection boundaries |
| Try independently authorized images | Supply your own permitted detector images, reference data and calibration configuration | A new result whose calibration and quality must be evaluated against those inputs |

```mermaid
flowchart LR
  F[Generated image and known reference] --> B[Background and RMS]
  B --> D[Candidate detection]
  D --> P[Empirical PSF and joint photometry]
  P --> R[Residual-source checks]
  R --> C[Calibration and quality selection]
  C --> O[New diagnostic tables and exports]
  F --> Q[Compare with known positions and brightnesses]
  O --> Q
```

The diagram describes the synthetic example. It does not expose the original challenge catalog or substitute a synthetic result for the historical science evaluation.

## Generate and process the fixture

The local verification used Python 3.14 with the versions in [requirements.txt](requirements.txt). Use a separate environment with those dependencies available and choose a new output directory for each run:

```bash
python tests/make_fixture.py --output-dir runs/check-01/input
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04
```

The generated image is 512 by 512 pixels and contains 81 injected Gaussian sources. The previously checked complete ver04 run recovered 81 detections and completed its photometry, residual and export stages. This exercises the implementation; it does not measure performance on crowded challenge images.

The following selection runs the synthetic method tests without requesting the separately retained catalog identity check:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_pipeline.py \
  -k background -k empirical -k held_out -k polynomial -k joint_fit -k selection -v
```

These selected tests call the actual background, detection, empirical PSF, WCS, local residual, joint-fit and selection functions. The historical full suite also included a catalog-identity check that depends on an artifact excluded from this edition; an unfiltered invocation is not the public source-only test command. The commands above are documented from the existing fixture and test source; the publication edit did not rerun the scientific pipeline.

## Source entry points

| Entry | What it does |
| --- | --- |
| [ver04 pipeline](scripts/run_0611ver04_pipeline.py) | Background/RMS maps, empirical PSF, peak detection, bright-wing handling, local joint PSF photometry, residual passes, calibration and quality layers |
| [selector and exporter](scripts/build_score_optimized_submission.py) | Historical quality cuts, configurable WCS application and output-schema checks |
| [WCS comparison](scripts/wcs_local_correction_v02.py) and [application](scripts/apply_wcs_v02_to_recommended_catalogs.py) | Polynomial sky models, nearest-neighbor residual correction, reference cross-validation and coordinate export |
| [modular detection](scripts/run_baseline_detection.py), [PSF](scripts/run_psf_baseline.py) and [WCS](scripts/run_wcs_validation.py) | Earlier independently runnable stages using the retained `src/csst_m31/` modules |
| [early standalone solver](scripts/solve_m31_dense_field.py) | Earlier aperture/bright-wing solution and reliability-layer export |

The modular baseline and early solver are separate development branches. Their outputs are not interchangeable with those of the complete ver04 route. The exporter requires compatible candidate diagnostics and calibration inputs; no fitted challenge configuration is included in this public edition.

For independently authorized science inputs, provide the image and reference layout described by the processing source, and run ver04 into a new directory:

```bash
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/authorized-inputs --output-dir runs/science-01/ver04
```

A subsequent export requires calibration appropriate to those inputs. The historical selection conditions remain explicit in the source:

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10.0
```

The retained `--calibrated-input` exporter route can instead accept a compatible diagnostic table with `ra_v02` and `dec_v02`; that route reapplies selection and schema conversion without fitting WCS. An exported file is a new result from the reader's inputs, not the original challenge submission.

## Decisions that make comparisons traceable

The code separates background estimation, empirical PSF measurement, coordinate calibration and final quality selection. A reviewer can therefore ask whether a change affected source finding, brightness, coordinate residuals or only the selected subset. Explicit input paths and fresh run directories preserve which configuration produced a comparison. The visible quality cuts make the submission trade-offs inspectable without hiding them behind a single score.

The owner coordinated the overall approach and task allocation, compared evaluation and submission strategies, and organised the original final catalog and documentation. Implementation involved teammates and AI; this does not assign sole authorship of the pipeline to the owner. [Contributions](docs/contributions.md) and [source provenance](docs/source-provenance.md) describe those roles and the preparation changes.

The scientific libraries retain their own authorship and licence terms. Full challenge-image reprocessing and a fresh crowded-field artificial-star evaluation were not part of the source-package checks. No official score or ranking is claimed. The original challenge image data and the fitted catalog artifacts are outside this source package.
