# CSST M31 Dense-Field Source Detection and Calibration

This repository contains a compact pipeline and final catalog product for the **CSST Dense Field Challenge: Exploring M31**.

The task is to detect point sources in extremely crowded simulated CSST images of M31, reject unreliable detections, calibrate source positions onto the sky, calibrate fluxes into magnitudes, and export a source catalog with image positions, celestial coordinates, and magnitudes.

## Project Goal

M31 is a highly crowded stellar field. Simple thresholding or aperture photometry is not reliable because many stars overlap, bright sources can contaminate nearby faint sources, and saturated or flat-topped bright stars can bias centroiding and photometry.

This project focuses on a conservative, score-optimized catalog strategy: instead of maximizing the number of detections, it prioritizes high-confidence sources with better photometric and astrometric reliability.

## Final Catalog

The final exported catalog is:

```text
catalogs/final_submission_score_optimized_v04.csv
```

It contains 557 high-confidence detected sources.

Columns:

| Column | Meaning |
|---|---|
| `source_id` | Internal source identifier |
| `chip` | CSST chip ID |
| `filter` | Filter name |
| `xImage` | Image x coordinate in pixels |
| `yImage` | Image y coordinate in pixels |
| `ra` | ICRS right ascension in degrees |
| `dec` | ICRS declination in degrees |
| `mag` | Calibrated magnitude |

## Method Overview

The full workflow used during development included:

1. Reading the four CSST simulated FITS images and the provided top-1000 reference catalogs.
2. Estimating image background and noise maps.
3. Building empirical PSF models from clean, bright, unsaturated reference stars.
4. Detecting point-source candidates with PSF-aware image filtering and local peak selection.
5. Handling bright or near-saturated stars using a bright-wing strategy instead of trusting flat-topped cores.
6. Assigning reliability layers based on source quality, PSF correlation, signal-to-noise ratio, crowding, and proximity to bright stars.
7. Fitting a custom WCS correction model using the reference stars and applying it to detected sources.
8. Selecting a final score-optimized subset of high-confidence sources.

## Score-Optimized Selection

The final catalog uses a deliberately conservative quality gate:

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10
```

This strategy sacrifices recall in order to improve purity, photometric stability, and astrometric stability.

## Artificial-Star Validation

Artificial-star injection tests were used during development to estimate how different catalog-selection strategies trade recall against photometric and astrometric accuracy.

For the final score-optimized strategy, the proxy validation result was approximately:

| Metric | Proxy value |
|---|---:|
| Artificial-star recall | 2.75% |
| Magnitude RMS | 0.049 mag |
| Position RMS | 6.05 mas |

The low recall is intentional. This version is designed as a high-reliability submission catalog rather than a deep-recall catalog.

## Code

The main export script is:

```text
code/build_score_optimized_submission.py
```

It reads the previously generated candidate catalog, applies the score-optimized quality gate, recomputes sky coordinates with the WCS correction model, and writes the final catalog.

## Notes

This repository is a cleaned portfolio version of the project. Large FITS images, intermediate diagnostic products, and private/team submission metadata are not included.

The project demonstrates practical astronomical image-processing skills, including crowded-field source detection, PSF-aware quality control, WCS calibration, photometric calibration, artificial-star testing, and score-aware catalog selection.
