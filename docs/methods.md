# Processing methods and actual defaults

## Ver04 path

Ver04 estimates clipped background and RMS values on 128-pixel boxes, interpolates the grids, and forms a noise-normalized image. It combines peaks from the background-subtracted and normalized images, using Gaussian smoothing with sigma 1 pixel, a 3-pixel local-maximum window and an 8-pixel edge margin. The chip detection thresholds are 12, 11, 12 and 10 for chips 12, 13, 17 and 18.

The 31 x 31 empirical PSF is the median of normalized, isolated reference-star stamps. If fewer than five acceptable stamps remain, it uses a Gaussian fallback with sigma 1.6 pixels and records that fallback. NUV aperture radius is 1.5 pixels; other filters use 2.5. Ordinary sky annuli span 5 to 8 pixels. Bright-wing photometry uses radii 2.5 to 8, with sky radii 10 to 14.

Candidate positions are refined in brightness-ordered groups using residual images after subtracting selected brighter sources. Local joint photometry represents neighboring sources with shifted PSF templates and a constant background. It weights pixels by the RMS map, solves linear least squares and clips negative source coefficients to zero. The H0 diagnostic sets the fitted target coefficient to zero while keeping the other coefficients fixed. Interpret its delta-chi-square as a conditional fit diagnostic; detection significance requires separate calibration.

Residual-pass thresholds are 7, 6.5, 7 and 5.5 by chip; proposed new peaks must be at least 2 pixels from existing candidates. They are measured again on the original image and can receive joint photometry. Heuristic reliability layers use flux/error, PSF correlation, neighbor separation, bright-star distance and edges. `p_real_proxy` records an empirical quality score.

The main ver04 WCS model uses a degree-5 polynomial in a local sky-offset frame, with a seeded 70/30 reference split for a diagnostic, then refits on all references. Photometric zero points use sigma-clipped reference comparisons, with separate bright-wing calibration when enough matched stars are available. Reference reuse in calibration and diagnostics must be considered when interpreting error estimates.

## Final WCS v02 and selection

The later WCS v02 code maps zero-based pixels to small-field local RA*cos(dec)/Dec offsets in milliarcseconds. It compares global polynomials and inverse-distance-weighted nearest-neighbor corrections to training residuals. Deterministic interleaved folds provide the implemented validation. The saved configuration supplies the degree, quality mask and local correction settings used when refitting on all accepted references. The `clean` reference mask contains the original 9216 x 9232 image-bound assumptions.

The final export keeps `precision_core/bright_wing_good`, magnitude <= 20, PSF correlation >= 0.8 and nearest-neighbor distance >= 10 pixels. It applies WCS v02 and emits the submission fields, adding `_score_opt` to the internal source identifier. Tight selection traded recall for the quantities used in the project's evaluation. Internal scoring helpers in `src/csst_m31/scoring.py` implement a surrogate for method comparison.

## Modular baseline

The modular background stage uses Photutils Background2D, sigma clipping at 3, a median estimator and a 3-box filter. The command-line default box size is 256; the small-image verification passes 64 explicitly. DAOStarFinder uses FWHM 3 pixels and threshold 8 on the normalized image. Its output-column mapping supports both retained and newer centroid spellings.

The modular PSF stage selects bright isolated reference stars, subtracts stamp-border backgrounds, recenters and median-stacks unit-normalized stamps. It performs fixed-template flux estimates at supplied positions, followed by a clipped median zero point. Ver04 adds local joint fitting of neighboring sources. The WCS stage evaluates the header and fits TAN/SIP with iterative residual clipping; its reported fit residuals use the fit references.

## Observed limits and next checks

The ver04 saturation-like rule uses both 63000 ADU and 99.5% of the image maximum. On the small unsaturated fixture it labels the brightest source saturation-like. Calibrate that threshold against the detector before scientific reuse. Some fixture sources also give large joint chi-square per pixel; evaluate the measurement uncertainties with artificial stars that represent the intended scene and PSF.

The complete synthetic run exercised background, PSF, joint fitting and export, with no new residual-pass sources accepted under its default initial-candidate limit. Evaluate recovery in dense blends, saturation and faint sources with artificial-star tests. Record injection locations, matching radius, spatial hold-out regions and source-selection policy, then measure completeness, false positives and magnitude/position errors by brightness and crowding.

## Library references

The modular baseline uses [DAOStarFinder](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.detection.DAOStarFinder.html), [Background2D](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.background.Background2D.html) and [Astropy WCS fitting](https://docs.astropy.org/en/stable/api/astropy.wcs.utils.fit_wcs_from_points.html). Its detector maps both the older and current centroid column names to the output table's `x/y` fields.

## Follow the actual modules

Ver04 and the modular baseline have separate inputs and defaults. The later WCS/export utilities use compatible measurement tables and caller-supplied calibration settings.

```mermaid
flowchart TD
  I[Local FITS and matching local reference table] --> V[run_0611ver04_pipeline.run_one_chip]
  V --> B[Background and RMS maps]
  V --> P[Reference-derived empirical PSF and WCS]
  B --> D[Raw and normalized candidate lists]
  P --> M[Candidate measurements]
  D --> M
  M --> J[Joint PSF photometry and residual recovery]
  J --> Z[Reference matching and zero points]
  Z --> O[Per-chip tables, arrays and diagnostic plots]
  O --> W[Optional WCS v02 comparison and refit]
  W --> E[Selection and reader-generated export]
```

| Source entry point | Inputs and behavior | Outputs or next reader action |
| --- | --- | --- |
| [make_fixture.py](../tests/make_fixture.py) | Generates a small Gaussian-star scene and corresponding reference inputs | Use these local files with the README's ver04 command |
| [run_0611ver04_pipeline.py](../scripts/run_0611ver04_pipeline.py), `run_one_chip` | Reads a FITS image and its adjacent `_top1000.cat`; calls `fit_wcs_with_validation`, `build_empirical_psf`, `estimate_background_rms_map`, both candidate detectors and `merge_candidate_lists` | Per-chip PSF/background/RMS/normalized arrays and previews, followed by measurements |
| Same script, `measure_candidates`, `apply_joint_photometry`, `residual_pass_recovery` | Measures original-image candidates, fits neighboring PSF templates and checks a residual detection pass | Position/flux diagnostics, fit quality and residual-source flags; the method limits above apply |
| Same script, `match_reference`, `sigma_clipped_zero_point`, `write_catalog` | Matches local reference stars, estimates the photometric zero point and converts coordinates | Per-chip catalogs and diagnostic comparisons |
| [wcs_local_correction_v02.py](../scripts/wcs_local_correction_v02.py) | Compares polynomial sky models and local corrections using a supplied diagnostic reference table | Validation comparisons and fitted model settings for those local references |
| [apply_wcs_v02_to_recommended_catalogs.py](../scripts/apply_wcs_v02_to_recommended_catalogs.py) | Applies a caller-supplied compatible WCS configuration and selection to local tables | Coordinate exports using the supplied model |
| [background.py](../src/csst_m31/background.py), [detection.py](../src/csst_m31/detection.py), [psf.py](../src/csst_m31/psf.py), [wcsfit.py](../src/csst_m31/wcsfit.py) | Modular baseline functions for background, DAO detection, empirical PSF measurement and astrometric fitting | Separate entry points for investigating individual methods |
| [io.py](../src/csst_m31/io.py), [visualization.py](../src/csst_m31/visualization.py), [scoring.py](../src/csst_m31/scoring.py) | Local input/schema handling, diagnostic plots and internal surrogate scoring | Tables, plots and internal comparison scores |

Inspect the maps, normalized images, PSF arrays and reference diagnostics between stages. Keep the reference selection and validation split with each comparison: both affect the interpretation of WCS and photometric residuals.
