# Source provenance and preparation changes

The retained modules and baseline stage scripts come from the modular `CSST/00new 20260614` branch. The complete ver04 pipeline comes from `CSST/11/0611ver04/run_0611ver04_pipeline.py`. The early standalone solution comes from `CSST/11/solve_m31_dense_field.py`. Final selection comes from `CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`, with WCS application and fitting from `CSST/11/20260614/code/`.

The catalog is copied from the retained portfolio's `catalogs/final_submission_score_optimized_v04.csv`. Original file identities are recorded in [source-origins.json](source-origins.json); the catalog has its own checksum sidecar.

The modular stage code and early solver preserve their original numerical implementations. The ver04 program has repetitive explanatory comments removed and an English overview added; executable operations and numerical constants are retained. WCS docstrings, generated report text and comments are converted to English. The final exporter retains the historical selection, WCS application, field conversion and format checks, while replacing one machine-specific root path with explicit command-line inputs. Hardcoded historical score summaries are not emitted as new measured results.

The package initializer is a new minimal English initializer because the original initializer was an unavailable local placeholder; numerical modules were locally readable. The original research YAML is retained as a historical configuration, with its distinction from actual script defaults documented.

This preparation adds the standard-library catalog validator, numerical tests, synthetic fixture generator, catalog overview plot and English documentation. It does not replace the real processing programs with the fixture generator. Full source-path records and detailed translation/verification logs are kept privately outside the candidate.
