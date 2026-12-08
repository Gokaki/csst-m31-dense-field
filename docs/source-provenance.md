# Source provenance and preparation changes

The retained modules and baseline stage scripts come from the modular `CSST/00new 20260614` branch. The complete ver04 pipeline comes from `CSST/11/0611ver04/run_0611ver04_pipeline.py`. The early standalone solution comes from `CSST/11/solve_m31_dense_field.py`. Final selection comes from `CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`, with WCS application and fitting from `CSST/11/20260614/code/`.

Original code identities are recorded in [source-origins.json](source-origins.json). Historical catalog checksums and fitted calibration settings are kept with the local research records.

The modular stages and early solver preserve their numerical implementations. Ver04 keeps its detection, photometry, residual and calibration calculations, with input checks, file selection, run planning and optional PNG output around that work. Its numerical constants remain unchanged. WCS documentation and generated reports use English. The final exporter keeps the historical selection, WCS application, field conversion and format checks, using explicit command-line inputs in place of a machine-specific root path.

The package has a minimal initializer. The research YAML records settings from the earlier modular branch; each script uses the defaults and options described by its own entry point.

The source edition includes a catalog validator, numerical tests and a synthetic fixture generator alongside the processing programs. Source-path records and detailed translation and verification logs are kept privately.
