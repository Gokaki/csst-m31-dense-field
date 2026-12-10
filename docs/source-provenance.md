# Source provenance

The modules and baseline scripts come from the modular `CSST/00new 20260614` branch. The complete ver04 pipeline comes from `CSST/11/0611ver04/run_0611ver04_pipeline.py`, and the early standalone solver from `CSST/11/solve_m31_dense_field.py`.

The final selector comes from `CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`. WCS fitting and application come from `CSST/11/20260614/code/`. [source-origins.json](source-origins.json) records the original paths and SHA256 hashes. The [published catalog](published-catalog.md) maps the historical catalog path to the current public file.

The modular stages and early solver retain their numerical calculations. Ver04 adds input checks, image selection, run planning and optional PNG output around its existing detection, photometry, residual recovery and calibration. The diagnostic scatter plots use labeled axes and units, with the original percentile display limits and sampling rules.

The final exporter applies the historical selection, WCS calibration, field conversion and format checks using command-line input paths. `configs/original_research_defaults.yaml` records settings from the earlier modular branch. Each script uses its own command-line defaults; see [data inputs](data-inputs.md) before changing configuration.
