"""Apply the historical ver04 quality selection and WCS correction before export."""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from apply_wcs_v02_to_recommended_catalogs import apply_model, train_final_model
LAYERS = {'precision_core', 'bright_wing_good'}
MAG_MAX = 20.0
PSF_MIN = 0.8
NN_MIN = 10.0

def add_wcs(table: pd.DataFrame, models: dict[str, dict[str, object]]) -> pd.DataFrame:
    """Apply the WCS v02 models and append RA/Dec."""
    parts = []
    for chip, group in table.groupby('chip'):
        model = models[str(int(chip))]
        xy = group[['xImage', 'yImage']].to_numpy(dtype=float) - 1.0
        ra, dec, density = apply_model(model, xy)
        out = group.copy()
        out['ra_v02'] = ra
        out['dec_v02'] = dec
        out['wcs_v02_local_density_px'] = density
        out['wcs_v02_rms_proxy_mas'] = float(model['rms_proxy_mas'])
        out['wcs_v02_p95_proxy_mas'] = float(model['p95_proxy_mas'])
        parts.append(out)
    return pd.concat(parts, ignore_index=True)

def score_gate(table: pd.DataFrame) -> pd.DataFrame:
    """Apply the historical score-optimized quality selection."""
    for col in ['mag', 'psf_corr', 'nearest_neighbor_px', 'xImage', 'yImage']:
        table[col] = pd.to_numeric(table[col], errors='coerce')
    mask = table['reliability_layer'].astype(str).isin(LAYERS) & (table['mag'] <= MAG_MAX) & (table['psf_corr'] >= PSF_MIN) & (table['nearest_neighbor_px'] >= NN_MIN)
    return table.loc[mask].copy().reset_index(drop=True)

def minimal(table: pd.DataFrame) -> pd.DataFrame:
    """Convert selected rows to the submission schema."""
    return pd.DataFrame({'source_id': [f'{sid}_score_opt' for sid in table['source_id'].astype(str).to_numpy()], 'chip': table['chip'].astype(int).to_numpy(), 'filter': table['filter'].astype(str).to_numpy(), 'xImage': table['xImage'].astype(float).to_numpy(), 'yImage': table['yImage'].astype(float).to_numpy(), 'ra': table['ra_v02'].astype(float).to_numpy(), 'dec': table['dec_v02'].astype(float).to_numpy(), 'mag': table['mag'].astype(float).to_numpy()})

def validate(table: pd.DataFrame) -> dict[str, object]:
    """Validate the submission table format."""
    finite = table[['chip', 'xImage', 'yImage', 'ra', 'dec', 'mag']].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    return {'n_rows': int(len(table)), 'all_required_numeric_finite': bool(finite.all()), 'n_duplicate_source_id': int(table['source_id'].duplicated().sum()), 'chip_counts': {str(k): int(v) for k, v in table['chip'].value_counts().sort_index().items()}, 'mag_min': float(table['mag'].min()) if len(table) else None, 'mag_max': float(table['mag'].max()) if len(table) else None}


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description="Apply the historical ver04 selection and export a catalog.")
    parser.add_argument("--candidate-dir", type=Path, help="Directory containing chip*/chip*_0611_catalog.csv")
    parser.add_argument("--calibrated-input", type=Path, help="Existing diagnostic CSV with ra_v02 and dec_v02; skips WCS fitting")
    parser.add_argument("--reference-dir", type=Path, help="Reference top1000 catalogs")
    parser.add_argument("--wcs-config", type=Path, help="Saved wcs_v02_best_by_chip.json")
    parser.add_argument("--output-dir", type=Path, required=True, help="New output directory; existing directories are refused")
    args = parser.parse_args()
    if args.output_dir.exists():
        parser.error("Choose a new output directory to preserve previous results.")
    if args.calibrated_input:
        raw = pd.read_csv(args.calibrated_input)
        selected = score_gate(raw.copy())
        required = {"ra_v02", "dec_v02"}
        if not required.issubset(selected.columns):
            parser.error("Calibrated input requires ra_v02 and dec_v02.")
        enriched = selected
    else:
        if not all([args.candidate_dir, args.reference_dir, args.wcs_config]):
            parser.error("Provide --calibrated-input or all of --candidate-dir, --reference-dir and --wcs-config.")
        paths = sorted(args.candidate_dir.glob("chip*/chip*_0611_catalog.csv"))
        if not paths:
            parser.error("No ver04 candidate catalogs found.")
        selected = score_gate(pd.concat([pd.read_csv(path) for path in paths], ignore_index=True))
        best = json.loads(args.wcs_config.read_text())
        models = {chip: train_final_model(chip, row, args.reference_dir) for chip, row in best.items()}
        enriched = add_wcs(selected, models)
    out = minimal(enriched)
    summary = validate(out)
    if not summary["all_required_numeric_finite"] or summary["n_duplicate_source_id"]:
        parser.error("Export validation failed: non-finite values or duplicate IDs.")
    args.output_dir.mkdir(parents=True)
    out.to_csv(args.output_dir / "selected_catalog.csv", index=False)
    enriched.to_csv(args.output_dir / "selected_diagnostic.csv", index=False)
    summary["quality_gate"] = {"layers": sorted(LAYERS), "mag_max": MAG_MAX, "psf_corr_min": PSF_MIN, "nearest_neighbor_px_min": NN_MIN}
    (args.output_dir / "validation.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
