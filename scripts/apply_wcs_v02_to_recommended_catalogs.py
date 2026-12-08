"""Apply WCS v02 local corrections to candidate catalogs."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from wcs_local_correction_v02 import inverse_tangent_plane_mas, knn_correct, predict_poly, quality_mask, read_top1000_catalog, tangent_plane_mas, fit_poly_model

def load_best(path: Path) -> dict[str, dict[str, object]]:
    """Read the selected WCS v02 parameters for each chip."""
    return json.loads(path.read_text(encoding='utf-8'))

def train_final_model(chip: str, best: dict[str, object], catalog_dir: Path) -> dict[str, object]:
    """Fit the final WCS v02 model on all qualified reference stars for one chip."""
    matches = sorted(catalog_dir.glob(f'*_{chip}_L0_V01_top1000.cat'))
    if not matches:
        matches = sorted(catalog_dir.glob(f'*_{chip}_*_top1000.cat'))
    if not matches:
        raise FileNotFoundError(f'No top1000 catalog for chip {chip}')
    ref = read_top1000_catalog(matches[0])
    xy_all = ref[['xImage', 'yImage']].to_numpy(dtype=float) - 1.0
    ra = ref['ra_orig'].to_numpy(dtype=float)
    dec = ref['dec_orig'].to_numpy(dtype=float)
    ra0 = float(np.nanmedian(ra))
    dec0 = float(np.nanmedian(dec))
    xi, eta = tangent_plane_mas(ra, dec, ra0, dec0)
    target_all = np.column_stack([xi, eta])
    qmode = str(best['quality_mode'])
    qmask = quality_mask(ref, xy_all, qmode)
    xy = xy_all[qmask]
    target = target_all[qmask]
    degree = int(best['degree'])
    poly = fit_poly_model(xy, target, degree=degree, ridge=1e-10)
    pred_train = predict_poly(poly, xy)
    residual_train = pred_train - target
    return {'chip': chip, 'ref': ref, 'ra0': ra0, 'dec0': dec0, 'quality_mode': qmode, 'degree': degree, 'model_type': str(best['model']), 'knn_k': int(best.get('knn_k', 0)), 'knn_power': float(best.get('knn_power', 0.0)), 'rms_proxy_mas': float(best['rms_mas']), 'p95_proxy_mas': float(best['p95_mas']), 'poly': poly, 'train_xy': xy, 'train_residual': residual_train}

def apply_model(model: dict[str, object], xy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Predict RA/Dec and return the median neighbor distance in pixels."""
    poly_pred = predict_poly(model['poly'], xy)
    density = np.full(len(xy), np.nan)
    corrected = poly_pred
    if model['model_type'] == 'poly_knn' and int(model['knn_k']) > 0:
        corr, density = knn_correct(np.asarray(model['train_xy'], dtype=float), np.asarray(model['train_residual'], dtype=float), xy, k=int(model['knn_k']), power=float(model['knn_power']), radius=None)
        corrected = poly_pred - corr
    ra, dec = inverse_tangent_plane_mas(corrected[:, 0], corrected[:, 1], float(model['ra0']), float(model['dec0']))
    return (ra, dec, density)

def add_ref_residuals_if_possible(table: pd.DataFrame, model: dict[str, object]) -> pd.DataFrame:
    """Compute reference residuals when reference-match indices are available."""
    if 'ref_match' not in table.columns or 'ref_index' not in table.columns:
        table['wcs_v02_ref_sep_mas'] = np.nan
        return table
    ref = model['ref']
    sep_values = np.full(len(table), np.nan)
    ref_match = table['ref_match'].astype(bool).to_numpy()
    ref_index = pd.to_numeric(table['ref_index'], errors='coerce').to_numpy()
    valid = ref_match & np.isfinite(ref_index)
    if not valid.any():
        table['wcs_v02_ref_sep_mas'] = sep_values
        return table
    idx = ref_index[valid].astype(int)
    good = (idx >= 0) & (idx < len(ref))
    valid_positions = np.where(valid)[0][good]
    idx = idx[good]
    ra_ref = ref.iloc[idx]['ra_orig'].to_numpy(dtype=float)
    dec_ref = ref.iloc[idx]['dec_orig'].to_numpy(dtype=float)
    dra = (table.iloc[valid_positions]['ra_v02'].to_numpy(dtype=float) - ra_ref) * np.cos(np.deg2rad(dec_ref)) * 3600.0 * 1000.0
    ddec = (table.iloc[valid_positions]['dec_v02'].to_numpy(dtype=float) - dec_ref) * 3600.0 * 1000.0
    sep_values[valid_positions] = np.sqrt(dra ** 2 + ddec ** 2)
    table['wcs_v02_ref_sep_mas'] = sep_values
    return table

def quality_from_density(density: pd.Series, rms_proxy: float) -> pd.Series:
    """Assign risk labels from neighbor distance and validation RMS."""
    values = pd.to_numeric(density, errors='coerce')
    q80 = values.quantile(0.8)
    q95 = values.quantile(0.95)
    labels = np.full(len(values), 'wcs_v02_good', dtype=object)
    labels[values > q80] = 'wcs_v02_sparse'
    labels[values > q95] = 'wcs_v02_very_sparse'
    if rms_proxy >= 1.0:
        labels = np.char.add(labels.astype(str), '_rms_gt1mas')
    return pd.Series(labels, index=density.index)

def process_catalog(path: Path, models: dict[str, dict[str, object]], out_dir: Path) -> dict[str, object]:
    """Apply the models to one candidate catalog."""
    table = pd.read_csv(path)
    parts = []
    for chip, group in table.groupby('chip'):
        chip_key = str(int(chip))
        model = models[chip_key]
        if {'x', 'y'}.issubset(group.columns):
            xy = group[['x', 'y']].to_numpy(dtype=float)
        elif {'xImage', 'yImage'}.issubset(group.columns):
            xy = group[['xImage', 'yImage']].to_numpy(dtype=float) - 1.0
        else:
            raise KeyError(f'{path} must contain either x/y or xImage/yImage columns')
        ra, dec, density = apply_model(model, xy)
        enriched = group.copy()
        enriched['ra_v02'] = ra
        enriched['dec_v02'] = dec
        enriched['wcs_v02_local_density_px'] = density
        enriched['wcs_v02_rms_proxy_mas'] = float(model['rms_proxy_mas'])
        enriched['wcs_v02_p95_proxy_mas'] = float(model['p95_proxy_mas'])
        enriched['wcs_v02_model'] = str(model['model_type'])
        enriched['wcs_v02_degree'] = int(model['degree'])
        enriched['wcs_v02_knn_k'] = int(model['knn_k'])
        enriched['wcs_v02_quality'] = quality_from_density(enriched['wcs_v02_local_density_px'], float(model['rms_proxy_mas']))
        enriched = add_ref_residuals_if_possible(enriched, model)
        parts.append(enriched)
    final = pd.concat(parts, ignore_index=True)
    out_path = out_dir / f'{path.stem}_wcs_v02.csv'
    final.to_csv(out_path, index=False)
    ref_sep = pd.to_numeric(final.get('wcs_v02_ref_sep_mas', pd.Series(dtype=float)), errors='coerce').dropna()
    return {'input': str(path), 'output': str(out_path), 'n': int(len(final)), 'n_ref_residual': int(len(ref_sep)), 'ref_wcs_rms_mas': float(np.sqrt(np.mean(ref_sep ** 2))) if len(ref_sep) else None, 'ref_wcs_median_mas': float(np.median(ref_sep)) if len(ref_sep) else None, 'ref_wcs_p95_mas': float(np.percentile(ref_sep, 95)) if len(ref_sep) else None, 'quality_counts': final['wcs_v02_quality'].value_counts(dropna=False).to_dict()}

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recommended-dir', type=Path, default=Path('20260614/outputs/recommended_catalogs'))
    parser.add_argument('--best-json', type=Path, default=Path('20260614/outputs/wcs_v02/wcs_v02_best_by_chip.json'))
    parser.add_argument('--catalog-dir', type=Path, default=Path('Data_Challenge_upload'))
    parser.add_argument('--out-dir', type=Path, default=Path('20260614/outputs/recommended_catalogs_wcs_v02'))
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    best = load_best(args.best_json)
    models = {chip: train_final_model(chip, row, args.catalog_dir) for chip, row in best.items()}
    rows = []
    for path in sorted(args.recommended_dir.glob('*.csv')):
        rows.append(process_catalog(path, models, args.out_dir))
    summary_path = args.out_dir / 'recommended_catalogs_wcs_v02_summary.json'
    summary_path.write_text(json.dumps(rows, ensure_ascii=False, indent=2), encoding='utf-8')
    print(f'[OK] wrote WCS v02 catalogs to {args.out_dir}')
    print(f'[OK] wrote {summary_path}')
if __name__ == '__main__':
    main()
