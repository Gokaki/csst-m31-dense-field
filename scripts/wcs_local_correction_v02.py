"""Fit polynomial sky models and compare nearest-neighbor residual corrections.
Reference coordinates use xImage/yImage minus one. The sky-plane mapping uses a small-field approximation."""
from __future__ import annotations
import argparse
import json
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
CAT_HEADER_FALLBACK = ['obj_ID', 'ID_chip', 'filter', 'xImage', 'yImage', 'ra', 'dec', 'ra_orig', 'dec_orig', 'z', 'mag', 'obj_type', 'pm_ra', 'pm_dec', 'RV', 'parallax', 'av', 'stellarmass', 'dm', 'teff', 'logg', 'feh', 'bulgemass', 'diskmass', 'detA', 'e1', 'e2', 'kappa', 'g1', 'g2', 'size', 'galType', 'veldisp']

@dataclass
class WCSStats:
    """Summary statistics for WCS residuals."""
    n: int
    rms_mas: float
    median_mas: float
    p68_mas: float
    p95_mas: float
    max_mas: float

def read_top1000_catalog(path: Path) -> pd.DataFrame:
    """Read a supplied reference catalog with its first-line column names."""
    first = path.read_text(encoding='utf-8', errors='ignore').splitlines()[0].strip()
    if first.startswith('#'):
        columns = first.lstrip('#').strip().split()
    else:
        columns = CAT_HEADER_FALLBACK
    table = pd.read_csv(path, sep='\\s+', comment='#', names=columns, engine='python')
    for col in ['xImage', 'yImage', 'ra_orig', 'dec_orig', 'mag']:
        table[col] = pd.to_numeric(table[col], errors='coerce')
    return table.dropna(subset=['xImage', 'yImage', 'ra_orig', 'dec_orig']).reset_index(drop=True)

def tangent_plane_mas(ra_deg: np.ndarray, dec_deg: np.ndarray, ra0_deg: float, dec0_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """Convert to small-field tangent-plane coordinates in milliarcseconds."""
    cos_dec0 = np.cos(np.deg2rad(dec0_deg))
    xi = (ra_deg - ra0_deg) * cos_dec0 * 3600.0 * 1000.0
    eta = (dec_deg - dec0_deg) * 3600.0 * 1000.0
    return (xi, eta)

def inverse_tangent_plane_mas(xi_mas: np.ndarray, eta_mas: np.ndarray, ra0_deg: float, dec0_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """Convert local milliarcsecond coordinates back to RA/Dec in degrees."""
    cos_dec0 = np.cos(np.deg2rad(dec0_deg))
    ra = ra0_deg + xi_mas / (3600.0 * 1000.0 * cos_dec0)
    dec = dec0_deg + eta_mas / (3600.0 * 1000.0)
    return (ra, dec)

def polynomial_terms(degree: int) -> list[tuple[int, int]]:
    """Return two-dimensional polynomial terms up to the total degree."""
    terms: list[tuple[int, int]] = []
    for total in range(degree + 1):
        for i in range(total + 1):
            terms.append((i, total - i))
    return terms

def normalized_xy(xy: np.ndarray, center: np.ndarray, scale: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Normalize pixel coordinates around zero for polynomial conditioning."""
    x = (xy[:, 0] - center[0]) / scale[0]
    y = (xy[:, 1] - center[1]) / scale[1]
    return (x, y)

def design_matrix(xy: np.ndarray, degree: int, center: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """Build the polynomial design matrix."""
    x, y = normalized_xy(xy, center, scale)
    return np.column_stack([x ** i * y ** j for i, j in polynomial_terms(degree)])

def fit_poly_model(xy: np.ndarray, target: np.ndarray, degree: int, ridge: float=0.0) -> dict[str, object]:
    """Fit a polynomial mapping from pixels to local sky coordinates."""
    center = np.nanmedian(xy, axis=0)
    scale = np.maximum(np.nanmax(np.abs(xy - center), axis=0), 1.0)
    matrix = design_matrix(xy, degree, center, scale)
    if ridge > 0:
        lhs = matrix.T @ matrix + ridge * np.eye(matrix.shape[1])
        rhs = matrix.T @ target
        coeff = np.linalg.solve(lhs, rhs)
    else:
        coeff = np.linalg.lstsq(matrix, target, rcond=None)[0]
    return {'degree': degree, 'center': center, 'scale': scale, 'coeff': coeff}

def predict_poly(model: dict[str, object], xy: np.ndarray) -> np.ndarray:
    """Predict local sky coordinates from the polynomial model."""
    degree = int(model['degree'])
    center = np.asarray(model['center'], dtype=float)
    scale = np.asarray(model['scale'], dtype=float)
    coeff = np.asarray(model['coeff'], dtype=float)
    return design_matrix(xy, degree, center, scale) @ coeff

def residual_stats(residual_xy_mas: np.ndarray) -> WCSStats:
    """Summarize the lengths of two-dimensional residual vectors."""
    sep = np.sqrt(np.sum(np.square(residual_xy_mas), axis=1))
    sep = sep[np.isfinite(sep)]
    if sep.size == 0:
        return WCSStats(0, np.nan, np.nan, np.nan, np.nan, np.nan)
    return WCSStats(n=int(sep.size), rms_mas=float(np.sqrt(np.mean(sep ** 2))), median_mas=float(np.median(sep)), p68_mas=float(np.percentile(sep, 68)), p95_mas=float(np.percentile(sep, 95)), max_mas=float(np.max(sep)))

def deterministic_folds(n: int, n_folds: int=5) -> list[tuple[np.ndarray, np.ndarray]]:
    """Create deterministic interleaved K-fold splits."""
    idx = np.arange(n)
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    for fold in range(n_folds):
        valid = idx % n_folds == fold
        train = ~valid
        folds.append((train, valid))
    return folds

def quality_mask(table: pd.DataFrame, xy: np.ndarray, mode: str) -> np.ndarray:
    """Build the quality mask for WCS reference stars."""
    mask = np.isfinite(xy).all(axis=1)
    mag = table['mag'].to_numpy(dtype=float)
    if mode in {'mag_clip', 'clean'}:
        lo, hi = np.nanquantile(mag, [0.02, 0.98])
        mask &= (mag >= lo) & (mag <= hi)
    if mode == 'clean':
        edge = np.minimum.reduce([xy[:, 0], xy[:, 1], 9216 - xy[:, 0], 9232 - xy[:, 1]])
        mask &= edge >= 80
    return mask

def knn_correct(train_xy: np.ndarray, train_residual: np.ndarray, query_xy: np.ndarray, k: int, power: float, radius: float | None) -> tuple[np.ndarray, np.ndarray]:
    """Estimate a local correction from training residuals using nearest neighbors."""
    tree = cKDTree(train_xy)
    k_eff = min(k, len(train_xy))
    dist, ind = tree.query(query_xy, k=k_eff)
    if k_eff == 1:
        dist = dist[:, None]
        ind = ind[:, None]
    valid = np.isfinite(dist)
    if radius is not None:
        valid &= dist <= radius
    weights = np.zeros_like(dist, dtype=float)
    weights[valid] = 1.0 / np.maximum(dist[valid], 1.0) ** power
    empty = weights.sum(axis=1) <= 0
    if np.any(empty):
        weights[empty] = 1.0
    weights = weights / weights.sum(axis=1, keepdims=True)
    corr = np.sum(train_residual[ind] * weights[:, :, None], axis=1)
    local_density = np.nanmedian(dist, axis=1)
    return (corr, local_density)

def evaluate_chip(table: pd.DataFrame, chip: str, out_dir: Path, n_folds: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare polynomial and nearest-neighbor residual models for one chip."""
    xy_all = table[['xImage', 'yImage']].to_numpy(dtype=float) - 1.0
    ra = table['ra_orig'].to_numpy(dtype=float)
    dec = table['dec_orig'].to_numpy(dtype=float)
    ra0 = float(np.nanmedian(ra))
    dec0 = float(np.nanmedian(dec))
    xi, eta = tangent_plane_mas(ra, dec, ra0, dec0)
    target_all = np.column_stack([xi, eta])
    summary_rows: list[dict[str, object]] = []
    residual_rows: list[pd.DataFrame] = []
    for qmode in ['all', 'mag_clip', 'clean']:
        qmask = quality_mask(table, xy_all, qmode)
        xy = xy_all[qmask]
        target = target_all[qmask]
        source_index = np.arange(len(table))[qmask]
        if len(xy) < 50:
            continue
        for degree in [1, 2, 3, 4, 5, 6]:
            fold_predictions: list[np.ndarray] = []
            fold_truth: list[np.ndarray] = []
            fold_xy: list[np.ndarray] = []
            fold_source_index: list[np.ndarray] = []
            fold_id: list[np.ndarray] = []
            for fold, (train_mask, valid_mask) in enumerate(deterministic_folds(len(xy), n_folds)):
                model = fit_poly_model(xy[train_mask], target[train_mask], degree=degree, ridge=1e-10)
                pred = predict_poly(model, xy[valid_mask])
                fold_predictions.append(pred)
                fold_truth.append(target[valid_mask])
                fold_xy.append(xy[valid_mask])
                fold_source_index.append(source_index[valid_mask])
                fold_id.append(np.full(valid_mask.sum(), fold))
            pred_all = np.vstack(fold_predictions)
            truth_all = np.vstack(fold_truth)
            valid_xy_all = np.vstack(fold_xy)
            valid_source_index = np.concatenate(fold_source_index)
            valid_fold_id = np.concatenate(fold_id)
            residual = pred_all - truth_all
            stats = residual_stats(residual)
            summary_rows.append({'chip': chip, 'model': 'poly', 'quality_mode': qmode, 'degree': degree, 'knn_k': 0, 'knn_power': 0.0, 'knn_radius': np.nan, **stats.__dict__})
            one = pd.DataFrame({'chip': chip, 'model': 'poly', 'quality_mode': qmode, 'degree': degree, 'source_index': valid_source_index, 'fold': valid_fold_id, 'x': valid_xy_all[:, 0], 'y': valid_xy_all[:, 1], 'dra_cosdec_mas': residual[:, 0], 'ddec_mas': residual[:, 1], 'sep_mas': np.sqrt(np.sum(residual ** 2, axis=1))})
            residual_rows.append(one)
            for k in [8, 16, 32, 64, 128]:
                for power in [1.0, 2.0]:
                    corrected_chunks: list[np.ndarray] = []
                    density_chunks: list[np.ndarray] = []
                    truth_chunks: list[np.ndarray] = []
                    xy_chunks: list[np.ndarray] = []
                    idx_chunks: list[np.ndarray] = []
                    fold_chunks: list[np.ndarray] = []
                    for fold, (train_mask, valid_mask) in enumerate(deterministic_folds(len(xy), n_folds)):
                        model = fit_poly_model(xy[train_mask], target[train_mask], degree=degree, ridge=1e-10)
                        pred_train = predict_poly(model, xy[train_mask])
                        residual_train = pred_train - target[train_mask]
                        pred_valid = predict_poly(model, xy[valid_mask])
                        corr, density = knn_correct(xy[train_mask], residual_train, xy[valid_mask], k=k, power=power, radius=None)
                        corrected_chunks.append(pred_valid - corr)
                        density_chunks.append(density)
                        truth_chunks.append(target[valid_mask])
                        xy_chunks.append(xy[valid_mask])
                        idx_chunks.append(source_index[valid_mask])
                        fold_chunks.append(np.full(valid_mask.sum(), fold))
                    pred_corr = np.vstack(corrected_chunks)
                    truth_corr = np.vstack(truth_chunks)
                    xy_corr = np.vstack(xy_chunks)
                    idx_corr = np.concatenate(idx_chunks)
                    fold_corr = np.concatenate(fold_chunks)
                    density_corr = np.concatenate(density_chunks)
                    res_corr = pred_corr - truth_corr
                    stats_corr = residual_stats(res_corr)
                    summary_rows.append({'chip': chip, 'model': 'poly_knn', 'quality_mode': qmode, 'degree': degree, 'knn_k': k, 'knn_power': power, 'knn_radius': np.nan, **stats_corr.__dict__})
                    residual_rows.append(pd.DataFrame({'chip': chip, 'model': 'poly_knn', 'quality_mode': qmode, 'degree': degree, 'knn_k': k, 'knn_power': power, 'source_index': idx_corr, 'fold': fold_corr, 'x': xy_corr[:, 0], 'y': xy_corr[:, 1], 'local_density_px': density_corr, 'dra_cosdec_mas': res_corr[:, 0], 'ddec_mas': res_corr[:, 1], 'sep_mas': np.sqrt(np.sum(res_corr ** 2, axis=1))}))
    summary = pd.DataFrame(summary_rows).sort_values(['rms_mas', 'p95_mas'])
    residuals = pd.concat(residual_rows, ignore_index=True) if residual_rows else pd.DataFrame()
    summary.to_csv(out_dir / f'chip{chip}_wcs_v02_model_search.csv', index=False)
    residuals.to_csv(out_dir / f'chip{chip}_wcs_v02_validation_residuals.csv', index=False)
    return (summary, residuals)

def make_plots(all_summary: pd.DataFrame, out_dir: Path) -> None:
    """Save plots comparing WCS models."""
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    best = all_summary.sort_values('rms_mas').groupby('chip', as_index=False).head(12)
    for chip, group in best.groupby('chip'):
        labels = [f'{r.model}:{r.quality_mode}:d{int(r.degree)}:k{int(r.knn_k)}:p{float(r.knn_power):.0f}' for r in group.itertuples()]
        plt.figure(figsize=(11, 6))
        plt.barh(np.arange(len(group)), group['rms_mas'])
        plt.yticks(np.arange(len(group)), labels, fontsize=7)
        plt.xlabel('validation RMS (mas)')
        plt.title(f'chip {chip} WCS v02 best models')
        plt.gca().invert_yaxis()
        plt.tight_layout()
        plt.savefig(out_dir / f'chip{chip}_wcs_v02_best_models.png', dpi=180)
        plt.close()

def write_report(all_summary: pd.DataFrame, out_path: Path) -> None:
    """Write the WCS v02 validation report."""
    best = all_summary.sort_values('rms_mas').groupby('chip', as_index=False).first()
    lines = ['# WCS v02 local residual correction', '', '## Purpose', '', 'Fit a local sky-coordinate model from reference pixels (xImage/yImage minus one) and ra_orig/dec_orig; compare polynomial models with nearest-neighbor residual corrections for spatially structured errors.', '', '## Best validation result per chip', '', '| chip | model | quality_mode | degree | k | power | RMS mas | median mas | p95 mas |', '| --- | --- | --- | --- | --- | --- | --- | --- | --- |']
    for row in best.itertuples():
        lines.append(f'| {row.chip} | {row.model} | {row.quality_mode} | {int(row.degree)} | {int(row.knn_k)} | {float(row.knn_power):.1f} | {float(row.rms_mas):.3f} | {float(row.median_mas):.3f} | {float(row.p95_mas):.3f} |')
    lines += ['', '## Interpretation', '', 'The model search selects either a global polynomial or a polynomial with a local residual correction, according to validation RMS.', '', 'These results use cross-validation on the supplied reference stars. Hidden-truth accuracy requires a separate evaluation.']
    out_path.write_text('\n'.join(lines), encoding='utf-8')

def main() -> None:
    parser = argparse.ArgumentParser(description="Compare polynomial WCS models and local reference-star residual corrections.")
    parser.add_argument('--catalog-dir', type=Path, default=Path('Data_Challenge_upload'))
    parser.add_argument('--out-dir', type=Path, default=Path('20260614/outputs/wcs_v02'))
    parser.add_argument('--fig-dir', type=Path, default=Path('20260614/figures/wcs_v02'))
    parser.add_argument('--report', type=Path, default=Path('20260614/reports/20260614_round02_wcs_v02.md'))
    parser.add_argument('--chips', default='12,13,17,18')
    parser.add_argument('--folds', type=int, default=5)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.fig_dir.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    all_rows = []
    best_by_chip = {}
    for chip in [part.strip() for part in args.chips.split(',') if part.strip()]:
        matches = sorted(args.catalog_dir.glob(f'*_{chip}_L0_V01_top1000.cat'))
        if not matches:
            matches = sorted(args.catalog_dir.glob(f'*_{chip}_*_top1000.cat'))
        if not matches:
            raise FileNotFoundError(f'No top1000 catalog for chip {chip}')
        table = read_top1000_catalog(matches[0])
        summary, _residuals = evaluate_chip(table, chip, args.out_dir, args.folds)
        all_rows.append(summary)
        best = summary.sort_values('rms_mas').iloc[0].to_dict()
        best_by_chip[str(chip)] = best
        print(f"chip {chip}: best {best['model']} q={best['quality_mode']} degree={best['degree']} k={best['knn_k']} power={best['knn_power']} rms={best['rms_mas']:.3f} mas p95={best['p95_mas']:.3f} mas", flush=True)
    all_summary = pd.concat(all_rows, ignore_index=True).sort_values(['chip', 'rms_mas'])
    all_summary.to_csv(args.out_dir / 'wcs_v02_model_search_all_chips.csv', index=False)
    (args.out_dir / 'wcs_v02_best_by_chip.json').write_text(json.dumps(best_by_chip, ensure_ascii=False, indent=2), encoding='utf-8')
    make_plots(all_summary, args.fig_dir)
    write_report(all_summary, args.report)
    print(f"[OK] wrote {args.out_dir / 'wcs_v02_model_search_all_chips.csv'}")
    print(f'[OK] wrote {args.report}')
if __name__ == '__main__':
    main()
