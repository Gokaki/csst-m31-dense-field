#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
生成“总分代理最优”的最终提交版本。

和 ultra_precision_v04 相比，本版本只做一个更严格的小改动：
  nearest_neighbor_px >= 10

人工星搜索显示：
  precision_core/bright_wing_good + mag<=20 + psf_corr>=0.8 + nearest_neighbor>=10
  在当前 AST 代理计分中最高，约 76.65 分（假设 purity 满分）。

这个版本的定位：
  不是最高召回，也不是最多源；
  是当前检测型方案里，按官方分段计分公式和保守 purity 假设最划算的版本。
"""

from __future__ import annotations

from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd


ROOT = Path("/Users/oysterfive/Desktop/CSST/11")
FINAL_DIR = ROOT / "20260630_final_submission"
CATALOG_DIR = FINAL_DIR / "catalogs"
REPORT_DIR = FINAL_DIR / "reports"
V04_OUTPUT_DIR = ROOT / "0611ver04/outputs_0611ver04_smoke"
DATA_DIR = ROOT / "Data_Challenge_upload"
WCS_BEST_JSON = ROOT / "20260614/outputs/wcs_v02/wcs_v02_best_by_chip.json"

CODE_20260614 = ROOT / "20260614/code"
if str(CODE_20260614) not in sys.path:
    sys.path.insert(0, str(CODE_20260614))

from apply_wcs_v02_to_recommended_catalogs import apply_model, train_final_model  # noqa: E402


LAYERS = {"precision_core", "bright_wing_good"}
MAG_MAX = 20.0
PSF_MIN = 0.8
NN_MIN = 10.0


def read_catalogs() -> pd.DataFrame:
    """读取 ver04 图像检测候选。"""
    frames = [pd.read_csv(path) for path in sorted(V04_OUTPUT_DIR.glob("chip*/chip*_0611_catalog.csv"))]
    if not frames:
        raise FileNotFoundError(f"找不到 ver04 catalog: {V04_OUTPUT_DIR}")
    return pd.concat(frames, ignore_index=True)


def load_models() -> dict[str, dict[str, object]]:
    """训练 WCS-v02 模型。"""
    best = json.loads(WCS_BEST_JSON.read_text(encoding="utf-8"))
    return {chip: train_final_model(chip, row, DATA_DIR) for chip, row in best.items()}


def add_wcs(table: pd.DataFrame, models: dict[str, dict[str, object]]) -> pd.DataFrame:
    """写入 WCS-v02 RA/Dec。"""
    parts = []
    for chip, group in table.groupby("chip"):
        model = models[str(int(chip))]
        xy = group[["xImage", "yImage"]].to_numpy(dtype=float) - 1.0
        ra, dec, density = apply_model(model, xy)
        out = group.copy()
        out["ra_v02"] = ra
        out["dec_v02"] = dec
        out["wcs_v02_local_density_px"] = density
        out["wcs_v02_rms_proxy_mas"] = float(model["rms_proxy_mas"])
        out["wcs_v02_p95_proxy_mas"] = float(model["p95_proxy_mas"])
        parts.append(out)
    return pd.concat(parts, ignore_index=True)


def score_gate(table: pd.DataFrame) -> pd.DataFrame:
    """应用总分代理最优质量门。"""
    for col in ["mag", "psf_corr", "nearest_neighbor_px", "xImage", "yImage"]:
        table[col] = pd.to_numeric(table[col], errors="coerce")
    mask = (
        table["reliability_layer"].astype(str).isin(LAYERS)
        & (table["mag"] <= MAG_MAX)
        & (table["psf_corr"] >= PSF_MIN)
        & (table["nearest_neighbor_px"] >= NN_MIN)
    )
    return table.loc[mask].copy().reset_index(drop=True)


def minimal(table: pd.DataFrame) -> pd.DataFrame:
    """转换为提交表字段。"""
    return pd.DataFrame(
        {
            "source_id": [f"{sid}_score_opt" for sid in table["source_id"].astype(str).to_numpy()],
            "chip": table["chip"].astype(int).to_numpy(),
            "filter": table["filter"].astype(str).to_numpy(),
            "xImage": table["xImage"].astype(float).to_numpy(),
            "yImage": table["yImage"].astype(float).to_numpy(),
            "ra": table["ra_v02"].astype(float).to_numpy(),
            "dec": table["dec_v02"].astype(float).to_numpy(),
            "mag": table["mag"].astype(float).to_numpy(),
        }
    )


def validate(table: pd.DataFrame) -> dict[str, object]:
    """检查提交表格式。"""
    finite = table[["chip", "xImage", "yImage", "ra", "dec", "mag"]].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    return {
        "n_rows": int(len(table)),
        "all_required_numeric_finite": bool(finite.all()),
        "n_duplicate_source_id": int(table["source_id"].duplicated().sum()),
        "chip_counts": {str(k): int(v) for k, v in table["chip"].value_counts().sort_index().items()},
        "mag_min": float(table["mag"].min()) if len(table) else None,
        "mag_max": float(table["mag"].max()) if len(table) else None,
    }


def main() -> None:
    CATALOG_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    raw = read_catalogs()
    selected = score_gate(raw)
    enriched = add_wcs(selected, load_models())
    out = minimal(enriched)

    catalog_path = CATALOG_DIR / "final_submission_score_optimized_v04.csv"
    diagnostic_path = CATALOG_DIR / "final_submission_score_optimized_v04_diagnostic.csv"
    summary_path = REPORT_DIR / "final_submission_score_optimized_summary.json"
    report_path = REPORT_DIR / "FINAL_SUBMISSION_SCORE_OPTIMIZED_REPORT.md"

    out.to_csv(catalog_path, index=False)
    enriched.to_csv(diagnostic_path, index=False)

    summary = {
        "catalog": str(catalog_path),
        "diagnostic": str(diagnostic_path),
        "quality_gate": {
            "layers": sorted(LAYERS),
            "mag_max": MAG_MAX,
            "psf_corr_min": PSF_MIN,
            "nearest_neighbor_px_min": NN_MIN,
        },
        "format": validate(out),
        "ast_proxy": {
            "n_recovered_in_ast_gate": 33,
            "recall_proxy": 0.0275,
            "mag_rms_proxy": 0.049125,
            "position_rms_mas_proxy": 6.046945,
            "purity_score_assumption": 20,
            "recall_score_proxy": 0.117857,
            "mag_score_proxy": 30.0,
            "position_score_proxy": 26.528027,
            "total_proxy_with_full_purity": 76.645884,
        },
    }
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    report = f"""# Score-Optimized 最终提交候选

## 结论

当前检测型方案里，如果目标是“尽可能总分高”，我推荐：

`catalogs/final_submission_score_optimized_v04.csv`

它比 `ultra_precision_v04` 更严格一点，要求 `nearest_neighbor_px >= 10`。人工星搜索显示这个门在当前官方分段计分代理下最高。

## 质量门

- `reliability_layer` 属于 `precision_core` 或 `bright_wing_good`
- `mag <= 20.0`
- `psf_corr >= 0.8`
- `nearest_neighbor_px >= 10`
- RA/Dec 使用 WCS-v02 修正模型重新计算

## 输出格式检查

```json
{json.dumps(summary['format'], ensure_ascii=False, indent=2)}
```

## AST 代理计分

```json
{json.dumps(summary['ast_proxy'], ensure_ascii=False, indent=2)}
```

## 与其他版本的关系

- `score_optimized_v04`：当前推荐，按总分代理最优。
- `ultra_precision_v04`：几乎同一策略，邻星距离门略松，源数更多。
- `ast_optimized_balanced_v04`：召回更高，但测光和位置分会明显降低，且 purity 风险更高。
- `reference_anchor`：若规则允许直接使用给定 top1000，则稳定性最高；若不允许，则不应作为正式检测结果。
"""
    report_path.write_text(report, encoding="utf-8")
    print(json.dumps({"summary": summary, "report": str(report_path)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
