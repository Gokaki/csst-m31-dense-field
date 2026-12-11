[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Published catalog

Open [final_submission_score_optimized_v04.csv](../final_submission_score_optimized_v04.csv) for the saved project result. It contains 557 entries with distinct source IDs: 310 NUV and 247 u records. A star observed in different filters can have separate entries.

| Column | Meaning |
| --- | --- |
| `source_id` | Identifier assigned by the export |
| `chip` | Detector chip identifier |
| `filter` | NUV or u |
| `xImage`, `yImage` | One-based image-pixel coordinates |
| `ra`, `dec` | ICRS right ascension and declination in degrees |
| `mag` | Calibrated magnitude in the stated filter |

The file is the original published final selection. Its SHA256 is `859f8b5b0a5c9b0f964d1565cd05879b6c64239d80e0980408d5dffc212ec5b3`, matching the historical catalog identity in [source-origins.json](source-origins.json). That record uses the earlier local path `catalogs/final_submission_score_optimized_v04.csv`; the public file is at the repository root.

The final selection keeps the quality layers and magnitude, PSF-correlation and neighbor-distance cuts documented in [methods](methods.md). Its celestial coordinates use the later WCS v02 calibration. The synthetic ver04 example produces a separate measurement table and diagnostic exports.

From the repository root, check the saved table and reproduce the overview:

```bash
python scripts/validate_catalog.py final_submission_score_optimized_v04.csv --expected-rows 557
python scripts/plot_retained_catalog.py --output runs/catalog-overview.png
```

The overview shows sky positions by filter and the magnitude distribution. Right ascension increases to the left. Choose a new output path when generating another figure.

---

<a id="japanese"></a>

# 日本語

## 公開星表

保存した結果は[final_submission_score_optimized_v04.csv](../final_submission_score_optimized_v04.csv)で確認できます。異なるsource IDを持つ557行で、NUVが310行、uが247行です。同じ星を別のフィルターで観測した場合は、別の行になることがあります。

| 列 | 意味 |
|---|---|
| `source_id` | 出力時に割り当てた識別子 |
| `chip` | 検出器チップの識別子 |
| `filter` | NUVまたはu |
| `xImage`, `yImage` | 1から数える画像の画素座標 |
| `ra`, `dec` | ICRSの赤経・赤緯、単位は度 |
| `mag` | 記載されたフィルターでの較正済み等級 |

このファイルは、当時公開した最終選別結果です。SHA256は`859f8b5b0a5c9b0f964d1565cd05879b6c64239d80e0980408d5dffc212ec5b3`で、[source-origins.json](source-origins.json)にある元の星表の値と一致します。その記録では以前のローカルパス`catalogs/final_submission_score_optimized_v04.csv`を使っていますが、公開ファイルはリポジトリのルートにあります。

最終選別には、[手法の説明](methods.md)にある品質層と、等級・PSF相関・近傍天体までの距離の条件を使っています。天球座標には後期のWCS v02較正を適用しています。ver04の生成画像例は、別の測定表と診断用出力を作ります。

ルートディレクトリから、保存表の検査と概観図の再生成を行えます。

```bash
python scripts/validate_catalog.py final_submission_score_optimized_v04.csv --expected-rows 557
python scripts/plot_retained_catalog.py --output runs/catalog-overview.png
```

概観図は、フィルター別の天球位置と等級分布を示します。赤経は左向きに増加します。別の図を作る際は、新しい出力パスを選んでください。

---

<a id="chinese"></a>

# 中文

## 公开星表

保存的项目结果见[final_submission_score_optimized_v04.csv](../final_submission_score_optimized_v04.csv)。共557条记录，source ID各不相同，其中310条NUV、247条u。同一恒星在不同滤光片下可以各有记录。

| 列 | 含义 |
|---|---|
| `source_id` | 导出时分配的标识 |
| `chip` | 探测器芯片标识 |
| `filter` | NUV或u |
| `xImage`, `yImage` | 从1开始的图像像素坐标 |
| `ra`, `dec` | ICRS赤经、赤纬，单位为度 |
| `mag` | 指定滤光片的校准星等 |

该文件是原来公开的最终筛选结果，SHA256为`859f8b5b0a5c9b0f964d1565cd05879b6c64239d80e0980408d5dffc212ec5b3`，与[source-origins.json](source-origins.json)中历史星表标识一致。来源记录使用较早的本地路径`catalogs/final_submission_score_optimized_v04.csv`；当前公开文件位于仓库根目录。

最终筛选保留[方法说明](methods.md)中的质量层，以及星等、PSF相关系数和邻近源距离阈值；天球坐标使用后期WCS v02校准。合成ver04示例生成独立的测量表和诊断输出。

在仓库根目录检查保存的表并复现概览图：

```bash
python scripts/validate_catalog.py final_submission_score_optimized_v04.csv --expected-rows 557
python scripts/plot_retained_catalog.py --output runs/catalog-overview.png
```

概览图显示各滤光片的天球位置和星等分布，赤经向左增加。生成另一张图时应选择新输出路径。
