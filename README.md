[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# CSST crowded-field source detection and calibration

Detect stars and measure their positions and brightness, expressed as magnitudes, in simulated CSST images of M31 (the Andromeda galaxy). The workflow combines background and noise maps, an empirical point spread function (PSF), joint photometry of neighbouring sources and residual-source detection. Bright-star wings and pixel-coordinate conventions affect the final selection.

I collaborated with friends in the second CSST Science Data Challenge (May–June 2026). This repository documents the catalog, processing methods, diagnostics and reproducible examples.

## Inspect the published catalog

The [published catalog](final_submission_score_optimized_v04.csv) contains 557 entries: 310 in NUV and 247 in u. Positions are one-based image pixels and ICRS sky coordinates in degrees; `mag` is the calibrated magnitude in the recorded filter. Entries in different filters are counted separately. See [catalog fields and provenance](docs/published-catalog.md) to inspect or validate the saved result.

![Sky positions and calibrated magnitudes of the published catalog](assets/catalog-overview.png)

## Prepare the environment and run an example

Local checks use Python 3.14 and the versions in [requirements.txt](requirements.txt). From the repository root, create an environment and install those dependencies. On macOS or Linux:

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Generate a 512 × 512 image with 81 known Gaussian sources. Check the selected inputs and run size, then process them into a new directory:

```bash
python tests/make_fixture.py --output-dir runs/check-01/input
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04 --plan
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04
```

The plan checks FITS headers and reference tables and prints JSON. The processing run checks the loaded pixels before fitting, then writes its input selection and options to `run_plan.json`. Choose a new output directory for each run; existing directories are refused to keep earlier chip results out of the export.

On this fixture, the complete ver04 run produces 81 detections and 80 successful joint fits. The brightest source receives the historical saturation-like classification described in the [method notes](docs/methods.md). Use these counts to check the example, then inspect the outputs:

| File under the run directory | What to inspect |
| --- | --- |
| `summary_all_chips.json` | Completed chips, detection counts, calibration diagnostics and export counts |
| `chip18/chip18_0611_catalog.csv` | Positions, photometry methods, fit diagnostics and quality layers |
| `chip18/chip18_reference_diagnostics.csv` | Comparisons with the supplied reference stars |
| `chip18/chip18_psf.npy` and `chip18/chip18_*image.npy` | The PSF, fitted model and residual arrays |
| `chip18/*.png` | Candidate overlays, background/noise maps and fit comparisons |
| `submission/*.csv` | Exports of the quality layers defined by ver04 |

A successful run prints the summary path. If processing fails, keep the partial files for diagnosis, fix the reported cause and rerun with a new output directory.

For a first visual check, open `chip18/chip18_overlay_candidates_refs.png` to compare detections with reference positions, then `chip18/chip18_mag_residual_vs_refmag.png` and `chip18/chip18_position_residual_vs_snr.png` for calibration diagnostics. Position residuals are in milliarcseconds and magnitude differences are in mag. These comparisons use the supplied calibration references. The generated Gaussian scene exercises the program; crowded-field recovery is evaluated with the artificial-star procedure in the method notes.

![Magnitude residuals from the generated 81-source example](assets/synthetic-photometry.png)

## Choose the work to run

Start with one image from your input directory:

```bash
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --plan
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --skip-plots
```

| Option | Effect |
| --- | --- |
| `--image NAME.fits` | Select an exact filename in the input directory. Repeat the option to select several images. |
| `--max-images N` | Process the first N selected filenames in sorted order. Each selected image still uses the full-image method. |
| `--plan` | Check headers and reference tables, print the selected files and array sizes, then exit before creating outputs. |
| `--skip-plots` | Skip PNG diagnostics while keeping the measurements, NPY arrays, residual calculations and summaries. |
| `--max-detections N` | Limit initial candidates per image. Residual recovery can add sources afterwards, so the final catalog may contain more than N rows. |

For example, add `--image synthetic_18_L0_V01.fits` to select the generated chip-18 image. Ver04 takes its chip identifier from the filename; use `--image` for chip selection. Omit `--skip-plots` when you want the diagnostic PNGs listed above.

The plan estimates the bytes occupied by float32 values in one image array and in the six saved full-image arrays. Fitting, temporary arrays, trees, tables and the PSF use additional memory or disk space. Selecting fewer images reduces total work; a full-size selected image still needs its working arrays. Changing the initial candidate limit also changes which sources enter measurement.

## Supply your own inputs

Ver04 reads `*.fits` directly inside `--data-dir`, using image extension 1 and an adjacent `<image-stem>_top1000.cat`. The reference table supplies pixel positions, sky coordinates and magnitudes. See [data inputs](docs/data-inputs.md) for the filename, header and coordinate conventions, and the standalone input-check command.

Challenge FITS images, supplied reference catalogs and fitted challenge WCS settings must be provided separately. The synthetic example supplies its own generated image and references. Calibration and source quality on another field should be evaluated using suitable reference stars and artificial-star tests.

## Processing entry points

| Entry | Use |
| --- | --- |
| [ver04 pipeline](scripts/run_0611ver04_pipeline.py) | Complete background, empirical PSF, peak detection, bright-wing handling, joint photometry, residual detection, calibration and quality-layer path |
| [selector and exporter](scripts/build_score_optimized_submission.py) | Apply the historical quality cuts and export compatible measurements with caller-supplied WCS calibration |
| [WCS comparison](scripts/wcs_local_correction_v02.py) and [application](scripts/apply_wcs_v02_to_recommended_catalogs.py) | Compare polynomial sky models and local residual corrections, then apply a selected model |
| [modular detection](scripts/run_baseline_detection.py), [PSF](scripts/run_psf_baseline.py) and [WCS](scripts/run_wcs_validation.py) | Run the earlier stages separately to examine one method |
| [early standalone solver](scripts/solve_m31_dense_field.py) | Run the earlier aperture/bright-wing approach |

The modular scripts run individual stages; ver04 runs the complete processing path. Check the [method notes](docs/methods.md) and input requirements when moving between them. `configs/original_research_defaults.yaml` belongs to the earlier modular branch; ver04 uses its own constants and command-line options.

## Repository map

| Folder | Contents |
| --- | --- |
| [scripts/](scripts/) | Command-line pipelines, input checks, catalog selection and export, and plotting tools |
| [src/csst_m31/](src/csst_m31/) | Reusable input checks, metadata, file I/O, run options, background and noise estimation, detection, PSF/WCS processing, plotting and comparison scores |
| [configs/](configs/) | Settings recorded for the earlier modular branch |
| [docs/](docs/) | Input requirements, methods, catalog fields, contributions, source provenance, verification and reuse notes |
| [assets/](assets/) | Catalog and photometry diagnostic figures |
| [tests/](tests/) | Generated FITS/reference fixtures and automated checks |

The published catalog is at the repository root. The root-level `build_score_optimized_submission.py` delegates to `scripts/build_score_optimized_submission.py`. Challenge input images and supplied reference catalogs are provided separately.

The later selection/export path requires a compatible diagnostic table and calibration for its input field. Its historical cuts are:

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10.0
```

Alternatively, `--calibrated-input` accepts a diagnostic CSV already containing `ra_v02` and `dec_v02` and reapplies selection and schema conversion.

## Check the methods

Run the synthetic numerical tests:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_pipeline.py \
  -k background -k empirical -k held_out -k polynomial -k joint_fit -k selection -v
```

These checks cover background estimation, detection, empirical PSF normalization and calibration, held-out WCS positions, local residual correction, joint fitting and selection boundaries. [Verification](docs/verification.md) records the tested inputs and results. The unfiltered suite also checks the historical catalog identity when that artifact is available locally.

## Contributions and reuse

I collaborated with friends on this project. The repository documents the catalog, processing methods and diagnostics. AI assisted with writing and checking code and organizing project documentation. [Contributions](docs/contributions.md) and [source provenance](docs/source-provenance.md) describe this work; [reuse](docs/reuse.md) covers contributor permissions and data scope.

---

<a id="japanese"></a>

# 日本語

## 星が密集したCSST画像の天体検出と較正

M31（アンドロメダ銀河）の模擬CSST画像から星を検出し、位置と、等級で表す明るさを測ります。背景・雑音マップ、経験的な点拡がり関数（PSF）、近傍天体の同時測光、残差画像からの追加検出を組み合わせています。明るい星の裾と画素座標の規約が、最終選別に影響します。

2026年5〜6月、第2回CSST科学データチャレンジに友人と協力して参加しました。本リポジトリには星表、処理方法、診断資料、再現可能な実行例を収録しています。

### 公開星表を見る

[公開星表](final_submission_score_optimized_v04.csv)はNUV 310行、u 247行の計557行です。位置は1始まりの画像画素座標と、度単位のICRS天球座標です。`mag`は記載されたフィルターの較正済み等級で、異なるフィルターは別々に数えます。保存結果の確認・検査方法は[星表の列と由来](docs/published-catalog.md)にあります。

![公開星表の天球位置と較正済み等級](assets/catalog-overview.png)

### 環境を用意して例を実行する

ローカルでの確認はPython 3.14と[requirements.txt](requirements.txt)のバージョンを使っています。ルートディレクトリで環境を作り、依存パッケージを入れます。macOS・Linuxでは次のように実行します。

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

既知のGaussian天体81個を含む512 × 512画素の画像を生成します。入力と実行規模を確認してから、新しい出力先で処理します。

```bash
python tests/make_fixture.py --output-dir runs/check-01/input
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04 --plan
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04
```

計画表示はFITSヘッダーと参照表を検査し、JSONを表示します。処理時にはフィット前に読み込んだ画素を検査し、選んだ入力とオプションを`run_plan.json`へ保存します。実行ごとに新しい出力先を使ってください。以前のチップ結果が出力に混ざらないよう、既存ディレクトリは拒否します。

この例のver04全工程では、検出81、同時フィット成功80となります。最も明るい天体は[手法の説明](docs/methods.md)にある既存の飽和に似た分類になります。まずこの数で実行を確認し、その後に出力を見てください。

| 出力先内のファイル | 確認する内容 |
|---|---|
| `summary_all_chips.json` | 完了したチップ、検出数、較正診断、出力数 |
| `chip18/chip18_0611_catalog.csv` | 位置、測光方法、フィット診断、品質層 |
| `chip18/chip18_reference_diagnostics.csv` | 与えた参照星との比較 |
| `chip18/chip18_psf.npy`と`chip18/chip18_*image.npy` | PSF、フィットモデル、残差配列 |
| `chip18/*.png` | 候補の重ね描き、背景・雑音マップ、フィット比較 |
| `submission/*.csv` | ver04で定義した品質層ごとの出力 |

成功すると要約ファイルのパスが表示されます。失敗した場合は、部分出力を診断用に残し、表示された原因を直して新しい出力先で再実行してください。

最初に`chip18/chip18_overlay_candidates_refs.png`で検出と参照位置を比べます。次に`chip18/chip18_mag_residual_vs_refmag.png`と`chip18/chip18_position_residual_vs_snr.png`で較正を確認します。位置残差はミリ秒角、等級差はmagです。比較には較正用に与えた参照を使っています。Gaussianの生成画像でプログラムの動作を確かめ、密集視野での天体の回収性能は手法の説明にある人工星試験で評価します。

![生成した81天体の例の等級残差](assets/synthetic-photometry.png)

### 処理する画像と規模を選ぶ

まず入力ディレクトリから1画像を選びます。

```bash
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --plan
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --skip-plots
```

| オプション | 動作 |
|---|---|
| `--image NAME.fits` | 入力内のファイル名を完全一致で選択します。複数画像には繰り返し指定します。 |
| `--max-images N` | 選択ファイルを名前順に並べた先頭N画像を処理します。各画像は画像全体を対象に処理します。 |
| `--plan` | ヘッダーと参照表を検査し、選択ファイルと配列サイズを表示して、出力を作る前に終了します。 |
| `--skip-plots` | PNG診断図を省略し、測定・NPY配列・残差計算・要約を残します。 |
| `--max-detections N` | 各画像の初期候補を制限します。その後の残差検出で追加できるため、最終星表はN行を超える場合があります。 |

例えば`--image synthetic_18_L0_V01.fits`で、生成したチップ18画像を選べます。ver04はファイル名からチップ番号を読むので、チップ選択には`--image`を使います。上記PNG診断図が必要なら`--skip-plots`を付けずに実行してください。

計画表示では、float32の1画像配列と、保存する画像全体と同じ大きさの配列6個の要素に必要なバイト数を見積もります。フィット、一時配列、木構造、表、PSFには追加のメモリやディスクが必要です。画像を減らすと総作業量は減りますが、大きな画像を選べばその画像全体を扱う作業配列が必要です。初期候補の上限を変えると、測定に入る天体も変わります。

### 自分の入力を使う

ver04は`--data-dir`直下の`*.fits`を拡張1から読み、隣接する`<image-stem>_top1000.cat`を使います。参照表には画素位置、天球座標、等級を用意します。ファイル名、ヘッダー、座標規約、単独検査コマンドは[入力データ](docs/data-inputs.md)にあります。

競技FITS、提供された参照星表、フィット済みの競技WCS設定は別途用意します。合成例は生成画像と参照を用意します。別視野での較正と天体品質は、適切な参照星と人工星試験で評価してください。

### 処理の入口

| 入口 | 用途 |
|---|---|
| [ver04](scripts/run_0611ver04_pipeline.py) | 背景、経験的PSF、ピーク検出、明るい星の裾への対処、同時測光、残差検出、較正、品質層までの全工程 |
| [選別・出力](scripts/build_score_optimized_submission.py) | 利用者が用意するWCS較正を使い、既存の品質条件を適用して互換形式の測定値を出力 |
| [WCS比較](scripts/wcs_local_correction_v02.py)と[適用](scripts/apply_wcs_v02_to_recommended_catalogs.py) | 多項式天球モデルと局所残差補正を比較し、選択モデルを適用 |
| [検出](scripts/run_baseline_detection.py)、[PSF](scripts/run_psf_baseline.py)、[WCS](scripts/run_wcs_validation.py) | 初期の各段階を別々に実行して手法を調べる |
| [初期の単体ソルバー](scripts/solve_m31_dense_field.py) | 初期の開口・明るい星の裾を使う方法を実行 |

モジュール構成のスクリプトは個々の段階を、ver04は全工程を実行します。切り替えるときは[手法](docs/methods.md)と入力条件を確認してください。`configs/original_research_defaults.yaml`は初期モジュール構成のもので、ver04は独自の定数とコマンドライン指定を使います。

### リポジトリの構成

| フォルダー | 主な内容 |
| --- | --- |
| [scripts/](scripts/) | 処理パイプライン、入力検査、星表の選別・出力、作図のコマンド |
| [src/csst_m31/](src/csst_m31/) | 入力検査、メタデータ、ファイル入出力、実行オプション、背景・雑音推定、検出、PSF/WCS処理、作図、比較スコアのモジュール |
| [configs/](configs/) | 初期のモジュール構成で使った設定記録 |
| [docs/](docs/) | 入力条件、処理方法、星表の項目、参加と協力の記録、コードと星表の由来、検証、再利用の説明 |
| [assets/](assets/) | 星表と測光診断の図 |
| [tests/](tests/) | 生成したFITS画像・参照表と自動確認用のファイル |

公開星表はリポジトリのルートにあります。ルートの`build_score_optimized_submission.py`は`scripts/build_score_optimized_submission.py`を呼び出します。競技の入力画像と提供された参照星表は別途用意します。

後期の選別・出力には、対応する診断表と、その入力視野の較正が必要です。当時の選別条件は次のとおりです。

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10.0
```

すでに`ra_v02`と`dec_v02`を含む診断CSVは、`--calibrated-input`で渡して選別と列形式の変換を再適用できます。

### 手法を確認する

合成データの数値テストを実行します。

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_pipeline.py \
  -k background -k empirical -k held_out -k polynomial -k joint_fit -k selection -v
```

背景推定、検出、経験的PSFの正規化・較正、検証用に分けたWCS位置、局所残差補正、同時フィット、選別境界を確認します。[検証記録](docs/verification.md)に入力と結果があります。絞り込まずに実行するテストには、元の星表がローカルにある場合、その識別情報の確認も含まれます。

### プロジェクトへの参加と再利用

友人と協力してこのプロジェクトに取り組みました。本リポジトリでは星表、処理方法、診断資料を紹介しています。AIはコードの作成・確認と文書整理を補助しました。[参加・協力](docs/contributions.md)では参加の経緯を、[ソースの由来](docs/source-provenance.md)ではコードの由来を記録し、[再利用](docs/reuse.md)に貢献者の許可とデータ範囲を示しています。

---

<a id="chinese"></a>

# 中文

## CSST密集星场源检测与校准

从M31（仙女座星系）的CSST模拟图像中检测恒星，测量其位置和以星等表示的亮度。流程结合背景和噪声图、经验点扩散函数（PSF）、近邻源联合测光和残差源检测；亮星翼与像素坐标约定会影响最终筛选。

2026年5月至6月，我与朋友合作参加第二轮CSST科学数据挑战大赛。本仓库整理了星表、处理方法、诊断资料和可复现示例。

### 查看公开星表

[公开星表](final_submission_score_optimized_v04.csv)共557条：310条NUV、247条u。位置给出从1开始的图像像素坐标，以及以度为单位的ICRS天球坐标；`mag`为对应滤光片的校准星等，不同滤光片分别计数。检查保存结果及验证方式见[星表字段与来源](docs/published-catalog.md)。

![公开星表的天球位置和校准星等](assets/catalog-overview.png)

### 准备环境并运行示例

本地检查使用Python 3.14与[requirements.txt](requirements.txt)中的版本。从仓库根目录创建环境、安装依赖。macOS或Linux下运行：

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

生成含81个已知高斯源的512 × 512图像。先检查输入与规模，再处理到新目录：

```bash
python tests/make_fixture.py --output-dir runs/check-01/input
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04 --plan
python scripts/run_0611ver04_pipeline.py --data-dir runs/check-01/input --output-dir runs/check-01/ver04
```

计划模式检查FITS头和参考表，打印JSON；处理时，在拟合前检查加载的像素，然后将输入选择和选项写入`run_plan.json`。每次选新输出目录；已有目录会被拒绝，以免早期芯片结果混入导出。

该示例的完整ver04得到81个检测和80个成功联合拟合，最亮源被标为[方法说明](docs/methods.md)中的历史类似饱和分类。先用这些数量检查示例，再看输出：

| 运行目录内的文件 | 检查内容 |
|---|---|
| `summary_all_chips.json` | 完成的芯片、检测数量、校准诊断和导出数 |
| `chip18/chip18_0611_catalog.csv` | 位置、测光方法、拟合诊断与质量层 |
| `chip18/chip18_reference_diagnostics.csv` | 与给定参考星的比较 |
| `chip18/chip18_psf.npy`与`chip18/chip18_*image.npy` | PSF、拟合模型和残差数组 |
| `chip18/*.png` | 候选叠图、背景和噪声图、拟合比较 |
| `submission/*.csv` | ver04各质量层的导出 |

成功运行会打印摘要路径。若处理失败，保留部分文件用于诊断，修复提示的原因，再用新目录运行。

首次看图可先开`chip18/chip18_overlay_candidates_refs.png`，比较检测与参考位置，再看`chip18/chip18_mag_residual_vs_refmag.png`和`chip18/chip18_position_residual_vs_snr.png`校准诊断。位置残差为毫角秒，星等差为mag；比较使用给定的校准参考。生成高斯场景用于检验程序，密集星场恢复性能按方法说明中的人工星程序评价。

![生成的81源示例中的星等残差](assets/synthetic-photometry.png)

### 选择处理范围

先从输入目录选一幅图：

```bash
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --plan
python scripts/run_0611ver04_pipeline.py --data-dir /path/to/inputs --output-dir runs/one-image --max-images 1 --skip-plots
```

| 选项 | 作用 |
|---|---|
| `--image NAME.fits` | 按输入目录中的确切文件名选择，可重复指定多幅。 |
| `--max-images N` | 按文件名排序后处理所选列表的前N幅，每幅仍按完整图像方法处理。 |
| `--plan` | 检查头和参考表，打印所选文件与数组大小，在创建输出前退出。 |
| `--skip-plots` | 省略PNG诊断图，保留测量、NPY数组、残差计算和摘要。 |
| `--max-detections N` | 限制每图初始候选；残差阶段之后仍可加源，最终星表可能超过N行。 |

例如加`--image synthetic_18_L0_V01.fits`选择生成的芯片18图像。ver04从文件名读芯片标识，因此用`--image`选芯片；需要上述PNG诊断图时省略`--skip-plots`。

计划估计单幅float32图像数组和六个保存的全图数组中元素占用的字节；拟合、临时数组、树结构、表及PSF还会消耗额外内存或磁盘。减少图像数能降低总工作量，选中的大图仍需其工作数组。改变初始候选上限也会改变进入测量的源。

### 提供自己的输入

ver04直接读取`--data-dir`内的`*.fits`扩展1及相邻`<image-stem>_top1000.cat`。参考表提供像素位置、天球坐标与星等。文件名、头、坐标约定及独立输入检查命令见[输入说明](docs/data-inputs.md)。

竞赛FITS图像、所给参考星表和拟合的竞赛WCS设置需另行提供；合成示例自带生成图及参考。其他星场的校准与源质量应使用合适参考星和人工星测试评价。

### 处理入口

| 入口 | 用途 |
|---|---|
| [ver04流程](scripts/run_0611ver04_pipeline.py) | 完整背景、经验PSF、峰检测、亮星翼处理、联合测光、残差检测、校准与质量层流程 |
| [筛选与导出](scripts/build_score_optimized_submission.py) | 使用调用者提供的WCS校准，应用历史质量条件并导出兼容测量 |
| [WCS比较](scripts/wcs_local_correction_v02.py)与[应用](scripts/apply_wcs_v02_to_recommended_catalogs.py) | 比较多项式天球模型和局部残差修正，再应用选定模型 |
| [模块化检测](scripts/run_baseline_detection.py)、[PSF](scripts/run_psf_baseline.py)与[WCS](scripts/run_wcs_validation.py) | 分开运行早期阶段，检查单个方法 |
| [早期独立求解器](scripts/solve_m31_dense_field.py) | 运行早期孔径及亮星翼方法 |

模块化脚本运行单独阶段，ver04运行完整流程。切换时查看[方法说明](docs/methods.md)及输入要求。`configs/original_research_defaults.yaml`属于早期模块化分支；ver04使用自己的常量与命令行选项。

### 仓库目录

| 目录 | 主要内容 |
| --- | --- |
| [scripts/](scripts/) | 命令行处理流程、输入检查、星表筛选与导出、绘图工具 |
| [src/csst_m31/](src/csst_m31/) | 输入检查、元数据、文件读写、运行选项、背景与噪声估计、检测、PSF/WCS处理、绘图和比较评分模块 |
| [configs/](configs/) | 早期模块化分支使用的设置记录 |
| [docs/](docs/) | 输入要求、处理方法、星表字段、贡献说明、来源记录、验证与复用说明 |
| [assets/](assets/) | 星表和测光诊断图 |
| [tests/](tests/) | 生成的FITS图像、参考表样例和自动检查文件 |

公开星表位于仓库根目录。根目录的`build_score_optimized_submission.py`会调用`scripts/build_score_optimized_submission.py`。竞赛输入图像和提供的参考星表需另行提供。

后期筛选导出需要兼容诊断表及相应输入场的校准。历史筛选为：

```text
reliability_layer in {precision_core, bright_wing_good}
mag <= 20.0
psf_corr >= 0.8
nearest_neighbor_px >= 10.0
```

也可用`--calibrated-input`接收已含`ra_v02`和`dec_v02`的诊断CSV，重新应用筛选和列结构转换。

### 检查方法

运行合成数值测试：

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_pipeline.py \
  -k background -k empirical -k held_out -k polynomial -k joint_fit -k selection -v
```

这些检查覆盖背景估计、检测、经验PSF归一化与校准、留出WCS位置、局部残差修正、联合拟合和筛选边界。[验证记录](docs/verification.md)保留所测输入与结果。未筛选的完整测试还会在历史星表本地可用时核对是否为同一份历史星表。

### 贡献与复用

我与朋友合作参与了这个项目。本仓库介绍星表、处理方法和诊断资料。AI协助编写和检查代码、整理文档。[贡献说明](docs/contributions.md)与[代码来源](docs/source-provenance.md)记录这些工作，[复用说明](docs/reuse.md)交代贡献者许可和数据范围。
