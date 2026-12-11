[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Data inputs

The generated fixture supplies an image and matching references. For another field, provide the FITS image and reference table in the layout below.

## Ver04 and the standalone solver

Place each image and its matching reference catalog in the same directory:

```text
input/
  example_18_L0_V01.fits
  example_18_L0_V01_top1000.cat
```

The image is read from FITS extension 1. Its header supplies `FILTER`. The filename must retain the chip as the third token from the end when split on underscores. Reference text starts with a `#` line containing whitespace-separated column names. Required columns for the complete ver04 path include `xImage`, `yImage`, `ra_orig`, `dec_orig` and `mag`. The challenge reference format can contain additional columns.

Place the image files directly in the input directory, with the `.fits` suffix. For ver04, select one image per chip in each run: filenames mapping to the same `chip<name>` output directory are rejected. Use separate runs for additional exposures of the same chip.

`xImage/yImage` are one-based. NumPy image indices and the modular detector's `x/y` are zero-based. The final WCS v02 application subtracts one before evaluating its model. Sky coordinates are in degrees and local residual calculations use milliarcseconds.

## Check the inputs before fitting

```bash
python scripts/check_inputs.py --data-dir /path/to/inputs
python scripts/check_inputs.py --data-dir /path/to/inputs --image example_18_L0_V01.fits --scan-pixels --json
```

The default check reads FITS extension 1 metadata and the reference rows. It reports missing files, unsuitable image dimensions, truncated uncompressed image data, missing columns and invalid reference values, with the affected file and a suggested action. It checks the selected files; other images in the directory can be handled in a later run.

Use `--scan-pixels` to read the selected pixels in blocks and count NaN or Inf values, including values that overflow when converted to ver04's float32 representation. Normal processing performs the same value check on its loaded image before fitting. Prepare a calibrated input copy with documented bad-pixel treatment when this check fails.

The standalone checker returns exit status 2 for errors. Warnings identify conditions to review, such as sparse references, missing filter metadata or reference positions outside the image. The existing PSF fallback, reference selection and calibration thresholds still apply during processing. Evaluate the fit diagnostics against your reference data after the run.

Use the pipeline's `--plan` to inspect the selected images, header shapes and array sizes. Run into a new output directory after resolving any errors. If computation fails partway through, retain the partial directory for diagnosis and choose a new destination for the next run.

## Modular stages

`run_baseline_detection.py`, `run_psf_baseline.py` and `run_wcs_validation.py` accept separate `--image-dir` and `--catalog-dir` arguments. Reference filenames must match `*_<chip>_*_top1000.cat`. The FITS loader selects the first image-like HDU by default. WCS validation also needs usable image-header WCS keywords.

The PSF stage consumes the detection CSVs from the detection stage. Pass `--detection-dir` explicitly when choosing a new output location. Give each stage explicit output paths for a new run.

## Final selection and WCS v02

The raw final-selection path expects `chip*/chip*_0611_catalog.csv`, the ver04 outputs containing `source_id`, `chip`, `filter`, `xImage`, `yImage`, `mag`, `reliability_layer`, `psf_corr` and `nearest_neighbor_px`. It also requires reference catalogs and the saved per-chip `wcs_v02_best_by_chip.json`.

Each WCS configuration entry is keyed by chip as a string and contains `quality_mode`, `degree`, `model`, `knn_k`, `knn_power`, `rms_mas` and `p95_mas`. These describe the selected model and its validation metrics. Keep the configuration with its corresponding evaluation.

To perform that search on supplied references, use `scripts/wcs_local_correction_v02.py --catalog-dir ... --chips 12,13,17,18 --out-dir ... --fig-dir ... --report ...`. It writes the model grid, chosen configuration and validation residuals. Interleaved K-fold validation is implemented in that script; spatial generalization requires an additional spatially separated evaluation.

A calibrated diagnostic CSV may instead enter via `--calibrated-input`. Supply measured positions already calibrated into `ra_v02/dec_v02`.

Use the per-chip WCS configuration from your corresponding model-selection run. The historical evaluation used degree 6 and local corrections for all four chips, with chip-specific quality masks and neighbor settings. Its diagnostic `knn_radius` fields used the Python JSON `NaN` spelling; Python's `json` reader accepts it, and the application leaves that field unused. Model-selection metrics describe validation against the supplied reference catalogs.

## Historical configuration file

`configs/original_research_defaults.yaml` records the earlier modular branch's background box size, PSF size and proposed quality limits. The scripts use their own command-line defaults. Change the relevant CLI options when running them; editing this historical YAML alone leaves their behavior unchanged. See [methods](methods.md) for the ver04 constants.

---

<a id="japanese"></a>

# 日本語

## 入力データ

生成例には画像と対応する参照データが含まれます。別の視野では、次の配置でFITS画像と参照星表を用意してください。

### ver04と単体ソルバー

画像と対応する参照星表は同じディレクトリに置きます。

```text
input/
  example_18_L0_V01.fits
  example_18_L0_V01_top1000.cat
```

画像はFITSの拡張1から読みます。フィルター情報はヘッダーの`FILTER`から読みます。ファイル名をアンダースコアで分けたとき、末尾から数えて第3要素がチップ番号になる命名を保ってください。参照テキストは、空白区切りの列名を持つ`#`行で始めます。ver04の全工程に必要な列は`xImage`、`yImage`、`ra_orig`、`dec_orig`、`mag`です。競技の参照形式には追加の列が含まれる場合があります。

`.fits`画像を入力ディレクトリの直下に置きます。ver04では1回の実行につき、各チップから1画像を選んでください。同じ`chip<name>`出力先に対応する複数ファイルは拒否します。同じチップの別の露出は、実行を分けて処理してください。

`xImage/yImage`は1始まりです。NumPyの画像添字とモジュール検出器の`x/y`は0始まりです。最終段階のWCS v02適用では、座標から1を引いてモデルを評価します。天球座標は度、局所残差はミリ秒角です。

### フィット前の入力検査

```bash
python scripts/check_inputs.py --data-dir /path/to/inputs
python scripts/check_inputs.py --data-dir /path/to/inputs --image example_18_L0_V01.fits --scan-pixels --json
```

通常の検査はFITS拡張1のメタデータと参照表の行を読みます。欠損ファイル、不適切な画像次元、非圧縮画像データの途切れ、欠けた列、無効な参照値について、対象ファイルと対処を示します。検査対象は選択したファイルで、ディレクトリ内の他画像は後から処理できます。

`--scan-pixels`を指定すると、選択画像をブロックごとに読み、NaN・Infを数えます。ver04のfloat32へ変換したときのオーバーフローも対象です。通常の処理でも、読み込んだ画像をフィット前に同じ方法で検査します。失敗した場合は、不良画素の処理方法を記録した較正済みの入力コピーを用意してください。

単独検査プログラムはエラー時に終了ステータス2を返します。警告は、参照が少ない、フィルター情報がない、参照位置が画像外といった確認事項を示します。処理中は既存のPSF代替処理、参照選択、較正のしきい値が引き続き使われます。実行後に、参照データに照らしてフィットの診断量を確認してください。

パイプラインの`--plan`で、選択画像、ヘッダーの形状、配列サイズを確認できます。エラーを解消してから新しい出力先で実行します。途中で計算が失敗した場合は部分出力を診断用に残し、次の実行では別の出力先を選んでください。

### モジュールごとの処理

`run_baseline_detection.py`、`run_psf_baseline.py`、`run_wcs_validation.py`は、別々の`--image-dir`と`--catalog-dir`を受け取ります。参照ファイル名は`*_<chip>_*_top1000.cat`に一致する必要があります。FITS読み込みは、既定では最初に見つかる画像形式のHDUを選びます。WCS検証には、画像ヘッダー内の利用可能なWCSキーワードも必要です。

PSF処理は、検出段階が出力したCSVを使います。新しい出力場所を選ぶ際は`--detection-dir`を明示し、各段階に新規実行用の出力パスを指定してください。

### 最終選別とWCS v02

元の測定表から最終選別を行う経路は、ver04の出力`chip*/chip*_0611_catalog.csv`を使います。必要な列は`source_id`、`chip`、`filter`、`xImage`、`yImage`、`mag`、`reliability_layer`、`psf_corr`、`nearest_neighbor_px`です。参照星表と、チップ別の保存設定`wcs_v02_best_by_chip.json`も必要です。

WCS設定は文字列のチップ番号をキーとし、各項目に`quality_mode`、`degree`、`model`、`knn_k`、`knn_power`、`rms_mas`、`p95_mas`を含みます。これらは選択したモデルと検証指標です。設定と対応する評価を一緒に残してください。

参照データでモデルを選ぶには、`scripts/wcs_local_correction_v02.py --catalog-dir ... --chips 12,13,17,18 --out-dir ... --fig-dir ... --report ...`を使います。モデルの候補一覧、選んだ設定、検証残差を出力します。このスクリプトには交互に割り当てるK分割検証が実装されています。空間的な汎化を調べるには、領域を分離した追加評価が必要です。

すでに較正済みの診断CSVは、`--calibrated-input`から渡せます。測定位置が`ra_v02/dec_v02`へ較正されている表を用意してください。

対応するモデル選択実行で得た、チップ別WCS設定を使います。当時の評価は4チップとも6次多項式と局所補正を使い、品質マスクと近傍設定はチップごとに選びました。診断項目`knn_radius`にはPython JSONの`NaN`表記があり、Pythonの`json`は読み込めます。適用処理はこの項目を使いません。モデル選択指標は、提供された参照星表に対する検証を表します。

### 以前の設定ファイル

`configs/original_research_defaults.yaml`は、初期のモジュール構成における背景ボックス、PSFサイズ、品質条件案の記録です。スクリプトにはそれぞれのコマンドライン既定値があります。実行時に該当するオプションを変更してください。この以前のYAMLだけを編集しても、スクリプトの動作は変わりません。ver04の定数は[手法の説明](methods.md)を参照してください。

---

<a id="chinese"></a>

# 中文

## 输入数据

生成示例提供图像及匹配的参考数据。处理另一片星场时，按下列布局准备FITS图像与参考星表。

### ver04与独立求解器

将每幅图像与对应参考星表放在同一目录：

```text
input/
  example_18_L0_V01.fits
  example_18_L0_V01_top1000.cat
```

图像从FITS扩展1读取，头部提供`FILTER`。文件名按下划线分割后，倒数第3个部分必须保留芯片标识。参考文本以`#`行开头，包含空白分隔的列名；完整ver04流程至少需要`xImage`、`yImage`、`ra_orig`、`dec_orig`和`mag`。竞赛参考格式可以有其他列。

将后缀`.fits`的图像直接放在输入目录内。每次ver04运行，每个芯片选择一幅图；映射到同一个`chip<name>`输出目录的重复文件会被拒绝。同一芯片的其他曝光应分次运行。

`xImage/yImage`从1开始，NumPy图像索引和模块化检测器的`x/y`从0开始。最终应用WCS v02前会减1再计算模型。天球坐标单位为度，局部残差单位为毫角秒。

### 拟合前检查输入

```bash
python scripts/check_inputs.py --data-dir /path/to/inputs
python scripts/check_inputs.py --data-dir /path/to/inputs --image example_18_L0_V01.fits --scan-pixels --json
```

默认检查读取FITS扩展1元数据和参考表记录，报告缺失文件、不合适的图像维数、截断的非压缩图像数据、缺列和无效参考值，并给出文件与处理建议。检查仅针对所选文件，目录内其他图像可以以后再处理。

`--scan-pixels`分块读取所选像素，统计NaN、Inf，包括转换为ver04使用的float32时溢出的值。正常处理也会在拟合前对已加载图像做相同检查。若不通过，应准备校准后的输入副本，并记录坏像素处理方式。

独立检查器遇错返回退出状态2。警告指出需要审视的条件，例如参考星稀少、滤光片元数据缺失、参考位置超出图像。处理时仍沿用既有PSF后备方案、参考筛选与校准阈值；运行后需对照参考数据检查拟合诊断量。

用流程的`--plan`查看所选图像、头部形状与数组大小。解决错误后选择新目录运行；若中途计算失败，保留部分目录用于诊断，下一次改用新目的地。

### 模块化阶段

`run_baseline_detection.py`、`run_psf_baseline.py`和`run_wcs_validation.py`分别接受`--image-dir`与`--catalog-dir`。参考文件名须匹配`*_<chip>_*_top1000.cat`。FITS加载器默认选择第一个图像型HDU；WCS验证还需要可用的图像头WCS关键词。

PSF阶段读取检测阶段输出的CSV。改选输出位置时，应显式传入`--detection-dir`，并为新运行的各阶段指定输出路径。

### 最终筛选与WCS v02

从原测量表进入最终筛选时，需要ver04输出`chip*/chip*_0611_catalog.csv`，含`source_id`、`chip`、`filter`、`xImage`、`yImage`、`mag`、`reliability_layer`、`psf_corr`和`nearest_neighbor_px`，还需参考星表及保存的各芯片`wcs_v02_best_by_chip.json`。

每个WCS配置项以字符串形式的芯片标识为键，包含`quality_mode`、`degree`、`model`、`knn_k`、`knn_power`、`rms_mas`和`p95_mas`，描述选中模型及验证指标。配置应与对应评价一同保存。

在提供的参考数据上进行模型选择，使用`scripts/wcs_local_correction_v02.py --catalog-dir ... --chips 12,13,17,18 --out-dir ... --fig-dir ... --report ...`。它输出模型网格、选定配置与验证残差。脚本实现交错K折验证；评估空间泛化还需要按空间分离的额外检验。

已校准的诊断CSV也可通过`--calibrated-input`进入，提供已校准为`ra_v02/dec_v02`的测量位置。

使用对应模型选择运行的各芯片WCS配置。当时四个芯片均采用6阶多项式和局部修正，质量掩码与近邻设置按芯片选择。诊断字段`knn_radius`使用Python JSON的`NaN`拼写，Python的`json`读取器可接受，应用程序不使用该字段。模型选择指标描述对提供参考星表的验证。

### 历史配置文件

`configs/original_research_defaults.yaml`记录早期模块化分支的背景盒大小、PSF尺寸及拟议质量阈值。各脚本使用自己的命令行默认值，运行时应修改相关CLI选项；只编辑这个历史YAML不会改变程序行为。ver04常量见[方法说明](methods.md)。
