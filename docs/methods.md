[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Processing methods and defaults

## Ver04 path

Ver04 estimates clipped background and RMS values on 128-pixel boxes, interpolates the grids, and forms a noise-normalized image. It combines peaks from the background-subtracted and normalized images, using Gaussian smoothing with sigma 1 pixel, a 3-pixel local-maximum window and an 8-pixel edge margin. The chip detection thresholds are 12, 11, 12 and 10 for chips 12, 13, 17 and 18.

The 31 x 31 empirical PSF is the median of normalized, isolated reference-star stamps. If fewer than five acceptable stamps remain, it uses a Gaussian fallback with sigma 1.6 pixels and records that fallback. NUV aperture radius is 1.5 pixels; other filters use 2.5. Ordinary sky annuli span 5 to 8 pixels. Bright-wing photometry uses radii 2.5 to 8, with sky radii 10 to 14.

Candidate positions are refined in brightness-ordered groups using residual images after subtracting selected brighter sources. Local joint photometry represents neighboring sources with shifted PSF templates and a constant background. It weights pixels by the RMS map, solves linear least squares and clips negative source coefficients to zero. The H0 diagnostic sets the fitted target coefficient to zero while keeping the other coefficients fixed. Interpret its delta-chi-square as a conditional fit diagnostic; detection significance requires separate calibration.

Residual-pass thresholds are 7, 6.5, 7 and 5.5 by chip; proposed new peaks must be at least 2 pixels from existing candidates. They are measured again on the original image and can receive joint photometry. Heuristic reliability layers use flux/error, PSF correlation, neighbor separation, bright-star distance and edges. `p_real_proxy` records an empirical quality score.

The main ver04 WCS model uses a degree-5 polynomial in a local sky-offset frame, with a seeded 70/30 reference split for a diagnostic, then refits on all references. Photometric zero points use sigma-clipped reference comparisons, with separate bright-wing calibration when enough matched stars are available. Reference reuse in calibration and diagnostics must be considered when interpreting error estimates.

## Final WCS v02 and selection

The later WCS v02 code maps zero-based pixels to small-field local RA*cos(dec)/Dec offsets in milliarcseconds. It compares global polynomials and inverse-distance-weighted nearest-neighbor corrections to training residuals. Deterministic interleaved folds provide the implemented validation. The saved configuration supplies the degree, quality mask and local correction settings used when refitting on all accepted references. The `clean` reference mask contains the original 9216 x 9232 image-bound assumptions.

The final export keeps `precision_core/bright_wing_good`, magnitude <= 20, PSF correlation >= 0.8 and nearest-neighbor distance >= 10 pixels. It applies WCS v02 and emits the submission fields, adding `_score_opt` to the internal source identifier. Tight selection traded recall for the quantities used in the project's evaluation. Internal scoring helpers in `src/csst_m31/scoring.py` implement a surrogate for method comparison.

## Modular baseline

The modular background stage uses Photutils Background2D, sigma clipping at 3, a median estimator and a 3-box filter. The command-line default box size is 256; the small-image verification passes 64 explicitly. DAOStarFinder uses FWHM 3 pixels and threshold 8 on the normalized image. Its output-column mapping supports both retained and newer centroid spellings.

The modular PSF stage selects bright isolated reference stars, subtracts stamp-border backgrounds, recenters and median-stacks unit-normalized stamps. It performs fixed-template flux estimates at supplied positions, followed by a clipped median zero point. Ver04 adds local joint fitting of neighboring sources. The WCS stage evaluates the header and fits TAN/SIP with iterative residual clipping; its reported fit residuals use the fit references.

## Observed limits and next checks

The ver04 saturation-like rule uses both 63000 ADU and 99.5% of the image maximum. On the small unsaturated fixture it labels the brightest source saturation-like. Calibrate that threshold against the detector before scientific reuse. Some fixture sources also give large joint chi-square per pixel; evaluate the measurement uncertainties with artificial stars that represent the intended scene and PSF.

The complete synthetic run exercised background, PSF, joint fitting and export, with no new residual-pass sources accepted under its default initial-candidate limit. Evaluate recovery in dense blends, saturation and faint sources with artificial-star tests. Record injection locations, matching radius, spatial hold-out regions and source-selection policy, then measure completeness, false positives and magnitude/position errors by brightness and crowding.

## Library references

The modular baseline uses [DAOStarFinder](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.detection.DAOStarFinder.html), [Background2D](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.background.Background2D.html) and [Astropy WCS fitting](https://docs.astropy.org/en/stable/api/astropy.wcs.utils.fit_wcs_from_points.html). Its detector maps both the older and current centroid column names to the output table's `x/y` fields.

## Processing modules

Ver04 and the modular baseline have separate inputs and defaults. The later WCS/export utilities use compatible measurement tables and caller-supplied calibration settings.

```mermaid
flowchart TD
  I[Local FITS and matching local reference table] --> V[run_0611ver04_pipeline.run_one_chip]
  V --> B[Background and RMS maps]
  V --> P[Reference-derived empirical PSF and WCS]
  B --> D[Raw and normalized candidate lists]
  P --> M[Candidate measurements]
  D --> M
  M --> J[Joint PSF photometry and residual recovery]
  J --> Z[Reference matching and zero points]
  Z --> O[Per-chip tables, arrays and diagnostic plots]
  O --> W[Optional WCS v02 comparison and refit]
  W --> E[Source selection and catalog export]
```

| Entry point | Inputs and processing | Outputs |
| --- | --- | --- |
| [make_fixture.py](../tests/make_fixture.py) | Generates a small Gaussian-star scene and corresponding reference inputs | FITS image and reference table for the README's ver04 command |
| [run_0611ver04_pipeline.py](../scripts/run_0611ver04_pipeline.py), `run_one_chip` | Reads a FITS image and its adjacent `_top1000.cat`; calls `fit_wcs_with_validation`, `build_empirical_psf`, `estimate_background_rms_map`, both candidate detectors and `merge_candidate_lists` | Per-chip PSF/background/RMS/normalized arrays and previews, followed by measurements |
| Same script, `measure_candidates`, `apply_joint_photometry`, `residual_pass_recovery` | Measures original-image candidates, fits neighboring PSF templates and checks a residual detection pass | Position/flux diagnostics, fit quality and residual-source flags; the method limits above apply |
| Same script, `match_reference`, `sigma_clipped_zero_point`, `write_catalog` | Matches local reference stars, estimates the photometric zero point and converts coordinates | Per-chip catalogs and diagnostic comparisons |
| [wcs_local_correction_v02.py](../scripts/wcs_local_correction_v02.py) | Compares polynomial sky models and local corrections using a supplied diagnostic reference table | Validation residuals and fitted model settings |
| [apply_wcs_v02_to_recommended_catalogs.py](../scripts/apply_wcs_v02_to_recommended_catalogs.py) | Applies a caller-supplied compatible WCS configuration and selection to local tables | Coordinate exports using the supplied model |
| [background.py](../src/csst_m31/background.py), [detection.py](../src/csst_m31/detection.py), [psf.py](../src/csst_m31/psf.py), [wcsfit.py](../src/csst_m31/wcsfit.py) | Modular baseline functions for background, DAO detection, empirical PSF measurement and astrometric fitting | Separate entry points for investigating individual methods |
| [io.py](../src/csst_m31/io.py), [visualization.py](../src/csst_m31/visualization.py), [scoring.py](../src/csst_m31/scoring.py) | Local input/schema handling, diagnostic plots and internal surrogate scoring | Tables, plots and internal comparison scores |

Inspect the maps, normalized images, PSF arrays and reference diagnostics between stages. Keep the reference selection and validation split with each comparison: both affect the interpretation of WCS and photometric residuals.

---

<a id="japanese"></a>

# 日本語

## 処理方法と既定値

### ver04の処理

ver04は128画素のボックスでクリッピングを用いた背景とRMSを推定し、格子を補間して、雑音で正規化した画像を作ります。背景を引いた画像と正規化画像から検出したピークを結合します。平滑化はsigma 1画素のGaussian、局所最大値の窓は3画素、画像端の余白は8画素です。チップ12、13、17、18の検出しきい値は、それぞれ12、11、12、10です。

31 × 31画素の経験的PSFは、孤立した参照星の切り出し画像を正規化し、その中央値から作ります。適切な画像が5枚未満の場合はsigma 1.6画素のGaussianに切り替え、その使用を記録します。NUVの測光開口半径は1.5画素、他のフィルターでは2.5画素です。通常の空の背景を測る環は半径5〜8画素、明るい星の裾を用いた測光は半径2.5〜8画素、背景の環は10〜14画素です。

候補を明るさ順のグループに分け、選択した明るい天体を引いた残差画像で位置を調整します。局所的な同時測光では、近傍天体を位置をずらしたPSFテンプレートと一定背景で表します。RMSマップで画素を重み付けし、線形最小二乗で解いて、負の天体係数を0にします。`H0`診断は、他の係数を固定したまま対象天体の係数を0にするものです。そのdelta-chi-squareは条件付きのフィット診断量として解釈してください。検出の有意性には別の較正が必要です。

残差段階のしきい値は、チップ順に7、6.5、7、5.5です。追加するピークは既存候補から2画素以上離れている必要があります。追加候補を元画像で再測定し、同時測光の対象にすることもできます。経験則による品質層は、フラックスと誤差の比、PSF相関、近傍天体との距離、明るい星との距離、画像端を使います。`p_real_proxy`は経験的な品質スコアです。

ver04の主なWCSモデルは、局所的な天球のずれを表す座標で5次多項式を使います。乱数seedを指定した参照データの70/30分割で診断した後、全参照で再フィットします。測光零点はsigma clippingした参照比較から求め、対応星が十分な場合は明るい星の裾の較正を別に行います。誤差を読む際には、較正と診断で参照を再利用していることを考慮してください。

### 最終WCS v02と選別

後期のWCS v02は、0始まりの画素を小視野の局所RA*cos(dec)/Decオフセットへ変換し、単位にミリ秒角を使います。大域的な多項式と、学習参照の残差に対する距離の逆数で重み付けした近傍補正を比較します。検証では、参照を決めた順序で交互に割り当てた分割を使います。保存設定は、採用した全参照への再フィットに使う次数、品質マスク、局所補正を指定します。`clean`参照マスクには、元画像9216 × 9232画素の境界を仮定した条件があります。

最終出力は`precision_core/bright_wing_good`を保ち、等級<=20、PSF相関>=0.8、近傍距離>=10画素を要求します。WCS v02を適用して提出用フィールドを出力し、内部のsource IDに`_score_opt`を付けます。厳しい選別により、回収率とプロジェクトの評価で用いる量との間にトレードオフが生じました。`src/csst_m31/scoring.py`の内部スコアは、手法比較のための代理評価です。

### モジュール構成の基準処理

背景処理はPhotutilsのBackground2D、3σのクリッピング、中央値推定、3ボックスのフィルターを使います。コマンドライン既定のボックスサイズは256で、小画像の確認では64を指定しています。DAOStarFinderは正規化画像にFWHM 3画素、しきい値8を使います。出力列の対応付けは、新旧両方の重心列名に対応します。

PSF処理では明るく孤立した参照星を選び、切り出し画像の端から背景を引いて中心をそろえ、和を1に正規化した画像の中央値を取ります。指定位置で固定テンプレートによるフラックスを求め、クリッピングを行った中央値から零点を決めます。ver04では近傍天体の局所同時フィットを追加しています。WCS段階はヘッダーを評価し、残差を反復的にクリッピングしてTAN/SIPをフィットします。報告するフィット残差はフィットに使った参照に対する値です。

### 実際に見られた制限と次の確認

ver04の飽和に似た分類には、63000 ADUと画像最大値の99.5%を使います。飽和していない小さな生成例でも、最も明るい天体がその分類になります。科学的に再利用する際は、検出器に合わせてこのしきい値を較正してください。生成例の一部では画素当たりの同時フィットchi-squareも大きくなるため、対象の画像とPSFを表す人工星で測定不確かさを評価してください。

合成例の全工程で背景、PSF、同時フィット、出力を通しましたが、既定の初期候補数では残差段階の新規天体は採用されませんでした。密集した重なり、飽和、暗い天体の回収を人工星試験で調べてください。注入位置、照合半径、空間的に分けた検証領域、天体選択方針を記録し、明るさと混雑度ごとに完全性、偽検出、等級・位置誤差を測ります。

### ライブラリの参照資料

モジュール構成の処理は[DAOStarFinder](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.detection.DAOStarFinder.html)、[Background2D](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.background.Background2D.html)、[AstropyのWCSフィット](https://docs.astropy.org/en/stable/api/astropy.wcs.utils.fit_wcs_from_points.html)を使います。検出器は新旧両方の重心列名を出力表の`x/y`に対応させます。

### 処理モジュール

ver04とモジュール構成の基準処理は、入力と既定値が異なります。後期のWCS・出力プログラムは、対応する測定表と利用者が用意する較正設定を使います。

```mermaid
flowchart TD
  I[ローカルFITSと対応する参照表] --> V[run_0611ver04_pipeline.run_one_chip]
  V --> B[背景とRMSマップ]
  V --> P[参照から得た経験的PSFとWCS]
  B --> D[非正規化と正規化画像の候補一覧]
  P --> M[候補の測定]
  D --> M
  M --> J[同時PSF測光と残差からの追加検出]
  J --> Z[参照との照合と零点]
  Z --> O[チップ別の表 配列 診断図]
  O --> W[任意のWCS v02比較と再フィット]
  W --> E[天体選別と星表出力]
```

| 入口 | 入力と処理 | 出力 |
|---|---|---|
| [make_fixture.py](../tests/make_fixture.py) | Gaussian星の小さな画像と対応する参照入力を生成 | READMEのver04コマンドで使うFITSと参照表 |
| [run_0611ver04_pipeline.py](../scripts/run_0611ver04_pipeline.py)、`run_one_chip` | FITSと隣接する`_top1000.cat`を読み、`fit_wcs_with_validation`、`build_empirical_psf`、`estimate_background_rms_map`、両候補検出器と`merge_candidate_lists`を実行 | チップ別PSF・背景・RMS・正規化配列とプレビュー、その後に測定 |
| 同スクリプトの`measure_candidates`、`apply_joint_photometry`、`residual_pass_recovery` | 元画像の候補測定、近傍PSFテンプレートのフィット、残差検出 | 位置・フラックスの診断、フィット品質、残差天体フラグ。上記の手法の制限が適用 |
| 同スクリプトの`match_reference`、`sigma_clipped_zero_point`、`write_catalog` | 局所参照との照合、測光零点の推定、座標変換 | チップ別星表と診断比較 |
| [wcs_local_correction_v02.py](../scripts/wcs_local_correction_v02.py) | 提供された診断用参照表で多項式天球モデルと局所補正を比較 | 検証残差とフィット済み設定 |
| [apply_wcs_v02_to_recommended_catalogs.py](../scripts/apply_wcs_v02_to_recommended_catalogs.py) | 利用者が用意する対応WCS設定と選別をローカル表に適用 | 指定モデルによる座標出力 |
| [background.py](../src/csst_m31/background.py)、[detection.py](../src/csst_m31/detection.py)、[psf.py](../src/csst_m31/psf.py)、[wcsfit.py](../src/csst_m31/wcsfit.py) | 背景、DAO検出、経験的PSF測定、位置較正のモジュール | 個々の手法を調べる独立した入口 |
| [io.py](../src/csst_m31/io.py)、[visualization.py](../src/csst_m31/visualization.py)、[scoring.py](../src/csst_m31/scoring.py) | ローカル入力と表形式、診断描画、内部代理スコア | 表、図、内部比較スコア |

各段階の間でマップ、正規化画像、PSF配列、参照診断を確認してください。参照の選択と検証用分割を各比較に残します。どちらもWCSと測光残差の解釈に影響します。

---

<a id="chinese"></a>

# 中文

## 处理方法与默认值

### ver04流程

ver04在128像素盒内剔除离群值后估计背景和RMS，插值网格并生成噪声归一化图像，合并背景扣除图和归一化图中的峰。使用sigma为1像素的高斯平滑、3像素局部极大窗口和8像素边缘余量。芯片12、13、17、18的检测阈值依次为12、11、12、10。

31 × 31经验PSF由归一化的孤立参考星小图取中位数构成。若合格小图少于五个，采用sigma为1.6像素的高斯后备模型，并记录该情况。NUV测光孔径半径1.5像素，其他滤光片2.5像素；通常天空背景环半径5至8像素。亮星翼测光使用2.5至8像素，背景半径10至14像素。

候选位置按亮度顺序分组，在扣除所选较亮源后的残差图上细化。局部联合测光以平移的PSF模板和常数背景表示近邻源，用RMS图给像素加权，求解线性最小二乘，并把负源系数截为0。`H0`诊断将目标系数设为0、固定其他系数，其delta-chi-square应解释为条件拟合诊断量；检出显著性需要另行校准。

残差轮阈值按芯片依次为7、6.5、7、5.5，新峰与已有候选须至少相距2像素。它们会在原图重新测量，也可以进行联合测光。启发式可靠性层使用通量与误差之比、PSF相关、近邻间距、亮星距离和边缘条件；`p_real_proxy`记录经验质量分。

主ver04 WCS模型在局部天球偏移坐标中使用5阶多项式，用固定随机种子的70/30参考划分进行诊断，再用全部参考重新拟合。测光零点来自sigma截断后的参考比较，匹配星足够时对亮星翼单独校准。解释误差估计时应考虑校准和诊断重复使用参考数据的影响。

### 最终WCS v02与筛选

后期WCS v02将从0开始的像素映射为小视场局部RA*cos(dec)/Dec偏移，单位为毫角秒；比较全局多项式与对训练残差进行反距离加权的近邻修正。验证按固定方式将参考记录交错分组。保存配置提供在全部合格参考上重新拟合时使用的阶数、质量掩码和局部修正设置。`clean`参考掩码含原9216 × 9232图像边界假设。

最终导出保留`precision_core/bright_wing_good`，要求星等<=20、PSF相关>=0.8、近邻距离>=10像素，应用WCS v02并输出提交字段，在内部源标识后加`_score_opt`。严格筛选在召回率与项目评价所用量之间作了取舍；`src/csst_m31/scoring.py`中的内部辅助评分是用于方法比较的代理指标。

### 模块化基线

模块化背景阶段使用Photutils Background2D、阈值3的sigma截断、中位数估计和3盒滤波。命令行默认盒大小256，小图验证显式使用64。DAOStarFinder在归一化图上使用FWHM 3像素、阈值8；输出列映射支持保留的旧重心列名和新版列名。

模块化PSF阶段选择明亮孤立参考星，减去小图边框背景、重新定心，对总和归一为1的小图取中位堆叠；在给定位置进行固定模板通量估计，再用截断中位数计算零点。ver04增加了近邻源局部联合拟合。WCS阶段评价头部，用迭代残差截断拟合TAN/SIP；报告的拟合残差使用拟合参考星。

### 已观察到的限制与后续检查

ver04的类似饱和规则同时使用63000 ADU和图像最大值的99.5%。在未饱和的小型示例中，最亮源也被标为类似饱和。科学复用前应按探测器校准该阈值。部分示例源的每像素联合chi-square也较大，应使用代表目标场景与PSF的人工星评价测量不确定度。

完整合成运行覆盖背景、PSF、联合拟合和导出；默认初始候选上限下没有接受新的残差轮源。应以人工星试验评价密集混叠、饱和与暗源恢复，记录注入位置、匹配半径、空间留出区域和源筛选策略，再按亮度与拥挤程度测量完备性、假阳性和星等/位置误差。

### 库参考资料

模块化基线使用[DAOStarFinder](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.detection.DAOStarFinder.html)、[Background2D](https://docs.astropy.org/projects/photutils/en/stable/api/photutils.background.Background2D.html)和[Astropy WCS拟合](https://docs.astropy.org/en/stable/api/astropy.wcs.utils.fit_wcs_from_points.html)。检测器把新旧重心列名映射为输出表的`x/y`。

### 处理模块

ver04与模块化基线有各自的输入及默认值；后期WCS、导出工具使用兼容测量表和调用者提供的校准设置。

```mermaid
flowchart TD
  I[本地FITS及匹配的参考表] --> V[run_0611ver04_pipeline.run_one_chip]
  V --> B[背景与RMS图]
  V --> P[参考星得到的经验PSF与WCS]
  B --> D[未归一化与归一化候选列表]
  P --> M[候选测量]
  D --> M
  M --> J[联合PSF测光与残差检出]
  J --> Z[参考匹配与零点]
  Z --> O[各芯片表 数组 诊断图]
  O --> W[可选WCS v02比较与重拟合]
  W --> E[源筛选和星表导出]
```

| 入口 | 输入与处理 | 输出 |
|---|---|---|
| [make_fixture.py](../tests/make_fixture.py) | 生成小型高斯星图及对应参考输入 | README ver04命令用的FITS和参考表 |
| [run_0611ver04_pipeline.py](../scripts/run_0611ver04_pipeline.py)、`run_one_chip` | 读取FITS和相邻`_top1000.cat`，调用`fit_wcs_with_validation`、`build_empirical_psf`、`estimate_background_rms_map`、两种候选检测和`merge_candidate_lists` | 各芯片PSF、背景、RMS、归一化数组和预览，再进入测量 |
| 同脚本`measure_candidates`、`apply_joint_photometry`、`residual_pass_recovery` | 测量原图候选，拟合邻近PSF模板并检查残差检测轮 | 位置/通量诊断、拟合质量、残差源标记；仍受上面的方法条件限制 |
| 同脚本`match_reference`、`sigma_clipped_zero_point`、`write_catalog` | 匹配局部参考星、估计测光零点并转换坐标 | 各芯片星表与诊断比较 |
| [wcs_local_correction_v02.py](../scripts/wcs_local_correction_v02.py) | 用提供的诊断参考表比较多项式天球模型与局部修正 | 验证残差与拟合模型设置 |
| [apply_wcs_v02_to_recommended_catalogs.py](../scripts/apply_wcs_v02_to_recommended_catalogs.py) | 将调用者提供的兼容WCS配置和筛选应用于本地表 | 使用所给模型的坐标导出 |
| [background.py](../src/csst_m31/background.py)、[detection.py](../src/csst_m31/detection.py)、[psf.py](../src/csst_m31/psf.py)、[wcsfit.py](../src/csst_m31/wcsfit.py) | 背景、DAO检测、经验PSF测量和天体位置拟合的模块化函数 | 用于检查各方法的独立入口 |
| [io.py](../src/csst_m31/io.py)、[visualization.py](../src/csst_m31/visualization.py)、[scoring.py](../src/csst_m31/scoring.py) | 本地输入与数据表结构处理、诊断图与内部代理评分 | 表、图和内部比较分数 |

阶段间查看各图、归一化图像、PSF数组和参考诊断，保存每次比较的参考选择和验证划分；二者都会影响WCS与测光残差的解释。
