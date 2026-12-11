[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Local verification

Local verification date: 2026-12-07. Runtime: Python 3.14; exact direct dependency versions are recorded in `requirements.txt`.

The numerical suite passed checks of background estimation, DAO centroids against injected positions, empirical PSF normalization and zero point, WCS fitting on held-out positions, polynomial/local residual calculations, ver04 detection and a joint fit of overlapping PSF templates, and final selection boundaries. A separate local check verified the historical catalog's checksum and schema.

The 512 × 512 fixture has 81 known Gaussian sources. Command-line runs completed for modular detection, PSF photometry, WCS validation, the complete ver04 pipeline and the earlier standalone solver. The modular detector found 81 sources; after the reference-minus-one coordinate adjustment, its reference match RMS was about 0.00652 pixels. The PSF baseline used 21 stamps and its reference calibration RMS was about 0.00633 mag on this constructed field.

The full ver04 run produced 81 detections, 80 successful joint fits and one saturation-like classification; no new residual-pass sources were accepted. That classification exposes the historical maximum-relative threshold described in the method notes.

Local exporter checks used both a newly generated candidate table with synthetic reference/WCS inputs and a historical diagnostic table with already calibrated coordinates. Reapplying selection to the historical table produced 557 records with matching source IDs and filters, and exact numeric equality in every submission column under the recorded pandas version. Its WCS and photometry came from the saved diagnostic table. The historical CSV remained byte-for-byte unchanged.

The published catalog has 557 rows with unique source IDs and finite numeric fields: 310 NUV and 247 u entries. Its checksum and field definitions are in [published catalog](published-catalog.md). To count individual stars across filters, match their sky positions.

For scientific evaluation on a new crowded field, run artificial-star completeness and contamination checks and compare against independent positions and magnitudes. The checks above used the generated scene and saved tables.

## Usage checks, 2026-12-08

The same 512 × 512 fixture was processed before and after the input and run-option changes. All 25 original output files, including numerical arrays, tables, summaries and PNGs, were byte-identical. A run with `--skip-plots` omitted its 10 PNGs and retained identical numerical files. The pipeline still returned 81 detections and 80 successful joint fits.

Command-line checks verified that missing or empty input directories, invalid selections and non-positive limits fail before creating outputs. An existing output directory remained unchanged. Planning selected one valid image without reading a second malformed input or creating the planned output directory. The plan reported 1,048,576 bytes per float32 image array and 6,291,456 bytes of elements across the six saved full-image arrays.

The input checker was exercised with constructed FITS and reference files, including missing HDUs, incomplete image data, malformed reference rows and non-finite pixel values. The resource-option tests cover literal file selection, positive limits and array-size calculations. Run the usage tests with:

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_usage_cli.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_input_checks.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_run_options.py -v
```

The image-count option changes the number of complete images processed. The initial detection limit has a different effect: on the fixture, setting it to 5 allowed the residual stage to add 76 sources, returning 81 rows in total.

## Example and figure checks, 2026-12-10

A fresh Python 3.14 environment installed the dependencies in `requirements.txt` and passed `pip check`. The README example again produced 81 detections and 80 successful joint fits. The usage, input, resource and selected numerical tests passed.

The updated scatter plots add ticks and units while retaining the original percentile limits and sampling. All 15 non-PNG outputs from the example were byte-identical before and after the plotting change. The published catalog retained its checksum and 557 rows. Its overview uses shared magnitude bins for NUV and u.

---

<a id="japanese"></a>

# 日本語

## ローカルでの確認

確認日：2026年12月7日。Python 3.14を使い、直接の依存パッケージの正確なバージョンを`requirements.txt`に記録しています。

数値テストでは、背景推定、注入した位置に対するDAO重心、経験的PSFの正規化と零点、検証用に取り分けた位置でのWCSフィット、多項式・局所残差の計算、ver04検出と重なったPSFテンプレートの同時フィット、最終選別の境界条件を確認しました。別のローカル検査で、元の星表のチェックサムと列形式も確認しました。

512 × 512画素の例には、既知のGaussian天体81個があります。コマンドラインで、モジュールごとの検出、PSF測光、WCS検証、ver04の全工程、初期の単体ソルバーが完了しました。モジュール検出器は81天体を検出し、参照座標から1を引いた後の照合RMSは約0.00652画素でした。PSF基準処理は21枚の切り出し画像を使い、この生成視野での参照較正RMSは約0.00633 magでした。

ver04の全工程では、検出81、同時フィット成功80、飽和に似た分類1となり、残差段階の新規天体は採用されませんでした。この分類で、手法の説明に記載した、画像最大値に依存する既存しきい値の挙動が分かりました。

ローカルの出力検査では、新しく生成した候補表と合成参照・WCS入力、および較正済み座標を含む当時の診断表を使いました。当時の表に選別を再適用すると557行となり、source IDとフィルターが一致し、記録したpandasのバージョンでは提出用の全数値列が完全一致しました。WCSと測光は保存済み診断表に由来します。元のCSVはバイト単位で変わっていません。

公開星表は、source IDが一意で数値が有限の557行です。NUV 310行、u 247行で、チェックサムと列の定義は[公開星表](published-catalog.md)にあります。フィルターをまたいで個々の星を数える場合は、天球位置を照合してください。

新しい密集視野を科学的に評価するには、人工星による完全性・混入の確認と、独立した位置・等級との比較を行ってください。上記の確認は生成画像と保存表を使ったものです。

### 2026年12月8日の使い方の確認

入力・実行オプションの変更前後に、同じ512 × 512画素の例を処理しました。数値配列、表、要約、PNGを含む元の出力25ファイルがすべてバイト単位で一致しました。`--skip-plots`実行は10個のPNGを出さず、数値ファイルは同一でした。検出81、同時フィット成功80も変わりませんでした。

コマンドラインの確認では、存在しない・空の入力ディレクトリ、不正な画像選択、正でない上限値は、出力を作る前にエラーとなりました。既存の出力ディレクトリは変更されませんでした。実行計画は、別の不正入力を読まずに有効な1画像を選び、予定出力先を作りませんでした。計画表示はfloat32画像1配列につき1,048,576バイト、保存する画像全体と同じ大きさの配列6個の要素合計で6,291,456バイトでした。

入力検査では、作成したFITSと参照ファイルを使い、HDUの欠損、画像データの不足、不正な参照行、有限でない画素値を調べました。リソース選択のテストは、ファイル名をそのまま指定する選択、正の上限値、配列サイズ計算を確認します。実行コマンドは次のとおりです。

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_usage_cli.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_input_checks.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_run_options.py -v
```

画像数のオプションは、完全な画像を処理する枚数を変えます。初期検出数の上限は別の効果があります。この生成例で上限を5にすると、残差段階が76天体を追加し、合計81行になりました。

### 2026年12月10日の例と図の確認

新しいPython 3.14環境に`requirements.txt`を入れ、`pip check`を通しました。READMEの例は再び検出81、同時フィット成功80となり、使い方・入力・リソース・選択した数値テストを通しました。

散布図の更新では、元のパーセンタイル範囲とサンプリングを保ったまま目盛りと単位を追加しました。描画変更の前後で、例のPNG以外の15出力はバイト単位で一致しました。公開星表のチェックサムと557行は変わらず、概観図にはNUVとuで共通の等級ビンを使っています。

---

<a id="chinese"></a>

# 中文

## 本地验证

验证日期为2026年12月7日，运行环境Python 3.14；直接依赖的确切版本记录在`requirements.txt`。

数值测试通过了背景估计、DAO重心与注入位置比较、经验PSF归一化和零点、留出位置上的WCS拟合、多项式与局部残差计算、ver04检测及重叠PSF模板联合拟合、最终筛选边界检查。另有本地检查确认历史星表校验和与列结构。

512 × 512示例含81个已知高斯源。模块化检测、PSF测光、WCS验证、完整ver04和早期独立求解器均完成命令行运行。模块化检测找到81个源；参考坐标减1调整后，匹配RMS约0.00652像素。PSF基线使用21个小图，在这个构造场景中的参考校准RMS约0.00633 mag。

完整ver04产生81个检测、80个成功联合拟合，以及一个类似饱和分类，未接受新的残差轮源。该分类显示了方法说明中历史阈值随图像最大值变化的行为。

本地导出检查分别使用新生成的候选表、合成参考与WCS输入，以及已包含校准坐标的历史诊断表。对历史表重新应用筛选，得到557条记录，源ID和滤光片一致；在记录的pandas版本下，每个提交数值列完全相同。其WCS与测光来自保存的诊断表，历史CSV逐字节未改。

公开星表共557行，源ID唯一、数值字段均有限，其中310条NUV、247条u。校验和及字段定义见[公开星表](published-catalog.md)。跨滤光片统计独立恒星时，需匹配其天球位置。

新密集星场的科学评价应开展人工星完备性和污染检查，并与独立位置、星等比较；上述检查使用的是生成场景和保存表。

### 2026年12月8日的使用检查

输入和运行选项改动前后，处理了同一个512 × 512示例。原来的25个输出文件——包括数值数组、表、摘要和PNG——均逐字节相同。`--skip-plots`省略10个PNG，保留相同的数值文件；流程仍得到81个检测、80个成功联合拟合。

命令行检查确认：输入目录缺失或为空、选择无效、上限不为正时，在创建输出前失败；已有输出目录保持不变。计划模式只选一幅有效图，不读取第二幅损坏输入，也不创建计划输出目录。报告每幅float32图像数组占1,048,576字节，六个保存的全图数组元素共6,291,456字节。

输入检查器使用构造FITS和参考文件，覆盖HDU缺失、图像数据不全、参考行格式错误和非有限像素。资源选项测试覆盖按原文件名选择、正数限制和数组大小计算。使用测试命令：

```bash
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_usage_cli.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_input_checks.py -v
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p test_run_options.py -v
```

图像数量选项改变完整图像的处理数量；初始检测限制的作用不同：示例中设为5后，残差阶段增加76个源，最终仍为81行。

### 2026年12月10日的示例和图检查

在新的Python 3.14环境安装`requirements.txt`依赖并通过`pip check`。README示例再次产生81个检测和80个成功联合拟合，使用、输入、资源和选定数值测试均通过。

更新后的散点图增加刻度与单位，保留原百分位范围和采样。绘图变化前后，示例的15个非PNG输出逐字节相同。公开星表维持原校验和与557行，概览图对NUV和u采用相同星等分箱。
