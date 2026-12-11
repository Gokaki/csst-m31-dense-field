[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Source provenance

The modules and baseline scripts come from the modular `CSST/00new 20260614` branch. The complete ver04 pipeline comes from `CSST/11/0611ver04/run_0611ver04_pipeline.py`, and the early standalone solver from `CSST/11/solve_m31_dense_field.py`.

The final selector comes from `CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`. WCS fitting and application come from `CSST/11/20260614/code/`. [source-origins.json](source-origins.json) records the original paths and SHA256 hashes. The [published catalog](published-catalog.md) maps the historical catalog path to the current public file.

The modular stages and early solver retain their numerical calculations. Ver04 adds input checks, image selection, run planning and optional PNG output around its existing detection, photometry, residual recovery and calibration. The diagnostic scatter plots use labeled axes and units, with the original percentile display limits and sampling rules.

The final exporter applies the historical selection, WCS calibration, field conversion and format checks using command-line input paths. `configs/original_research_defaults.yaml` records settings from the earlier modular branch. Each script uses its own command-line defaults; see [data inputs](data-inputs.md) before changing configuration.

---

<a id="japanese"></a>

# 日本語

## ソースの由来

モジュールと初期段階のスクリプトは、モジュール構成の`CSST/00new 20260614`ブランチに由来します。全工程を実行するver04は`CSST/11/0611ver04/run_0611ver04_pipeline.py`、初期の単体ソルバーは`CSST/11/solve_m31_dense_field.py`に由来します。

最終選別プログラムの元は`CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`です。WCSのフィットと適用は`CSST/11/20260614/code/`に由来します。[source-origins.json](source-origins.json)に元のパスとSHA256を記録しています。[公開星表の説明](published-catalog.md)では、以前の星表パスと現在の公開ファイルの対応を示しています。

モジュールごとの処理と初期ソルバーは、元の数値計算を保っています。ver04には、既存の検出、測光、残差画像からの追加検出、較正の前後に、入力検査、画像選択、実行計画の表示、PNG出力の切り替えを追加しました。診断用散布図には軸名と単位を表示し、元のパーセンタイルによる表示範囲とサンプリング方法を保っています。

最終出力プログラムは、コマンドラインで指定した入力に、既存の選別条件、WCS較正、フィールド変換と書式検査を適用します。`configs/original_research_defaults.yaml`は初期モジュール構成の設定記録です。各スクリプトはそれぞれのコマンドライン既定値を使うので、設定を変える前に[入力の説明](data-inputs.md)を確認してください。

---

<a id="chinese"></a>

# 中文

## 代码来源

模块和基线脚本来自模块化分支`CSST/00new 20260614`。完整ver04流程来自`CSST/11/0611ver04/run_0611ver04_pipeline.py`，早期独立求解器来自`CSST/11/solve_m31_dense_field.py`。

最终筛选器来自`CSST/11/20260630_final_submission/code/build_score_optimized_submission.py`；WCS拟合和应用程序来自`CSST/11/20260614/code/`。[source-origins.json](source-origins.json)记录原路径和SHA256，[公开星表说明](published-catalog.md)对应历史星表路径与当前公开文件。

模块化阶段和早期求解器保留原数值计算。ver04围绕既有检测、测光、残差检出和校准，增加了输入检查、图像选择、运行计划和可选PNG输出。诊断散点图标明坐标轴名称与单位，保留原百分位显示范围和采样规则。

最终导出器通过命令行输入路径，应用历史筛选、WCS校准、字段转换和格式检查。`configs/original_research_defaults.yaml`记录早期模块化分支设置。每个脚本使用自己的命令行默认参数，改配置前请先读[输入说明](data-inputs.md)。
