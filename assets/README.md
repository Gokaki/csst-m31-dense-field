[English](#english) · [日本語](#japanese) · [中文](#chinese)

<a id="english"></a>

# Figures

`catalog-overview.png` shows the published root-level catalog: 310 NUV and 247 u entries, with shared magnitude bins. Reproduce it with `python scripts/plot_retained_catalog.py --output runs/catalog-overview.png`.

`synthetic-photometry.png` is the magnitude-residual diagnostic from the README’s generated 512 × 512, 81-source example. Run ver04 with PNG output enabled and open `chip18/chip18_mag_residual_vs_refmag.png`. Its axes retain the historical display limits: x 1st–99th percentiles and y ±0.5 mag.

---

<a id="japanese"></a>

# 日本語

## 図

`catalog-overview.png`は、ルートにある公開星表のNUV 310行とu 247行を、共通の等級ビンで表示します。`python scripts/plot_retained_catalog.py --output runs/catalog-overview.png`で再生成できます。

`synthetic-photometry.png`は、READMEの512 × 512画素・81天体の生成例から得た等級残差の診断図です。PNG出力を有効にしてver04を実行し、`chip18/chip18_mag_residual_vs_refmag.png`を開いてください。軸の表示範囲は元の設定を保ち、横軸は第1〜第99パーセンタイル、縦軸は±0.5 magです。

---

<a id="chinese"></a>

# 中文

## 图

`catalog-overview.png`显示根目录公开星表的310条NUV和247条u记录，使用相同星等分箱。复现命令为`python scripts/plot_retained_catalog.py --output runs/catalog-overview.png`。

`synthetic-photometry.png`是README中生成的512 × 512像素、81个源示例的星等残差诊断图。运行ver04并开启PNG输出后，查看`chip18/chip18_mag_residual_vs_refmag.png`。坐标轴保留历史显示范围：横轴第1至第99百分位，纵轴±0.5 mag。
