# CAD_model/ — SolidWorks / STEP 原始幾何

幾何的 **source of truth**。Maxwell 模型與 `mt_constants.m` 的尺寸必須對齊這裡。

## 結構：`<CAD 名>/{SLDPRT,STEP}/`

```
CAD_model/
├── Long_fei_hexapole/   {SLDPRT, STEP}   ← Long Fei 2016 六極（matlab 名 long2016_hexapole_halfcut）
├── Zhi_Peng_hexapole/   {SLDPRT, STEP}   ← 志鵬平面六極（matlab 名 zhi_peng）
├── NTU_hexapole/        {SLDPRT, STEP, scripts}
├── hung_hexapole/       {SLDPRT, STEP}
├── Single_pole/         {SLDPRT, STEP}   ← 不同極型的單極（論文 2.1.3）
└── Kuo_quadrupole/      {SLDPRT, STEP}
```

CAD 名與 `matlab/` 模型名的對照表見 repo 根目錄 `CLAUDE.md`「資料夾地圖」。

## Single_pole 的 STEP

- `cylinder_sharp_tip.STEP` 抽自 long2016 P1，磁極以實測輪廓（R40 µm 尖端、半錐角 11.4918°、錐長 14.8267、block 端 r 3.000）解析旋轉重建（B-spline 版 AEDT 匯入成 sheet）；`cylinder_half_*` 為其 z ≤ 0 半切（原點 = 極尖、極軸 +x）。
- `Tip_cut_*.STEP` 為對應的尖端模型在 x = 1 mm 截去尖端，再整體平移 −1 mm（截面中心 = 原點，block 端面 x = 36.0918）：Tip_cut_cylinder ← cylinder_sharp_tip、Tip_cut_half_cylinder ← cylinder_half_sharp_tip、Tip_cut_flat ← Flat magnetic pole、Tip_cut_flat_block ← Flat_pole_block。
- `*_block.STEP` 為平板極（Flat / Step / Tip_cut_flat）裝上同一組 block + core，座標與 cylinder_half_sharp_tip 相同（極尖 x = 0、平板 z −3～0、block 位置一致；平板末端補長 5.75 µm 接上 block）。

## 檔案類型
- `*.SLDPRT` / `*.SLDASM` — SolidWorks 原檔（可編輯的母檔）。
- `*.STEP` — 中性格式匯出（解析尺寸、跨軟體交換、匯入 AEDT）。

## 規則
- 改 Maxwell 幾何 / `mt_constants` 前**必先量對應 CAD**，不一致須通報使用者拍板。
