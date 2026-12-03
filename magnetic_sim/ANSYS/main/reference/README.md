# reference/ — 文件（LaTeX 推導 / 報告）+ 流程 SOP + 論文 PDF

技術推導、報告 LaTeX 原稿與編譯 PDF、待討論問題，以及跨主題流程 SOP。

## 結構
```
reference/
├── workflows/                   ← 流程 SOP（cad-export / comsol-livelink / field-plot），入口見 workflows/README.md
├── Question/                    ← 待討論的研究問題（每題一份 .md；解決後刪除）
├── scripts/                     ← 單檔報告的 LaTeX 原稿（quantitative_measure、inverse_model、VarianceCalculation、Sensor_location、calib_noise_v2）
├── charge_model_fitting/        ← 電荷模型擬合推導（fitting_derivation / general / Current&Hall_sensor / Voltage single / Voltage eighteen）
├── Force_model/                 ← 力模型與反模型（Fourier_2D、Real_time_inverse model、Quantitative measure、Current & Voltage、
│                                   Modeling_Calibration - Magnetic Force_CHM、Hall_snesor_base_force_model）
├── Solve_B_matrix/<model>/      ← B_S 矩陣推導
├── Noise analyze/               ← 雜訊分析（Noise_analysis、VarianceCalculation、calib_noise）
├── error_definition/{pdf,scripts}
├── ur_iteration/{pdf,scripts}
├── sensor_placement_geometry/{pdf,scripts}
├── Unit Reference Sheet/{pdf,scripts}   ← 單位表（unit-reference.md 的來源）
├── effective_permeability/      ← 等效磁導率
├── Sensor location/             ← sensor 位置
├── Amplifier gain/              ← 放大器增益
├── List of figures/             ← 論文圖目錄
└── literature/                  ← 參考文獻 PDF
```

## 檔案類型
- `*.tex`（原稿）/ `*.pdf`（編譯產物）/ `*.m`（LaTeX 表格產生器）/ `*.md`（SOP、問題、說明）。

## 規則
- **跑流程 / 操作前先看 `workflows/README.md`** 找對應 SOP。
- LaTeX 原稿放 `<topic>/scripts/`（或單檔報告放 `scripts/`），編譯 PDF 放 `<topic>/pdf/`。
- 校正包的 `figures/` 不進 git；報告要用的圖請複製到該報告自己的資料夾，不要只引用 `matlab/.../figures/` 的路徑。
