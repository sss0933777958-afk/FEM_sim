# FEM Simulation Workspace

`FEM_sim/` 是 FEM 模擬容器，session 一律開在這個根目錄。**本檔是全 repo 唯一的 CLAUDE.md。**
活躍工作全在 `magnetic_sim/ANSYS/main/`（下稱 `main/`），求解器只用 Maxwell（APDL 線已停用並刪除）。
`magnetic_sim/ANSYS/backup/` 是歸檔，活躍程式不得依賴它。

## 🔒 鐵則

1. **不擅自更動檔案架構**：未經使用者明確指示，不得移動 / 改名 / 刪除 / 新建資料夾 / 重組目錄 / 搬移檔案，一律**先問**。新增功能組資料夾也算。改既有檔的**內文**不受此限。
2. **改動同步 README**：改某夾內容 → 更新該夾 `README.md`；新增 / 改名 / 移動夾（須先問）→ 更新上層索引 README 與本檔「資料夾地圖」。範圍只限受影響的那幾份。
3. 所有新產物寫進 `main/` 下對應子目錄，不得寫到其他設計目錄或外部路徑。

## 資料夾地圖

`main/` 底下（每夾有自己的 `README.md`，動該夾前先讀）：

| 資料夾 | 放什麼 |
|---|---|
| `CAD_model/<CAD 名>/{SLDPRT,STEP}/` | SolidWorks 原檔 + STEP（幾何 **source of truth**） |
| `matlab/Flux/Maxwell/` | 磁場校正（電流版 / 電壓版） |
| `matlab/Force/Maxwell/` | 力模型校正與反模型分析 |
| `Paper_figures/` | 論文圖與其繪圖腳本（`paper_fig/`、`paper_fig_plot/`）、`doc/`、`draw_io/` |
| `reference/` | LaTeX 原稿 + PDF + 論文 |

模型名稱：`CAD_model/` 與 `matlab/` 用不同名稱，指同一個物理模型：

| `CAD_model/` | `matlab/`（config、data、utils、figures 的 `<model>`） |
|---|---|
| `Long_fei_hexapole` | `long2016_hexapole_halfcut` |
| `Zhi_Peng_hexapole` | `zhi_peng` |
| `NTU_hexapole` | `NTU_hexapole` |
| `hung_hexapole` | `hung_hexapole` |
| `Single_pole` | `Single_pole` |
| `Kuo_quadrupole` | （尚無） |

MATLAB 校正包結構：`config/`（模型設定）、`function/` + `main/`（校正求解）、`data/`（校正結果 `.mat`，只留最終定案版；Force/Maxwell 改放定案圖的資料 `<圖名>.mat`）、`results/`（PDF）、`utils/scripts/<model>/`（額外計算的腳本）、`utils/data/<model>/`（額外計算的結果，不進 git；兩個校正包的 `figures/`、`plot/` 也不進 git）、`plot/`（只畫圖）、`figures/<model>/<極型>/`（依極型分 `hexapole`、`single_pole`、`pair_pole`，不分 current / voltage；草稿圖放 `figures/<model>/_draft/`，不進 git，定案流程見 `figure-style.md`）。與校正無關的分析一律走 `utils/scripts/<model>` → `utils/data/<model>` → `plot`，不另開暫存資料夾。

**新類別與案例（Flux、Force 都照做）**：以後新的類別（模型）與其案例一律照此流程（新增資料夾本身仍須先問）：場資料 `D:\Maxwell_sim\<類別>\export\<案例>\` → 設定 `Flux/Maxwell/config/<類別>/<案例>/mt_constants.m`（一案例一夾，Force 共用）→ 沿用既有 `main/`，頂部 `MODEL = <類別>`、`GEOM = <案例>` 切換，不另開 main → 結果 `data/<類別>/.mat/`（不分案例子夾，靠檔名中的 `<案例>` 區分）→ PDF `results/<類別>/{single,eighteen}/`（檔名帶 `<案例>`）→ 圖 `figures/<類別>/<極型>/`。

Maxwell 專案在 repo 外：`D:\Maxwell_sim\<model>\{cad,project,scripts,export,materials}\`（`export/` 是匯出的 `.fld` 場）。**本專案的校正資料一律從 `D:\Maxwell_sim\<model>\export\<類別>\` 讀取**（`<類別>` = 該模型的案例子夾，如 long2016 的 `gap(100um)`、NTU 的 `single_pole`）。

資料流：

```
CAD_model (STEP) → D:\Maxwell_sim project → AEDT → export/*.fld
                                                     ↓
   matlab/{Flux,Force}/Maxwell/main → data/*.mat → utils → plot → figures/*.png、results/*.pdf
```

## Quick Triggers（動手前先讀全文）

規則檔都在 `.claude/rules/`。

| 觸發 | 規則檔 |
|---|---|
| 動校正包的結構 / 輸出 / 座標系 / 編號 / 單位 | `calibration-shared-structure.md`（結構凍結、改先問）、`calibration-transfer-matrix-output.md`、`actuator-frame.md`、`pole-coil-numbering.md`、`unit-reference.md` |
| 畫圖 / 改圖 / 調字級 | `figure-style.md` |
| 寫 / 改任何 `plot/**` 腳本 | `plot-scripts-pure.md`（只准 load `.mat` → 畫圖） |
| 動 `results/` | `results-pdf-only.md`（只放 PDF） |
| 新建檔案 / 取檔名 / 命名 variant | `short-names.md` |
| 想複製一支腳本做變體 | `modify-existing-files.md`（改現有那支） |
| 照文件寫 / 改腳本 | `doc-symbols.md`（變數、欄位、註解一律用文件符號） |
| 腳本需要模型常數 / 看到 `addpath(backup)` | `no-backup-data.md`（一律走 `model_config(...)`） |

## Hexapole Design Constraints (Mandatory)

These constraints apply to ALL hexapole designs in this repo. They are non-negotiable.

1. **Orthogonal pair axes**: 3 opposing pole pairs (P1-P2, P3-P4, P5-P6) must have mutually perpendicular connecting lines
2. **Tips on common sphere**: All 6 pole tips at distance R_norm from the sphere center (R_norm is adjustable)
3. **60-degree azimuthal offset**: Upper layer rotated 60 deg relative to Lower layer
4. **alpha = arctan(sqrt(2)) = 54.74 deg is FIXED**: derived from constraints 1-3, not a free parameter
   - `R_norm_xy = R_norm * sqrt(2/3)` and `R_norm_z = R_norm / sqrt(3)` — these formulas are locked
   - Lower poles at 0, 120, 240 deg; Upper poles at 60, 180, 300 deg

## Rules
- All code comments in English; explanations to user in Traditional Chinese

## Prohibitions
- NEVER change geometry parameters or material properties without explicit user approval
- NEVER change alpha (54.74 deg) or the R_norm_xy / R_norm_z formulas
- NEVER produce a pole configuration that violates pair-axis orthogonality

## Notation Standard
All symbols and terms follow Fei Long's 2016 dissertation (B, Phi, q, K_I, rho, R_a, g_I, N_c, ...).

- Use **paper pole names** (P1-P6) in all user-facing text, figures, and discussion; coil indices (1-6) only in simulation and raw data context
- **Coil → pole mapping is PER-MODEL, not a global rule** — it is each model's build order, not physics.
  long2016 `[1,3,6,5,2,4]` / NTU `[1,3,6,5,2,4]` / **hung `identity`**; new models: identity (coil k = Pk).
  Never copy another model's map — see `.claude/rules/pole-coil-numbering.md`.
- **禁用 "WP" 這個字眼**（使用者拍板 2026-08-06）：圖、軸標、圖例、註解、對話一律不用。那一點就叫**原點**（六極尖共球球心 = 繪圖座標原點），圖上以黑點標示、不加文字。既有檔不強制回溯清理，動到哪個檔就順手改。
- Two meanings of rho: physical (500 um) vs fitted (900 um) — always clarify which
- Units: Maxwell outputs Tesla; figures use mT（完整單位表見 `unit-reference.md`）
