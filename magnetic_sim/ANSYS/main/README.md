# magnetic_sim/ANSYS/main/ — 活躍工作區

六極電磁微探針的 FEM 模擬（Ansys Maxwell）+ 集總參數（點磁荷）模型校正。目前**唯一活躍**的工作根。

**完整規則與導覽見 repo 根目錄的 [`CLAUDE.md`](../../../CLAUDE.md)**（鐵則、資料夾地圖、資料流、Quick Triggers）。
本檔只是**人看的入口**：這裡有什麼、東西放哪、怎麼跑。

> 求解器只用 Maxwell。APDL 線（`apdl/`、`ANSYS_data/`、`model_check/`、`matlab/*/APDL/`）已停用並刪除，需要時從 git 歷史找回。

## 模型

| matlab 名 | CAD 名 | 是什麼 | 狀態 |
|---|---|---|---|
| `long2016_hexapole_halfcut` | `Long_fei_hexapole` | Long Fei 2016 論文六極（下極半切錐、上極全錐） | **主力** |
| `zhi_peng` | `Zhi_Peng_hexapole` | 志鵬平面六極 | 對照 |
| `NTU_hexapole` | `NTU_hexapole` | NTU 扁平板六極 | 對照 |
| `hung_hexapole` | `hung_hexapole` | Hung 六極 | 對照 |
| `Single_pole` | `Single_pole` | 不同極型的單極（論文 2.1.3） | 進行中 |
| — | `Kuo_quadrupole` | 四極 | 只有 CAD |

幾何鐵則（所有六極通用、不可協商）：三對極軸互相正交、六極尖共球（`R_norm`）、上下層方位差 60°
⇒ `alpha = arctan(√2) = 54.74°` **鎖死**，`R_norm_xy = R_norm·√(2/3)`、`R_norm_z = R_norm/√3`。

## 頂層夾

| 夾 | 放什麼 | 什麼時候來這裡 |
|---|---|---|
| `CAD_model/` | SolidWorks 原檔 + STEP —— **幾何 source of truth** | 量尺寸、匯入 AEDT |
| `matlab/` | `Flux/Maxwell/`（磁場校正）、`Force/Maxwell/`（力模型與反模型） | 校正、算矩陣、畫圖 |
| `Paper_figures/` | `paper_fig/Section*/`（論文圖）+ `paper_fig_plot/{plot,data}`（產生端）+ `doc/`、`draw_io/` | 論文圖 |
| `reference/` | LaTeX 推導 / 報告 PDF、`Question/`、論文 PDF | 推導、問題紀錄 |

Maxwell 專案與匯出場在 repo 外：`D:\Maxwell_sim\<model>\{cad,project,scripts,export,materials}\`。

## 資料流

```
CAD_model (STEP)
  → D:\Maxwell_sim\<model>\project      [AEDT 求解]
  → D:\Maxwell_sim\<model>\export\<案例>\*.fld     場（Tesla）
  → matlab/{Flux,Force}/Maxwell/main/              校正管線
  → data/<model>/  +  results/<model>/*.pdf  +  figures/<model>/
  → Paper_figures/paper_fig_plot/plot/*.m  →  Paper_figures/paper_fig/Section*/*.png
```

## 最重要的幾條規則

1. **不擅自更動檔案架構**（移動 / 改名 / 刪除 / 新建夾）——一律先問。改既有檔內文不受此限。
2. **禁止使用 `backup/` 的資料與程式**；常數一律走 `model_config(model, geom)`。
3. **改幾何前先量 CAD**；不一致不可自己選值，通報使用者拍板。
4. 圖先輸出到 `figures/<model>/_draft/`，定案才進正式位置（`figure-style.md`）。
5. 對外一律用 **P1–P6**（paper 名）；線圈編號只在模擬 / raw 資料脈絡時提。

完整清單見 `../../../CLAUDE.md` 的 Quick Triggers 與 `../../../.claude/rules/`。
