# matlab/ — MATLAB 分析程式碼

讀 Maxwell 匯出場（`.fld`）做點電荷模型擬合、解轉移矩陣、出結果 PDF，以及力模型與反模型分析。

## 兩個校正包

```
matlab/
├── Flux/Maxwell/    ← 磁場校正（電流版 / 電壓版）；function/、main/ 依極型分 hexapole/、single_pole/
└── Force/Maxwell/   ← 力模型校正、反模型分析；沒有自己的 config/，經 load_flux_calib 用 Flux/Maxwell/config/
```

APDL 分支（`*/APDL/Calibration_using_FEM_modeling/`）已刪除。

## 共用結構

```
config/<model>/[<geom>/]mt_constants.m   幾何 + 物理常數 + 路由旗標（唯一常數來源，只在 Flux）
function/                                校正求解函式（只放 main 用的）
main/                                    driver：只改頂部旗標
utils/scripts/<model>/                   額外計算的腳本：讀 .mat → 算 → 存 utils/data/<model>/
utils/data/<model>/                      額外計算的結果 .mat（不進 git）
plot/<model>/                            繪圖腳本（只 load .mat → 出圖）
data/<model>/                            Flux：校正結果 .mat（只留定案版）
                                         Force：定案圖的資料 <圖名>.mat
results/<model>/{single,eighteen}/       結果 PDF（single = USE_BIAS false、eighteen = true）
figures/<model>/<極型>/                   定案圖（hexapole / single_pole / pair_pole）
figures/<model>/_draft/                   草稿圖（不進 git）
                                         兩個校正包的 figures/、plot/ 整包不進 git
common_path/                             路徑 resolver
```

分工：**校正** `main/` + `function/` → `data/` → **額外計算** `utils/scripts/<model>/` → `utils/data/<model>/`
→ **畫圖** `plot/<model>/` → `figures/`（草稿 `_draft/`，定案流程見 `figure-style.md`）。

## 跑法

```matlab
% 改 main.m 頂部旗標即可切換
MODEL='long2016_hexapole_halfcut'; GEOM='tip40um';
BASE='voltage';           % 'current' | 'voltage'
USE_BIAS=true;            % false = single、true = eighteen
R_select=150e-6;          % 定案取樣半徑
```
跑完自動存 `.mat` 並呼叫 `emit_results` 出 PDF。

## 規則（動手前先讀全文）

- 結構凍結：新增 / 改名 / 移動 / 刪除檔或夾**一律先問**（`calibration-shared-structure.md`）。
- **禁止使用 `backup/` 的資料與程式**（`no-backup-data.md`）——常數一律 `model_config(model, geom)`。
- 全程 **actuator frame**（`actuator-frame.md`）；**coil→paper map 是 per-model 不可互抄**（`pole-coil-numbering.md`）。
- `plot/` 只畫圖（`plot-scripts-pure.md`）；`results/` 只放 PDF（`results-pdf-only.md`）。
- 單位：ℓ̂ µm、場 mT、ĝ_I mT/A、ĝ_V mT/mV、V mV（`unit-reference.md`）。
