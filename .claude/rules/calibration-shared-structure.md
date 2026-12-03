# 校正包結構凍結

適用兩個校正包：`matlab/{Flux,Force}/Maxwell/`。

## 結構

```
config/<model>/[<geom>/]   模型設定與幾何（R_act、Pc_base、sensor、方法旗標）
function/                  校正求解函式
main/main.m                driver（頂部旗標切換 model / variant / base / USE_BIAS）
utils/scripts/<model>/      額外計算的腳本：讀校正 .mat → 運算 → 存到 utils/data/<model>/
utils/data/<model>/         額外計算的結果 .mat（不進 git；定案圖要用的資料抽到 data/）
plot/                       只做繪圖的腳本
common_path/                路徑 resolver
data/<model>/               Flux 包：校正結果 .mat，只留最終定案的版本（自描述：結果 + 設定條件）
                            Force/Maxwell：定案圖的資料 <圖名>.mat（只含該圖用到的數值 + src、t 兩欄）
results/<model>/{single,eighteen}/   PDF（single = USE_BIAS false、eighteen = true）
figures/<model>/<極型>/       定案圖檔：Maxwell 依極型分 hexapole / single_pole / pair_pole，不分 current / voltage、
                            不分 single / eighteen
figures/<model>/_draft/       草稿圖（不進 git，見 figure-style.md 出圖流程）
                            兩個校正包的 figures/、plot/ 整包不進 git（浮動檔案，只留本機）
```

資料流：`main + function`（校正 → `data/`）→ `utils/scripts/<model>/`（運算 → `utils/data/<model>/`）→ `plot/`（→ `figures/`）。
Force/Maxwell 定案圖：`utils/scripts/<model>/` → `data/<model>/<圖名>.mat` → `plot/<model>/<圖名>.m` → `figures/<model>/<極型>/`。

## 規則

1. **新增 / 改名 / 移動 / 刪除資料夾或檔案、重組檔案切分、新增校正模型，一律先問。**
2. 改既有檔的內文（修 bug、加參數或分支）不受限。
3. 模型設定一律由 `config/` 提供，`function/` 只消費，不在函式裡寫死幾何。Force 沒有自己的 `config/`，經 `load_flux_calib` 使用 `Flux/Maxwell/config/`。
4. 與校正無關的分析（從校正結果拿資料、額外計算、畫圖看）一律走 `utils/scripts/<model>/` → `utils/data/<model>/` → `plot/`，不另開暫存資料夾。
5. `data/` 只留最終定案的校正結果（Force/Maxwell 是定案圖的資料）；被取代的舊版本刪除。
