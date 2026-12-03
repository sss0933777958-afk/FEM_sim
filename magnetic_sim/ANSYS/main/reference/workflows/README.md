# magnetic_sim/ANSYS/main/ Workflows

## 👉 怎麼用(給使用者)

跟 Claude 講自然句就會啟動對應流程,**不用記檔名、不用組長指令**。
缺參數 Claude 會主動問;中途遇到 ⏸ 檢查點,你批准才下一步。

### Input / Modeling(Round 1)

| 你要做什麼 | 對 Claude 講(任一句) | 啟動的流程 |
|---|---|---|
| 從 SolidWorks 出 STEP | 「出 STEP」「重 export 模型」 | [cad-export](cad-export.md) |

### Simulation / Post-processing(Round 2)

| 你要做什麼 | 對 Claude 講(任一句) | 啟動的流程 |
|---|---|---|
| 跑 COMSOL `.mph`(DC / AC) | 「跑 COMSOL」「LiveLink」「COMSOL 頻掃」 | [comsol-livelink](comsol-livelink.md) |

### Analysis / Visualization(Round 2)

| 你要做什麼 | 對 Claude 講(任一句) | 啟動的流程 |
|---|---|---|
| 畫場圖(contour / quiver / streamline / placement) | 「畫場圖」「畫 quiver」「畫 sensor 位置」 | [field-plot](field-plot.md) |

> ⚠ 沒命中觸發片語時 Claude 會即興做、結果可能跟 SOP 不一致。
> 不確定講什麼時用上表那幾句最保險。

---

## Pipeline 全圖

```
SLDPRT
  │  → [cad-export]
  ▼
STEP ──→ D:\Maxwell_sim 專案（AEDT）──→ export/*.fld ──→ matlab/{Flux,Force}/Maxwell
  │
  └─→ [comsol-livelink]   (替代 / 補強)
```

APDL 相關 SOP（step-to-apdl、apdl-geom-build、apdl-fem-run、apdl-postproc、iges-sync-quick、model-check、h1h2-analysis、charge-model-fit、bs-matrix-derive）已隨 APDL 線刪除；校正與矩陣改由 `matlab/{Flux,Force}/Maxwell` 管線處理。

## SOP 一覽

| 階段 | 文件 | 做什麼 |
|---|---|---|
| input | [cad-export.md](cad-export.md) | SolidWorks 出 STEP |
| sim | [comsol-livelink.md](comsol-livelink.md) | COMSOL DC/AC + LiveLink 自動化 |
| viz | [field-plot.md](field-plot.md) | 場視覺化(5 種圖型) |

## 觸發機制

本資料夾所有 SOP 由本 README 索引（原 `.claude/rules/main-workflows.md` 觸發表已於 2026-08-06 刪除）。
要新增 SOP 時:寫 `<新名>.md` → 在本 README 加列(含觸發片語)。
