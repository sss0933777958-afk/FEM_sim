# CAD_model/Zhi_Peng_hexapole/ — 志鵬平面六極原始幾何（source of truth）

**用途**：志鵬平面六極（平板極、R_norm 594 µm）的 SolidWorks 原檔與 STEP；此 model 幾何的 source of truth。`matlab/` 名 `zhi_peng`。

**內容**：
- `SLDPRT/hexapole/` — 零件與組合件（`zhi_peng_hexapole.SLDPRT`、`zhi_peng_hexapole_V2.SLDPRT`、`zhi_peng_R500.SLDPRT`、`YOKE.SLDPRT`、`yoke_zhi_peng.SLDPRT` 等）。
- `STEP/` — `zhi_peng_hexapole.STEP`、`zhi_peng_R500{,_100um_gap,_V2,_V2_gap,_V2_split}.STEP`。

**資料來源 / 流向**：pipeline 起點。SolidWorks → STEP → Maxwell（`D:\Maxwell_sim`）→ `matlab/`。

**命名 / 慣例**：`R500` = 工作半徑 500 µm 版；`_V2` = 第二版幾何；`_gap` = 含氣隙；`_split` = 極分割版（Maxwell 用）。

**相關**：`../README.md`、`../../../../../CLAUDE.md`、`reference/workflows/cad-export.md`。
