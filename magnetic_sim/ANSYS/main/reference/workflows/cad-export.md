# cad-export

從 SolidWorks SLDPRT 出 STEP（紀錄 / Maxwell 匯入 / COMSOL / SEMulator）。

## 何時用

- 新設計第一次定型
- 改了 SLDPRT 尺寸 / 拓樸 → 要重 export

## 輸入

| 參數 | 範例 |
|---|---|
| `{topic}` | `Long_fei_hexapole` / `Kuo_quadrupole` / `Single_pole`（`CAD_model/` 的 CAD 名） |
| `{sldprt}` | `magnetic_sim/ANSYS/main/CAD_model/{topic}/SLDPRT/<name>.SLDPRT` |
| `{basename}` | `<name>`（不含副檔名） |

## 步驟

1. **確認目錄存在**：`magnetic_sim/ANSYS/main/CAD_model/{topic}/{SLDPRT,STEP}/`（不存在要先問使用者再建）。

2. **SolidWorks 匯出 STEP** → `CAD_model/{topic}/STEP/{basename}.STEP`
   - File → Save As → STEP AP214
   - Options → 單位 `Meter`

3. ⏸ **檢查點**：在 SolidWorks 與 AEDT 匯入後目視確認形狀、單位、原點；不過就回 SLDPRT 修，不要 re-export。

4. **紀錄版本** — 在 `CAD_model/{topic}/STEP/_VERSIONS.md` 加一行：
   ```
   YYYY-MM-DD | {basename} | <一句改了什麼>
   ```

## 產物

- [ ] `CAD_model/{topic}/STEP/{basename}.STEP`
- [ ] `_VERSIONS.md` 多一行

## 常見坑

- STEP header 寫 m 但 instance 寫 mm → 匯入後尺寸錯 1000×
- 改了 SLDPRT 卻沒重出 STEP → 版本漂移

## 適用 topic

任何 `CAD_model/` 下的 topic；與極型（quadrupole / hexapole / 單極）無關。
