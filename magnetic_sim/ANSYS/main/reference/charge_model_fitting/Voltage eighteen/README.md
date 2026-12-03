# reference/charge_model_fitting/Hall_sensor_base_no_fix_l/ — no-fix-ℓ 成本函數推導

**用途**：Hall-sensor 校正「**不固定 ℓ̂**」(no-fix-ℓ；profiled ℓ / 18-param bias 電荷模型) 流程的
成本函數推導文件。對應的舊程式包在 APDL 分支，已隨 APDL 線刪除（見 git 歷史）；現行電壓版校正在 `matlab/Flux/Maxwell/`（`USE_BIAS = true`）。

**內容**：
- `pdf/cost_function.pdf` — 成本函數推導（編譯產物）。
- `scripts/cost_function.tex` — 上述 PDF 的 LaTeX 原稿。

**相關**：fix-ℓ 版見 `../Hall_snesor_base_fix_l/`；本機 LaTeX 編譯見 memory `reference_local_latex_compile`。
