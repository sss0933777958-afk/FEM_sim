# magnetic_sim/ANSYS/ — ANSYS 求解器子層

**用途**：磁學模擬（Ansys Maxwell）與點磁荷模型校正。分活躍設計與歸檔兩層。

**內容**：
- `main/` — ★ 目前唯一活躍設計：六極電磁微探針。pipeline：CAD_model → Maxwell（`D:\Maxwell_sim`）→ matlab → Paper_figures；各子夾有自己的 README。
- `backup/` — 歸檔（非活躍）設計：`hexapole-long2016/`、`hung/`。

**相關**：工作目錄全域規則見 `../../CLAUDE.md`（含資料夾架構地圖 + 產物落點）與 `../../.claude/rules/`；流程 SOP 見 `main/reference/workflows/`；歸檔說明見 `backup/README.md`；COMSOL 部分見 `../COMSOL/README.md`。
