# ACS Omega 投稿材料

本文件夹存放投稿 **ACS Omega** 所需的全部文档（由 `manuscript/manuscript_draft.md` 自动转换为 ACS 格式）。

## 文件索引

| 文件 | 说明 |
|---|---|
| `manuscript_ACS_Omega.pdf` | **主稿件**（ACS 格式，图/表/参考文献内嵌；TOC graphic 单独上传、不内嵌） |
| `Supporting_Information.pdf` | **支持信息**（Table S1 逐位点 CO₂/CH₄ 结合能） |
| `cover_letter.md` | 投稿信（粘贴到 Paragon Plus 文本框） |
| `figures/TOC_graphic.png` | TOC/abstract graphic（单独上传） |
| `submission_checklist.md` | **提交前必读**：占位符（ORCID/DOI/日期/编辑名）+ ACS 特有改动 + 遗留项 |

## 源文件（可复现）

- `manuscript_ACS_Omega.md` / `Supporting_Information.md` — Markdown 源
- `build_manuscript.py` — `manuscript_draft.md` → ACS 格式的转换脚本
- `make_TOC_graphic.py` — 生成 TOC graphic

## 重新生成 PDF

```bash
python build_manuscript.py
python make_TOC_graphic.py
pandoc manuscript_ACS_Omega.md -o manuscript_ACS_Omega.pdf --pdf-engine=xelatex -H header.tex \
  -V mainfont="Times New Roman" -V CJKmainfont="SimSun" \
  -V geometry:margin=2.5cm -V fontsize=11pt -V linestretch=1.25 --standalone
pandoc Supporting_Information.md -o Supporting_Information.pdf --pdf-engine=xelatex \
  -V mainfont="Times New Roman" -V geometry:margin=2.5cm -V fontsize=11pt --standalone
```

提交前请先按 `submission_checklist.md` 补齐占位符。
