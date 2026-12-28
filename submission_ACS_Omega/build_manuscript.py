#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
manuscript_draft.md (Elsevier 风格) → ACS Omega 投稿格式 manuscript_ACS_Omega.md。

转换内容：
  1. 删除 Highlights / Graphical Abstract 两节（ACS 无此格式）
  2. 摘要压缩到 ≤250 词（ACS Omega 建议）
  3. TOC/abstract graphic 不内嵌（单独上传，见 figures/TOC_graphic.png）
  4. 尾部章节名改 ACS 惯例：Declaration of Competing Interest→Notes、Data Availability→Data
     Availability Statement、Authorship Statement→Author Contributions，并新增 Associated Content
  5. 正文引用 [N]/[N,M]/[N–M] → 上标 ^N^ / ^N,M^ / ^N–M^（ACS 编号上标）
  6. 参考文献列表 [N] → (N)（ACS 编号格式）
仅对 manuscript_draft.md 做机械改写，不改任何数据/参数/结论。
"""
import re
import sys

SRC = "D:/claude code/paper/05_Molecular_Simulation_Adsorption/project/manuscript/manuscript_draft.md"
DST = "D:/claude code/paper/05_Molecular_Simulation_Adsorption/project/submission_ACS_Omega/manuscript_ACS_Omega.md"

src = open(SRC, encoding="utf-8").read()

# ---------- 1. 删除 Highlights 节 ----------
src = re.sub(r"## Highlights\s*\n.*?(?=\n## Graphical Abstract)", "", src, flags=re.S)

# ---------- 2. 删除 Graphical Abstract 节 ----------
src = re.sub(r"## Graphical Abstract\s*\n.*?(?=\n## Abstract)", "", src, flags=re.S)

# ---------- 3. 压缩摘要 ----------
new_abstract = (
    "Competitive adsorption of CH\u2084 and CO\u2082 in shale kerogen governs shale-gas "
    "production and CO\u2082 sequestration, yet molecular simulation is limited by "
    "fixed point charges that cannot respond to the electrostatic field at polar O/N "
    "sites. We benchmark a zero-shot machine-learned interatomic potential (MACE-MP-0) "
    "against a classical grand-canonical Monte Carlo (GCMC) baseline (Dreiding + TraPPE, "
    "RASPA2) on a type II-C kerogen model and a Langmuir reconstruction of published "
    "CH\u2084 data for a type I kerogen (SCN009) at 333 K. At the corrected 1.2 "
    "g/cm\u00b3 density, the classical arm underpredicts the Henry constant by \u224824% "
    "and saturation capacity by \u224862% (Q_st\u2070 = 22.9 kJ/mol), while the MLIP gives "
    "15.2 kJ/mol at O sites but collapses the isotherm, so the arms deviate in opposite "
    "directions, isolating CH\u2084 dispersion. Extended to CO\u2082, the MLIP binds up to "
    "25.7 kJ/mol more strongly than CH\u2084 at polar O sites (deepest Q_st\u2070 = 34.2 "
    "kJ/mol). A like-for-like comparison with the charged classical field\u2014CO\u2082 "
    "held rigid, Coulomb summed without truncation\u2014shows the fixed point charges do "
    "not overbind CO\u2082: the deepest O-site Q_st\u2070 is 30.2 (classical) versus "
    "34.2 kJ/mol (MLIP), agreeing to \u22485 kJ/mol across 20 heteroatom sites. Two "
    "artifacts (a 12.8 \u00c5 hard-cutoff Coulomb, non-rigid adsorbate relaxation) explain "
    "a spurious \u201cpoint-charge overbinding.\u201d The systematic gap is CH\u2084 "
    "dispersion (\u22484\u20139 kJ/mol), confirmed by a reduced-scale MLIP binary GCMC "
    "(S = 7\u201318 vs classical 1.8\u20135.2). This establishes the MLIP as a credible "
    "reference validating the fixed-charge CO\u2082 description; a two-term selectivity "
    "model isolates dispersion as the missing term."
)
# 原摘要为单个超长段（## Abstract 之后、**Keywords** 之前）
src = re.sub(
    r"(## Abstract\s*\n)\n.*?(?=\n\*\*Keywords)",
    lambda m: m.group(1) + "\n" + new_abstract,
    src, flags=re.S,
)

# ---------- 4. TOC graphic 不内嵌正文 ----------
# ACS Omega 的 TOC/abstract graphic 是 Paragon Plus 单独上传项（figures/TOC_graphic.png），
# 不嵌入稿件正文——内嵌会占用 figure 计数器并把 TOC 图排成 "Figure 1"，与正文 Fig.1–4 冲突。

# ---------- 4b. 删除残留的独立 `---` 水平线（正文表格 |---| 不受影响） ----------
src = re.sub(r"(?m)^---\s*$", "", src)

# ---------- 5. 尾部章节名 + Associated Content ----------
src = src.replace(
    "## Declaration of Competing Interest\n\nThe authors declare that they have no known "
    "competing financial interests or personal relationships that could have appeared to "
    "influence the work reported in this paper.",
    "## Notes\n\nThe authors declare no competing financial interest.",
)
src = src.replace("## Data Availability", "## Data Availability Statement")
src = src.replace("## Authorship Statement", "## Author Contributions")

# 在 Acknowledgements 前插入 Associated Content
src = src.replace(
    "## Acknowledgements",
    "## Associated Content\n\n**Supporting Information.** The Supporting Information is "
    "available free of charge on the ACS Publications website. "
    "Table S1: per-site zero-shot MACE-MP-0 CO\u2082/CH\u2084 binding energies (kJ/mol) on the "
    "II-C kerogen monomer (20 heteroatom sites); Supplementary Note: protocol-detail "
    "spot-checks referenced in \u00a74.2. (PDF)\n\n## Acknowledgements",
)

# ---------- 6. 正文引用 → 上标（仅正文部分，参考文献列表单独处理） ----------
ref_marker = "## References"
idx = src.index(ref_marker)
body = src[:idx]
refs = src[idx:]

# 正文 [N]/[N,M]/[N–M] → ^N^（en-dash U+2013）
body = re.sub(r"\[(\d+(?:[,\u2013]\d+)*)\]", r"^\1^", body)

# 参考文献列表 [N] → (N)（行首）
refs = re.sub(r"(?m)^\[(\d+)\]", r"(\1)", refs)

src = body + refs

open(DST, "w", encoding="utf-8").write(src)

# 简单校验：打印转换统计
n_sup = len(re.findall(r"\^(\d+(?:[,\u2013]\d+)*)\^", body))
n_ref = len(re.findall(r"(?m)^\(\d+\)", refs))
print(f"[OK] 写入 {DST}")
print(f"     上标引用数 = {n_sup}  参考文献条目 = {n_ref}")
# 摘要词数
wc = len(re.findall(r"\S+", new_abstract))
print(f"     摘要词数 = {wc}")
