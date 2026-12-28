#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修复投稿图脚本：去内嵌标题、统一图编号、修 Fig.1 文字重叠。
 1. 所有 set_title(...) 行删除（图题由论文 caption 提供，图内不再有标题）
 2. 输出文件名改为与论文图号一致：
      fig4_kerogen_structure.png  -> fig1_kerogen_structure.png   (论文 Fig.1)
      fig1_three_way.png          -> fig2_three_way.png           (论文 Fig.2)
      fig2_co2_polarization.png   -> fig3_co2_polarization.png    (论文 Fig.3)
      fig3_binary_competitive.png -> fig4_binary_competitive.png  (论文 Fig.4)
 3. make_structure_figure.py 图例从 upper left 移到 upper right，避免与 "(a)" 重叠
"""
import re

EDITS = {
    "make_paper_figures.py": [
        ("fig1_three_way.png", "fig2_three_way.png"),
        ("fig2_co2_polarization.png", "fig3_co2_polarization.png"),
        ("fig3_binary_competitive.png", "fig4_binary_competitive.png"),
        ("# Fig. 1  —— 三方 CH4", "# Fig. 2  —— 三方 CH4"),
        ("# Fig. 2  —— CO2 位点极化", "# Fig. 3  —— CO2 位点极化"),
        ("# Fig. 3  —— 二元竞争", "# Fig. 4  —— 二元竞争"),
    ],
    "make_structure_figure.py": [
        ("fig4_kerogen_structure.png", "fig1_kerogen_structure.png"),
        ('ax1.legend(loc="upper left",', 'ax1.legend(loc="upper right",'),
    ],
    "density_sensitivity.py": [],
}

# 删除所有 set_title 行（含缩进，整行）
TITLE_RE = re.compile(r"^[ \t]*[a-zA-Z0-9_]+\.set_title\(.*\)[ \t]*$")

for fname, repls in EDITS.items():
    with open(fname, encoding="utf-8") as f:
        lines = f.readlines()

    out = []
    n_title = 0
    for ln in lines:
        if TITLE_RE.match(ln.rstrip("\n")):
            n_title += 1
            continue  # 删除该行
        out.append(ln)

    text = "".join(out)
    n_repl = 0
    for a, b in repls:
        c = text.count(a)
        n_repl += c
        text = text.replace(a, b)

    with open(fname, "w", encoding="utf-8") as f:
        f.write(text)

    print(f"[{fname}] 删标题行 {n_title} 处；替换 {n_repl} 处")
