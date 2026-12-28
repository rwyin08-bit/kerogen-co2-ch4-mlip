#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
生成 ACS Omega TOC/abstract graphic（结构图 + 关键数字版，替代旧纯柱状图版）。

设计：左栏 II-C 干酪根单体球棍结构（O/N/S 杂原子放大高亮，即决定 CO₂ 吸附的
官能团），右栏两行核心结论：
  CO₂  —— fixed-charge ≈ MLIP（最深 O 位点 Q_st⁰ 30.2 vs 34.2 kJ/mol，无过结合）
  CH₄  —— 唯一系统缺口是色散（≈4–9 kJ/mol）

数据（来自 manuscript/analysis 已有结果，不臆造）：
  CO₂ 最深 O 位点 Q_st⁰：fixed-charge 30.2、MLIP 34.2，文献窗口 25–35。
  CH₄ 同类位点（site 4）Q_st⁰：like-for-like OPLS-AA 18.0、MLIP 13.7，实验窗口 12–20。
仅依赖 numpy + matplotlib（300 dpi + Times New Roman，与其它投稿图同规格）。
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = "../"   # 脚本在 submission_ACS_Omega/ 下，数据在 ../models、../classical_gcmc

matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})

ELEM_COLOR = {"C": "#3a3a3a", "H": "#cfcfcf", "O": "#d62728",
              "N": "#3050d0", "S": "#e6a817"}
R_COV = {"H": 0.31, "C": 0.76, "O": 0.66, "N": 0.71, "S": 1.05}
BOND_F = 1.25


def read_xyz(path):
    with open(path) as f:
        lines = f.readlines()
    n = int(lines[0].strip().split()[0])
    elems, coords = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        elems.append(p[0])
        coords.append([float(p[1]), float(p[2]), float(p[3])])
    return elems, np.array(coords)


def derive_bonds(elems, coords):
    bonds = []
    n = len(elems)
    for i in range(n):
        ri = R_COV[elems[i]]
        for j in range(i + 1, n):
            if np.linalg.norm(coords[i] - coords[j]) < (ri + R_COV[elems[j]]) * BOND_F:
                bonds.append((i, j))
    return bonds


# ---------------- 干酪根单体 ----------------
elems, coords = read_xyz(ROOT + "models/kerogens_xyz/kerogen_II-C.xyz")
bonds = derive_bonds(elems, coords)
c = coords - coords.mean(axis=0)

fig = plt.figure(figsize=(3.5, 2.0), dpi=300)

# ---- 左栏：单体球棍 ----
ax = fig.add_axes([0.00, 0.10, 0.56, 0.78], projection="3d")
for (i, j) in bonds:
    a, b = elems[i], elems[j]
    heavy = a if a != "H" else b
    if heavy == "H":
        heavy = "C"
    ax.plot([c[i, 0], c[j, 0]], [c[i, 1], c[j, 1]], [c[i, 2], c[j, 2]],
            color=ELEM_COLOR[heavy], lw=0.4, alpha=0.85, zorder=1)
for el in ("C", "H", "O", "N", "S"):
    idx = [k for k, e in enumerate(elems) if e == el]
    size = {"C": 8, "H": 3.5, "O": 27, "N": 23, "S": 32}[el]
    ax.scatter(c[idx, 0], c[idx, 1], c[idx, 2], s=size, c=ELEM_COLOR[el],
               edgecolor="k", linewidth=0.2, depthshade=False, zorder=3)

lo = c.min(axis=0) - 2.0
hi = c.max(axis=0) + 2.0
ax.set_xlim(lo[0], hi[0])
ax.set_ylim(lo[1], hi[1])
ax.set_zlim(lo[2], hi[2])
ax.set_box_aspect([hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]])
ax.set_axis_off()
ax.view_init(elev=12, azim=-55)

# 左栏底部元素图例（仅高亮杂原子）
lx = 0.05
for (lab, col) in [("O", ELEM_COLOR["O"]), ("N", ELEM_COLOR["N"]),
                   ("S", ELEM_COLOR["S"])]:
    fig.text(lx, 0.045, lab, color=col, fontsize=7, fontweight="bold",
             ha="left", va="center")
    lx += 0.055
fig.text(0.02, 0.045, "II-C kerogen (O/N/S highlighted):", fontsize=6.5,
         ha="left", va="center", color="0.3")

# ---- 右栏：核心结论 ----
axr = fig.add_axes([0.60, 0.10, 0.38, 0.78])
axr.axis("off")
axr.set_xlim(0, 1)
axr.set_ylim(0, 1)

# 标题
fig.text(0.5, 0.945,
         "Zero-shot MLIP validates fixed-charge CO$_2$ adsorption on shale kerogen",
         ha="center", va="top", fontsize=8.5, fontweight="bold")

# CO₂ 块（红）
axr.text(0.02, 0.90, "CO$_2$  (polar O/N)", fontsize=8, fontweight="bold",
         color=ELEM_COLOR["O"], va="top")
axr.text(0.02, 0.78, "fixed-charge $\\approx$ MLIP", fontsize=7.5, va="top")
axr.text(0.02, 0.66, "deepest O-site $Q_{st}^{0}$:", fontsize=7, va="top")
axr.text(0.02, 0.55, "30.2  vs  34.2 kJ/mol", fontsize=7.5, va="top",
         fontweight="bold")
axr.text(0.02, 0.44, "$\\rightarrow$ no overbinding", fontsize=7, va="top",
         style="italic", color="0.25")

# 分隔线
axr.plot([0.02, 0.98], [0.36, 0.36], color="0.6", lw=0.6)

# CH₄ 块（蓝）
axr.text(0.02, 0.28, "CH$_4$  (non-polar)", fontsize=8, fontweight="bold",
         color=ELEM_COLOR["N"], va="top")
axr.text(0.02, 0.16, "sole gap: dispersion", fontsize=7.5, va="top")
axr.text(0.02, 0.04, "$\\approx$ 4–9 kJ/mol", fontsize=7.5, va="top",
         fontweight="bold")

out = "figures/TOC_graphic.png"
fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"[OK] {out}")
print(f"  monomer: {len(elems)} atoms, {len(bonds)} bonds")
