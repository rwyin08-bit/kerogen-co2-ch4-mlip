#!/usr/bin/env python3
"""
投稿级结构图 Fig.4：II-C 干酪根单体 + 8 单体无定形框架。

  (a) 单个 II-C 单体（481 原子，C242H219N5O13S2）球棍模型，按元素着色，
      O/N/S 杂原子放大标注（展示决定 CO2 吸附的官能团化学）。
  (b) 8 单体周期框架（3848 原子，33.74 Å 立方盒，1.2 g/cm3）骨架视图，
      显示无定形纳米孔网络 + 杂原子空间分布。

数据：
  单体  models/kerogens_xyz/kerogen_II-C.xyz（标准 xyz，无键 → 按共价半径推导）
  框架  classical_gcmc/kerogen_relaxed_1.2_relaxed.data（LAMMPS，含 Atoms/Bonds 段）

仅依赖 numpy + matplotlib（300 dpi + Times New Roman，与 make_paper_figures.py 同规格）。
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = "../"

matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10,
})

# CPK 配色
ELEM_COLOR = {"C": "#3a3a3a", "H": "#cfcfcf", "O": "#d62728",
              "N": "#3050d0", "S": "#e6a817"}

# 共价半径（Angstrom），用于单体键连推导
R_COV = {"H": 0.31, "C": 0.76, "O": 0.66, "N": 0.71, "S": 1.05}
BOND_F = 1.25

TYPE2ELEM = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}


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
    """按共价半径推导键连（单体）。"""
    bonds = []
    n = len(elems)
    for i in range(n):
        ri = R_COV[elems[i]]
        for j in range(i + 1, n):
            d = np.linalg.norm(coords[i] - coords[j])
            if d < (ri + R_COV[elems[j]]) * BOND_F:
                bonds.append((i, j))
    return bonds


def read_lammps_data(path):
    """解析 LAMMPS data：返回 (elems, coords, bonds, box_L)。"""
    with open(path) as f:
        lines = f.readlines()
    L = None
    for ln in lines:
        if "xlo xhi" in ln:
            p = ln.split()
            L = float(p[1]) - float(p[0])
            break

    # 段头可能带注释（如 "Atoms # molecular"），用 startswith 定位
    def find_section(name):
        for idx, ln in enumerate(lines):
            if ln.strip().startswith(name):
                return idx
        return -1

    i_atoms = find_section("Atoms")
    i_bonds = find_section("Bonds")

    # Atoms 段（id mol type x y z，取列 3/4/5）
    elems, coords = [], []
    j = i_atoms + 1
    while j < len(lines):
        s = lines[j].strip()
        if s.startswith(("Bonds", "Velocities", "Angles", "Dihedrals", "Impropers")):
            break
        p = lines[j].split()
        if len(p) >= 5 and p[0].isdigit():
            elems.append(TYPE2ELEM[int(p[2])])
            coords.append([float(p[3]), float(p[4]), float(p[5])])
        j += 1

    # Bonds 段（bid btype atom1 atom2）
    bonds = []
    if i_bonds >= 0:
        j = i_bonds + 1
        while j < len(lines):
            s = lines[j].strip()
            if s.startswith(("Angles", "Dihedrals", "Impropers", "Velocities")):
                break
            p = lines[j].split()
            if len(p) >= 4 and p[0].isdigit():
                bonds.append((int(p[2]) - 1, int(p[3]) - 1))
            j += 1
    return elems, np.array(coords), bonds, L


def draw_bonds(ax, coords, bonds, elems, lw=0.6, alpha=0.9):
    """把键画成线段，颜色取两端重原子（非 H）颜色，全 H 键灰色。"""
    seg = []
    cols = []
    for (i, j) in bonds:
        a, b = elems[i], elems[j]
        heavy = a if a != "H" else b
        if heavy == "H":
            heavy = "C"
        seg.append((coords[i], coords[j]))
        cols.append(ELEM_COLOR[heavy])
    for (p1, p2), c in zip(seg, cols):
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]],
                color=c, lw=lw, alpha=alpha, zorder=1)


def panel_label(ax, letter, x=0.02, y=0.95):
    ax.text2D(x, y, f"({letter})", transform=ax.transAxes,
              fontsize=13, fontweight="bold", va="top", ha="left")


def fig():
    # ---- (a) 单体 ----
    elems_m, coords_m = read_xyz(ROOT + "models/kerogens_xyz/kerogen_II-C.xyz")
    bonds_m = derive_bonds(elems_m, coords_m)
    c = coords_m - coords_m.mean(axis=0)

    fig = plt.figure(figsize=(9.6, 4.6))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")

    draw_bonds(ax1, c, bonds_m, elems_m, lw=0.7)

    for el in ("C", "H", "O", "N", "S"):
        idx = [k for k, e in enumerate(elems_m) if e == el]
        size = {"C": 18, "H": 8, "O": 60, "N": 50, "S": 70}[el]
        ax1.scatter(c[idx, 0], c[idx, 1], c[idx, 2],
                    s=size, c=ELEM_COLOR[el], edgecolor="k",
                    linewidth=0.3, depthshade=False, label=el, zorder=3)

    ax1.set_title("II-C monomer (C$_{242}$H$_{219}$N$_5$O$_{13}$S$_2$)", loc="center", fontsize=9)
    ax1.legend(loc="upper left", fontsize=8, frameon=False, ncol=5,
               markerscale=0.6, handletextpad=0.1, columnspacing=0.6)
    panel_label(ax1, "a")
    _set_3d(ax1)

    # ---- (b) 框架 ----
    elems_f, coords_f, bonds_f, L = read_lammps_data(
        ROOT + "classical_gcmc/kerogen_relaxed_1.2_relaxed.data")

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    draw_bonds(ax2, coords_f, bonds_f, elems_f, lw=0.25, alpha=0.55)

    # 重原子着色（H 略去以减重，但保留其空间体积感用极淡点）
    for el in ("C", "O", "N", "S"):
        idx = [k for k, e in enumerate(elems_f) if e == el]
        size = {"C": 4, "O": 12, "N": 11, "S": 15}[el]
        ax2.scatter(coords_f[idx, 0], coords_f[idx, 1], coords_f[idx, 2],
                    s=size, c=ELEM_COLOR[el], edgecolor="none",
                    depthshade=False, zorder=3)

    # 周期盒轮廓
    for a in (0, L):
        for b in (0, L):
            ax2.plot([a, a], [b, b], [0, L], color="k", lw=0.5, alpha=0.35)
            ax2.plot([a, a], [0, L], [b, b], color="k", lw=0.5, alpha=0.35)
            ax2.plot([0, L], [a, a], [b, b], color="k", lw=0.5, alpha=0.35)

    ax2.set_title("8-monomer framework (3848 atoms, 33.74 Å, 1.2 g/cm$^3$)",
                  loc="center", fontsize=9)
    panel_label(ax2, "b")
    _set_3d(ax2)

    fig.tight_layout()
    out = ROOT + "analysis/fig4_kerogen_structure.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] {out}")
    print(f"  monomer: {len(elems_m)} atoms, {len(bonds_m)} bonds")
    print(f"  framework: {len(elems_f)} atoms, {len(bonds_f)} bonds, box {L:.2f} A")


def _set_3d(ax):
    ax.set_axis_off()
    ax.view_init(elev=18, azim=-60)


if __name__ == "__main__":
    fig()
