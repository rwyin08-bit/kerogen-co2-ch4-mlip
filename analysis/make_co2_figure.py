#!/usr/bin/env python3
"""
CO2 vs CH4 位点结合能对比图（MLIP MACE-MP-0 零样本，对应论文 Fig 3a）。

产出两张图：
  fig_co2_site_dU.png   —— 同位点 ΔU(CH4) vs ΔU(CO2) 散点（按近邻元素着色）+ y=x 对角线；
                           对角线上方=CO2 更强吸附（静电/极化增强），极性 O 点偏离最大。
  fig_co2_site_ddU.png  —— 分位点类型（O/芳氢/芳香 C）的 ΔΔU=ΔU(CO2)-ΔU(CH4) 柱状图，
                           显示增强的位点选择性 O > 芳氢 > 芳香 C。

数据：../mlip/results/ch4_ii_c_sites_150.csv（steps=150 对齐版）与 co2_ii_c_sites.csv。
"""

import argparse
import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    rows = []
    with open(path) as f:
        for row in csv.DictReader(f):
            rows.append((int(row["site"]), row["nearest_element"],
                         float(row["dU_kJ_mol"])))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ch4", default="../mlip/results/ch4_ii_c_sites_150.csv")
    ap.add_argument("--co2", default="../mlip/results/co2_ii_c_sites.csv")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    ch4 = {s: (el, u) for s, el, u in load(args.ch4)}
    co2 = {s: (el, u) for s, el, u in load(args.co2)}
    sites = sorted(set(ch4) & set(co2))

    el_color = {"O": "#d62728", "H": "#7f7f7f", "C": "#1f77b4",
                "N": "#2ca02c", "S": "#ff7f0e"}

    # ---- Fig A：同位点 ΔU 散点 ----
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    for s in sites:
        el_c, u_c = ch4[s]
        el_o, u_o = co2[s]
        ax.scatter(u_c, u_o, s=64, c=el_color.get(el_c, "#000"),
                   edgecolor="k", linewidth=0.6, zorder=3,
                   label=el_c if el_c not in ax.get_legend_handles_labels()[1] else "")
    lo = min(min(u for _, u in ch4.values()), min(u for _, u in co2.values())) - 2
    hi = max(max(u for _, u in ch4.values()), max(u for _, u in co2.values())) + 2
    ax.plot([lo, hi], [lo, hi], "k--", lw=0.8, label="y = x (ΔΔU = 0)")
    ax.axhline(0, color="0.6", lw=0.5)
    ax.axvline(0, color="0.6", lw=0.5)
    ax.set_xlabel("ΔU(CH$_4$)  [kJ/mol]")
    ax.set_ylabel("ΔU(CO$_2$)  [kJ/mol]")
    ax.set_title("MACE-MP-0 zero-shot site binding\n(shaded above y=x = CO$_2$ stronger)")
    # 给 O 位点标注
    for s in sites:
        if ch4[s][0] == "O":
            ax.annotate("O site", (ch4[s][1], co2[s][1]),
                        xytext=(4, 4), textcoords="offset points",
                        color=el_color["O"], fontweight="bold")
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    fig.tight_layout()
    f1 = os.path.join(args.outdir, "fig_co2_site_dU.png")
    fig.savefig(f1, dpi=160)
    print(f"[OK] {f1}")

    # ---- Fig B：分位点类型 ΔΔU 柱状 ----
    by_el = defaultdict(list)
    for s in sites:
        el = ch4[s][0]
        by_el[el].append(co2[s][1] - ch4[s][1])
    # 顺序固定：O, N, S, H, C
    order = [e for e in ["O", "N", "S", "H", "C"] if e in by_el]
    means = [np.mean(by_el[e]) for e in order]
    errs = [np.std(by_el[e]) for e in order] if any(len(by_el[e]) > 1 for e in order) else None

    fig, ax = plt.subplots(figsize=(4.6, 4.0))
    bars = ax.bar(order, means, yerr=errs if errs else None,
                  color=[el_color[e] for e in order], capsize=4, width=0.6)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_ylabel("ΔΔU = ΔU(CO$_2$)−ΔU(CH$_4$)  [kJ/mol]")
    ax.set_xlabel("nearest framework element")
    ax.set_title("CO$_2$ electrostatic/polarization\nenhancement by site type")
    for b, m in zip(bars, means):
        ax.text(b.get_x() + b.get_width()/2, m - 0.6, f"{m:.1f}",
                ha="center", va="top", fontsize=9)
    fig.tight_layout()
    f2 = os.path.join(args.outdir, "fig_co2_site_ddU.png")
    fig.savefig(f2, dpi=160)
    print(f"[OK] {f2}")


if __name__ == "__main__":
    main()
