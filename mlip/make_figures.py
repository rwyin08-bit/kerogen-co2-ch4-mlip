#!/usr/bin/env python3
"""
零样本 MLIP CH4 吸附评估 —— 出图（阶段 0 可交付物）。

读 results/ch4_benzene_benchmark*.csv 与 results/ch4_ii_c_sites.csv，生成：
  fig1_dispersion_benchmark.png   色散 + 约束基准：MP-0 vs OFF23，单苯 + 夹层(d=8/d=7)，对照 CCSD(T)
  fig2_site_binding.png           位点分辨结合能：CH4 在 II-C 单体表面位点 ΔU（按最近元素着色）

用法：python mlip/make_figures.py（需先跑完 CSV）
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")

ELEMENT_COLOR = {"C": "#333333", "H": "#bbbbbb", "O": "#d62728",
                 "N": "#1f77b4", "S": "#ffc800"}
MODEL_COLOR = {"MACE-MP-0": "#4472c4", "MACE-OFF23": "#ed7d31"}
REF_CCSDT = -5.0              # CH4–苯 CCSD(T) ~ -5.0 kJ/mol
QST_BAND = (12.0, 20.0)       # 实验 CH4/干酪根 Q_st 区间 kJ/mol


def load_bench(path):
    rows = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            rows[(r["system"], r["model"])] = float(r["dU_kJ_mol"])
    return rows


def load_sites(path):
    sites = []
    with open(path) as f:
        for r in csv.DictReader(f):
            sites.append((int(r["site"]), float(r["dU_kJ_mol"]),
                          r["nearest_element"], float(r["dist_A"])))
    sites.sort(key=lambda x: x[1])
    return sites


def fig_dispersion(bench, out):
    """bench 合并了 d=7/d=8 的 (system, model) -> kJ/mol。"""
    groups = [
        ("CH$_4$–benzene\nsingle surface", "CH4-benzene"),
        ("CH$_4$–sandwich\nd = 8 Å", "CH4-sandwich(d=8.0)"),
        ("CH$_4$–sandwich\nd = 7 Å", "CH4-sandwich(d=7.0)"),
    ]
    models = ["MACE-MP-0", "MACE-OFF23"]
    x = list(range(len(groups)))
    width = 0.36

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for i, m in enumerate(models):
        vals = [bench.get((key, m), float("nan")) for _, key in groups]
        lbl = ("MACE-MP-0 (PBE, no disp.)" if m == "MACE-MP-0"
               else "MACE-OFF23 (disp.-corrected)")
        ax.bar([xi - width/2 + i*width for xi in x], vals, width,
               color=MODEL_COLOR[m], label=lbl)
        for xi, v in zip(x, vals):
            ax.text(xi - width/2 + i*width, v - 0.5, f"{v:.1f}",
                    ha="center", va="top", fontsize=8)
    ax.axhline(REF_CCSDT, color="k", ls="--", lw=1)
    ax.text(0.42, REF_CCSDT + 0.15, "CCSD(T) CH$_4$–benzene", fontsize=8)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([g for g, _ in groups], fontsize=8)
    ax.set_ylabel("CH$_4$ binding energy $\\Delta U$ (kJ/mol)")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("Dispersion deficit vs. confinement enhancement", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_sites(sites, out):
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    xs = list(range(len(sites)))
    vals = [s[1] for s in sites]
    cols = [ELEMENT_COLOR.get(s[2], "#888888") for s in sites]
    ax.bar(xs, vals, color=cols, edgecolor="k", lw=0.5)
    ax.axhline(0, color="k", lw=0.8)
    ax.axhline(vals[0], color="#d62728", ls="--", lw=1)
    ax.text(0.5, vals[0] + 0.4, f"best $\\Delta U$ = {vals[0]:.1f} kJ/mol",
            fontsize=8, color="#d62728")
    ax.axhspan(-QST_BAND[1], -QST_BAND[0], color="#2ca02c", alpha=0.12)
    ax.text(len(xs)-0.4, -QST_BAND[0], "exp. $Q_\\mathrm{st}^0$ (12–20 kJ/mol)",
            ha="right", va="bottom", fontsize=8, color="#2ca02c")
    ax.set_xticks(xs)
    ax.set_xticklabels([s[2] for s in sites], fontsize=9)
    ax.set_xlabel("site (ranked by $\\Delta U$; label = nearest framework element)")
    ax.set_ylabel("CH$_4$ binding energy $\\Delta U$ (kJ/mol)")
    ax.set_title("Site-resolved CH$_4$–kerogen(II-C monomer), MACE-MP-0")
    from matplotlib.patches import Patch
    handles = [Patch(color=c, label=el) for el, c in ELEMENT_COLOR.items()]
    ax.legend(handles=handles, fontsize=8, frameon=False, ncol=5, loc="lower right")
    fig.tight_layout()
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"[OK] {out}")


def main():
    bench = {}
    for name in ["ch4_benzene_benchmark.csv", "ch4_benzene_benchmark_d8.csv"]:
        p = os.path.join(RESULTS, name)
        if os.path.exists(p):
            bench.update(load_bench(p))
    if bench:
        fig_dispersion(bench, os.path.join(RESULTS, "fig1_dispersion_benchmark.png"))
    else:
        print("[跳过] 苯基准 CSV 缺失")

    sites_path = os.path.join(RESULTS, "ch4_ii_c_sites.csv")
    if os.path.exists(sites_path):
        fig_sites(load_sites(sites_path), os.path.join(RESULTS, "fig2_site_binding.png"))
    else:
        print(f"[跳过] 位点 CSV 尚未生成：{sites_path}")


if __name__ == "__main__":
    main()
