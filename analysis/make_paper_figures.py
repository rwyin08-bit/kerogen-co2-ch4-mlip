#!/usr/bin/env python3
"""
投稿级出图：把三方 CH4 / CO2 位点极化 / 二元竞争 拼成多面板图，统一 300 dpi + Times New Roman。

输出（对应论文图编号）：
  fig1_three_way.png           Fig.1   (a) CH4 等温线三方  (b) Q_st 三方柱
  fig2_co2_polarization.png    Fig.2   (a) CO2 vs CH4 位点 dU 散点  (b) 分元素 ΔΔU 柱
  fig3_binary_competitive.png  Fig.3   (a) 二元装载  (b) 选择性 S

数据：与 make_three_way_figure.py / make_co2_figure.py / make_binary_figure.py 相同。
"""
import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = "../"

# ---- 投稿规格：Times New Roman + 300 dpi ----
matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10,
    "axes.titlesize": 10,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "axes.linewidth": 0.8,
    "savefig.dpi": 300,
})


def read_lines(path):
    with open(path, "rb") as f:
        data = f.read()
    for enc in ("utf-8", "gbk"):
        try:
            return data.decode(enc).splitlines()
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", errors="replace").splitlines()


def load_isotherm(path):
    """通用等温线加载：返回 (P[MPa], q[mmol/g])，按 P 排序。"""
    lines = [ln for ln in read_lines(path)
             if ln.strip() and not ln.strip().startswith("#")]
    reader = csv.reader(lines)
    header = [h.strip().lower() for h in next(reader)]
    iP = header.index("p_mpa") if "p_mpa" in header else header.index("pressure_mpa")
    iq = header.index("loading_mmol_g") if "loading_mmol_g" in header else header.index("loading_mol_uc")
    P, q = [], []
    for row in reader:
        if len(row) <= max(iP, iq):
            continue
        try:
            P.append(float(row[iP])); q.append(float(row[iq]))
        except (ValueError, IndexError):
            continue
    P, q = np.array(P, float), np.array(q, float)
    o = np.argsort(P)
    return P[o], q[o]


def load_sites(path):
    """位点结合能：site / nearest_element / dU_kJ_mol。"""
    rows = []
    with open(path) as f:
        for row in csv.DictReader(f):
            rows.append((int(row["site"]), row["nearest_element"],
                         float(row["dU_kJ_mol"])))
    return rows


def panel_label(ax, letter):
    ax.text(0.0, 1.05, f"({letter})", transform=ax.transAxes,
            fontsize=12, fontweight="bold", va="bottom", ha="left")


# ======================================================================
# Fig. 1  —— 三方 CH4
# ======================================================================
def fig1():
    P_e, q_e = load_isotherm(ROOT + "data/experimental/CH4_isotherm_reference.csv")
    P_r, q_r = load_isotherm(ROOT + "classical_gcmc/classical_CH4_1.2.csv")
    mace_path = ROOT + "mlip/mlip_CH4_T333.csv"
    has_mace = os.path.isfile(mace_path)
    P_m, q_m = load_isotherm(mace_path) if has_mace else (np.array([]), np.array([]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))

    # (a) 等温线
    ax1.plot(P_e, q_e, "ko-", mfc="none", ms=6, label="Experiment (Li 2018, SCN009)")
    ax1.plot(P_r, q_r, "b^--", ms=6,
             label="Classical GCMC (RASPA2, 1.2 g/cm$^3$)")
    if has_mace:
        ax1.plot(P_m, q_m, "rs-", ms=5,
                 label="MLIP GCMC (MACE-MP-0, trend only)")
    ax1.set_xlabel("Pressure (MPa)")
    ax1.set_ylabel("Absolute CH$_4$ loading (mmol/g)")
    ax1.set_title("CH$_4$ adsorption isotherms (333 K)", loc="left")
    ax1.legend(frameon=False)
    ax1.set_xlim(0, 31)
    ax1.set_ylim(0, 0.55)
    if has_mace:
        ax1.annotate("MLIP (MACE-MP-0) $Q_{st}^0$ = 15.2 kJ/mol\n"
                     "(O-site, in exp. 12–20 window)\n"
                     "isotherm: reduced-step GCMC, trend only",
                     xy=(0.03, 0.97), xycoords="axes fraction",
                     va="top", ha="left", fontsize=7.5,
                     bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="0.6"))
    panel_label(ax1, "a")

    # (b) Q_st 柱
    ax2.axhspan(12.0, 20.0, color="0.90", zorder=0)
    ax2.text(0.5, 12.4, "experimental window 12–20 kJ/mol", fontsize=8,
             ha="left", va="bottom", color="0.35")
    labels = ["MLIP\n(MACE-MP-0,\nO-site)", "Classical\n(Dreiding+\nTraPPE)",
              "Experiment\n(shale / kerogen)"]
    vals = [15.2, 22.9, 15.5]
    errs = [0.0, 0.0, 4.5]
    colors = ["tab:red", "tab:blue", "0.4"]
    for i, (l, v, e, c) in enumerate(zip(labels, vals, errs, colors)):
        ax2.bar(i, v, yerr=e, color=c, alpha=0.85, width=0.6, capsize=6, label=l)
    ax2.axhline(19.2, color="0.4", ls=":", lw=1)
    ax2.text(2.35, 19.4, "Rexer 2014 (19.2)", fontsize=7, color="0.3")
    ax2.set_xticks(range(3)); ax2.set_xticklabels(labels, fontsize=8)
    ax2.set_ylabel("$Q_{st}^0$ (kJ/mol)")
    ax2.set_title("Zero-coverage isosteric heat of CH$_4$", loc="left")
    ax2.set_ylim(0, 24)
    ax2.grid(axis="y", alpha=0.3)
    panel_label(ax2, "b")

    fig.tight_layout()
    out = ROOT + "analysis/fig1_three_way.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] {out}")


# ======================================================================
# Fig. 2  —— CO2 位点极化
# ======================================================================
def fig2():
    ch4 = {s: (el, u) for s, el, u in load_sites(ROOT + "mlip/results/ch4_ii_c_sites_150.csv")}
    co2 = {s: (el, u) for s, el, u in load_sites(ROOT + "mlip/results/co2_ii_c_sites.csv")}
    sites = sorted(set(ch4) & set(co2))
    el_color = {"O": "#d62728", "H": "#7f7f7f", "C": "#1f77b4",
                "N": "#2ca02c", "S": "#ff7f0e"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.2))

    # (a) 同位点 ΔU 散点
    for s in sites:
        el_c, u_c = ch4[s]
        el_o, u_o = co2[s]
        ax1.scatter(u_c, u_o, s=64, c=el_color.get(el_c, "#000"),
                    edgecolor="k", linewidth=0.6, zorder=3,
                    label=el_c if el_c not in ax1.get_legend_handles_labels()[1] else "")
    lo = min(min(u for _, u in ch4.values()), min(u for _, u in co2.values())) - 2
    hi = max(max(u for _, u in ch4.values()), max(u for _, u in co2.values())) + 2
    ax1.plot([lo, hi], [lo, hi], "k--", lw=0.8, label="y = x ($\Delta\Delta U$ = 0)")
    ax1.axhline(0, color="0.6", lw=0.5)
    ax1.axvline(0, color="0.6", lw=0.5)
    ax1.set_xlabel("$\Delta U$(CH$_4$)  [kJ/mol]")
    ax1.set_ylabel("$\Delta U$(CO$_2$)  [kJ/mol]")
    ax1.set_title("MACE-MP-0 zero-shot site binding", loc="left")
    for s in sites:
        if ch4[s][0] == "O":
            ax1.annotate("O site", (ch4[s][1], co2[s][1]),
                         xytext=(4, 4), textcoords="offset points",
                         color=el_color["O"], fontweight="bold")
    ax1.legend(loc="upper left", frameon=False, fontsize=8)
    ax1.set_xlim(lo, hi); ax1.set_ylim(lo, hi)
    panel_label(ax1, "a")

    # (b) 分元素 ΔΔU 柱
    by_el = defaultdict(list)
    for s in sites:
        el = ch4[s][0]
        by_el[el].append(co2[s][1] - ch4[s][1])
    order = [e for e in ["O", "N", "S", "H", "C"] if e in by_el]
    means = [np.mean(by_el[e]) for e in order]
    errs = ([np.std(by_el[e]) for e in order]
            if any(len(by_el[e]) > 1 for e in order) else None)
    bars = ax2.bar(order, means, yerr=errs if errs else None,
                   color=[el_color[e] for e in order], capsize=4, width=0.6)
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_ylabel("$\Delta\Delta U$ = $\Delta U$(CO$_2$)$-$\Delta U$(CH$_4$)  [kJ/mol]")
    ax2.set_xlabel("nearest framework element")
    ax2.set_title("CO$_2$ electrostatic/polarization enhancement", loc="left")
    for b, m in zip(bars, means):
        ax2.text(b.get_x() + b.get_width() / 2, m - 0.6, f"{m:.1f}",
                 ha="center", va="top", fontsize=9)
    panel_label(ax2, "b")

    fig.tight_layout()
    out = ROOT + "analysis/fig2_co2_polarization.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] {out}")


# ======================================================================
# Fig. 3  —— 二元竞争
# ======================================================================
def fig3():
    path = ROOT + "classical_gcmc/classical_binary_CO2_CH4_1.2.csv"
    with open(path, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    P = np.array([float(r["P_MPa"]) for r in rows])
    qCO2 = np.array([float(r["CO2_mmol_g"]) for r in rows])
    qCH4 = np.array([float(r["CH4_mmol_g"]) for r in rows])
    S = np.array([float(r["selectivity_CO2_CH4"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))

    ax1.plot(P, qCO2, "o-", color="tab:red", label="CO$_2$")
    ax1.plot(P, qCH4, "s-", color="tab:blue", label="CH$_4$")
    ax1.set_xlabel("Pressure (MPa)")
    ax1.set_ylabel("Loading (mmol/g)")
    ax1.set_title("Equimolar binary, 333 K", loc="left")
    ax1.legend(frameon=False)
    ax1.set_xlim(0, 31)
    ax1.set_ylim(0, None)
    panel_label(ax1, "a")

    ax2.plot(P, S, "o-", color="0.3")
    ax2.axhline(1.0, color="0.8", ls=":")
    ax2.set_xlabel("Pressure (MPa)")
    ax2.set_ylabel("Selectivity $S = q_{CO_2}/q_{CH_4}$")
    ax2.set_title("CO$_2$/CH$_4$ selectivity (fixed-charge)", loc="left")
    ax2.set_xlim(0, 31)
    ax2.set_ylim(0, 6)
    panel_label(ax2, "b")

    fig.tight_layout()
    out = ROOT + "analysis/fig3_binary_competitive.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] {out}")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
