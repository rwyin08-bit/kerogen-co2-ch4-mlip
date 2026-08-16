#!/usr/bin/env python3
"""
三方对比图：CH4 吸附等温线 + 等量吸附热 Q_st 汇总。

数据：
  - 经典 GCMC（RASPA2）          classical_CH4.csv
  - 经典 GCMC（numpy 互验）      lj_CH4_T333.csv
  - 实验 Li 2018（重建）         CH4_isotherm_reference.csv
  - MLIP Q_st（MACE-MP-0，O 位点）= 15.2 kJ/mol（来自 zero_shot_mlip_assessment.md）

输出两张图：
  fig_three_way_isotherm.png   等温线三方（含 LJ 互验）
  fig_three_way_qst.png        Q_st 三方（MLIP / 经典 / 实验窗口）
"""

import csv
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "../"


def read_lines(path):
    with open(path, "rb") as f:
        data = f.read()
    for enc in ("utf-8", "gbk"):
        try:
            return data.decode(enc).splitlines()
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", errors="replace").splitlines()


def load(path):
    lines = [ln for ln in read_lines(path)
             if ln.strip() and not ln.strip().startswith("#")]
    reader = csv.reader(lines)
    header = [h.strip() for h in next(reader)]
    def col(*names):
        for n in names:
            for i, h in enumerate(header):
                if h.lower() == n.lower():
                    return i
        return None
    iP = col("P_MPa", "pressure_MPa")
    iq = col("loading_mmol_g", "loading_mol_uc")
    P, q = [], []
    for row in reader:
        if len(row) <= max(iP, iq):
            continue
        try:
            p, v = float(row[iP]), float(row[iq])
        except (ValueError, IndexError):
            continue
        P.append(p); q.append(v)
    P, q = np.array(P, float), np.array(q, float)
    o = np.argsort(P)
    return P[o], q[o]


def main():
    P_e, q_e = load(ROOT + "data/experimental/CH4_isotherm_reference.csv")
    # 经典臂取 1.2 g/cm³ 压实后的重算等温线（classical_CH4_1.2.csv）
    P_r, q_r = load(ROOT + "classical_gcmc/classical_CH4_1.2.csv")

    mace_path = ROOT + "mlip/mlip_CH4_T333.csv"
    has_mace = os.path.isfile(mace_path)
    P_m, q_m = load(mace_path) if has_mace else (np.array([]), np.array([]))

    # ---- 图 1：等温线三方 ----
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    ax.plot(P_e, q_e, "ko-", mfc="none", ms=6, label="Experiment (Li 2018, SCN009)")
    ax.plot(P_r, q_r, "b^--", ms=6,
            label="Classical GCMC (RASPA2, 1.2 g/cm$^3$)")
    if has_mace:
        ax.plot(P_m, q_m, "rs-", ms=5,
                label="MLIP GCMC (MACE-MP-0, trend only)")
    ax.set_xlabel("Pressure (MPa)")
    ax.set_ylabel("Absolute CH$_4$ loading (mmol/g)")
    ax.set_title("CH$_4$ on kerogen II-C, 333 K")
    ax.legend(frameon=False, fontsize=8)
    ax.set_xlim(0, 31)
    ax.set_ylim(0, 0.55)
    if has_mace:
        ax.annotate("MLIP (MACE-MP-0) $Q_{st}^0$ = 15.2 kJ/mol\n"
                    "(O-site, in exp. 12–20 window)\n"
                    "isotherm: reduced-step GCMC, trend only",
                    xy=(0.03, 0.97), xycoords="axes fraction",
                    va="top", ha="left", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="0.6"))
    else:
        ax.annotate("MLIP (MACE-MP-0) $Q_{st}^0$ = 15.2 kJ/mol\n"
                    "(O-site, in exp. 12–20 window)\n"
                    "— full isotherm not run (CPU)",
                    xy=(0.03, 0.97), xycoords="axes fraction",
                    va="top", ha="left", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="0.6"))
    fig.tight_layout()
    out1 = ROOT + "analysis/fig_three_way_isotherm.png"
    fig.savefig(out1, dpi=150)
    print(f"[OK] {out1}")

    # ---- 图 2：Q_st 三方 ----
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.axhspan(12.0, 20.0, color="0.90", zorder=0)
    ax.text(0.5, 12.4, "experimental window 12–20 kJ/mol", fontsize=8,
            ha="left", va="bottom", color="0.35")
    labels = ["MLIP\n(MACE-MP-0,\nO-site)", "Classical\n(Dreiding+\nTraPPE)",
              "Experiment\n(shale / kerogen)"]
    vals = [15.2, 22.9, 15.5]
    errs = [0.0, 0.0, 4.5]   # 实验窗口 ±(20-12)/2≈4，中值取 15.5
    colors = ["tab:red", "tab:blue", "0.4"]
    for i, (l, v, e, c) in enumerate(zip(labels, vals, errs, colors)):
        ax.bar(i, v, yerr=e, color=c, alpha=0.85, width=0.6, capsize=6,
               label=l)
    ax.axhline(19.2, color="0.4", ls=":", lw=1)
    ax.text(2.35, 19.4, "Rexer 2014 (19.2)", fontsize=7, color="0.3")
    ax.set_xticks(range(3)); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("$Q_{st}^0$ (kJ/mol)")
    ax.set_title("Zero-coverage isosteric heat of CH$_4$")
    ax.set_ylim(0, 24)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    out2 = ROOT + "analysis/fig_three_way_qst.png"
    fig.savefig(out2, dpi=150)
    print(f"[OK] {out2}")


if __name__ == "__main__":
    main()
