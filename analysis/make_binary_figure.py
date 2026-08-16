#!/usr/bin/env python3
"""
二元 CO2/CH4 竞争吸附图：装载 vs P + 选择性 S vs P。
数据：classical_binary_CO2_CH4_1.2.csv（RASPA2 等摩尔 y=0.5，带电框架 + TraPPE）。
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "../"


def load(path):
    with open(path, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    P = np.array([float(r["P_MPa"]) for r in rows])
    qCO2 = np.array([float(r["CO2_mmol_g"]) for r in rows])
    qCH4 = np.array([float(r["CH4_mmol_g"]) for r in rows])
    S = np.array([float(r["selectivity_CO2_CH4"]) for r in rows])
    return P, qCO2, qCH4, S


def main():
    P, qCO2, qCH4, S = load(ROOT + "classical_gcmc/classical_binary_CO2_CH4_1.2.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))

    ax1.plot(P, qCO2, "o-", color="tab:red", label="CO$_2$")
    ax1.plot(P, qCH4, "s-", color="tab:blue", label="CH$_4$")
    ax1.set_xlabel("Pressure (MPa)")
    ax1.set_ylabel("Loading (mmol/g)")
    ax1.set_title("Equimolar binary, 333 K\n(charged classical baseline)")
    ax1.legend(frameon=False)
    ax1.set_xlim(0, 31)
    ax1.set_ylim(0, None)

    ax2.plot(P, S, "o-", color="0.3")
    ax2.axhline(1.0, color="0.8", ls=":")
    ax2.set_xlabel("Pressure (MPa)")
    ax2.set_ylabel("Selectivity $S = q_{CO_2}/q_{CH_4}$")
    ax2.set_title("CO$_2$/CH$_4$ selectivity (fixed-charge)")
    ax2.set_xlim(0, 31)
    ax2.set_ylim(0, 6)

    fig.tight_layout()
    out = ROOT + "analysis/fig_binary_co2_ch4.png"
    fig.savefig(out, dpi=150)
    print(f"[OK] {out}")


if __name__ == "__main__":
    main()
