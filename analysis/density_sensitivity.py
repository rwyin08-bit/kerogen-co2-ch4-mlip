#!/usr/bin/env python3
"""
密度敏感性分析（评审 #1b）：CH4 容量 vs 干酪根密度 (1.035/1.1/1.2/1.3 g/cm³)。

对每个密度的 GCMC 等温线取 q@30 MPa（直接测量，无外推）为主容量指标，Langmuir q_m
为次指标，画"容量 vs 密度"曲线并叠实验 n0=0.428 mmol/g 横线，展示：
  (1) 容量随密度单调下降（物理：孔隙体积减小）；
  (2) 容量在 ≈1.13 g/cm³ 处越过实验值——在 a-priori 1.2 g/cm³ 的 *下方*，
      即 a-priori 密度不是"事后拟合容量"的取值（拟合值应落在 ≈1.13，而非 1.2）。

用法：
  python density_sensitivity.py [--csvdir ../classical_gcmc/scan] [--out fig2_density_sensitivity.png]
"""
import argparse, os, csv, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N0_EXP = 0.428  # mmol/g（Li2018 SCN009 Langmuir 最大绝对吸附量）
DENSITIES = [1.035, 1.1, 1.2, 1.3]


def lang(P, qm, b):
    return qm * b * P / (1.0 + b * P)


def fit_langmuir(P, q):
    """Lineweaver-Burk 线性化 1/q = 1/qm + (1/(qm b)) 1/P → qm, b, R²（含保护）。"""
    if np.any(q <= 0):
        return np.nan, np.nan, np.nan
    invP, invq = 1.0 / P, 1.0 / q
    A = np.vstack([np.ones_like(invP), invP]).T
    coef, *_ = np.linalg.lstsq(A, invq, rcond=None)
    if coef[0] <= 0:
        return np.nan, np.nan, np.nan
    qm, b = 1.0 / coef[0], coef[0] / coef[1]
    resid = q - lang(P, qm, b)
    ss_res, ss_tot = np.sum(resid**2), np.sum((q - np.mean(q))**2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    return qm, b, r2


def load_csv(path):
    P, q = [], []
    with open(path) as f:
        rd = csv.DictReader(f)
        for row in rd:
            P.append(float(row["P_MPa"]))
            q.append(float(row["loading_mmol_g"]))
    return np.array(P), np.array(q)


def crossover_density(d_arr, q30_arr):
    """线性插值求 q@30MPa 越过 n0 的密度（单调下降假设）。"""
    idx = np.where(q30_arr >= N0_EXP)[0]
    if len(idx) == 0 or len(idx) == len(q30_arr):
        return np.nan
    i = idx[-1]          # 最后一个 >= n0 的点
    j = i + 1            # 第一个 < n0 的点
    if j >= len(q30_arr):
        return np.nan
    rho = d_arr[i] + (d_arr[j] - d_arr[i]) * (q30_arr[i] - N0_EXP) / (q30_arr[i] - q30_arr[j])
    return rho


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csvdir", default="../classical_gcmc/scan")
    ap.add_argument("--out", default="fig2_density_sensitivity.png")
    args = ap.parse_args()

    rows = []
    for d in DENSITIES:
        tag = f"{d}".replace(".", "_")
        path = os.path.join(args.csvdir, f"classical_CH4_{tag}.csv")
        if not os.path.isfile(path):
            print(f"[WARN] 缺 {path}，跳过", file=sys.stderr)
            continue
        P, q = load_csv(path)
        qm, b, r2 = fit_langmuir(P, q)
        kh = qm * b if not np.isnan(qm) else np.nan
        q30 = q[-1]
        rows.append((d, qm, b, r2, kh, q30))
        print(f"rho={d:.3f}  q_m={qm:.4f}  b={b:.4f}  R²={r2:.4f}  "
              f"K_H={kh:.4f}  q@30MPa={q30:.4f}  (n0={N0_EXP})")

    if len(rows) < 2:
        print("[ERR] CSV 不足，先跑 density_scan.sh")
        return

    d_arr = np.array([r[0] for r in rows])
    qm_arr = np.array([r[1] for r in rows])
    q30_arr = np.array([r[5] for r in rows])
    rho_c = crossover_density(d_arr, q30_arr)
    print(f"crossover density (q@30MPa = n0) = {rho_c:.3f} g/cm³")

    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.plot(d_arr, q30_arr, "o-", color="#d62728", lw=1.6, ms=6,
            label="loading @ 30 MPa (measured)")
    ax.plot(d_arr, qm_arr, "s--", color="#1f77b4", lw=1.4, ms=6,
            label="Langmuir $q_m$ (fitted)")
    ax.axhline(N0_EXP, color="grey", ls=":", lw=1.2,
               label=f"experiment $n_0$ = {N0_EXP} mmol/g")

    # a-priori 密度 1.2 竖线
    ax.axvline(1.2, color="black", ls="--", lw=0.9, alpha=0.55)
    ax.text(1.2, ax.get_ylim()[1] * 0.97, "a-priori 1.2 g/cm³",
            rotation=90, va="top", ha="right", fontsize=8, color="black")
    # 越过实验值的密度（若有）
    if not np.isnan(rho_c):
        ax.axvline(rho_c, color="#d62728", ls=":", lw=0.9, alpha=0.7)
        ax.text(rho_c, ax.get_ylim()[0] + 0.03, f"{rho_c:.2f}",
                rotation=90, va="bottom", ha="left", fontsize=8, color="#d62728")

    ax.set_xlabel("kerogen bulk density (g/cm³)")
    ax.set_ylabel("CH₄ capacity (mmol/g)")
    ax.legend(fontsize=8, frameon=False, loc="center left")
    ax.set_xlim(1.0, 1.35)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    print(f"[OK] 图已存 {args.out}")


if __name__ == "__main__":
    main()
