#!/usr/bin/env python3
"""
CH4 等温线通用定量分析：Langmuir 拟合（Lineweaver-Burk）+ 与 Li-2018 实验对比。

用于 II-C 与 I-A（Type I 对照，#8a）两条经典 GCMC 等温线的同口径分析：
  q_m（饱和量）、b（Langmuir 亲和常数）、K_H = q_m*b（亨利常数，mmol g^-1 MPa^-1）。

实验参考（Li 2018, SCN009 型 I 干酪根, 333 K）：
  n0 = 0.428 mmol/g,  P_L = 2.86 MPa  →  K_H^exp = n0/P_L = 0.1497 ≈ 0.150 mmol g^-1 MPa^-1。

用法：
  python analyze_ch4_isotherm.py classical_CH4_1.2.csv
  python analyze_ch4_isotherm.py classical_CH4_IA.csv
"""

import argparse
import csv

import numpy as np

# Li 2018 实验（Langmuir 重建）
N0_EXP = 0.428   # mmol/g 饱和量
PL_EXP = 2.86    # MPa
KH_EXP = N0_EXP / PL_EXP


def langmuir(P, qm, b):
    return qm * b * P / (1.0 + b * P)


def analyze(path):
    P, q = [], []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            P.append(float(row["P_MPa"]))
            q.append(float(row["loading_mmol_g"]))
    P = np.array(P)
    q = np.array(q)

    # Langmuir 拟合（Lineweaver-Burk：1/q = 1/qm + (1/(qm b)) /P）
    invP, invq = 1.0 / P, 1.0 / q
    A = np.vstack([np.ones_like(invP), invP]).T
    coef, _, _, _ = np.linalg.lstsq(A, invq, rcond=None)
    qm = 1.0 / coef[0]
    b = coef[0] / coef[1]
    qfit = langmuir(P, qm, b)
    ss_res = np.sum((q - qfit) ** 2)
    ss_tot = np.sum((q - q.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot
    KH = qm * b

    print(f"=== {path} ===")
    print(f"Langmuir: q_m = {qm:.4f} mmol/g,  b = {b:.4f} MPa^-1,  R^2 = {r2:.4f}")
    print(f"K_H = q_m*b = {KH:.4f} mmol g^-1 MPa^-1")
    print(f"实验 Li2018: n0 = {N0_EXP} mmol/g,  P_L = {PL_EXP} MPa,  K_H = {KH_EXP:.4f}")
    print(f"  q_m 比值  sim/exp = {qm/N0_EXP:.3f}  ({(qm/N0_EXP-1)*100:+.1f}%)")
    print(f"  K_H 比值  sim/exp = {KH/KH_EXP:.3f}  ({(KH/KH_EXP-1)*100:+.1f}%)")
    print()
    return qm, b, KH


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csvs", nargs="+", help="一个或多个等温线 CSV")
    args = ap.parse_args()
    for path in args.csvs:
        analyze(path)


if __name__ == "__main__":
    main()
