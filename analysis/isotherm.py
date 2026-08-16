#!/usr/bin/env python3
"""
吸附等温线拟合（Langmuir / Freundlich / 双位点 Langmuir）。

仅依赖 numpy（双位点 Langmuir 需 scipy，缺失时跳过）。

用法：
  python isotherm.py --file classical_CH4_T333.csv
输入 CSV 至少含两列：P_MPa, loading_mmol_g（或 loading_mol_uc）。
"""

import argparse
import csv
import numpy as np


def load_iso(path):
    P, q = [], []
    with open(path) as f:
        rd = csv.DictReader(f)
        for row in rd:
            p = float(row.get("P_MPa", row.get("pressure_MPa")))
            # 优先用 mmol/g，否则用 mol/uc
            if "loading_mmol_g" in row and row["loading_mmol_g"] not in ("", "None"):
                val = float(row["loading_mmol_g"])
            elif "loading_mol_uc" in row:
                val = float(row["loading_mol_uc"])
            else:
                raise KeyError("CSV 需含 P_MPa 与 loading_mmol_g(或 loading_mol_uc) 列")
            P.append(p)
            q.append(val)
    P = np.array(P, float)
    q = np.array(q, float)
    order = np.argsort(P)
    return P[order], q[order]


def r2(q_true, q_pred):
    ss_res = np.sum((q_true - q_pred) ** 2)
    ss_tot = np.sum((q_true - q_true.mean()) ** 2)
    return 1.0 - ss_res / ss_tot


def fit_langmuir(P, q):
    """单点 Langmuir：q = qm * b * P / (1 + b * P)。
    线性化：P/q = 1/(qm b) + P/qm。"""
    mask = q > 0
    P_, q_ = P[mask], q[mask]
    y = P_ / q_
    A = np.vstack([P_, np.ones_like(P_)]).T
    slope, intercept = np.linalg.lstsq(A, y, rcond=None)[0]
    qm = 1.0 / slope
    b = slope / intercept
    q_pred = qm * b * P / (1.0 + b * P)
    return {"qm": qm, "b": b, "R2": r2(q, q_pred), "q_pred": q_pred}


def fit_freundlich(P, q):
    """Freundlich：q = K * P^(1/n)。log q = log K + (1/n) log P。"""
    mask = (q > 0) & (P > 0)
    A = np.vstack([np.log(P[mask]), np.ones_like(P[mask])]).T
    coef = np.linalg.lstsq(A, np.log(q[mask]), rcond=None)[0]
    n = 1.0 / coef[0]
    K = np.exp(coef[1])
    q_pred = K * P ** (1.0 / n)
    return {"K": K, "n": n, "R2": r2(q, q_pred), "q_pred": q_pred}


def fit_dual_langmuir(P, q):
    """双位点 Langmuir（需 scipy）。"""
    try:
        from scipy.optimize import curve_fit
    except ImportError:
        return None
    def model(P, qm1, b1, qm2, b2):
        return qm1 * b1 * P / (1 + b1 * P) + qm2 * b2 * P / (1 + b2 * P)
    p0 = [q.max(), 0.1, q.max(), 0.01]
    popt, _ = curve_fit(model, P, q, p0=p0, maxfev=20000)
    q_pred = model(P, *popt)
    return {"qm1": popt[0], "b1": popt[1], "qm2": popt[2], "b2": popt[3],
            "R2": r2(q, q_pred), "q_pred": q_pred}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    args = ap.parse_args()
    P, q = load_iso(args.file)

    print(f"数据点 {len(P)} 个，P 范围 {P.min():.3g}–{P.max():.3g} MPa，q 范围 {q.min():.3g}–{q.max():.3g}")
    for name, fn in [("Langmuir", fit_langmuir), ("Freundlich", fit_freundlich),
                     ("Dual-Langmuir", fit_dual_langmuir)]:
        r = fn(P, q)
        if r is None:
            print(f"\n[{name}] 需要 scipy，跳过（pip install scipy 可启用）")
            continue
        print(f"\n[{name}]")
        for k, v in r.items():
            if k != "q_pred":
                print(f"  {k:>6} = {v:.6g}")


if __name__ == "__main__":
    main()
