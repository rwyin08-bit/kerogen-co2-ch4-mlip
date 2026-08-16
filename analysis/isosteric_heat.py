#!/usr/bin/env python3
"""
等量吸附热 q_st（Clausius–Clapeyron 方程）。

由 ≥2 个温度的等温线，在相同吸附量 q 处：
    q_st = -R · (ln P2 − ln P1) / (1/T2 − 1/T1)

用法：
  python isosteric_heat.py --files T313.csv T333.csv --temps 313 333
输入 CSV 同 isotherm.py（P_MPa, loading_mmol_g）。输出 q_st(kJ/mol) 随 q 的曲线 CSV。
"""

import argparse
import csv
import numpy as np

R = 8.314462618  # J/(mol·K)


def load_iso(path):
    P, q = [], []
    with open(path) as f:
        rd = csv.DictReader(f)
        for row in rd:
            p = float(row.get("P_MPa", row.get("pressure_MPa")))
            val = float(row["loading_mmol_g"]) if "loading_mmol_g" in row else float(row["loading_mol_uc"])
            P.append(p)
            q.append(val)
    P, q = np.array(P, float), np.array(q, float)
    order = np.argsort(q)   # 按 q 单调排序，便于插值
    return P[order], q[order]


def isosteric_heat(isotherms):
    """isotherms: list of (T, P, q)。返回 (q_grid, q_st) 数组。"""
    # 取最小公共 q 范围
    q_lo = max(iso[2].min() for iso in isotherms)
    q_hi = min(iso[2].max() for iso in isotherms)
    q_grid = np.linspace(q_lo, q_hi, 40)

    # 每个 q 处，各温度插值出 ln P
    lnP = []
    for T, P, q in isotherms:
        lnP.append(np.interp(q_grid, q, np.log(P)))
    lnP = np.array(lnP)
    Ts = np.array([iso[0] for iso in isotherms], float)
    invT = 1.0 / Ts

    # 对每个 q，lnP = A·(1/T) + B 线性拟合，斜率 A = -q_st/R
    A = np.vstack([invT, np.ones_like(invT)]).T   # 加截距列
    q_st = []
    for i in range(q_grid.size):
        sol = np.linalg.lstsq(A, lnP[:, i], rcond=None)[0]
        slope = sol[0]
        q_st.append(-R * slope / 1000.0)   # 转 kJ/mol
    return q_grid, np.array(q_st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", nargs="+", required=True, help="各温度等温线 CSV")
    ap.add_argument("--temps", nargs="+", type=float, required=True, help="对应温度 K")
    ap.add_argument("--out", default="isosteric_heat.csv")
    args = ap.parse_args()
    assert len(args.files) == len(args.temps), "files 与 temps 数量必须一致"

    isotherms = []
    for f, T in zip(args.files, args.temps):
        P, q = load_iso(f)
        isotherms.append((T, P, q))
        print(f"加载 {f}: T={T}K, {len(P)} 点")

    q_grid, q_st = isosteric_heat(isotherms)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["loading_mmol_g", "q_st_kJ_mol"])
        for q, h in zip(q_grid, q_st):
            w.writerow([q, h])
    print(f"\n等量吸附热范围：{q_st.min():.2f} – {q_st.max():.2f} kJ/mol")
    print(f"[OK] 已写入 {args.out}")


if __name__ == "__main__":
    main()
