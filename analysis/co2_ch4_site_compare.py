#!/usr/bin/env python3
"""
CO2 vs CH4 位点结合能对比（MLIP MACE-MP-0，零样本）。

读取 gas_binding.py 产出的两个位点 CSV（同一 seed=1 → 同一起始宿主原子/方向序列，
位点 i 可一一对应），对比：

  - 最稳位点 ΔU_min（CH4 已知 O 位点 -12.47 → Q_st=15.2）
  - 同一 O 位点 CO2 相对 CH4 的增强 ΔΔU = ΔU_CO2 - ΔU_CH4
  - 极性位点（O）vs 非极性位点（C/H）增强差异 —— 极化/四极矩的位点选择性
  - 单分子零覆盖极限下的 CO2/CH4 选择性 S = exp(-ΔΔU/RT)（仅示意，非真实选择性）

用途：论文核心论点直接检验——MLIP 里 CO2 四极矩+极化在极性 O 位点的增强是否
      显著高于无四极矩的 CH4。
"""

import argparse
import csv

import numpy as np

R_GAS = 8.314462618


def load(path):
    rows = []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({
                "site": int(row["site"]),
                "dU": float(row["dU_kJ_mol"]),
                "el": row["nearest_element"],
                "dist": float(row["dist_A"]),
            })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ch4", default="../mlip/results/ch4_ii_c_sites.csv")
    ap.add_argument("--co2", default="../mlip/results/co2_ii_c_sites.csv")
    ap.add_argument("--T", type=float, default=333.15)
    args = ap.parse_args()

    ch4 = load(args.ch4)
    co2 = load(args.co2)
    n = min(len(ch4), len(co2))
    print(f"位点数：CH4={len(ch4)}  CO2={len(co2)}  → 对比前 {n} 个（同 seed 序列）")
    print("=" * 78)
    print(f"{'site':>4} {'el':>2} {'dU_CH4':>9} {'dU_CO2':>9} {'ΔΔU(CO2-CH4)':>13}")
    print("-" * 78)

    rows = []
    for i in range(n):
        a, b = ch4[i], co2[i]
        ddu = b["dU"] - a["dU"]
        rows.append((i + 1, a["el"], a["dU"], b["dU"], ddu))
        print(f"{i+1:>4} {a['el']:>2} {a['dU']:>9.2f} {b['dU']:>9.2f} {ddu:>13.2f}")

    print("=" * 78)

    # 最稳位点（各自）
    ch4_min = min(ch4, key=lambda x: x["dU"])
    co2_min = min(co2, key=lambda x: x["dU"])
    print(f"CH4 最稳：ΔU={ch4_min['dU']:.2f} kJ/mol (近 {ch4_min['el']}, "
          f"{ch4_min['dist']:.2f} A) → Q_st={-ch4_min['dU']+R_GAS*args.T/1000:.1f}")
    print(f"CO2 最稳：ΔU={co2_min['dU']:.2f} kJ/mol (近 {co2_min['el']}, "
          f"{co2_min['dist']:.2f} A) → Q_st={-co2_min['dU']+R_GAS*args.T/1000:.1f}")

    # 极性 O 位点对比（找 CH4 里近 O 的位点）
    o_sites = [r for r in rows if r[1] == "O"]
    if o_sites:
        s, el, du_c, du_o, ddu = o_sites[0]
        print("-" * 78)
        print(f"极性 O 位点（site {s}）：ΔU_CH4={du_c:.2f}  ΔU_CO2={du_o:.2f}  "
              f"ΔΔU={ddu:.2f} kJ/mol")
        S = np.exp(-ddu * 1000.0 / (R_GAS * args.T))
        print(f"  单分子零覆盖极限选择性 S≈exp(-ΔΔU/RT) = {S:.1f}（仅示意，"
              f"真实选择性需混合 GCMC）")

    # 分元素平均增强
    print("-" * 78)
    from collections import defaultdict
    by_el = defaultdict(list)
    for r in rows:
        by_el[r[1]].append(r[4])
    for el in sorted(by_el):
        vals = by_el[el]
        print(f"  近 {el} 位点（{len(vals)} 个）：ΔΔU(CO2-CH4) 均值 = "
              f"{np.mean(vals):+.2f} kJ/mol")

    print("=" * 78)
    print("解读：ΔΔU 越负 → CO2 相对 CH4 在该类位点的静电/极化增强越强。")
    print("极性 O 位点的 ΔΔU 应显著负于芳香 C/H 位点，即四极矩+极化的位点选择性。")


if __name__ == "__main__":
    main()
