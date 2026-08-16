#!/usr/bin/env python3
"""
20 个杂原子位点（13 O + 5 N + 2 S）CO2/CH4 位点结合能扫描结果分析。

读取 `mlip/results/hetero_ch4_co2_sites.csv`（gas_hetero_binding.py 产出，逐位点增量写入）：
  列：site, element, dU_CH4_kJ_mol, dU_CO2_kJ_mol, ddu_kJ_mol
  （dU 均为冻结单体 + 只弛豫气体分子的 BFGS 局部极小；S 位点埋在噻吩环内 → 无重叠起始方向 → 跳过）

检验两条假设：
  H1（O 位点是 CO2 最深吸附位）：O 位点 ΔU_CO2 均值/最深值显著负于 N/S 位点；
  H2（N/S 位点也吸附 CO2，但较 O 浅）：N/S 位点 ΔU_CO2 < 0 且浅于 O。

同时给出 Q_st⁰ = -ΔU_min + RT（333 K），并与 CO2 经典臂（带电 TraPPE+Gasteiger，Widom）对照，
量化「极化/电荷转移」贡献 = MLIP Q_st − 经典 Q_st（论文核心卖点）。

用法：
  python hetero_scan_analyze.py [--csv ../mlip/results/hetero_ch4_co2_sites.csv] [--T 333.15]
"""

import argparse
import csv
import sys
from collections import defaultdict

import numpy as np

R_GAS = 8.314462618


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="../mlip/results/hetero_ch4_co2_sites.csv")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--classical-co2-qst", type=float, default=None,
                    help="经典臂 CO2 Q_st^0 (kJ/mol)，填入后输出极化贡献 = MLIP - 经典")
    args = ap.parse_args()

    rows = []
    with open(args.csv) as f:
        for r in csv.DictReader(f):
            rows.append({
                "site": int(r["site"]),
                "el": r["element"],
                "ch4": float(r["dU_CH4_kJ_mol"]),
                "co2": float(r["dU_CO2_kJ_mol"]),
                "ddu": float(r["ddu_kJ_mol"]),
            })

    if not rows:
        print("[ERR] 无数据（扫描尚未写入任何位点？）", file=sys.stderr)
        sys.exit(1)

    print(f"杂原子位点已扫描 {len(rows)} 个（目标 20 = 13 O + 5 N + 2 S；S 可能被跳过）")
    print("=" * 82)

    # 逐位点
    print(f"{'site':>4} {'el':>2} {'ΔU_CH4':>9} {'ΔU_CO2':>9} {'ΔΔU':>9}")
    print("-" * 82)
    for r in rows:
        print(f"{r['site']:>4} {r['el']:>2} {r['ch4']:>9.2f} {r['co2']:>9.2f} {r['ddu']:>9.2f}")

    # 分元素统计
    by_el = defaultdict(list)
    for r in rows:
        by_el[r["el"]].append(r)

    print("=" * 82)
    print("分元素统计（O/N/S）：")
    print(f"{'元素':>3} {'n':>3} {'ΔU_CH4均值':>11} {'ΔU_CO2均值':>11} "
          f"{'ΔU_CO2最深':>11} {'ΔΔU均值':>9}")
    print("-" * 82)
    for el in ["O", "N", "S"]:
        if el not in by_el:
            print(f"{el:>3}   0   （未命中/被跳过）")
            continue
        v = by_el[el]
        ch4s = [x["ch4"] for x in v]
        co2s = [x["co2"] for x in v]
        ddus = [x["ddu"] for x in v]
        print(f"{el:>3} {len(v):>3} {np.mean(ch4s):>+11.2f} {np.mean(co2s):>+11.2f} "
              f"{min(co2s):>+11.2f} {np.mean(ddus):>+9.2f}")

    # H1/H2 检验
    print("=" * 82)
    o_co2 = [x["co2"] for x in by_el.get("O", [])]
    n_co2 = [x["co2"] for x in by_el.get("N", [])]
    s_co2 = [x["co2"] for x in by_el.get("S", [])]

    # 全局最深 CO2 位点
    deepest = min(rows, key=lambda x: x["co2"])
    print(f"全局最深 CO2 位点：site {deepest['site']}（{deepest['el']}） "
          f"ΔU_CO2 = {deepest['co2']:.2f} kJ/mol")
    print(f"  → Q_st⁰(CO2) = -ΔU + RT = { -deepest['co2'] + R_GAS*args.T/1000:.1f} kJ/mol")

    # 对应 CH4
    print(f"  同一位点 CH4：ΔU = {deepest['ch4']:.2f} kJ/mol → Q_st⁰ = "
          f"{-deepest['ch4'] + R_GAS*args.T/1000:.1f} kJ/mol")
    print(f"  ΔΔU(CO2-CH4) = {deepest['ddu']:.2f} kJ/mol")

    # H1
    if o_co2:
        o_mean = np.mean(o_co2)
        print("-" * 82)
        print(f"H1（O 位点是 CO2 最深吸附位）：O 位点 ΔU_CO2 均值 {o_mean:+.2f} kJ/mol")
        if n_co2:
            print(f"   vs N 位点均值 {np.mean(n_co2):+.2f} → "
                  f"{'✔ O 更深，H1 成立' if o_mean < np.mean(n_co2) else '✘ O 未更深'}")

    # H2
    if n_co2 or s_co2:
        all_shallow = [x for x in (n_co2 + s_co2)]
        shallow_mean = np.mean(all_shallow) if all_shallow else float("nan")
        print(f"H2（N/S 位点也吸附 CO2 但较 O 浅）：N/S 位点 ΔU_CO2 均值 {shallow_mean:+.2f} kJ/mol"
              + ("（< 0，吸附；浅于 O）" if shallow_mean < 0 and (not o_co2 or shallow_mean > o_mean)
                 else "（吸附/深浅关系见上）"))

    # 极化贡献（若提供经典臂 Q_st）
    if args.classical_co2_qst is not None:
        mlip_qst = -deepest["co2"] + R_GAS * args.T / 1000
        pol = mlip_qst - args.classical_co2_qst
        print("=" * 82)
        print(f"极化/电荷转移贡献（核心卖点）：")
        print(f"  MLIP CO2 Q_st⁰ = {mlip_qst:.1f} kJ/mol")
        print(f"  经典 CO2 Q_st⁰ = {args.classical_co2_qst:.1f} kJ/mol")
        print(f"  差值 = {pol:+.1f} kJ/mol（固定点电荷力场所缺的极化/电荷转移项）")

    print("=" * 82)


if __name__ == "__main__":
    main()
