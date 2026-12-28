#!/usr/bin/env python3
"""
把 20 位点全量重算并汇总（#47 完成 5 个放弃位点后）：
  - MLIP 20 位点（hetero_ch4_co2_sites_20.csv）
  - 经典 CO2 20 位点（rigid_fullcoul 15 + _5）
  - 经典 CH4 20 位点（classical_ch4_rigid 15 + _5）

输出用于更新论文 Table 3 / §3.2 的 H1(固定电荷≈MLIP) 与 H2(元素序 O>S>N) 数字。
"""
import csv
import re
import os
import numpy as np

R_GAS = 8.314462618
T = 333.15
RES = "../mlip/results"

# ---- MLIP 20 位点 ----
mlip = {}   # site -> (el, dU_CH4, dU_CO2, ddu)
with open(f"{RES}/hetero_ch4_co2_sites_20.csv") as f:
    for r in csv.DictReader(f):
        mlip[int(r["site"])] = (r["element"], float(r["dU_CH4_kJ_mol"]),
                                float(r["dU_CO2_kJ_mol"]), float(r["ddu_kJ_mol"]))

# ---- 经典 CO2（parse txt）----
def parse_co2_txt(path):
    out = {}
    with open(path, encoding="utf-8") as f:
        for ln in f:
            m = re.match(r"site\s+(\d+)\s+([ONS]):\s+刚性\+完整库仑\s+ΔU=\s*([-+0-9.]+)", ln)
            if m:
                out[int(m.group(1))] = float(m.group(3))
    return out

co2 = {}
co2.update(parse_co2_txt(f"{RES}/classical_co2_rigid_fullcoul.txt"))
co2.update(parse_co2_txt(f"{RES}/classical_co2_rigid_fullcoul_5.txt"))

# ---- 经典 CH4（CSV）----
ch4 = {}
for path in [f"{RES}/classical_ch4_rigid.csv", f"{RES}/classical_ch4_rigid_5.csv"]:
    with open(path) as f:
        for r in csv.DictReader(f):
            ch4[int(r["site"])] = float(r["dU_CH4_kJ_mol"])

assert set(mlip) == set(co2) == set(ch4) == set(range(1, 21)), \
    (set(mlip) ^ set(range(1, 21)), set(co2) ^ set(range(1, 21)), set(ch4) ^ set(range(1, 21)))

print("=" * 78)
print("20 位点全量统计（13 O + 5 N + 2 S）")
print("=" * 78)

# ---- 1. MLIP 元素分辨（Table 3）----
print("\n[1] MLIP 元素分辨（Table 3 更新用）")
by = {}
for s, (el, a, b, c) in mlip.items():
    by.setdefault(el, []).append((a, b, c))
print(f"{'el':>3} {'n':>3} {'dU_CH4 mean':>12} {'dU_CO2 mean':>12} {'ddU mean':>10} "
      f"{'deepest CO2':>11} {'Qst deep':>8}")
for el in ["O", "N", "S"]:
    v = by[el]
    a = np.mean([x[0] for x in v]); b = np.mean([x[1] for x in v]); c = np.mean([x[2] for x in v])
    dmin = min(x[1] for x in v); qst = -dmin + R_GAS * T / 1000.0
    print(f"{el:>3} {len(v):>3} {a:>+12.2f} {b:>+12.2f} {c:>+10.2f} {dmin:>+11.2f} {qst:>8.1f}")

# ---- 2. 经典 vs MLIP CO2（H1）----
print("\n[2] 经典 vs MLIP CO2 一致性（H1，20 位点）")
diffs = [co2[s] - mlip[s][2] for s in mlip]
print(f"  20 位点均值 经典−MLIP = {np.mean(diffs):+.2f} kJ/mol (n={len(diffs)})")
for el in ["O", "N", "S"]:
    d = [co2[s] - mlip[s][2] for s in mlip if mlip[s][0] == el]
    print(f"  {el}: 均值 经典−MLIP = {np.mean(d):+.2f} kJ/mol (n={len(d)})")

# 最深 O（CO2）
o_class = min([s for s in mlip if mlip[s][0] == "O"], key=lambda s: co2[s])
o_mlip = min([s for s in mlip if mlip[s][0] == "O"], key=lambda s: mlip[s][2])
print(f"  最深 O CO2: 经典 site {o_class} ΔU={co2[o_class]:+.2f} Q_st={-co2[o_class]+R_GAS*T/1000:.1f}")
print(f"              MLIP  site {o_mlip} ΔU={mlip[o_mlip][2]:+.2f} Q_st={-mlip[o_mlip][2]+R_GAS*T/1000:.1f}")

# ---- 3. ΔΔU（选择性，H2）----
print("\n[3] ΔΔU = ΔU(CO2) − ΔU(CH4)（20 位点均值）")
dd_class = np.mean([co2[s] - ch4[s] for s in mlip])
dd_mlip = np.mean([mlip[s][2] - mlip[s][1] for s in mlip])
print(f"  经典 ΔΔU 均值 = {dd_class:+.2f} kJ/mol")
print(f"  MLIP  ΔΔU 均值 = {dd_mlip:+.2f} kJ/mol")
print(f"  差距（MLIP−经典）= {dd_mlip - dd_class:+.2f} kJ/mol")

# ---- 4. CH4 色散缺口（同类位点）----
print("\n[4] CH4 同类位点（经典 OPLS-AA − MLIP，20 位点）")
dch4 = [ch4[s] - mlip[s][1] for s in mlip]
print(f"  20 位点均值 经典−MLIP CH4 = {np.mean(dch4):+.2f} kJ/mol (n={len(dch4)})")
for el in ["O", "N", "S"]:
    d = [ch4[s] - mlip[s][1] for s in mlip if mlip[s][0] == el]
    print(f"  {el}: 均值 经典−MLIP CH4 = {np.mean(d):+.2f} kJ/mol (n={len(d)})")
# 最深 O CH4
oc_class = min([s for s in mlip if mlip[s][0] == "O"], key=lambda s: ch4[s])
oc_mlip = min([s for s in mlip if mlip[s][0] == "O"], key=lambda s: mlip[s][1])
qst_c = -ch4[oc_class] + R_GAS * T / 1000.0
qst_m = -mlip[oc_mlip][1] + R_GAS * T / 1000.0
print(f"  最深 O CH4: 经典 site {oc_class} Q_st={qst_c:.1f}  MLIP site {oc_mlip} Q_st={qst_m:.1f}  差={qst_c-qst_m:+.1f}")

print("\n[OK]")
