# -*- coding: utf-8 -*-
"""
重跑 MLIP 位点数据后，与经典 15 位配对复算关键统计量。
用法：python analysis/recompute_site_stats.py <mlip_csv> [label]
输出：MSD/MAE/RMSE、分元素均差、site 4/16 同位点差、最深位、CH4 色散差。
"""
import sys, csv, re
import numpy as np

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

mlip_csv = sys.argv[1]
label = sys.argv[2] if len(sys.argv) > 2 else "new"

# ---- 读 MLIP 20 位 ----
mlip = {}
with open(mlip_csv, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        mlip[int(r["site"])] = {
            "el": r["element"],
            "ch4": float(r["dU_CH4_kJ_mol"]),
            "co2": float(r["dU_CO2_kJ_mol"]),
            "ddu": float(r["ddu_kJ_mol"]),
        }

# ---- 读经典 CO2 刚性全库仑（15 位，格式：site N O: ... ΔU= -18.10 Q_st=...）----
class_co2 = {}
for ln in open("mlip/results/classical_co2_rigid_fullcoul.txt", encoding="utf-8"):
    m = re.match(r"site (\d+) (\w):.*ΔU=\s*(-?[\d.]+)", ln)
    if m:
        class_co2[int(m.group(1))] = float(m.group(3))

# ---- 读经典 CH4 刚性 ----
class_ch4 = {}
with open("mlip/results/classical_ch4_rigid.csv", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        class_ch4[int(r["site"])] = float(r["dU_CH4_kJ_mol"])

R = 8.314462618
T = 333.15

print(f"=== 复算（{label}）===")
print(f"经典 CO2 位数={len(class_co2)}  经典 CH4 位数={len(class_ch4)}  MLIP 位数={len(mlip)}")
print()

# ---- CO2 配对统计（经典 − MLIP）----
paired = [s for s in sorted(mlip) if s in class_co2]
delta = {s: class_co2[s] - mlip[s]["co2"] for s in paired}
d = np.array(list(delta.values()))
print(f"CO2 可配对位点数 = {len(paired)}（经典缺 {sorted(set(mlip)-set(class_co2))}）")
print(f"  MSD(经典−MLIP) = {d.mean():+.2f}  MAE = {np.abs(d).mean():.2f}  RMSE = {np.sqrt((d**2).mean()):.2f}")
print(f"  |δ|<=5 的位点数 = {(np.abs(d)<=5).sum()}/{len(d)}")
print()

# 分元素
for el in ["O", "N", "S"]:
    idx = [i for i, s in enumerate(paired) if mlip[s]["el"] == el]
    if idx:
        de = d[idx]
        print(f"  {el} (n={len(idx)}): MSD={de.mean():+.2f}  MAE={np.abs(de).mean():.2f}  RMSE={np.sqrt((de**2).mean()):.2f}")
print()

# ---- site 4 / site 16 同位点差 ----
for s in [4, 16]:
    if s in class_co2 and s in mlip:
        cd = class_co2[s] - mlip[s]["co2"]
        qc = -class_co2[s] + R*T/1000
        qm = -mlip[s]["co2"] + R*T/1000
        print(f"site {s} ({mlip[s]['el']}): 经典 CO2 ΔU={class_co2[s]:+.2f}  MLIP={mlip[s]['co2']:+.2f}  "
              f"差(经典−MLIP)={cd:+.2f}  Qproxy 经典={qc:.1f} MLIP={qm:.1f}")
print()

# ---- 最深位 ----
deep = min(mlip, key=lambda s: mlip[s]["co2"])
print(f"MLIP 最深 CO2 位 = site {deep} ({mlip[deep]['el']})  ΔU={mlip[deep]['co2']:.2f}  Qproxy={-mlip[deep]['co2']+R*T/1000:.1f}")
deep_c = min(class_co2, key=lambda s: class_co2[s])
print(f"经典 最深 CO2 位 = site {deep_c}  ΔU={class_co2[deep_c]:.2f}  Qproxy={-class_co2[deep_c]+R*T/1000:.1f}")
print()

# ---- CH4 色散差（经典刚性 − MLIP）----
ch4p = [s for s in sorted(mlip) if s in class_ch4]
dch4 = np.array([class_ch4[s] - mlip[s]["ch4"] for s in ch4p])
print(f"CH4 可配对位点数 = {len(ch4p)}")
print(f"  经典 CH4 更强(均值) = {dch4.mean():+.2f} kJ/mol  范围=[{dch4.min():+.2f}, {dch4.max():+.2f}]")
och4 = [i for i, s in enumerate(ch4p) if mlip[s]["el"] == "O"]
if och4:
    print(f"  O 位均值 = {dch4[och4].mean():+.2f} kJ/mol")
print()

# ---- 增强 ΔΔU 分元素（MLIP 侧）----
for el in ["O", "N", "S"]:
    dd = np.array([mlip[s]["ddu"] for s in sorted(mlip) if mlip[s]["el"] == el])
    if len(dd):
        print(f"MLIP ΔΔU {el} (n={len(dd)}): 均值={dd.mean():+.2f}  最负={dd.min():+.2f}")
