# -*- coding: utf-8 -*-
"""单一事实源：从新 20 位点 CSV + 经典数据生成全文所有统计数字 + 主表。
输出 numbers_reference.md（供正文逐处核对）+ 主表 CSV。
"""
import csv, re, sys
import numpy as np
from scipy import stats as st

sys.stdout.reconfigure(encoding="utf-8")
ROOT = "../"
MLIP = ROOT + "mlip/results/hetero_ch4_co2_sites_20_min8.csv"
CCO2 = ROOT + "mlip/results/classical_co2_rigid_fullcoul.txt"
CCH4 = ROOT + "mlip/results/classical_ch4_rigid.csv"
OUT = "numbers_reference.md"
R = 8.314462618; T = 333.15

# 载数据
mlip = {}
for r in csv.DictReader(open(MLIP, encoding="utf-8")):
    mlip[int(r["site"])] = {
        "el": r["element"], "ch4": float(r["dU_CH4_kJ_mol"]),
        "co2": float(r["dU_CO2_kJ_mol"]), "ddu": float(r["ddu_kJ_mol"]),
    }
cco2 = {}
for ln in open(CCO2, encoding="utf-8"):
    m = re.match(r"site (\d+) (\w):.*ΔU=\s*(-?[\d.]+)", ln)
    if m: cco2[int(m.group(1))] = float(m.group(3))
cch4 = {}
for r in csv.DictReader(open(CCH4, encoding="utf-8")):
    cch4[int(r["site"])] = float(r["dU_CH4_kJ_mol"])

acc = sorted(set(mlip) & set(cco2) & set(cch4))
L = []

def p(s=""):
    L.append(s)

p("# 全文数字参考（单一事实源）")
p()
p("数据：`hetero_ch4_co2_sites_20_min8.csv`（MLIP, min-over-8）+ 经典 CO₂ 刚性全库仑 15 位 + 经典 CH₄ 刚性 15 位。")
p()

# --- MLIP 分元素统计 ---
p("## 1. MLIP 20 位点分元素统计")
p()
p("| 元素 | n | ΔU(CO₂) 均值 | ΔU(CO₂) 最深 | Q_st⁰(最深) | ΔΔU 均值 | ΔΔU 最负 |")
p("|---|---|---|---|---|---|---|")
for el in ["O", "N", "S"]:
    s = [k for k, v in mlip.items() if v["el"] == el]
    co2 = [mlip[k]["co2"] for k in s]; ddu = [mlip[k]["ddu"] for k in s]
    deep = min(s, key=lambda k: mlip[k]["co2"])
    qst = -mlip[deep]["co2"] + R*T/1000
    p(f"| {el} | {len(s)} | {np.mean(co2):+.2f} | {np.min(co2):+.2f} | {qst:.1f} | {np.mean(ddu):+.2f} | {np.min(ddu):+.2f} |")
p()

# --- 经典−MLIP CO2（15 可达位点）---
p("## 2. 经典 − MLIP（CO₂，15 可达位点）")
p()
d = {s: cco2[s] - mlip[s]["co2"] for s in acc}
dv = np.array(list(d.values()))
p(f"- MSD（经典−MLIP）= {dv.mean():+.2f} kJ/mol")
p(f"- MAE = {np.abs(dv).mean():.2f}  RMSE = {np.sqrt((dv**2).mean()):.2f}")
p(f"- |δ|≤5 的位点数 = {(np.abs(dv)<=5).sum()}/{len(dv)}")
for el in ["O", "N", "S"]:
    idx = [i for i, s in enumerate(acc) if mlip[s]["el"] == el]
    if idx:
        de = dv[idx]
        p(f"- {el} (n={len(idx)}): MSD = {de.mean():+.2f}")
p(f"- **O/N 偏移 = δO − δN = {dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='O']].mean():+.2f} − ({dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='N']].mean():+.2f}) = {dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='O']].mean() - dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='N']].mean():+.2f} kJ/mol**")
p()

# --- CH4 色散差（经典刚性 − MLIP）---
p("## 3. CH₄ 色散差（经典刚性 − MLIP，15 可达位点）")
p()
dh = np.array([cch4[s] - mlip[s]["ch4"] for s in acc])
p(f"- 15 位均值 = {dh.mean():+.2f} kJ/mol（经典更深）")
oh = [i for i, s in enumerate(acc) if mlip[s]["el"] == "O"]
p(f"- O 位 (n={len(oh)}) 均值 = {dh[oh].mean():+.2f}")
p(f"- 范围 = {dh.min():+.2f} 到 {dh.max():+.2f}")
p()

# --- ΔΔU（经典 vs MLIP，15 位）---
p("## 4. ΔΔU（经典 vs MLIP，15 可达位点）")
p()
cddu = [cco2[s] - cch4[s] for s in acc]
mddu = [mlip[s]["ddu"] for s in acc]
p(f"- 经典 15 位均值 ΔΔU = {np.mean(cddu):+.2f}")
p(f"- MLIP  15 位均值 ΔΔU = {np.mean(mddu):+.2f}")
p(f"- gap = {np.mean(mddu)-np.mean(cddu):+.2f}")
p()

# --- 位点排序 ---
p("## 5. 位点排序（CO₂ 结合，最深在前）")
p()
rc = sorted(acc, key=lambda s: cco2[s]); rm = sorted(acc, key=lambda s: mlip[s]["co2"])
p(f"- 经典最深 5：{[(s, round(cco2[s],1)) for s in rc[:5]]}")
p(f"- MLIP  最深 5：{[(s, round(mlip[s]['co2'],1)) for s in rm[:5]]}")
rho, pv = st.spearmanr([rc.index(s) for s in acc], [rm.index(s) for s in acc])
p(f"- Spearman ρ = {rho:.3f} (p = {pv:.3f})")
p()

# --- 主表 ---
p("## 6. 20 位点主表（逐位点）")
p()
p("| site | el | MLIP CH₄ | MLIP CO₂ | MLIP ΔΔU | 经典 CO₂ | 经典 CH₄ | 经典 ΔΔU | 经典−MLIP CO₂ |")
p("|---|---|---|---|---|---|---|---|---|")
for s in sorted(mlip):
    m = mlip[s]
    cc = f"{cco2[s]:+.2f}" if s in cco2 else "—"
    ch = f"{cch4[s]:+.2f}" if s in cch4 else "—"
    cdd = f"{cco2[s]-cch4[s]:+.2f}" if s in cco2 and s in cch4 else "—"
    dcd = f"{cco2[s]-m['co2']:+.2f}" if s in cco2 else "—"
    p(f"| {s} | {m['el']} | {m['ch4']:+.2f} | {m['co2']:+.2f} | {m['ddu']:+.2f} | {cc} | {ch} | {cdd} | {dcd} |")

open(OUT, "w", encoding="utf-8").write("\n".join(L))
print(f"[OK] {OUT}")
print(f"MSD={dv.mean():+.2f}  MAE={np.abs(dv).mean():.2f}  RMSE={np.sqrt((dv**2).mean()):.2f}  O/N={dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='O']].mean()-dv[[i for i,s in enumerate(acc) if mlip[s]['el']=='N']].mean():+.2f}")
