#!/usr/bin/env python3
"""
审稿加固：经典 CH4 位点能量 = **刚性四面体 CH4**（修复非刚性缺陷）。

`classical_ch4_bfgs.py`（产出 +1.0 kJ/mol「色散过结合」）与 CO2 臂同病：计算器只算
host–gas 相互作用、**不含 CH4 内部 C–H 键能**，故 BFGS 里 CH4 的 C + 4H 是独立 LJ 粒子、
可散架。CH4 不带电（纯 LJ，无库仑截断问题），唯一需修的是刚性。

本脚本：刚性四面体 CH4（C–H=1.087 Å，与 MLIP CH4_AA 同几何），6 自由度 = C 位置(3)
+ 欧拉角(3)，平移梯度解析（受力求和）、转动梯度数值中心差分，scipy BFGS，8 个随机起始
取向取最深。LJ 保持 12.8 Å 截断 + 最小镜像（对齐经典臂，无尾修正；CH4 短程 LJ 截断尾项
可忽略）。与 MLIP 同种子/同中心/同重叠检查。

用法（mlip/ 目录）：python classical_ch4_rigid.py
输出写 results/classical_ch4_rigid.csv
"""

import argparse
import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from classical_ch4_bfgs import (
    DREIDING, OPLS_CH4, CH4_AA, CH4_SYMBOLS, CH4_CHARGES, CO2_AA,
    random_rotation_matrix, host_gas_energy_forces,
)

R_GAS = 8.314462618


def make_eg(host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q, cell, cutoff):
    """返回 (energy, jac)。x=[cx,cy,cz, phi,theta,psi]。"""
    def energy(x):
        c = x[0:3]
        R = Rotation.from_euler("zyz", x[3:6]).as_matrix()
        gas = CH4_AA @ R.T + c
        E, _ = host_gas_energy_forces(gas, host_pos, host_sig, host_eps, host_q,
                                      gas_sig, gas_eps, gas_q, cell, cutoff)
        return E

    def jac(x):
        h = 1e-5
        c = x[0:3]
        R = Rotation.from_euler("zyz", x[3:6]).as_matrix()
        gas = CH4_AA @ R.T + c
        E, F = host_gas_energy_forces(gas, host_pos, host_sig, host_eps, host_q,
                                      gas_sig, gas_eps, gas_q, cell, cutoff)
        g = -F                                       # dE/dr_i
        grad = np.zeros(6)
        grad[0:3] = g.sum(axis=0)                    # 平移（解析）
        for i in range(3):                            # 转动（数值）
            xp = x.copy(); xm = x.copy()
            xp[3 + i] += h; xm[3 + i] -= h
            grad[3 + i] = (energy(xp) - energy(xm)) / (2 * h)
        return grad
    return energy, jac


def find_center(host_pos, cell, j, offset, ntry, seed):
    """与 classical_ch4_bfgs.main 逐字一致（同 MLIP 中心搜索）。"""
    site_rng = np.random.default_rng(1000 + seed)
    for _ in range(ntry):
        direction = site_rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        c = (host_pos[j] + direction * offset) % cell
        ok = True
        for aa in (CH4_AA, CO2_AA):
            R = random_rotation_matrix(site_rng)
            gp = aa @ R.T + c
            d = gp[:, None, :] - host_pos[None, :, :]
            d -= cell * np.round(d / cell)
            r2 = np.einsum("ijk,ijk->ij", d, d)
            if r2.min() < 2.0 ** 2:
                ok = False
                break
        if ok:
            return c, site_rng
    return None, site_rng


def relax_rigid(host_pos, host_sym, cell, center, rng, nrot=8, cutoff=12.8):
    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    host_q = np.zeros(len(host_pos))
    gas_sig = np.array([OPLS_CH4[s][0] for s in CH4_SYMBOLS])
    gas_eps = np.array([OPLS_CH4[s][1] for s in CH4_SYMBOLS])
    gas_q = CH4_CHARGES
    energy, jac = make_eg(host_pos, host_sig, host_eps, host_q,
                          gas_sig, gas_eps, gas_q, cell, cutoff)
    best = None
    for _ in range(nrot):
        # 随机起始取向（随机欧拉角）
        eul0 = rng.uniform(0.0, 2.0 * math.pi, size=3)
        x0 = np.array([center[0], center[1], center[2], eul0[0], eul0[1], eul0[2]])
        R0 = Rotation.from_euler("zyz", eul0).as_matrix()
        gas0 = CH4_AA @ R0.T + center
        d = gas0[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        res = minimize(energy, x0, jac=jac, method="BFGS",
                       options={"gtol": 1e-6, "maxiter": 300})
        E = float(res.fun)
        if best is None or E < best[0]:
            best = (E, res.x)
    if best is None:
        return None
    return best[0] * 96.485


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="../models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--mlip-sites", default="results/hetero_ch4_co2_sites.csv")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--cutoff", type=float, default=12.8)
    ap.add_argument("--max-sites", type=int, default=0)
    ap.add_argument("--sites", default="", help="只跑指定 1-based 位点编号（逗号分隔，如 5,13,15,17,18）")
    ap.add_argument("--out", default="results/classical_ch4_rigid.csv")
    args = ap.parse_args()

    from ase.io import read

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host_pos = host.positions.copy()
    symbols = host.get_chemical_symbols()

    mlip_ch4 = {}
    if os.path.isfile(args.mlip_sites):
        with open(args.mlip_sites) as f:
            for row in csv.DictReader(f):
                mlip_ch4[int(row["site"])] = float(row["dU_CH4_kJ_mol"])

    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]
    if args.max_sites > 0:
        hetero_idx = hetero_idx[:args.max_sites]

    if os.path.dirname(args.out):
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", newline="") as f:
        csv.writer(f).writerow(["site", "element", "dU_CH4_kJ_mol"])

    only = {int(x) for x in args.sites.split(",") if x.strip()} if args.sites else None

    rows = []
    for k, j in enumerate(hetero_idx):
        if only is not None and (k + 1) not in only:
            continue
        el = symbols[j]
        center, rng = find_center(host_pos, cell, j, args.offset, args.ntry, k)
        if center is None:
            print(f"  {k+1:2d} {el}: 无重叠起始方向，跳过", flush=True)
            continue
        dU = relax_rigid(host_pos, symbols, cell, center, rng, cutoff=args.cutoff)
        if dU is None:
            print(f"  {k+1:2d} {el}: 弛豫失败，跳过", flush=True)
            continue
        rows.append((k + 1, el, dU))
        ml = mlip_ch4.get(k + 1, float("nan"))
        print(f"  {k+1:2d} {el}:  ΔU_CH4(刚性OPLS)={dU:+7.2f}  MLIP={ml:+7.2f}  "
              f"Δ(经典−MLIP)={dU-ml:+7.2f} kJ/mol", flush=True)
        with open(args.out, "a", newline="") as f:
            csv.writer(f).writerow([k + 1, el, f"{dU:.4f}"])

    diffs = [r[2] - mlip_ch4[r[0]] for r in rows if r[0] in mlip_ch4]
    o_rows = [r for r in rows if r[1] == "O"]
    print("=" * 70)
    if diffs:
        print(f"经典刚性 OPLS-AA − MLIP  ΔU(CH4)  均值 = {np.mean(diffs):+.2f} kJ/mol (n={len(diffs)})")
    if o_rows:
        dU_class = min(r[2] for r in o_rows)
        site_class = [r[0] for r in o_rows if r[2] == dU_class][0]
        qst_class = -dU_class + R_GAS * args.T / 1000.0
        ml_o = {s: mlip_ch4[s] for s in mlip_ch4 if any(r[0] == s and r[1] == "O" for r in o_rows)}
        if ml_o:
            site_ml = min(ml_o, key=ml_o.get)
            qst_ml = -ml_o[site_ml] + R_GAS * args.T / 1000.0
            print(f"经典最深 O(site {site_class}) ΔU={dU_class:+.2f} → Q_st⁰={qst_class:.1f}")
            print(f"MLIP  最深 O(site {site_ml})   ΔU={ml_o[site_ml]:+.2f} → Q_st⁰={qst_ml:.1f}")
            print(f"=> 经典 CH4 色散过结合(刚性同类位点) = {qst_class:.1f} − {qst_ml:.1f} = {qst_class-qst_ml:+.1f} kJ/mol")
    print("=" * 70)
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
