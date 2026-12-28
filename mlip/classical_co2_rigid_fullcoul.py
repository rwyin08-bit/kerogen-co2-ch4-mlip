#!/usr/bin/env python3
"""
审稿加固 #4（最终修复）：经典 CO2 位点能量 = **刚性线性 CO2 + 完整直接库仑（无截断）**。

发现两个独立缺陷，都会虚高经典 CO2 结合能：
  1) **硬截断库仑**（审稿人 #4 质疑）：12.8 Å 实空间硬截断破坏局域电中性，site 14
     从 −65.25(12.8Å) 跳到 −37.4(14Å)→−26.9(16Å)…，是强截断依赖伪影。
  2) **非刚性 CO2**：原 classical_site_bfgs.py 的计算器只算 host–gas 相互作用、**不含
     CO2 内部 C–O 键能**，故 BFGS 里 CO2 的 3 个原子是独立粒子、可无代价拉伸分离。
     （MACE 侧因自含键项而保持 CO2 刚性，非同口径。）

本脚本同时修复两者：
  - **刚性**：线性 O–C–O，C–O=1.16 Å（TraPPE 定义）。5 自由度 = C 位置(3) + 分子轴方向(2)，
    解析梯度 scipy BFGS。
  - **完整库仑**：孤立中性单体（净电荷≈0）→ 全原子直接 1/r（481 对 × 3，无截断无周期像），
    这是孤立体系的精确静电，不需要 Ewald。
  - LJ 保持 12.8 Å 截断（对齐经典臂 GCMC）。

用法（mlip/ 目录）：python classical_co2_rigid_fullcoul.py --sites 11,14,16
输出写 results/classical_co2_rigid_fullcoul.txt
"""

import argparse
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize

from classical_site_bfgs import (
    random_rotation_matrix, CO2_AA, CH4_AA, CO2_SYMBOLS, CO2_CHARGES,
    DREIDING, TRAPPE_CO2, R_GAS,
)

KB_EV = 8.617333262145e-5
K_COULOMB = 14.399645478
R_GAS = 8.314462618
CO_BOND = 1.16  # TraPPE CO2 刚性 C–O 键长 (Å)


def host_gas_fullcoul_forces(gas_pos, host_pos, host_sig, host_eps, host_q,
                             gas_sig, gas_eps, gas_q, lj_cutoff):
    """host–gas 能+气体受力：LJ 截断、库仑完整直接求和（无 PBC）。gas 顺序 O,C,O。"""
    d = gas_pos[:, None, :] - host_pos[None, :, :]
    r2 = np.einsum("ijk,ijk->ij", d, d)
    r = np.sqrt(r2)
    sig_ij = (gas_sig[:, None] + host_sig[None, :]) / 2.0
    eps_ij = np.sqrt(gas_eps[:, None] * host_eps[None, :]) * KB_EV
    m_lj = (r > 1e-6) & (r < lj_cutoff)
    m_coul = r > 1e-6
    sr = sig_ij / np.where(m_lj, r, 1.0)
    lj = 4.0 * eps_ij * (sr**12 - sr**6)
    coul = K_COULOMB * (gas_q[:, None] * host_q[None, :]) / np.where(m_coul, r, 1.0)
    E = float(np.sum(np.where(m_lj, lj, 0.0)) + np.sum(np.where(m_coul, coul, 0.0)))
    r_inv_lj = np.where(m_lj, 1.0 / r, 0.0)
    dlj_dr = 4.0 * eps_ij * r_inv_lj * (-12.0 * sr**12 + 6.0 * sr**6)
    r_inv_c = np.where(m_coul, 1.0 / r, 0.0)
    dcoul_dr = -K_COULOMB * (gas_q[:, None] * host_q[None, :]) * r_inv_c * r_inv_c
    dE_dr = np.where(m_lj, dlj_dr, 0.0) + np.where(m_coul, dcoul_dr, 0.0)
    F = np.sum(-dE_dr[..., None] * d * r_inv_c[..., None], axis=1)  # (3,3)
    return E, F


def find_center(host_pos, cell, j, offset, ntry, seed):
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


def make_energy_grad(host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q, lj_cutoff):
    def fg(x):
        # x = [cx, cy, cz, theta, phi]；C 在 (cx,cy,cz)，轴 u(θ,φ)，O1=C−d u，O2=C+d u
        c = x[0:3]
        th, ph = x[3], x[4]
        u = np.array([math.sin(th) * math.cos(ph),
                      math.sin(th) * math.sin(ph),
                      math.cos(th)])
        gas = np.vstack([c - CO_BOND * u, c, c + CO_BOND * u])  # O, C, O
        E, F = host_gas_fullcoul_forces(gas, host_pos, host_sig, host_eps, host_q,
                                        gas_sig, gas_eps, gas_q, lj_cutoff)
        g = -F  # 每个原子的梯度（dE/dr_i）
        grad = np.zeros(5)
        grad[0:3] = g[0] + g[1] + g[2]                       # 平移
        du_th = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
        du_ph = np.array([-math.sin(th) * math.sin(ph), math.sin(th) * math.cos(ph), 0.0])
        grad[3] = CO_BOND * (g[2] - g[0]).dot(du_th)          # 转动（θ）
        grad[4] = CO_BOND * (g[2] - g[0]).dot(du_ph)          # 转动（φ）
        return E, grad
    return fg


def relax_rigid(host_pos, host_sym, host_q, cell, center, rng,
                fmax=0.03, nrot=8, lj_cutoff=12.8):
    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    gas_sig = np.array([TRAPPE_CO2[s][0] for s in CO2_SYMBOLS])
    gas_eps = np.array([TRAPPE_CO2[s][1] for s in CO2_SYMBOLS])
    gas_q = CO2_CHARGES
    fg = make_energy_grad(host_pos, host_sig, host_eps, host_q,
                          gas_sig, gas_eps, gas_q, lj_cutoff)
    best = None
    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas0 = CO2_AA @ R.T + center           # 起始刚性几何
        c0 = gas0[1]                            # C 原子即中心
        # 轴方向由 O2−O1 归一化
        u0 = (gas0[2] - gas0[0]); u0 /= np.linalg.norm(u0)
        th0 = math.acos(np.clip(u0[2], -1, 1))
        ph0 = math.atan2(u0[1], u0[0])
        x0 = np.array([c0[0], c0[1], c0[2], th0, ph0])
        # 起始重叠检查
        d = gas0[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        res = minimize(fg, x0, jac=True, method="BFGS",
                       options={"gtol": fmax * 0.02, "maxiter": 300})
        E = float(res.fun)
        if best is None or E < best[0]:
            best = (E, res.x)
    if best is None:
        return None, None
    return best[0] * 96.485, best[1]


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="../models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--charges", default="../classical_gcmc/kerogen_II-C_gasteiger.charges")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--sites", default="11,14,16")
    ap.add_argument("--out", default="results/classical_co2_rigid_fullcoul.txt")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",")]
    from ase.io import read

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host_pos = host.positions.copy()
    symbols = host.get_chemical_symbols()
    n_host = len(host_pos)

    host_q = []
    with open(args.charges, encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 3:
                host_q.append(float(p[2]))
    host_q = np.array(host_q)
    assert len(host_q) == n_host

    lines = []
    def emit(s=""):
        lines.append(s); print(s, flush=True)

    emit(f"单体净电荷 {host_q.sum():+.3f} e；CO2 刚性线性 C–O={CO_BOND} Å")
    emit("=" * 78)
    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]
    for site in sites:
        k = site - 1
        j = hetero_idx[k]
        el = symbols[j]
        center, rng = find_center(host_pos, cell, j, args.offset, args.ntry, k)
        if center is None:
            emit(f"site {site} {el}: 无重叠起始方向")
            continue
        dU, x = relax_rigid(host_pos, symbols, host_q, cell, center, rng)
        if dU is None:
            emit(f"site {site} {el}: 弛豫失败")
            continue
        c = x[0:3]
        dist = np.linalg.norm(c - host_pos[j])
        emit(f"site {site} {el}:  刚性+完整库仑 ΔU={dU:+8.2f}  Q_st={-dU + R_GAS*args.T/1000:.1f}  "
             f"C-杂原子距={dist:.2f} Å")
    emit("=" * 78)
    if os.path.dirname(args.out):
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[OK] 结果已写 {args.out}")


if __name__ == "__main__":
    main()
