#!/usr/bin/env python3
"""
审稿加固 #5（新协议敏感性）：**刚性** CO2 的库仑截断连续扫描。

背景：修正后的经典 CO2 位点协议 = 刚性线性 CO2 + 完整直接库仑（无截断），
最深 O（site 4）Q_st=30.2（替代旧的 68.0 双重伪影）。审稿人进一步追问：
修正值本身对库仑截断是否稳健？

本脚本对若干位点，在**刚性协议下**把库仑截断从 12.8 Å 连续扫到 30 Å（及无截断 ∞），
保持几何同种子/同起始，展示 ΔU 单调收敛到完整库仑值——证明 30.2 不是又一层截断伪影。
（中性孤立单体，库仑尾项按偶极/四极快衰减，预期 ~16-20 Å 即收敛，与旧非刚性
 12.8→30 Å 的 +17~38 kJ/mol 剧烈跳变形成对照。）

用法（mlip/ 目录）：
  python classical_co2_rigid_cutoff_scan.py --sites 4,16 --cutoffs 12.8,16,20,24,30,0
输出写 results/classical_co2_rigid_cutoff_scan.txt
"""

import argparse
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize

from classical_site_bfgs import (
    random_rotation_matrix, CO2_AA, CO2_SYMBOLS, CO2_CHARGES,
    DREIDING, TRAPPE_CO2, R_GAS, KB_EV, K_COULOMB,
)
from classical_co2_rigid_fullcoul import find_center

R_GAS = 8.314462618
CO_BOND = 1.16


def host_gas_forces(gas_pos, host_pos, host_sig, host_eps, host_q,
                    gas_sig, gas_eps, gas_q, lj_cutoff, coul_cutoff):
    """host–gas 能+气体受力：LJ 截断，库仑可截断（coul_cutoff<=0 → 完整无截断）。"""
    d = gas_pos[:, None, :] - host_pos[None, :, :]
    r2 = np.einsum("ijk,ijk->ij", d, d)
    r = np.sqrt(r2)
    sig_ij = (gas_sig[:, None] + host_sig[None, :]) / 2.0
    eps_ij = np.sqrt(gas_eps[:, None] * host_eps[None, :]) * KB_EV
    m_lj = (r > 1e-6) & (r < lj_cutoff)
    m_coul = (r > 1e-6) & ((coul_cutoff <= 0) | (r < coul_cutoff))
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


def relax_rigid_cutoff(host_pos, host_sym, host_q, cell, center, rng,
                       coul_cutoff, fmax=0.03, nrot=8, lj_cutoff=12.8):
    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    gas_sig = np.array([TRAPPE_CO2[s][0] for s in CO2_SYMBOLS])
    gas_eps = np.array([TRAPPE_CO2[s][1] for s in CO2_SYMBOLS])
    gas_q = CO2_CHARGES

    def fg(x):
        c = x[0:3]
        th, ph = x[3], x[4]
        u = np.array([math.sin(th) * math.cos(ph),
                      math.sin(th) * math.sin(ph),
                      math.cos(th)])
        gas = np.vstack([c - CO_BOND * u, c, c + CO_BOND * u])
        E, F = host_gas_forces(gas, host_pos, host_sig, host_eps, host_q,
                               gas_sig, gas_eps, gas_q, lj_cutoff, coul_cutoff)
        g = -F
        grad = np.zeros(5)
        grad[0:3] = g[0] + g[1] + g[2]
        du_th = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
        du_ph = np.array([-math.sin(th) * math.sin(ph), math.sin(th) * math.cos(ph), 0.0])
        grad[3] = CO_BOND * (g[2] - g[0]).dot(du_th)
        grad[4] = CO_BOND * (g[2] - g[0]).dot(du_ph)
        return E, grad

    best = None
    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas0 = CO2_AA @ R.T + center
        c0 = gas0[1]
        u0 = (gas0[2] - gas0[0]); u0 /= np.linalg.norm(u0)
        th0 = math.acos(np.clip(u0[2], -1, 1))
        ph0 = math.atan2(u0[1], u0[0])
        x0 = np.array([c0[0], c0[1], c0[2], th0, ph0])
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
    ap.add_argument("--sites", default="4,16")
    ap.add_argument("--cutoffs", default="12.8,16,20,24,30,0", help="逗号分隔；0=无截断(∞)")
    ap.add_argument("--out", default="results/classical_co2_rigid_cutoff_scan.txt")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",")]
    cutoffs = [float(x) for x in args.cutoffs.split(",")]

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

    emit(f"单体净电荷 {host_q.sum():+.3f} e；CO2 刚性 C–O={CO_BOND} Å；LJ 截断 12.8 Å")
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
        emit(f"site {site} {el}  刚性 CO2 库仑截断扫描:")
        full_dU = None
        for cc in cutoffs:
            dU, x = relax_rigid_cutoff(host_pos, symbols, host_q, cell, center, rng, cc)
            if dU is None:
                emit(f"    cutoff={cc:>5} A  弛豫失败")
                continue
            if cc <= 0:
                full_dU = dU
            lab = "∞(full)" if cc <= 0 else f"{cc:g} Å"
            d = "" if full_dU is None else f"  Δ(full)={dU - full_dU:+7.2f}"
            qst = -dU + R_GAS * args.T / 1000.0
            emit(f"    cutoff={lab:>8}  ΔU={dU:+8.2f}  Q_st={qst:5.1f}{d}")
        emit("")
    emit("=" * 78)
    if os.path.dirname(args.out):
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[OK] 结果已写 {args.out}")


if __name__ == "__main__":
    main()
