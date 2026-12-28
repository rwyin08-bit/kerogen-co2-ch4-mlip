#!/usr/bin/env python3
"""
审稿加固 #4（根本修复）：经典 CO2 点位能量用**完整直接库仑（无截断、无周期像）**。

问题：论文里经典 CO2 最深 O 位点 ΔU=−65.25（→Q_st=68.0）用的是 12.8 Å 实空间
**硬截断**库仑 + 最小镜像。硬截断对带电(即使净中性)体系破坏局域电中性，把
位点能量搞成强截断依赖的伪影（见 classical_co2_cutoff_scan.py：site 14 从
−65.25(12.8Å) 跳到 −37.4(14Å) → −26.9(16Å)…）。

关键物理：位点扫描是**孤立中性单体 + CO2**（MACE 因短程截断也只看到局域环境，
等价于孤立单体），所以正确的经典静电就是**全原子直接库仑 1/r（不截断）**，
根本不需要 Ewald（Ewald 只为收敛周期像的晶格和，孤立体系不需要）。

本脚本：LJ 用 12.8 Å 截断（对齐经典臂），库仑用**完整直接求和**（CO2 3×481 对，无截断），
同种子/同起始/同几何重弛豫 CO2，得到物理正确的经典位点 ΔU。

用法（mlip/ 目录）：python classical_co2_fullcoul.py --sites 11,14,16
"""

import argparse
import math
import os
import sys

import numpy as np

from classical_site_bfgs import (
    random_rotation_matrix, CO2_AA, CH4_AA, CO2_SYMBOLS, CO2_CHARGES,
    DREIDING, TRAPPE_CO2, R_GAS,
)

KB_EV = 8.617333262145e-5
K_COULOMB = 14.399645478
R_GAS = 8.314462618


def host_gas_fullcoul_forces(gas_pos, host_pos, host_sig, host_eps, host_q,
                             gas_sig, gas_eps, gas_q, lj_cutoff):
    """host–gas 相互作用能+气体受力：LJ 截断、库仑完整直接求和（无 PBC）。"""
    d = gas_pos[:, None, :] - host_pos[None, :, :]          # (ng, nh, 3)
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

    # LJ 力（仅 m_lj）
    r_inv_lj = np.where(m_lj, 1.0 / r, 0.0)
    dlj_dr = 4.0 * eps_ij * r_inv_lj * (-12.0 * sr**12 + 6.0 * sr**6)
    # 库仑力（完整）
    r_inv_c = np.where(m_coul, 1.0 / r, 0.0)
    dcoul_dr = -K_COULOMB * (gas_q[:, None] * host_q[None, :]) * r_inv_c * r_inv_c
    dE_dr = np.where(m_lj, dlj_dr, 0.0) + np.where(m_coul, dcoul_dr, 0.0)  # (ng, nh)
    F = np.sum(-dE_dr[..., None] * d * r_inv_c[..., None], axis=1)          # (ng, 3)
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


def relax_fullcoul(host_pos, host_sym, host_q, cell, center, rng,
                   fmax=0.03, steps=150, lj_cutoff=12.8, nrot=8):
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
    from ase.calculators.calculator import Calculator

    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    gas_sig = np.array([TRAPPE_CO2[s][0] for s in CO2_SYMBOLS])
    gas_eps = np.array([TRAPPE_CO2[s][1] for s in CO2_SYMBOLS])
    gas_q = CO2_CHARGES
    n_host = len(host_pos)
    energy_args = (host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q, lj_cutoff)

    class _Calc(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=None, system_changes=None):
            super().calculate(atoms, properties, system_changes)
            gas = atoms.positions[n_host:]
            e, fg = host_gas_fullcoul_forces(gas, *energy_args)
            f = np.zeros_like(atoms.positions)
            f[n_host:] = fg
            self.results["energy"] = e
            self.results["forces"] = f

    best = None
    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = CO2_AA @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        full = Atoms(symbols=list(host_sym) + CO2_SYMBOLS,
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=False)
        full.set_constraint(FixAtoms(indices=list(range(n_host))))
        full.calc = _Calc()
        opt = BFGS(full, logfile=None)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy()
        if best is None or dU_eV < best[0]:
            best = (dU_eV, full.positions[n_host:].copy())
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
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--sites", default="11,14,16")
    ap.add_argument("--out", default="results/classical_co2_fullcoul.txt")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",")]

    from ase.io import read

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host.set_cell(cell)
    host.set_pbc(False)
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

    emit(f"单体净电荷 {host_q.sum():+.3f} e（中性，孤立体系直接库仑正确）")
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
        dU, pos = relax_fullcoul(host_pos, symbols, host_q, cell, center, rng,
                                 args.fmax, args.steps, 12.8)
        if dU is None:
            emit(f"site {site} {el}: 弛豫失败")
            continue
        # 终态 CO2 重心到杂原子距离
        dist = np.linalg.norm(pos.mean(axis=0) - host_pos[j])
        emit(f"site {site} {el}:  完整库仑 ΔU={dU:+8.2f}  Q_st={-dU + R_GAS*args.T/1000:.1f}  "
             f"CO2-杂原子距={dist:.2f} Å")
    emit("=" * 78)
    os.makedirs(os.path.dirname(args.out), exist_ok=True) if os.path.dirname(args.out) else None
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[OK] 结果已写 {args.out}")


if __name__ == "__main__":
    main()
