#!/usr/bin/env python3
"""
审稿加固 #4：经典 CO2 点位能量的非 Ewald 实空间截断敏感性。

论文里经典 CO2 最深 O 位点(site 14) ΔU=−65.25 kJ/mol（→Q_st=68.0）用的是
12.8 Å 实空间硬截断库仑(非 Ewald)。审稿人质疑截断可能推高该值。

本脚本两种互补测度（均为同一 site/种子/起始几何，逐字对齐 classical_site_bfgs.py）：
  1) **定几何截断误差**：先在 12.8 Å 弛豫得到位点极小几何，然后**保持该几何不动**，
     用 host_gas_energy 在 12.8/14/16/20/24/30 Å 分别求能 —— 纯截断误差（无弛豫混淆）。
  2) **全库仑弛豫**：在 30 Å（≈单体全库仑，无截断）重新弛豫，看极小几何/能量是否移动。

中性体系（单体净电荷≈0、CO2=0），库仑尾项按偶极-偶极衰减，预期 12.8 Å 已基本收敛。
margin=35 保证 30 Å 截断不触发最小镜像自重叠（半胞 >> 30 Å）。

用法（mlip/ 目录）：python classical_co2_cutoff_scan.py --sites 11,14,16
输出写 results/classical_co2_cutoff_scan.txt（不 tail，避免丢头）。
"""

import argparse
import math
import os
import sys

import numpy as np

from classical_site_bfgs import (
    host_gas_energy, host_gas_energy_forces, random_rotation_matrix,
    CO2_AA, CH4_AA, CO2_SYMBOLS, CO2_CHARGES, DREIDING, TRAPPE_CO2, R_GAS,
)

R_GAS = 8.314462618
QST = lambda dU, T: -dU + R_GAS * T / 1000.0


def find_center(host_pos, cell, j, offset, ntry, seed):
    """复现 classical_site_bfgs.main 起始中心搜索（逐字一致）。"""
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


def relax_co2(host_pos, host_sym, host_q, cell, center, rng,
              fmax=0.03, steps=150, cutoff=12.8, nrot=8):
    """弛豫 CO2 到经典位点极小，返回 (ΔU_kJ, final_gas_pos)；失败 (None, None)。"""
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
    energy_args = (host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q,
                   cell, cutoff)

    class _Calc(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=None, system_changes=None):
            super().calculate(atoms, properties, system_changes)
            gas = atoms.positions[n_host:]
            e, fg = host_gas_energy_forces(gas, *energy_args)
            f = np.zeros_like(atoms.positions)
            f[n_host:] = fg
            self.results["energy"] = e
            self.results["forces"] = f

    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = CO2_AA @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        full = Atoms(symbols=list(host_sym) + CO2_SYMBOLS,
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
        full.set_constraint(FixAtoms(indices=list(range(n_host))))
        full.calc = _Calc()
        opt = BFGS(full, logfile=None)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy()
        return dU_eV * 96.485, full.positions[n_host:].copy()
    return None, None


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="../models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--charges", default="../classical_gcmc/kerogen_II-C_gasteiger.charges")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=35.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--sites", default="11,14,16")
    ap.add_argument("--cutoffs", default="12.8,14,16,20,24,30")
    ap.add_argument("--out", default="results/classical_co2_cutoff_scan.txt")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",")]
    cutoffs = [float(x) for x in args.cutoffs.split(",")]

    from ase.io import read

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    ext = host.positions.max(axis=0) - host.positions.min(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host.set_cell(cell)
    host.set_pbc(True)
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
        lines.append(s)
        print(s, flush=True)

    emit(f"单体范围 {ext.round(1)} Å；margin={args.margin} → cell={cell.round(1)} Å "
         f"(半胞 {cell.min()/2:.1f} Å >> max cutoff {max(cutoffs)} Å)")
    emit(f"单体净电荷 {host_q.sum():+.3f} e；CO2 净电荷 0（中性体系）")
    emit("=" * 88)

    host_sig = np.array([DREIDING[s][0] for s in symbols])
    host_eps = np.array([DREIDING[s][1] for s in symbols])
    gas_sig = np.array([TRAPPE_CO2[s][0] for s in CO2_SYMBOLS])
    gas_eps = np.array([TRAPPE_CO2[s][1] for s in CO2_SYMBOLS])
    gas_q = CO2_CHARGES
    eargs = (host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q, cell)

    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]

    for site in sites:
        k = site - 1
        j = hetero_idx[k]
        el = symbols[j]
        center, rng0 = find_center(host_pos, cell, j, args.offset, args.ntry, k)
        if center is None:
            emit(f"site {site} {el}: 无重叠起始方向")
            continue

        # 1) 参考弛豫（12.8 Å，论文协议）
        dU128, pos128 = relax_co2(host_pos, symbols, host_q, cell, center, rng0,
                                  args.fmax, args.steps, 12.8)
        if dU128 is None:
            emit(f"site {site} {el}: 12.8 Å 弛豫失败")
            continue
        emit(f"site {site} {el}  参考(12.8Å) ΔU={dU128:+8.2f}  Q_st={QST(dU128, args.T):.1f}")

        # 2) 定几何截断误差（保持 12.8 极小几何不动）
        fixed = []
        emit(f"  [定几何] 保持 12.8Å 极小几何，逐截断求能:")
        for c in cutoffs:
            e = host_gas_energy(pos128, *(eargs + (c,))) * 96.485
            fixed.append(e)
            emit(f"      cutoff={c:>4.1f} Å  ΔU={e:+8.2f}  Δ(12.8Å)={e - dU128:+7.2f} kJ/mol")

        # 3) 全库仑弛豫（30 Å）
        rng30 = np.random.default_rng(1000 + k)
        dU30, pos30 = relax_co2(host_pos, symbols, host_q, cell, center, rng30,
                                args.fmax, args.steps, 30.0)
        if dU30 is not None:
            shift = np.linalg.norm(pos30 - pos128)
            emit(f"  [全库仑弛豫] 30Å ΔU={dU30:+8.2f}  Q_st={QST(dU30, args.T):.1f}  "
                 f"几何位移={shift:.2f} Å  Δ(12.8Å)={dU30 - dU128:+7.2f} kJ/mol")
        emit("-" * 88)

    os.makedirs(os.path.dirname(args.out), exist_ok=True) if os.path.dirname(args.out) else None
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"[OK] 结果已写 {args.out}")


if __name__ == "__main__":
    main()
