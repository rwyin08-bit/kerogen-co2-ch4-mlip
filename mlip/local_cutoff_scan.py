#!/usr/bin/env python3
"""
审稿加固：MLIP 结合能的「局域截断」收敛性扫描（证明孤立单体 481 原子已充分）。

MACE-MP-0 有有限截断 r_max（~5-6 A），故位点结合能只取决于气体分子局域环境。
本脚本对若干官能团位点，把宿主**截断到杂原子 r A 以内**（r=4/5/6/7/8/10/∞），
用与 gas_hetero_binding.py 完全相同的种子/起始几何/弛豫协议重算 ΔU(CH4)、ΔU(CO2)：

    ΔU(r) = E(cluster_r ∪ gas) − E(cluster_r) − E_gas

若 ΔU(r) 在 r≈r_max+~3 A 处收敛到全单体值，则证明 (a) MACE 结合能是局域量、
(b) 孤立单体计算没有因截断引入的边界伪影。这正是审稿人对「位点极小」口径的追问。

用法（mlip/ 目录）：
  python local_cutoff_scan.py --sites 1,4,11,16 --radii 4,5,6,7,8,10,0
输出写 results/local_cutoff_scan.csv。
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

from gas_hetero_binding import (
    CH4_AA, CH4_AA_SYMBOLS, CO2_AA, CO2_AA_SYMBOLS, GASES,
    random_rotation_matrix,
)

R_GAS = 8.314462618


def relax_gas(host_pos, host_sym, cell, n_host, gas_aa, gas_sym, center, rng,
              calc, E_cluster, E_gas, fmax=0.03, steps=150, nrot=8):
    """在 center 处弛豫单个气体，返回 ΔU(kJ/mol)；失败返回 None。

    宿主为截断簇（cluster），冻结簇原子，只弛豫气体。协议与 gas_hetero_binding.relax_one 一致。
    """
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms

    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = gas_aa @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        full = Atoms(symbols=list(host_sym) + list(gas_sym),
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
        full.set_constraint(FixAtoms(indices=list(range(n_host))))
        full.calc = calc
        opt = BFGS(full)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy() - E_cluster - E_gas
        return dU_eV * 96.485
    return None


def cluster_energy(host_pos, host_sym, cell, mask, calc):
    from ase import Atoms
    a = Atoms(symbols=[s for s, m in zip(host_sym, mask) if m],
              positions=host_pos[mask], cell=cell, pbc=True)
    a.calc = calc
    return a.get_potential_energy()


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="../models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--model", default="medium")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=200)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--sites", default="1,4,11,16")
    ap.add_argument("--radii", default="4,5,6,7,8,10,0", help="逗号分隔；0=全单体(∞)")
    ap.add_argument("--out", default="results/local_cutoff_scan.csv")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",") if x.strip()]
    radii = [float(x) for x in args.radii.split(",") if x.strip()]

    from ase.io import read
    from mace.calculators import mace_mp

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host.set_cell(cell)
    host.set_pbc(True)
    n_host = len(host)
    host_pos = host.positions.copy()
    host_sym = host.get_chemical_symbols()

    calc = mace_mp(model=args.model, default_dtype="float32", device="cpu")
    try:
        print(f"[info] MACE r_max = {calc.r_max} A", flush=True)
    except Exception:
        print("[info] (无法读取 calc.r_max)", flush=True)

    host.calc = calc
    E_host_full = host.get_potential_energy()
    E_gas = {}
    for g, (aa, sym) in GASES.items():
        from ase import Atoms
        iso = Atoms(symbols=sym, positions=aa, cell=cell, pbc=True)
        iso.calc = calc
        E_gas[g] = iso.get_potential_energy()
    print(f"E_host={E_host_full:.1f} eV  E_CH4={E_gas['ch4']:.4f}  E_CO2={E_gas['co2']:.4f}",
          flush=True)
    print("-" * 78, flush=True)

    hetero_idx = [i for i, s in enumerate(host_sym) if s in ("O", "N", "S")]

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "r_A", "dU_CH4_kJ_mol", "dU_CO2_kJ_mol"])

    for site in sites:
        k = site - 1
        j = hetero_idx[k]
        el = host_sym[j]
        # 与 gas_hetero_binding 同种子、同起始中心搜索（对全单体）
        site_rng = np.random.default_rng(1000 + k)
        center = None
        for _ in range(args.ntry):
            direction = site_rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            c = (host_pos[j] + direction * args.offset) % cell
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
                center = c
                break
        if center is None:
            print(f"site {site} {el}: 无重叠起始方向，跳过", flush=True)
            continue

        for r in radii:
            if r <= 0:
                mask = np.ones(n_host, dtype=bool)
                rlab = "full"
            else:
                d = host_pos - host_pos[j]
                d -= cell * np.round(d / cell)
                mask = np.einsum("ij,ij->i", d, d) < r * r
                rlab = f"{r:g}"
            c_pos = host_pos[mask]
            c_sym = [s for s, m in zip(host_sym, mask) if m]
            n_c = len(c_pos)
            if n_c < 3:
                print(f"site {site} {el} r={rlab}: 簇太小({n_c} 原子)，跳过", flush=True)
                continue
            E_cluster = cluster_energy(host_pos, host_sym, cell, mask, calc)
            row = [site, el, rlab]
            ok_all = True
            for g, (aa, sym) in GASES.items():
                dU = relax_gas(c_pos, c_sym, cell, n_c, aa, sym, center, site_rng,
                               calc, E_cluster, E_gas[g], args.fmax, args.steps)
                if dU is None:
                    print(f"site {site} {el} r={rlab} {g}: 弛豫失败", flush=True)
                    row.append("nan"); ok_all = False
                else:
                    row.append(f"{dU:.4f}")
            with open(args.out, "a", newline="") as f:
                w = csv.writer(f)
                w.writerow(row)
            print(f"  site {site:2d} {el} r={rlab:>4}: "
                  f"ΔU_CH4={row[3]:>9}  ΔU_CO2={row[4]:>9} kJ/mol", flush=True)

    print("[OK]", args.out, flush=True)


if __name__ == "__main__":
    main()
