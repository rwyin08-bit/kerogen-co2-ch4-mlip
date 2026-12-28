#!/usr/bin/env python3
"""
评审加固：MACE-OFF23（含色散）对若干代表性 O 位点重算 CH4（及 CO2）结合能，
定量约束「MACE-MP-0 缺 ~5-10 kJ/mol CH4 色散」这一说法。

背景：MACE-MP-0 是 PBE 训练、无色散修正，系统性低估非极性 CH4 的结合能；MACE-OFF23
在训练时加入色散（D3 类），应更接近色散包含的真实值。但 OFF23 对 481 原子 II-C 单体
**爆掉**（E/atom −645 eV，超训练分布），只能用于 <~100 原子片段。因此本脚本对每个 O 位点
截取半径 r=8 A 的**局域子簇**（~30-80 原子），在**同一子簇、同一刚性弛豫协议、同一种子**
下分别用 MP-0 与 OFF23 弛豫气体，差值即该位点的色散贡献。

协议（与 gas_hetero_binding.py 一致）：
  - 冻结子簇原子，只弛豫气体（刚性 FixBondLengths，tol=1e-6，MACE float32 力噪声）
  - ΔU = E(cluster ∪ gas) − E(cluster) − E_gas
  - 起始中心/取向：seed = 1000+k，offset=3.0 A，ntry=20（同主扫描）
  - 关键：MP-0 与 OFF23 用**完全相同**的起始几何与子簇，差值只来自模型（色散）

用法（mlip/ 目录）：
  python off23_o_sites.py --sites 3,4,7,16,20 --r 8 --out results/off23_o_sites.csv
仅依赖 mace-torch + ase + numpy。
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


def relax_gas_rigid(host_pos, host_sym, cell, n_host, gas_aa, gas_sym, center, rng,
                    calc, E_cluster, E_gas, fmax=0.03, steps=150, nrot=8):
    """在 center 处弛豫单个**刚性**气体（FixBondLengths），返回 ΔU(kJ/mol)、弛豫后气体坐标。

    失败返回 (None, None)。协议与 gas_hetero_binding.relax_one_rigid 一致。
    """
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms, FixBondLengths

    ng = len(gas_sym)
    pairs = [(i, j) for i in range(ng) for j in range(i + 1, ng)]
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
        cons = [FixAtoms(indices=list(range(n_host)))]
        cons += [FixBondLengths([(n_host + i, n_host + j) for i, j in pairs], tolerance=1e-6)]
        full.set_constraint(cons)
        full.calc = calc
        opt = BFGS(full)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy() - E_cluster - E_gas
        return dU_eV * 96.485, full.positions[n_host:].copy()
    return None, None


def single_point(host_pos, host_sym, cell, n_host, gas_pos, gas_sym, calc, E_cluster, E_gas):
    """在给定气体坐标做单点计算，返回 ΔU(kJ/mol)。"""
    from ase import Atoms
    full = Atoms(symbols=list(host_sym) + list(gas_sym),
                 positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
    full.calc = calc
    dU_eV = full.get_potential_energy() - E_cluster - E_gas
    return dU_eV * 96.485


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
    ap.add_argument("--sites", default="3,4,7,16,20")
    ap.add_argument("--r", type=float, default=8.0, help="局域子簇截断半径 A")
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--out", default="results/off23_o_sites.csv")
    args = ap.parse_args()

    sites = [int(x) for x in args.sites.split(",") if x.strip()]

    from ase.io import read
    from mace.calculators import mace_mp, mace_off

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
    hetero_idx = [i for i, s in enumerate(host_sym) if s in ("O", "N", "S")]

    # 两个模型（float32，CPU）
    models = {
        "MP-0":   mace_mp(model="medium", default_dtype="float32", device="cpu"),
        "OFF23":  mace_off(model="medium", device="cpu", default_dtype="float32"),
    }
    try:
        print(f"[info] MP-0 r_max={models['MP-0'].r_max} A  OFF23 r_max={models['OFF23'].r_max} A",
              flush=True)
    except Exception:
        print("[info] (无法读取 r_max)", flush=True)

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "r_A", "gas",
                    "dU_MP0_kJ_mol", "dU_OFF23_kJ_mol",
                    "dU_OFF23_at_MP0geom_kJ_mol", "disp_gap_kJ_mol"])

    rows = []
    for site in sites:
        k = site - 1
        j = hetero_idx[k]
        el = host_sym[j]
        site_rng = np.random.default_rng(1000 + k)

        # 子簇：host 内距杂原子 r 以内
        d = host_pos - host_pos[j]
        d -= cell * np.round(d / cell)
        mask = np.einsum("ij,ij->i", d, d) < args.r * args.r
        c_pos = host_pos[mask]
        c_sym = [s for s, m in zip(host_sym, mask) if m]
        n_c = len(c_pos)

        # 起始中心（同 gas_hetero_binding：ntry 个随机方向找无重叠）
        center = None
        for _ in range(args.ntry):
            direction = site_rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            c = (host_pos[j] + direction * args.offset) % cell
            ok = True
            for aa in (CH4_AA, CO2_AA):
                R = random_rotation_matrix(site_rng)
                gp = aa @ R.T + c
                dd = gp[:, None, :] - host_pos[None, :, :]
                dd -= cell * np.round(dd / cell)
                r2 = np.einsum("ijk,ijk->ij", dd, dd)
                if r2.min() < 2.0 ** 2:
                    ok = False
                    break
            if ok:
                center = c
                break
        if center is None:
            print(f"site {site} {el}: 无重叠起始方向，跳过", flush=True)
            continue

        # 子簇能量（每个模型各自算，因为不同模型能量尺度不同）
        E_cluster = {name: cluster_energy(host_pos, host_sym, cell, mask, calc)
                     for name, calc in models.items()}
        # 孤立气体能量（每个模型各自）
        E_gas = {}
        for name, calc in models.items():
            E_gas[name] = {}
            for g, (aa, sym) in GASES.items():
                from ase import Atoms
                iso = Atoms(symbols=sym, positions=aa, cell=cell, pbc=True)
                iso.calc = calc
                E_gas[name][g] = iso.get_potential_energy()

        print(f"site {site:2d} {el}: 子簇 {n_c} 原子 (r={args.r:g} A)", flush=True)

        for g, (aa, sym) in GASES.items():
            # MP-0 弛豫（找其最小几何）
            dU_mp0, mp0_geom = relax_gas_rigid(
                c_pos, c_sym, cell, n_c, aa, sym, center, site_rng,
                models["MP-0"], E_cluster["MP-0"], E_gas["MP-0"][g], args.fmax, args.steps)
            # OFF23 弛豫（找其最小几何）
            dU_off, off_geom = relax_gas_rigid(
                c_pos, c_sym, cell, n_c, aa, sym, center, site_rng,
                models["OFF23"], E_cluster["OFF23"], E_gas["OFF23"][g], args.fmax, args.steps)
            if dU_mp0 is None or dU_off is None:
                print(f"  {g}: 弛豫失败 (MP0={dU_mp0} OFF23={dU_off})", flush=True)
                continue
            # 在 MP-0 弛豫几何上对 OFF23 做单点 → 消除几何差异、纯模型（色散）差
            dU_off_at_mp0geom = single_point(
                c_pos, c_sym, cell, n_c, mp0_geom, sym, models["OFF23"],
                E_cluster["OFF23"], E_gas["OFF23"][g])
            disp_gap = dU_off - dU_mp0  # OFF23 弛豫 − MP-0 弛豫
            rows.append([site, el, args.r, g, dU_mp0, dU_off, dU_off_at_mp0geom, disp_gap])
            with open(args.out, "a", newline="") as f:
                w = csv.writer(f)
                w.writerow([site, el, args.r, g, f"{dU_mp0:.4f}", f"{dU_off:.4f}",
                            f"{dU_off_at_mp0geom:.4f}", f"{disp_gap:.4f}"])
            print(f"  {g}: MP-0={dU_mp0:+7.2f}  OFF23={dU_off:+7.2f}  "
                  f"OFF23@MP0geom={dU_off_at_mp0geom:+7.2f}  色散差={disp_gap:+7.2f} kJ/mol",
                  flush=True)

    if not rows:
        print("[ERR] 无有效位点")
        return

    print("=" * 72)
    # CH4 色散差统计
    ch4_gaps = [r[7] for r in rows if r[3] == "ch4"]
    co2_gaps = [r[7] for r in rows if r[3] == "co2"]
    if ch4_gaps:
        print(f"CH4 色散差 (OFF23 − MP-0)：n={len(ch4_gaps)}  均值={np.mean(ch4_gaps):+.2f}  "
              f"范围=[{min(ch4_gaps):+.2f}, {max(ch4_gaps):+.2f}] kJ/mol")
    if co2_gaps:
        print(f"CO2 色散差 (OFF23 − MP-0)：n={len(co2_gaps)}  均值={np.mean(co2_gaps):+.2f}  "
              f"范围=[{min(co2_gaps):+.2f}, {max(co2_gaps):+.2f}] kJ/mol")
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
