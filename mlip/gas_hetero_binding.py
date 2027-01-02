#!/usr/bin/env python3
"""
定向官能团位点结合能扫描：CO2 vs CH4 在**每一个 O/N/S 杂原子**上的 MACE 结合能。

与 gas_binding.py 的区别：gas_binding 随机撒点（绝大多数落在 C/H 上，O/N/S 只命中少数）；
本脚本**显式遍历单体的全部杂原子**（II-C 单体有 13 O + 5 N + 2 S = 20 个官能团位点），
在每个位点把气体放在杂原子外 ~3.2 A 的随机方向（同 seed → CH4 与 CO2 同方向，可一一对比），
冻结单体、只弛豫气体（BFGS），报 ΔU = E(host+gas) - E(host) - E(gas)。

输出：每位点 ΔU(CH4)、ΔU(CO2)、ΔΔU，以及分元素（O/N/S）的增强统计——
直接检验 H1（含 O 官能团）与 H2（含 N/S 官能团）两个假设。

用法：
  python mlip/gas_hetero_binding.py --structure models/kerogens_xyz/kerogen_II-C.xyz \
      --T 333 --margin 8 --out results/hetero_ch4_co2_sites.csv
仅依赖 mace-torch + ase + numpy。
"""

import argparse
import csv
import math
import sys
from collections import defaultdict

import numpy as np

R_GAS = 8.314462618

CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_AA_SYMBOLS = ["C", "H", "H", "H", "H"]

CO_BOND = 1.16
CO2_AA = np.array([
    [-CO_BOND, 0.0, 0.0],
    [0.0, 0.0, 0.0],
    [CO_BOND, 0.0, 0.0],
], dtype=float)
CO2_AA_SYMBOLS = ["O", "C", "O"]

GASES = {
    "ch4": (CH4_AA, CH4_AA_SYMBOLS),
    "co2": (CO2_AA, CO2_AA_SYMBOLS),
}


def random_rotation_matrix(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--model", default="medium")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--offset", type=float, default=3.0, help="起始位置距杂原子 A")
    ap.add_argument("--ntry", type=int, default=20, help="每位点尝试的随机方向数（找无重叠方向）")
    ap.add_argument("--max-sites", type=int, default=0, help="只跑前 N 个杂原子（0=全部，供冒烟测试）")
    ap.add_argument("--only", default="", help="只跑指定 1-based 位点编号（逗号分隔，如 5,13,15,17,18）")
    ap.add_argument("--rigid", action="store_true", help="刚性气体弛豫（FixBondLengths，用于周期/密排对照）")
    ap.add_argument("--out", default="results/hetero_ch4_co2_sites.csv")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    from ase.io import read
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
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
    symbols = host.get_chemical_symbols()

    # 杂原子索引（O/N/S）
    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]
    if args.max_sites > 0:
        hetero_idx = hetero_idx[:args.max_sites]
    print(f"杂原子位点数：O={sum(symbols[i]=='O' for i in hetero_idx)}  "
          f"N={sum(symbols[i]=='N' for i in hetero_idx)}  "
          f"S={sum(symbols[i]=='S' for i in hetero_idx)}  （共 {len(hetero_idx)}）")

    calc = mace_mp(model=args.model, default_dtype="float32", device="cpu")
    host.calc = calc
    E_host = host.get_potential_energy()
    E_gas = {}
    for g, (aa, sym) in GASES.items():
        iso = Atoms(symbols=sym, positions=aa, cell=cell, pbc=True)
        iso.calc = calc
        E_gas[g] = iso.get_potential_energy()

    print(f"E_host={E_host:.1f} eV  E_CH4={E_gas['ch4']:.4f}  E_CO2={E_gas['co2']:.4f}")
    print("-" * 70)

    import os
    os.makedirs(os.path.dirname(args.out), exist_ok=True) if os.path.dirname(args.out) else None
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "dU_CH4_kJ_mol", "dU_CO2_kJ_mol", "ddu_kJ_mol"])
        f.flush()

    only = {int(x) for x in args.only.split(",") if x.strip()} if args.only else None

    rows = []
    for k, j in enumerate(hetero_idx):
        if only is not None and (k + 1) not in only:
            continue
        el = symbols[j]
        # 每位点同 seed → CH4 与 CO2 用同一起始中心（可一一对比）
        site_rng = np.random.default_rng(1000 + k)
        center = None
        for _ in range(args.ntry):
            direction = site_rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            c = (host_pos[j] + direction * args.offset) % cell
            # 检查 CH4 与 CO2 两种分子在该方向都能无重叠放置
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
            print(f"  {k+1:2d} {el}: 无重叠起始方向，跳过", flush=True)
            continue

        dU = {}
        relax = relax_one_rigid if args.rigid else relax_one
        for g, (aa, sym) in GASES.items():
            dU[g] = relax(host_pos, cell, n_host, symbols, aa, sym, center,
                          site_rng, calc, E_host, E_gas[g], args.fmax, args.steps)
        if dU["ch4"] is None or dU["co2"] is None:
            print(f"  {k+1:2d} {el}: 弛豫失败，跳过", flush=True)
            continue
        ddu = dU["co2"] - dU["ch4"]
        rows.append((k + 1, el, dU["ch4"], dU["co2"], ddu))
        print(f"  {k+1:2d} {el}:  ΔU_CH4={dU['ch4']:+7.2f}  ΔU_CO2={dU['co2']:+7.2f}  "
              f"ΔΔU={ddu:+7.2f} kJ/mol", flush=True)
        # 增量写 CSV（防止长任务中途崩溃丢数据）
        with open(args.out, "a", newline="") as f:
            w = csv.writer(f)
            w.writerow([k + 1, el, f"{dU['ch4']:.4f}", f"{dU['co2']:.4f}", f"{ddu:.4f}"])

    if not rows:
        print("[ERR] 无有效位点")
        return

    print(f"[OK] {args.out}")

    # 分元素统计
    print("-" * 70)
    by_el = defaultdict(list)
    for (_, el, u_c, u_o, ddu) in rows:
        by_el[el].append((u_c, u_o, ddu))
    print(f"{'元素':>3} {'n':>3} {'ΔU_CH4均值':>12} {'ΔU_CO2均值':>12} {'ΔΔU均值':>10} "
          f"{'Qst_CO2':>8}")
    for el in ["O", "N", "S"]:
        if el not in by_el:
            continue
        v = by_el[el]
        uc = np.mean([x[0] for x in v]); uo = np.mean([x[1] for x in v])
        ddu = np.mean([x[2] for x in v])
        qst = -np.min([x[1] for x in v]) + R_GAS * args.T / 1000.0
        print(f"{el:>3} {len(v):>3} {uc:>+12.2f} {uo:>+12.2f} {ddu:>+10.2f} {qst:>8.1f}")
    print("=" * 70)
    print("解读：ΔΔU=ΔU(CO2)-ΔU(CH4) 越负，CO2 在该类官能团的静电/极化增强越强。")
    print("H1：O 位点应显著负；H2：N/S 位点也应负（极化/电荷转移在含 N/S 官能团同样增强）。")


def relax_one(host_pos, cell, n_host, symbols, gas_aa, gas_sym, center, rng, calc,
              E_host, E_gas, fmax, steps, nrot=8):
    """在 center 处弛豫单个气体，返回 ΔU(kJ/mol)；失败返回 None。

    尝试多个随机取向（避开重叠），取弛豫后最深的 ΔU。
    """
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms

    best = None
    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = gas_aa @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        full = Atoms(symbols=symbols + list(gas_sym),
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
        full.set_constraint(FixAtoms(indices=list(range(n_host))))
        full.calc = calc
        opt = BFGS(full)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy() - E_host - E_gas
        if best is None or dU_eV < best:
            best = dU_eV
    return None if best is None else best * 96.485


def relax_one_rigid(host_pos, cell, n_host, symbols, gas_aa, gas_sym, center, rng, calc,
                    E_host, E_gas, fmax, steps, nrot=8):
    """在 center 处弛豫单个**刚性**气体，返回 ΔU(kJ/mol)；失败返回 None。

    与 relax_one 的唯一区别：除冻结宿主外，额外对气体所有原子对施加 FixBondLengths（刚体），
    防止密排/挤压环境下自由气体（尤其 CH4 的 H）坍缩进宿主触发 MACE 短程伪深阱。
    与论文 §4.2(vii) 的「刚性吸附质」口径一致。
    """
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms, FixBondLengths

    ng = len(gas_sym)
    pairs = [(i, j) for i in range(ng) for j in range(i + 1, ng)]
    best = None
    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = gas_aa @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0 ** 2:
            continue
        full = Atoms(symbols=symbols + list(gas_sym),
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
        cons = [FixAtoms(indices=list(range(n_host)))]
        # tolerance 放松到 1e-6：MACE float32 力有 ~1e-7 数值噪声，默认 1e-13 会让
        # FixBondLengths 的投影迭代永不收敛（RuntimeError: Did not converge）。
        cons += [FixBondLengths([(n_host + i, n_host + j) for i, j in pairs], tolerance=1e-6)]
        full.set_constraint(cons)
        full.calc = calc
        opt = BFGS(full)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy() - E_host - E_gas
        if best is None or dU_eV < best:
            best = dU_eV
    return None if best is None else best * 96.485


if __name__ == "__main__":
    main()
