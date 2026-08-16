#!/usr/bin/env python3
"""
CH4–苯结合能基准：定量定位 MACE-MP-0 的色散误差 + 约束倍增效应（阶段 0 支撑）。

两个干净的模型体系（小分子，MACE-OFF23 也适用）：
  1. CH4–单苯（分散力下限）：对照 CCSD(T) ≈ -5.0 kJ/mol。
     MACE-MP-0（PBE 无色散）应偏低 ~30%，MACE-OFF23（含色散）应接近。
  2. CH4–双苯夹层（狭缝孔约束模型）：两片苯平行相距 d，CH4 在中间，冻结苯、
     只弛豫 CH4。验证"约束使结合能近倍增"的假设。

输出 CSV：results/ch4_benzene_benchmark.csv 列 = system, model, dU_kJ_mol

用法：
  python mlip/ch4_benzene_benchmark.py --d 7.0 --out results/ch4_benzene_benchmark.csv
仅依赖 mace-torch + ase + numpy，CPU 上 ~1 分钟。
"""

import argparse
import csv
import math
import sys

import numpy as np

CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_SYM = ["C", "H", "H", "H", "H"]

# CCSD(T)/CBS 参考值（文献）：CH4–苯 ~ -5.0 kJ/mol
REF_CCSDT = -5.0


def relax_binding(host, calc, ch4_start, fmax=0.02, steps=40):
    """冻结 host、只弛豫 CH4，返回结合能 ΔU (kJ/mol)。"""
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms

    host.calc = calc
    E_host = host.get_potential_energy()
    iso = Atoms(CH4_SYM, positions=CH4_AA, cell=host.cell, pbc=True)
    iso.calc = calc
    E_CH4 = iso.get_potential_energy()

    sys_atoms = host + Atoms(CH4_SYM, positions=ch4_start)
    sys_atoms.set_cell(host.cell)
    sys_atoms.set_pbc(True)
    sys_atoms.set_constraint(FixAtoms(indices=list(range(len(host)))))
    sys_atoms.calc = calc
    BFGS(sys_atoms).run(fmax=fmax, steps=steps)
    dU_eV = sys_atoms.get_potential_energy() - E_host - E_CH4
    return dU_eV * 96.485


def make_benzene(vacuum=8.0):
    from ase.build import molecule
    b = molecule("C6H6")
    b.center(vacuum=vacuum)
    b.set_pbc(True)
    return b


def make_sandwich(d, vacuum=8.0):
    """两片苯平行（xy 面），中心距 d A，CH4 放在几何中心。"""
    from ase import Atoms
    b = make_benzene(vacuum=vacuum)
    top = b.copy()
    top.positions[:, 2] += d / 2
    bot = b.copy()
    bot.positions[:, 2] -= d / 2
    host = top + bot
    host.center(vacuum=vacuum)
    host.set_pbc(True)
    c = host.positions.mean(axis=0)
    return host, c


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=float, default=7.0, help="双苯中心距 A（狭缝孔径）")
    ap.add_argument("--out", default="results/ch4_benzene_benchmark.csv")
    ap.add_argument("--fmax", type=float, default=0.02)
    args = ap.parse_args()

    from mace.calculators import mace_mp, mace_off

    models = {
        "MACE-MP-0":  mace_mp(model="medium", default_dtype="float32", device="cpu"),
        "MACE-OFF23": mace_off(model="medium", device="cpu", default_dtype="float32"),
    }

    rows = []
    print(f"CH4–苯结合能基准  [双苯中心距 d={args.d} A]")
    print(f"{'system':<22} {'model':<12} {'dU(kJ/mol)':>12}")
    print("-" * 52)

    benzene = make_benzene()
    bcenter = benzene.positions.mean(axis=0)
    for name, calc in models.items():
        dU = relax_binding(benzene, calc, CH4_AA + bcenter + [0, 0, 3.5], fmax=args.fmax)
        rows.append(["CH4-benzene", name, dU])
        print(f"{'CH4-benzene':<22} {name:<12} {dU:+12.2f}")

    sandwich, scenter = make_sandwich(args.d)
    for name, calc in models.items():
        dU = relax_binding(sandwich, calc, CH4_AA + scenter, fmax=args.fmax)
        rows.append([f"CH4-sandwich(d={args.d})", name, dU])
        print(f"{f'CH4-sandwich(d={args.d})':<22} {name:<12} {dU:+12.2f}")

    print("-" * 52)
    print(f"参考 CCSD(T): CH4–苯 ≈ {REF_CCSDT:+.1f} kJ/mol")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "model", "dU_kJ_mol"])
        w.writerows(rows)
    print(f"[OK] 已写入 {args.out}")


if __name__ == "__main__":
    main()
