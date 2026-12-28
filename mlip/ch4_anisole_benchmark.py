#!/usr/bin/env python3
"""
CH4–茴香醚（甲氧基苯，O 官能团芳烃）结合能基准：在**含 O 位点**上量化 MACE-MP-0 的色散缺口。

背景：评审要求「用 MACE-OFF23 对若干代表性 O 位点重算，定量约束 MLIP 缺 5-10 kJ/mol 色散」。
但 OFF23 对 481 原子 II-C 单体爆掉（E/atom −645 eV 超训练分布），无法直接在干酪根 O 位点上跑。
因此用**完整的含 O 芳烃模型**（茴香醚 COc1ccccc1，16 原子）代表干酪根的 O-官能团芳环位点：
CH4 无四极矩，其「O 位点」色散结合本质上是周围芳环 C/H 的 vdW 接触，故完整芳烃是合理代理。

对照：CH4–苯（单环，CCSD(T) ≈ −5.0 kJ/mol）与 CH4–双苯夹层（约束倍增）见 ch4_benzene_benchmark.py。

协议与 ch4_benzene_benchmark.py 一致：冻结宿主、只弛豫 CH4（刚性），ΔU = E(host+CH4)−E(host)−E(CH4)。

用法（mlip/ 目录）：
  python ch4_anisole_benchmark.py --structure anisole.xyz --out results/ch4_anisole_benchmark.csv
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


def relax_binding_rigid(host, calc, ch4_start, fmax=0.02, steps=60):
    """冻结 host、刚性弛豫 CH4（FixBondLengths），返回结合能 ΔU (kJ/mol)。"""
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms, FixBondLengths

    host.calc = calc
    E_host = host.get_potential_energy()
    iso = Atoms(CH4_SYM, positions=CH4_AA, cell=host.cell, pbc=True)
    iso.calc = calc
    E_CH4 = iso.get_potential_energy()

    sys_atoms = host + Atoms(CH4_SYM, positions=ch4_start)
    sys_atoms.set_cell(host.cell)
    sys_atoms.set_pbc(True)
    n_host = len(host)
    cons = [FixAtoms(indices=list(range(n_host)))]
    cons += [FixBondLengths([(n_host + i, n_host + j)
                             for i in range(5) for j in range(i + 1, 5)], tolerance=1e-6)]
    sys_atoms.set_constraint(cons)
    sys_atoms.calc = calc
    BFGS(sys_atoms).run(fmax=fmax, steps=steps)
    dU_eV = sys_atoms.get_potential_energy() - E_host - E_CH4
    return dU_eV * 96.485


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="anisole.xyz")
    ap.add_argument("--out", default="results/ch4_anisole_benchmark.csv")
    ap.add_argument("--offset", type=float, default=3.2, help="CH4 起始距 O 原子 A")
    ap.add_argument("--fmax", type=float, default=0.02)
    args = ap.parse_args()

    from ase.io import read
    from mace.calculators import mace_mp, mace_off

    host = read(args.structure)
    sym = host.get_chemical_symbols()
    oi = [i for i, s in enumerate(sym) if s == "O"][0]
    # 加真空，设 pbc
    host.center(vacuum=8.0)
    host.set_pbc(True)
    opos = host.positions[oi]

    models = {
        "MACE-MP-0":  mace_mp(model="medium", default_dtype="float32", device="cpu"),
        "MACE-OFF23": mace_off(model="medium", device="cpu", default_dtype="float32"),
    }

    rows = []
    print(f"CH4–茴香醚(O 位点)结合能基准  [起始距 O {args.offset} A]")
    print(f"{'model':<12} {'dU(kJ/mol)':>12}")
    print("-" * 28)

    # 起始位置：O 原子沿 +x（真空方向）偏移 offset A，CH4 C 放在那里
    ch4_start = CH4_AA + opos + [args.offset, 0.0, 0.0]
    for name, calc in models.items():
        dU = relax_binding_rigid(host, calc, ch4_start, fmax=args.fmax)
        rows.append([name, dU])
        print(f"{name:<12} {dU:+12.2f}")

    # 色散缺口
    mp0 = dict(rows)["MACE-MP-0"]
    off = dict(rows)["MACE-OFF23"]
    print("-" * 28)
    print(f"色散缺口 (OFF23 − MP-0) = {off - mp0:+.2f} kJ/mol")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "model", "dU_kJ_mol"])
        w.writerows([["CH4-anisole", n, v] for n, v in rows])
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
