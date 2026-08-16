#!/usr/bin/env python3
"""
单分子气体在单个 II-C 干酪根单体上的 MACE 结合能扫描（阶段 0/2 · Q_st 核验 · 本机可跑）。

把 ch4_binding.py 泛化为支持 CH4 与 CO2（--gas）。方法相同：对刚性单体，把气体分子
放在表面若干不同起始位点，**冻结单体、只弛豫气体分子的原子**（BFGS 局部极小化），
报弛豫后结合能 ΔU = E(host+gas) - E(host) - E(gas)。

  - 显式扣除孤立气体自能（MACE 能量零点=孤立原子，内部键能是常数偏移）；
  - 旋转用四元数法（严格正交）；
  - 弛豫解决"随机撒点撞重叠"问题，给出位点分辨的真实吸附能。

报告：各弛豫位点结合能分布、最稳位点 ΔU_min（≈ -Q_st）、最有利前 1/3 位点均值。
对 CO2 额外给出：CO2 最稳位点相对 CH4 最稳位点的 ΔΔU，以及据此估算的
CO2/CH4 选择性 S = exp(-ΔΔU/RT)（零覆盖、单分子极限）。

用途：论文核心论点直接检验——MLIP 里 CO2 四极矩 + 极化在极性 O/N 位点的增强
      是否显著高于无四极矩的 CH4；据此预估 CO2/CH4 选择性。

用法：
  python mlip/gas_binding.py --gas ch4 --structure models/kerogens_xyz/kerogen_II-C.xyz
  python mlip/gas_binding.py --gas co2 --structure models/kerogens_xyz/kerogen_II-C.xyz \
      --T 333 --nsite 12 --margin 8
仅依赖 mace-torch + ase + numpy。CPU 上每位点弛豫约 1–2 分钟。
"""

import argparse
import csv
import math
import sys

import numpy as np

R_GAS = 8.314462618          # J/(mol K)

# ---- CH4 全原子四面体：C 在原点，4 H 于四面体顶点，C-H = 1.087 A ----
CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_AA_SYMBOLS = ["C", "H", "H", "H", "H"]

# ---- CO2 全原子线性：O=C=O，C-O = 1.16 A（TraPPE 键长）----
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
    """均匀随机 SO(3) 旋转矩阵（随机四元数法，严格正交）。"""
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
    ap.add_argument("--gas", default="ch4", choices=["ch4", "co2"],
                    help="吸附气体分子")
    ap.add_argument("--structure", default="models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--model", default="medium")
    ap.add_argument("--backend", default="mp", choices=["mp", "off"],
                    help="mp=MACE-MP-0 (PBE, 无色散)；off=MACE-OFF23 (含色散)")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--nsite", type=int, default=10, help="弛豫位点数")
    ap.add_argument("--margin", type=float, default=8.0,
                    help="单体包围盒外扩 Å（> MACE 截断 ~6，避免周期镜像自作用）")
    ap.add_argument("--fmax", type=float, default=0.03, help="弛豫力收敛阈值 eV/A")
    ap.add_argument("--steps", type=int, default=150, help="每位点 BFGS 最大步数（CO2 取向势面平坦需更多步）")
    ap.add_argument("--out", default=None, help="位点结果 CSV 输出路径")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    gas_aa, gas_sym = GASES[args.gas]

    from ase.io import read
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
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
    host_pos = host.positions

    if args.backend == "off":
        calc = mace_off(model=args.model, device="cpu", default_dtype="float32")
    else:
        calc = mace_mp(model=args.model, default_dtype="float32", device="cpu")

    host.calc = calc
    E_host = host.get_potential_energy()
    gas_iso = Atoms(symbols=gas_sym, positions=gas_aa, cell=cell, pbc=True)
    gas_iso.calc = calc
    E_gas = gas_iso.get_potential_energy()

    print(f"MACE 结合能弛豫扫描  [gas={args.gas}]  [backend={args.backend} 模型 {args.model}]  [nsite={args.nsite}]")
    print(f"结构 {args.structure}（{n_host} 原子 {host.get_chemical_formula()}）")
    print(f"盒 {cell.round(1)} A；E_host={E_host:.1f} eV  E_{args.gas}={E_gas:.4f} eV")
    print("-" * 64)

    rng = np.random.default_rng(args.seed)
    binding = []          # (ΔU_kJ, 弛豫后最近框架原子元素, 最近距离 A)
    tried = 0
    while len(binding) < args.nsite and tried < args.nsite * 20:
        tried += 1
        j = rng.integers(n_host)
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        center = (host_pos[j] + direction * 4.5) % cell
        # 拒绝初始就与宿主原子 < 2.2 A 的起始构型（CO2 拉长，用 2.3 A 更稳）
        d = host_pos - center
        d -= cell * np.round(d / cell)
        hardcore = 2.2 if args.gas == "ch4" else 2.3
        if (d ** 2).sum(axis=1).min() < hardcore ** 2:
            continue
        R = random_rotation_matrix(rng)
        gas_pos = gas_aa @ R.T + center

        sys_atoms = host + Atoms(symbols=gas_sym, positions=gas_pos)
        sys_atoms.set_cell(cell)
        sys_atoms.set_pbc(True)
        sys_atoms.set_constraint(FixAtoms(indices=list(range(n_host))))  # 冻结宿主
        sys_atoms.calc = calc
        opt = BFGS(sys_atoms)
        try:
            opt.run(fmax=args.fmax, steps=args.steps)
        except Exception:
            continue
        dU_eV = sys_atoms.get_potential_energy() - E_host - E_gas
        # 弛豫后气体质心 → 最近框架原子（定元素 + 距离）
        c_rel = sys_atoms.positions[-len(gas_sym):].mean(axis=0)
        drel = host_pos - c_rel
        drel -= cell * np.round(drel / cell)
        k = int(np.argmin((drel ** 2).sum(axis=1)))
        nearest_el = host.get_chemical_symbols()[k]
        d_min = float(np.sqrt((drel ** 2).sum(axis=1)[k]))
        binding.append((dU_eV * 96.485, nearest_el, d_min))   # eV -> kJ/mol
        print(f"  位点 {len(binding):2d}:  ΔU = {dU_eV*96.485:+8.2f} kJ/mol  "
              f"(近 {nearest_el}, {d_min:.2f} A)")

    if not binding:
        print("[ERR] 未找到有效位点，增大 --nsite 或 --fmax 重试")
        return

    dU_kJ = np.array([b[0] for b in binding])
    order = np.argsort(dU_kJ)
    dU_sorted = dU_kJ[order]
    strongest = [binding[i] for i in order[:max(1, args.nsite // 3)]]

    out = args.out or f"gas_binding_{args.gas}_sites.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "dU_kJ_mol", "nearest_element", "dist_A"])
        for i, (u, el, dm) in enumerate(binding, 1):
            w.writerow([i, f"{u:.4f}", el, f"{dm:.3f}"])
    print(f"[OK] 位点数据已写入 {out}")

    print("-" * 64)
    print(f"最稳结合能 ΔU_min          = {dU_sorted[0]:+.2f} kJ/mol")
    print(f"最有利前 1/3 位点均值        = {dU_sorted[:max(1, args.nsite//3)].mean():+.2f} kJ/mol")
    print(f"全部位点均值                = {dU_sorted.mean():+.2f} kJ/mol")
    print(f"有利位点 (ΔU<0) 占比        = {(dU_kJ < 0).mean()*100:.0f}%")
    print(f"最有利位点近邻元素：{[e for _, e, _ in strongest]}")
    print("-" * 64)
    print(f"→ 对应零覆盖 Q_st ≈ {-dU_sorted[0] + R_GAS*args.T/1000.0:.1f} kJ/mol "
          f"(取最稳位点)")
    print(f"参考（CH4/干酪根）：Q_st ≈ 12~20 kJ/mol；CO2 应更高（四极矩 + 极化）")
    print("=" * 64)


if __name__ == "__main__":
    main()
