#!/usr/bin/env python3
"""
CH4 在单个 II-C 干酪根单体上的 MACE 结合能扫描（阶段 0 · Q_st 核验 · 本机可跑）。

方法：对刚性单体，把 CH4 放在表面若干不同起始位点，**冻结单体、只弛豫 CH4 的
5 个原子**（BFGS 局部极小化），报弛豫后的结合能 ΔU = E(host+CH4) - E(host) - E(CH4)。
  - 已显式扣除 CH4 孤立自能；
  - 旋转用四元数法（严格正交）；
  - 弛豫解决"随机撒点撞重叠"问题，给出位点分辨的真实吸附能。

报告：各弛豫位点结合能分布、最稳位点 ΔU_min（≈ -Q_st）、最有利前 1/3 位点均值。

用途：阶段 0 关键验收——零样本 MACE-MP-0 的 CH4–干酪根结合能是否落 12–20 kJ/mol
      （对应 Q_st）；并顺带给出 O/N/S 官能团 vs 芳香 C 的位点差异（呼应创新点③）。

用法：
  python mlip/ch4_binding.py --structure models/kerogens_xyz/kerogen_II-C.xyz \
      --T 333 --nsite 10 --margin 8
仅依赖 mace-torch + ase + numpy。CPU 上每位点弛豫约 1–2 分钟。
"""

import argparse
import math
import sys

import numpy as np

R_GAS = 8.314462618          # J/(mol K)

CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_AA_SYMBOLS = ["C", "H", "H", "H", "H"]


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
    ap.add_argument("--structure", default="models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--model", default="medium")
    ap.add_argument("--backend", default="mp", choices=["mp", "off"],
                    help="mp=MACE-MP-0 (PBE, 无色散)；off=MACE-OFF23 (含色散)")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--nsite", type=int, default=10, help="弛豫位点数")
    ap.add_argument("--margin", type=float, default=8.0,
                    help="单体包围盒外扩 Å（> MACE 截断 ~6，避免周期镜像自作用）")
    ap.add_argument("--fmax", type=float, default=0.03, help="弛豫力收敛阈值 eV/A")
    ap.add_argument("--out", default="ch4_ii_c_sites.csv", help="位点结果 CSV 输出路径")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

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
    ch4_iso = Atoms(symbols=CH4_AA_SYMBOLS, positions=CH4_AA, cell=cell, pbc=True)
    ch4_iso.calc = calc
    E_CH4 = ch4_iso.get_potential_energy()

    print(f"MACE 结合能弛豫扫描  [backend={args.backend} 模型 {args.model}]  [nsite={args.nsite}]")
    print(f"结构 {args.structure}（{n_host} 原子 {host.get_chemical_formula()}）")
    print(f"盒 {cell.round(1)} A；E_host={E_host:.1f} eV  E_CH4={E_CH4:.4f} eV")
    print("-" * 64)

    rng = np.random.default_rng(args.seed)
    binding = []          # (ΔU_kJ, 弛豫后最近框架原子元素, 最近距离 A)
    tried = 0
    while len(binding) < args.nsite and tried < args.nsite * 20:
        tried += 1
        # 起始位点：随机宿主原子外 ~4.5 A（较远，避免初始硬重叠）
        j = rng.integers(n_host)
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        center = (host_pos[j] + direction * 4.5) % cell
        # 拒绝初始就与宿主原子 < 2.2 A 的起始构型
        d = host_pos - center
        d -= cell * np.round(d / cell)
        if (d ** 2).sum(axis=1).min() < 2.2 ** 2:
            continue
        R = random_rotation_matrix(rng)
        ch4_pos = CH4_AA @ R.T + center

        sys_atoms = host + Atoms(symbols=CH4_AA_SYMBOLS, positions=ch4_pos)
        sys_atoms.set_cell(cell)
        sys_atoms.set_pbc(True)
        sys_atoms.set_constraint(FixAtoms(indices=list(range(n_host))))  # 冻结宿主
        sys_atoms.calc = calc
        opt = BFGS(sys_atoms)
        try:
            opt.run(fmax=args.fmax, steps=60)
        except Exception:
            continue
        dU_eV = sys_atoms.get_potential_energy() - E_host - E_CH4
        # 弛豫后 CH4 质心 → 最近框架原子（定元素 + 距离），更严谨地定结合位点
        c_rel = sys_atoms.positions[-5:].mean(axis=0)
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

    # 存 CSV（按位点原顺序）
    import csv
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "dU_kJ_mol", "nearest_element", "dist_A"])
        for i, (u, el, dm) in enumerate(binding, 1):
            w.writerow([i, f"{u:.4f}", el, f"{dm:.3f}"])
    print(f"[OK] 位点数据已写入 {args.out}")

    print("-" * 64)
    print(f"最稳结合能 ΔU_min          = {dU_sorted[0]:+.2f} kJ/mol")
    print(f"最有利前 1/3 位点均值        = {dU_sorted[:max(1, args.nsite//3)].mean():+.2f} kJ/mol")
    print(f"全部位点均值                = {dU_sorted.mean():+.2f} kJ/mol")
    print(f"有利位点 (ΔU<0) 占比        = {(dU_kJ < 0).mean()*100:.0f}%")
    print(f"最有利位点近邻元素：{[e for _, e, _ in strongest]}")
    print("-" * 64)
    print(f"→ 对应零覆盖 Q_st ≈ {-dU_sorted[0] + R_GAS*args.T/1000.0:.1f} kJ/mol "
          f"(取最稳位点)")
    print("参考：CH4/干酪根 Q_st ≈ 12~20 kJ/mol（含水页岩 12~15，纯干酪根 ~20）")
    print("=" * 64)


if __name__ == "__main__":
    main()
