#!/usr/bin/env python3
"""
构建干酪根狭缝孔模型（阶段 0 最小闭环 Step 1）。

思路：
  1. 读入干酪根单体结构（mol2/PDB，用户从文献获取，如 Ungerer II-C 单体）。
  2. 在 x/y 方向复制单体，铺成一层"干酪根壁"。
  3. 上下对称放置两块壁，中间留出狭缝孔（gap 即孔径）。
  4. 输出 LAMMPS data 文件（供 MD / fix gcmc / RASPA 转换）。

依赖：ase（pip install ase）。
注意：本脚本只做几何装配，不做力场参数赋值与弛豫——分子内坐标来自文献，
      装配后需在 LAMMPS 里做一次 NPT/NVT 弛豫（用 Dreiding/COMPASS 或 MLIP）。

用法示例：
  python build_kerogen_slit.py --structure kerogen_IIc.mol2 \
      --gap 20.0 --replicate 3 3 1 --out kerogen_slit.data
"""

import argparse
from ase import Atoms
from ase.io import read, write


def build_slab(monomer: Atoms, replicate=(3, 3, 1)) -> Atoms:
    """把单体在 x/y 方向复制，得到一层干酪根壁。"""
    slab = monomer.repeat(replicate)
    return slab


def build_slit(monomer: Atoms, gap: float, replicate=(3, 3, 1),
               vacuum: float = 40.0) -> Atoms:
    """上下两块干酪根壁 + 中间狭缝。"""
    slab = build_slab(monomer, replicate)
    # 上下壁：各放在 cell 的上下两端
    top = slab.copy()
    bot = slab.copy()

    # 用 z 向厚度 + gap 定义 cell 高度
    z_min = monomer.positions[:, 2].min()
    z_max = monomer.positions[:, 2].max()
    thick = z_max - z_min
    # 把壁移到 z=0 起
    bot.positions[:, 2] -= z_min
    cell_z = 2 * thick + gap + vacuum

    # 顶壁翻转放上端（可选：沿 z 镜像，使官能团朝向孔隙）
    top.positions[:, 2] = -top.positions[:, 2] + z_min  # 镜像
    top.positions[:, 2] += thick + gap + (2 * z_min)

    system = bot + top
    # cell：x/y 取 slab 尺寸 + 少量真空，z 取 cell_z
    system.cell = [slab.cell[0], slab.cell[1], cell_z]
    system.pbc = [True, True, True]
    return system


def main():
    ap = argparse.ArgumentParser(description="构建干酪根狭缝孔")
    ap.add_argument("--structure", required=True, help="干酪根单体结构文件 (mol2/pdb/xyz)")
    ap.add_argument("--gap", type=float, default=20.0, help="狭缝孔径 (Å)")
    ap.add_argument("--replicate", type=int, nargs=3, default=(3, 3, 1),
                    help="单体在 x y z 方向复制数")
    ap.add_argument("--vacuum", type=float, default=40.0, help="z 向额外真空 (Å)")
    ap.add_argument("--out", default="kerogen_slit.data", help="输出 LAMMPS data 文件名")
    args = ap.parse_args()

    monomer = read(args.structure)
    system = build_slit(monomer, args.gap, tuple(args.replicate), args.vacuum)

    # 输出 LAMMPS data（需要原子类型/电荷；若无则给出提示）
    try:
        write(args.out, system, format="lammps-data")
        print(f"[OK] 已写出 {args.out}，原子数 {len(system)}，cell {system.cell}")
    except Exception as e:
        # 没有原子类型信息时，先写出 xyz 供人工加类型
        xyz_out = args.out.replace(".data", ".xyz")
        write(xyz_out, system)
        print(f"[WARN] 无法直接写 LAMMPS data（缺原子类型/电荷）：{e}")
        print(f"[INFO] 已写出 {xyz_out}，请用 force field 工具补原子类型后再转 data。")


if __name__ == "__main__":
    main()
