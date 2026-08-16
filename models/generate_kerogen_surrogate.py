#!/usr/bin/env python3
"""
生成"干酪根替代模型"（石墨烯狭缝 + O/N/S 官能团），仅用于方法验证。

⚠️ 明确说明：这不是真实干酪根结构，而是用于**阶段 0 跑通方法链**的碳质孔隙替代物。
   正式结果必须替换为真实 Ungerer II-C 结构（见《获取干酪根结构指南.md》）。

输出：XYZ 文件（含元素，无电荷）。可再用 ASE 转 LAMMPS data。

仅依赖 numpy，本机可跑：
  python generate_kerogen_surrogate.py --gap 20 --nx 8 --ny 6 --out kerogen_surrogate.xyz
"""

import argparse
import numpy as np

A_LATT = 2.46                       # 石墨烯晶格常数 a (Å)
A_CC = A_LATT / np.sqrt(3.0)        # C–C 键长 ≈ 1.42 Å
LAYER_D = 3.35                      # 石墨烯层间距 (Å)


def build_graphene(nx, ny):
    """在 xy 平面生成 nx×ny 个矩形晶胞（每胞 4 原子）的石墨烯片。

    矩形胞：x 边长 = a，y 边长 = √3·a。返回 (positions, Lx, Ly)。
    """
    ax = A_LATT
    by = np.sqrt(3.0) * A_LATT
    basis = np.array([
        [0.0, 0.0],                 # A 子格
        [A_LATT / 2.0, by / 6.0],   # B 子格
        [A_LATT / 2.0, by / 2.0],   # A 子格
        [0.0, 2.0 * by / 3.0],      # B 子格
    ])
    atoms = []
    for i in range(nx):
        for j in range(ny):
            atoms.append(basis + np.array([i * ax, j * by]))
    return np.vstack(atoms), nx * ax, ny * by


def add_functional_groups(surface_C, rng, z_dir, n_O=0.06, n_N=0.03, n_S=0.02):
    """在表面 C 上加含氧官能团（O）、吡啶型 N、噻吩型 S。
    z_dir=+1 朝 +z（底壁朝孔隙），-1 朝 -z（顶壁朝孔隙）。
    返回 (元素列表, 附加原子位置, 附加元素列表)。"""
    elements = ["C"] * len(surface_C)
    extra_pos, extra_el = [], []
    n = len(surface_C)
    for idx in rng.choice(n, size=max(1, int(n * n_N)), replace=False):
        elements[idx] = "N"
    for idx in rng.choice(n, size=max(1, int(n * n_S)), replace=False):
        if elements[idx] == "C":
            elements[idx] = "S"
    for idx in rng.choice(n, size=max(1, int(n * n_O)), replace=False):
        if elements[idx] == "C":
            extra_pos.append(surface_C[idx] + np.array([0.0, 0.0, 1.4 * z_dir]))
            extra_el.append("O")
    return elements, np.array(extra_pos), extra_el


def build_slit(nx, ny, gap, n_func):
    """两块石墨烯壁 + 中间狭缝 + 表面官能团。返回 (positions, elements, cell)。"""
    rng = np.random.RandomState(42)   # 固定种子，可复现
    pos, Lx, Ly = build_graphene(nx, ny)
    z_bot = 0.0
    z_top = gap + LAYER_D

    bot = np.column_stack([pos, np.full(len(pos), z_bot)])
    top = np.column_stack([pos, np.full(len(pos), z_top)])

    el_bot, ex_bot, exel_bot = add_functional_groups(
        bot, rng, +1.0, n_O=n_func, n_N=n_func / 2, n_S=n_func / 3)
    el_top, ex_top, exel_top = add_functional_groups(
        top, rng, -1.0, n_O=n_func, n_N=n_func / 2, n_S=n_func / 3)

    positions = np.vstack([bot, top, ex_bot, ex_top])
    elements = el_bot + el_top + exel_bot + exel_top

    cell_z = z_top + LAYER_D + 20.0   # 顶部再加真空层
    return positions, elements, np.array([Lx, Ly, cell_z])


def write_xyz(path, positions, elements, cell):
    with open(path, "w") as f:
        f.write(f"{len(positions)}\n")
        f.write(f'Lattice="{cell[0]} 0 0 0 {cell[1]} 0 0 0 {cell[2]}" kerogen-surrogate\n')
        for el, p in zip(elements, positions):
            f.write(f"{el:2s} {p[0]:10.4f} {p[1]:10.4f} {p[2]:10.4f}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=8, help="x 方向晶胞数")
    ap.add_argument("--ny", type=int, default=6, help="y 方向晶胞数")
    ap.add_argument("--gap", type=float, default=20.0, help="狭缝孔径 Å")
    ap.add_argument("--func", type=float, default=0.06, help="官能团覆盖比例")
    ap.add_argument("--out", default="kerogen_surrogate.xyz")
    args = ap.parse_args()

    pos, el, cell = build_slit(args.nx, args.ny, args.gap, args.func)
    write_xyz(args.out, pos, el, cell)
    n_el = {e: el.count(e) for e in sorted(set(el))}
    print(f"[OK] 写出 {args.out}：{len(el)} 原子，cell {cell.round(2)} Angstrom")
    print(f"     元素组成 {n_el}（C 为主体 + O/N/S 官能团）")
    print(f"     [注意] 这是方法验证用替代模型，正式结果请用真实 Ungerer II-C 结构替换。")


if __name__ == "__main__":
    main()
