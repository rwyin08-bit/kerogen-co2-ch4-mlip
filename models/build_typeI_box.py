#!/usr/bin/env python3
"""
审稿加固（#53）：构建 Type I 对照模型（Ungerer I-A）的 8 单体无定形盒，供经典 GCMC。

II-C 有 MedeA .sci（含精确键连），但 I-A 只有 .xyz（无键）。本脚本用**距离键连推断**
（共价半径×1.30，cap 2.0 A）重建键，并在 II-C 上已对照验证：该推断把 II-C 的 541 条
精确键**逐条复现**（0 假阳、0 漏检）。键级按键长推断（芳香 C=C/C=N/C=O <阈值 → 双键），
平衡键长/键角仍按 build_kerogen_box.py 的自洽平均方案，力常数用 Dreiding 默认值。

其余流程与 build_kerogen_box.py 完全一致：随机旋转 + 网格摆放 → 低密度初始 → LAMMPS
NPT 压缩到 1.2 g/cm³ → NVT 弛豫 → RASPA GCMC。密度取 1.2 g/cm³（与 II-C 相同）以
**隔离干酪根类型效应**，不混入成熟度/密度差异。

用法：
  python build_typeI_box.py kerogens_xyz/kerogen_I-A.xyz --n 8 --out kerogen_IA_box.data
"""

import argparse
import math

import numpy as np
from ase.io import read

from build_kerogen_box import (
    random_rotation, bond_angle_type_key, angle_type_key,
    derive_bond_angle_types, write_lammps_data, MASS, AVOGADRO,
)

COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}


def infer_bond_order(a, b, d):
    """按键长推断键级：0=单键，1=双/芳香。仅用于 Dreiding 力常数（350/700）。"""
    ab = {a, b}
    if ab == {"C", "C"} and d < 1.45:
        return 1
    if ab == {"C", "O"} and d < 1.30:
        return 1
    if ab == {"C", "N"} and d < 1.35:
        return 1
    if ab == {"N", "O"} and d < 1.30:
        return 1
    return 0


def infer_bonds(elems, coords):
    """距离键连推断：返回 [(i, j, order)...]（0-based）。"""
    n = len(elems)
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[i] - coords[j]))
            cut = min((COV[elems[i]] + COV[elems[j]]) * 1.30, 2.0)
            if d < cut:
                bonds.append((i, j, infer_bond_order(elems[i], elems[j], d)))
    return bonds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("xyz", help="Ungerer .xyz 单分子（无键）")
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--spacing", type=float, default=None)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="kerogen_IA_box.data")
    args = ap.parse_args()

    rng = np.random.RandomState(args.seed)
    a = read(args.xyz)
    elems = a.get_chemical_symbols()
    coords = a.positions.copy()
    bonds = infer_bonds(elems, coords)
    n_mono = len(elems)
    mass_mono = sum(MASS[e] for e in elems)
    print(f"[xyz] {args.xyz}: {n_mono} 原子, 推断 {len(bonds)} 键")

    centroid = coords.mean(axis=0)
    max_r = np.linalg.norm(coords - centroid, axis=1).max()
    spacing = args.spacing or (2 * max_r + 10.0)
    g = math.ceil(args.n ** (1.0 / 3.0))
    L = g * spacing

    btype, triples = derive_bond_angle_types(elems, bonds)

    blen = {}
    for i, j, order in bonds:
        key = bond_angle_type_key((elems[i], elems[j], order))
        bt = btype[key]
        d = np.linalg.norm(coords[i] - coords[j])
        blen.setdefault(bt, []).append(d)
    bond_r0 = {bt: float(np.mean(v)) for bt, v in blen.items()}
    bond_k = {bt: {0: 350.0, 1: 700.0, 2: 1050.0}[key[1]]
              for key, bt in btype.items()}

    a_vals = {}
    for i, j, k in triples:
        v1 = coords[i] - coords[j]
        v2 = coords[k] - coords[j]
        c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        ang = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        key = angle_type_key((elems[i], elems[j], elems[k]))
        a_vals.setdefault(key, []).append(ang)
    angle_keys = {key: tid for tid, key in enumerate(sorted(a_vals), start=1)}
    angle_theta0 = {angle_keys[key]: float(np.mean(v)) for key, v in a_vals.items()}

    atoms, bond_rows, angle_rows = [], [], []
    placed = 0
    for ix in range(g):
        for iy in range(g):
            for iz in range(g):
                if placed >= args.n:
                    break
                R = random_rotation(rng)
                rot = (coords - centroid) @ R.T
                center = np.array([ix, iy, iz]) * spacing + spacing / 2.0
                pos = (rot + center) % L
                offset = placed * n_mono
                for aa in range(n_mono):
                    atoms.append((placed + 1, elems[aa], pos[aa, 0], pos[aa, 1], pos[aa, 2]))
                for (i, j, order) in bonds:
                    bt = btype[bond_angle_type_key((elems[i], elems[j], order))]
                    bond_rows.append((offset + i + 1, offset + j + 1, bt))
                for (i, j, k) in triples:
                    at = angle_keys[angle_type_key((elems[i], elems[j], elems[k]))]
                    angle_rows.append((offset + i + 1, offset + j + 1, offset + k + 1, at))
                placed += 1

    write_lammps_data(args.out, atoms, bond_rows, angle_rows, L, bond_r0, bond_k, angle_theta0)

    tot_mass_g = placed * mass_mono / AVOGADRO
    rho_init = tot_mass_g / (L ** 3 * 1e-24)
    print(f"[OK] 单体 {n_mono} 原子 / {len(bonds)} 键 / {len(triples)} 角，分子量 {mass_mono:.1f} g/mol")
    print(f"     复制 {placed} 个单体，盒边长 {L:.1f} A，{len(atoms)} 原子")
    print(f"     键类型 {len(bond_r0)} 种、角类型 {len(angle_theta0)} 种")
    print(f"     初始低密度 {rho_init:.3f} g/cm3（NPT 压缩目标 ~1.2）")
    print(f"[OK] 写出 {args.out}")


if __name__ == "__main__":
    main()
