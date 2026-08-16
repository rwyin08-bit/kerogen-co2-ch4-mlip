#!/usr/bin/env python3
"""
将 Ungerer/Collell 干酪根 .xyz（单分子）转换为 LAMMPS data 文件。

type_map 顺序必须与 deepmd_input.json 保持一致：["H","C","O","N","S"]
  → H=1, C=2, O=3, N=4, S=5
（经典力场用 LAMMPS 时，type 编号也按此映射，电荷由力场决定、此处填 0。）

纯标准库实现（无 numpy/ASE），任何有 Python 的机器均可运行。

用法：
  python xyz_to_lammps.py kerogens_xyz/kerogen_II-C.xyz --padding 5.0 --out kerogen_II-C.data
"""

import argparse

# 元素 → (type_id, 原子质量 g/mol)。顺序必须与 MLIP type_map 一致。
TYPE_MAP = {
    "H": (1, 1.008),
    "C": (2, 12.011),
    "O": (3, 15.999),
    "N": (4, 14.007),
    "S": (5, 32.065),
}
NTYPES = len(TYPE_MAP)


def read_xyz(path):
    """读取 .xyz，返回 [(element, x, y, z), ...]。"""
    with open(path) as f:
        lines = f.readlines()
    n = int(lines[0].strip())
    atoms = []
    for line in lines[2:2 + n]:
        parts = line.split()
        el = parts[0]
        x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
        atoms.append((el, x, y, z))
    return atoms


def write_lammps_data(atoms, out, padding):
    xs = [a[1] for a in atoms]
    ys = [a[2] for a in atoms]
    zs = [a[3] for a in atoms]
    xlo, xhi = min(xs) - padding, max(xs) + padding
    ylo, yhi = min(ys) - padding, max(ys) + padding
    zlo, zhi = min(zs) - padding, max(zs) + padding

    with open(out, "w") as f:
        f.write("LAMMPS data file (Ungerer/Collell kerogen, single molecule)\n\n")
        f.write(f"{len(atoms)} atoms\n")
        f.write(f"{NTYPES} atom types\n\n")
        f.write(f"{xlo:.6f} {xhi:.6f} xlo xhi\n")
        f.write(f"{ylo:.6f} {yhi:.6f} ylo yhi\n")
        f.write(f"{zlo:.6f} {zhi:.6f} zlo zhi\n\n")
        f.write("Masses\n\n")
        for el, (tid, mass) in sorted(TYPE_MAP.items(), key=lambda kv: kv[1][0]):
            f.write(f"{tid} {mass:.4f}  # {el}\n")
        f.write("\nAtoms  # full\n\n")
        for i, (el, x, y, z) in enumerate(atoms, start=1):
            tid = TYPE_MAP[el][0]
            f.write(f"{i} 1 {tid} 0.0 {x:.6f} {y:.6f} {z:.6f}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("xyz", help="输入 .xyz 文件")
    ap.add_argument("--padding", type=float, default=5.0, help="包围盒真空层 Å")
    ap.add_argument("--out", default=None, help="输出 .data 路径（默认同名）")
    args = ap.parse_args()

    atoms = read_xyz(args.xyz)
    out = args.out or args.xyz.rsplit(".", 1)[0] + ".data"
    write_lammps_data(atoms, out, args.padding)

    comp = {}
    for el, *_ in atoms:
        comp[el] = comp.get(el, 0) + 1
    comp_str = " ".join(f"{el}{n}" for el, n in sorted(comp.items()))
    print(f"[OK] {args.xyz} → {out}")
    print(f"     {len(atoms)} 原子，组成 {comp_str}")
    print(f"     type_map: H=1 C=2 O=3 N=4 S=5（与 deepmd_input.json 一致）")


if __name__ == "__main__":
    main()
