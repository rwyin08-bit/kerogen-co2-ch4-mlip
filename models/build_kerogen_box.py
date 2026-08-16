#!/usr/bin/env python3
"""
构建干酪根无定形盒子（阶段 0 经典 GCMC 基线的 Step 0/1）。

从 Ungerer/Collell 的 .sci 文件解析**原子 + 共价键连**（.xyz 只有坐标、没有键），
复制 N 个单体（随机旋转 + 网格摆放）成一个低密度周期盒，输出**自包含 LAMMPS data**：
  - 原子类型按元素（H=1 C=2 O=3 N=4 S=5，与 deepmd_input.json 一致）
  - 键/角从 .sci 键连推导，键类型按 (元素对, 键级)，角类型按 (中心元素, 邻元素对)
  - 平衡键长 r0 / 平衡键角 theta0 直接从 MOPAC 优化几何自洽求平均（无需查表）
  - 力常数用 Dreiding 默认值（见文件内常量，可核对 Mayo 1990）

⚠️ 输出是"低密度初始构型"，需在 LAMMPS 里 NPT 压缩到 ~1.2 g/cm³ 再 NVT 弛豫
   （见 classical_gcmc/equilibrate.lmp）。干酪根单体 as-built 是松散折叠结构，
   直接复制到目标密度会严重重叠，故必须"低密度摆放 → 压缩"。

用法：
  python build_kerogen_box.py kerogen_II-C.sci --n 8 --out kerogen_box.data
仅依赖 numpy。
"""

import argparse
import math
import numpy as np

ELEMENT = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S"}
TYPE = {"H": 1, "C": 2, "O": 3, "N": 4, "S": 5}
MASS = {"H": 1.008, "C": 12.011, "O": 15.999, "N": 14.007, "S": 32.065}
# Dreiding LJ 12-6 参数（units real）：epsilon(kcal/mol)、sigma(Angstrom)
EPS = {"H": 0.0152, "C": 0.0951, "O": 0.0957, "N": 0.0774, "S": 0.3440}
SIG = {"H": 2.846, "C": 3.473, "O": 3.033, "N": 3.261, "S": 3.590}
# Dreiding 键/角力常数（LAMMPS harmonic 约定：E=K(r-r0)^2 / E=K(theta-theta0)^2）
BOND_K = {0: 350.0, 1: 700.0, 2: 1050.0}   # 键级 0/1/2 → 单/双(芳香)/三键
ANGLE_K = 50.0                              # kcal/mol/rad^2
AVOGADRO = 6.02214076e23


def extract_block(lines, colname):
    """返回 @Columns <colname> 后第一个 @data..@end 之间的行。"""
    n, i = len(lines), 0
    while i < n and lines[i].strip() != f"@Columns {colname}":
        i += 1
    while i < n and lines[i].strip() != "@end":
        i += 1
    i += 1
    while i < n and lines[i].strip() != "@data":
        i += 1
    i += 1
    start = i
    while i < n and lines[i].strip() != "@end":
        i += 1
    return lines[start:i]


def parse_sci(path):
    """解析 .sci，返回 (elements[], coords[N,3], bonds[(i,j,order)...])。"""
    with open(path) as f:
        lines = f.readlines()
    elements, coords = [], []
    for line in extract_block(lines, "Atom"):
        p = line.split()
        if len(p) < 5:
            continue
        z = int(p[0])
        x = float(p[1].lstrip("{"))
        y = float(p[2])
        zz = float(p[3].rstrip("}"))
        elements.append(ELEMENT[z])
        coords.append([x, y, zz])
    bonds = []
    for line in extract_block(lines, "Bond"):
        p = line.split()
        if len(p) < 4:
            continue
        bonds.append((int(p[0]), int(p[1]), int(p[3])))   # atom1 atom2 order
    return elements, np.array(coords), bonds


def random_rotation(rng):
    """均匀 SO(3) 旋转矩阵（随机四元数法）。"""
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def bond_angle_type_key(el):
    """键类型 key：元素对（排序）+ 键级。"""
    a, b, order = el
    return (tuple(sorted((a, b))), order)


def angle_type_key(els):
    """角类型 key：中心元素 + 两端元素（排序）。"""
    i, j, k = els
    return (j, tuple(sorted((i, k))))


def derive_bond_angle_types(elements, bonds):
    """从 .sci 键连推导键类型与角类型，返回 (bond_types, angle_triples)。
    bond_types: {key: 类型编号}；angle_triples: [(i,j,k)...]。"""
    n = len(elements)
    neighbors = [[] for _ in range(n)]
    for i, j, _ in bonds:
        neighbors[i].append(j)
        neighbors[j].append(i)

    btype = {}
    for i, j, order in bonds:
        key = bond_angle_type_key((elements[i], elements[j], order))
        btype.setdefault(key, len(btype) + 1)

    triples = []
    for j in range(n):
        nbr = neighbors[j]
        for a in range(len(nbr)):
            for b in range(a + 1, len(nbr)):
                triples.append((nbr[a], j, nbr[b]))
    return btype, triples


def write_lammps_data(out, atoms, bonds, angles, box, bond_r0, bond_k, angle_theta0):
    """自包含 LAMMPS data（molecular 风格，含 pair/bond/angle coeffs）。"""
    natoms = len(atoms)
    nbonds = len(bonds)
    nangles = len(angles)
    ntypes = len(TYPE)
    nbt = len(bond_r0)
    nat = len(angle_theta0)
    L = box

    with open(out, "w") as f:
        f.write("LAMMPS data: kerogen box (Ungerer II-C, pre-equilibration)\n\n")
        f.write(f"{natoms} atoms\n{nbonds} bonds\n{nangles} angles\n\n")
        f.write(f"{ntypes} atom types\n{nbt} bond types\n{nat} angle types\n\n")
        f.write(f"0.0 {L:.6f} xlo xhi\n0.0 {L:.6f} ylo yhi\n0.0 {L:.6f} zlo zhi\n\n")
        f.write("Masses\n\n")
        for el in ["H", "C", "O", "N", "S"]:
            f.write(f"{TYPE[el]} {MASS[el]:.4f}  # {el}\n")
        f.write("\nPair Coeffs  # lj/cut\n\n")
        for el in ["H", "C", "O", "N", "S"]:
            f.write(f"{TYPE[el]} {EPS[el]:.6f} {SIG[el]:.4f}\n")
        f.write("\nBond Coeffs  # harmonic\n\n")
        for tid in sorted(bond_r0):
            f.write(f"{tid} {bond_k[tid]:.2f} {bond_r0[tid]:.4f}\n")
        f.write("\nAngle Coeffs  # harmonic\n\n")
        for tid in sorted(angle_theta0):
            f.write(f"{tid} {ANGLE_K:.2f} {angle_theta0[tid]:.4f}\n")
        f.write("\nAtoms  # molecular\n\n")
        for aid, (mol, el, x, y, z) in enumerate(atoms, start=1):
            f.write(f"{aid} {mol} {TYPE[el]} {x:.6f} {y:.6f} {z:.6f}\n")
        f.write("\nBonds\n\n")
        for bid, (i, j, bt) in enumerate(bonds, start=1):
            f.write(f"{bid} {bt} {i} {j}\n")
        f.write("\nAngles\n\n")
        for aid, (i, j, k, at) in enumerate(angles, start=1):
            f.write(f"{aid} {at} {i} {j} {k}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sci", help="干酪根 .sci 文件（含键连）")
    ap.add_argument("--n", type=int, default=8, help="单体数量")
    ap.add_argument("--spacing", type=float, default=None,
                    help="网格间距 Å（默认=2*最大半径+10，避免重叠）")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="kerogen_box.data")
    args = ap.parse_args()

    rng = np.random.RandomState(args.seed)
    elements, coords, bonds = parse_sci(args.sci)
    n_mono = len(elements)
    mass_mono = sum(MASS[e] for e in elements)

    # 单体几何中心 + 最大半径（旋转不改变半径）
    centroid = coords.mean(axis=0)
    max_r = np.linalg.norm(coords - centroid, axis=1).max()
    spacing = args.spacing or (2 * max_r + 10.0)
    g = math.ceil(args.n ** (1.0 / 3.0))
    L = g * spacing

    btype, triples = derive_bond_angle_types(elements, bonds)

    # 平衡键长 r0：对每个键类型取 as-built 平均键长（自洽）
    blen = {}
    for i, j, order in bonds:
        key = bond_angle_type_key((elements[i], elements[j], order))
        bt = btype[key]
        d = np.linalg.norm(coords[i] - coords[j])
        blen.setdefault(bt, []).append(d)
    bond_r0 = {bt: float(np.mean(v)) for bt, v in blen.items()}
    # 键类型 key = (元素对, 键级)，键级即 key[1]，直接映射到力常数
    bond_k = {bt: BOND_K[key[1]] for key, bt in btype.items()}

    # 平衡键角 theta0：对角类型取 as-built 平均角（自洽）
    a_vals = {}
    for i, j, k in triples:
        v1 = coords[i] - coords[j]
        v2 = coords[k] - coords[j]
        c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
        ang = math.degrees(math.acos(max(-1.0, min(1.0, c))))
        key = angle_type_key((elements[i], elements[j], elements[k]))
        a_vals.setdefault(key, []).append(ang)
    angle_keys = {key: tid for tid, key in enumerate(sorted(a_vals), start=1)}
    angle_theta0 = {angle_keys[key]: float(np.mean(v)) for key, v in a_vals.items()}

    # 组装 N 个单体：随机旋转 + 网格平移 + 周期回卷
    atoms = []        # (mol_id, element, x, y, z)
    bond_rows = []    # (i, j, bond_type)
    angle_rows = []   # (i, j, k, angle_type)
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
                for a in range(n_mono):
                    atoms.append((placed + 1, elements[a], pos[a, 0], pos[a, 1], pos[a, 2]))
                for (i, j, order) in bonds:
                    bt = btype[bond_angle_type_key((elements[i], elements[j], order))]
                    bond_rows.append((offset + i + 1, offset + j + 1, bt))
                for (i, j, k) in triples:
                    at = angle_keys[angle_type_key((elements[i], elements[j], elements[k]))]
                    angle_rows.append((offset + i + 1, offset + j + 1, offset + k + 1, at))
                placed += 1

    write_lammps_data(args.out, atoms, bond_rows, angle_rows, L, bond_r0, bond_k, angle_theta0)

    tot_mass_g = placed * mass_mono / AVOGADRO
    rho_init = tot_mass_g / (L ** 3 * 1e-24)
    print(f"[OK] 单体 {n_mono} 原子 / {len(bonds)} 键 / {len(triples)} 角，分子量 {mass_mono:.1f} g/mol")
    print(f"     复制 {placed} 个单体，盒边长 {L:.1f} Angstrom，{len(atoms)} 原子")
    print(f"     键类型 {len(bond_r0)} 种、角类型 {len(angle_theta0)} 种")
    print(f"     初始低密度 {rho_init:.3f} g/cm3（NPT 压缩目标 ~1.2）")
    print(f"[OK] 写出 {args.out}")


if __name__ == "__main__":
    main()
