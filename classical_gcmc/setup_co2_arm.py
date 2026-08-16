#!/usr/bin/env python3
"""
生成「CO2 经典臂」全套 RASPA 输入（带电荷框架 + TraPPE CO2）。

依赖 gasteiger_charges.py 已产出 kerogen_II-C_gasteiger.charges（481 行单体电荷）。
本脚本：
  1. 解析 kerogen_relaxed.data（原子 ID / 分子 ID / 元素类型 / 坐标），
     对每个原子按 (atom_id-1) % 481 取单体 Gasteiger 电荷，复制 8 单体 → 3848 逐原子电荷；
  2. 写出 Frameworks/kerogen_co2/kerogen.cif（含 _atom_site_charge）；
  3. 写出 pseudo_atoms.def（干酪根 H/C/O/N/S + C_co2/O_co2，CO2 带电）；
  4. 写出 force_field_mixing_rules.def（干酪根 Dreiding + TraPPE CO2 C/O LJ）；
  5. 写出 co2.def（TraPPE 3 位点刚性 CO2，C=+0.70/O=-0.35，C-O=1.16 A）。

TraPPE CO2 参数：Potoff & Siepmann, AIChE J. 2001, 47, 1676
  C: eps/kB=27.0 K, sigma=2.80 A, q=+0.70 e
  O: eps/kB=79.0 K, sigma=3.05 A, q=-0.35 e

用法：
  python setup_co2_arm.py
"""

import argparse
import os
import sys

RASPA_DIR = "Frameworks/kerogen_co2"
DATA = "kerogen_relaxed.data"
CHARGES = "kerogen_II-C_gasteiger.charges"

# 元素类型映射（与 build_kerogen_box.py / lammps_to_raspa_cif.py 一致）
TYPE_TO_ELEM = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}
ELEM_TO_LABEL = {"H": "H_ker", "C": "C_ker", "O": "O_ker", "N": "N_ker", "S": "S_ker"}
MASS = {"H": 1.008, "C": 12.011, "O": 15.999, "N": 14.007, "S": 32.065}


def parse_relaxed_data(path):
    """解析 kerogen_relaxed.data，返回 [(atom_id, elem, x, y, z)...]（文件顺序）+ box。"""
    atoms = []
    box = None
    masses = {}
    section = None
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            low = s.lower()
            if low.startswith("masses"):
                section = "masses"; continue
            if low.startswith("atoms"):
                section = "atoms"; continue
            if low.startswith(("bonds", "angles", "velocities", "dihedrals",
                               "impropers", "pair coeffs", "bond coeffs", "angle coeffs")):
                section = None; continue
            if section == "masses":
                p = s.split()
                masses[int(p[0])] = float(p[1])
            elif section == "atoms":
                p = s.split()
                if len(p) < 6:
                    continue
                # molecular/full 风格：id mol type [q] x y z [ix iy iz]
                aid = int(p[0])
                tid = int(p[2])
                # 找到 x y z：molecular 从 p[3] 起，full 从 p[4] 起（跳过电荷）
                xyz = p[3:6]
                try:
                    x, y, z = (float(xyz[0]), float(xyz[1]), float(xyz[2]))
                except ValueError:
                    x, y, z = (float(p[4]), float(p[5]), float(p[6]))
                atoms.append((aid, TYPE_TO_ELEM[tid], x, y, z))
            elif "xlo xhi" in s:
                box = [float(p) for p in s.split()[:2]]
            elif "ylo yhi" in s:
                box = (box or []) + [float(p) for p in s.split()[:2]]
            elif "zlo zhi" in s:
                box = (box or []) + [float(p) for p in s.split()[:2]]
    return atoms, box


def main():
    sys.stdout.reconfigure(encoding="utf-8")

    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=DATA, help="框架 data（默认 kerogen_relaxed.data，1.2 用 *_1.2_relaxed.data）")
    ap.add_argument("--charges", default=CHARGES)
    ap.add_argument("--raspa-dir", default=RASPA_DIR)
    args = ap.parse_args()

    # 读单体电荷
    q = []
    with open(args.charges, encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) >= 3:
                q.append(float(p[2]))
    n_mono = len(q)
    assert n_mono == 481, f"单体电荷应为 481 行，实际 {n_mono}"

    # 读框架原子
    atoms, box = parse_relaxed_data(args.data)
    print(f"框架原子 {len(atoms)}（单体 {n_mono}，8 单体应 = {8 * n_mono}）")
    xlo, xhi, ylo, yhi, zlo, zhi = box
    a, b, c = xhi - xlo, yhi - ylo, zhi - zlo
    print(f"盒 {a:.4f} x {b:.4f} x {c:.4f} A")

    os.makedirs(args.raspa_dir, exist_ok=True)

    # 1) 带电 CIF
    cif = os.path.join(args.raspa_dir, "kerogen.cif")
    with open(cif, "w") as f:
        f.write("data_kerogen\n")
        f.write("_audit_creation_method   setup_co2_arm.py (Gasteiger charges)\n")
        f.write(f"_cell_length_a   {a:.6f}\n")
        f.write(f"_cell_length_b   {b:.6f}\n")
        f.write(f"_cell_length_c   {c:.6f}\n")
        f.write("_cell_angle_alpha   90.0\n_cell_angle_beta   90.0\n_cell_angle_gamma   90.0\n")
        f.write("_symmetry_cell_setting   triclinic\n_symmetry_space_group_name_H-M   'P 1'\n")
        f.write("loop_\n_atom_site_label\n_atom_site_type_symbol\n")
        f.write("_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_charge\n")
        for (aid, el, x, y, z) in atoms:
            label = ELEM_TO_LABEL[el]
            qq = q[(aid - 1) % n_mono]
            fx = (x - xlo) / a
            fy = (y - ylo) / b
            fz = (z - zlo) / c
            f.write(f"{label}  {el}  {fx:.8f}  {fy:.8f}  {fz:.8f}  {qq:.6f}\n")
    print(f"[OK] {cif}（含逐原子 Gasteiger 电荷）")

    # 2) pseudo_atoms.def（干酪根 + CO2）
    pse = os.path.join(args.raspa_dir, "pseudo_atoms.def")
    with open(pse, "w") as f:
        f.write("#number of pseudo atoms\n7\n")
        f.write("#type      print   as    chem  oxidation   mass        charge   polarization B-factor radii  connectivity anisotropic anisotropic-type   tinker-type\n")
        f.write("H_ker      yes     H     H     0           1.008       0.0      0.0          1.0      1.0    0            0           relative           0\n")
        f.write("C_ker      yes     C     C     0           12.011      0.0      0.0          1.0      1.0    0            0           relative           0\n")
        f.write("O_ker      yes     O     O     0           15.999      0.0      0.0          1.0      1.0    0            0           relative           0\n")
        f.write("N_ker      yes     N     N     0           14.007      0.0      0.0          1.0      1.0    0            0           relative           0\n")
        f.write("S_ker      yes     S     S     0           32.065      0.0      0.0          1.0      1.0    0            0           relative           0\n")
        f.write("C_co2      yes     C     C     0           12.011      0.70       0.0          1.0      1.0    0            0           relative           0\n")
        f.write("O_co2      yes     O     O     0           15.999      -0.35      0.0          1.0      1.0    0            0           relative           0\n")
    print(f"[OK] {pse}")

    # 3) force_field_mixing_rules.def
    ffm = os.path.join(args.raspa_dir, "force_field_mixing_rules.def")
    with open(ffm, "w") as f:
        f.write("# general rule for shifted vs truncated\nshifted\n")
        f.write("# general rule tailcorrections\nno\n")
        f.write("# number of defined interactions\n7\n")
        f.write("# type interaction, parameters.    IMPORTANT: define shortest matches first\n")
        f.write("H_ker          lennard-jones    7.65      2.846        // Dreiding H_\n")
        f.write("C_ker          lennard-jones    47.86     3.473        // Dreiding C_3\n")
        f.write("O_ker          lennard-jones    48.16     3.033        // Dreiding O_3\n")
        f.write("N_ker          lennard-jones    38.95     3.261        // Dreiding N_2\n")
        f.write("S_ker          lennard-jones    173.1     3.590        // Dreiding S_3\n")
        f.write("C_co2          lennard-jones    27.0      2.80         // TraPPE CO2 C (Potoff & Siepmann 2001)\n")
        f.write("O_co2          lennard-jones    79.0      3.05         // TraPPE CO2 O (Potoff & Siepmann 2001)\n")
        f.write("# general mixing rule for Lennard-Jones\nLorentz-Berthelot\n")
    print(f"[OK] {ffm}")

    # 4) co2.def（TraPPE 3 位点刚性 CO2，C=+0.70/O=-0.35，C-O=1.16 A）
    cod = os.path.join(args.raspa_dir, "co2.def")
    with open(cod, "w") as f:
        f.write("# critical constants: Temperature [T], Pressure [Pa], and Acentric factor [-]\n")
        f.write("304.1282\n7377300.0\n0.22394\n")
        f.write("#Number Of Atoms\n 3\n")
        f.write("# Number of groups\n1\n")
        f.write("# CO2-group\nrigid\n")
        f.write("# number of atoms\n3\n")
        f.write("# atomic positions\n")
        f.write("0 O_co2     0.0           0.0           1.16\n")
        f.write("1 C_co2     0.0           0.0           0.0\n")
        f.write("2 O_co2     0.0           0.0          -1.16\n")
        f.write("# Chiral centers Bond  BondDipoles Bend  UrayBradley InvBend  Torsion Imp. Torsion Bond/Bond Stretch/Bend Bend/Bend Stretch/Torsion Bend/Torsion IntraVDW IntraCoulomb\n")
        f.write("               0    2            0    0            0       0        0            0         0            0         0               0            0        0            0\n")
        f.write("# Bond stretch: atom n1-n2, type, parameters\n")
        f.write("0 1 RIGID_BOND\n")
        f.write("1 2 RIGID_BOND\n")
        f.write("# Number of config moves\n0\n")
    print(f"[OK] {cod}")

    # 核对框架净电荷
    tot = sum(q[(aid - 1) % n_mono] for (aid, *_ ) in atoms)
    print("-" * 60)
    print(f"框架净电荷 = {tot:+.4f}（Gasteiger 中性单体复制，应为 0）")


if __name__ == "__main__":
    main()
