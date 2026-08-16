#!/usr/bin/env python3
"""
把 LAMMPS 平衡后的干酪根框架（kerogen_relaxed.data）转为 RASPA .cif 框架文件。

只取原子坐标 + 盒长（RASPA 视框架为刚性，不需要键/角）。元素由 Masses 段反推，
伪原子标签 {H,C,O,N,S}_ker 与 pseudo_atoms.def 一一对应。

用法：
  python lammps_to_raspa_cif.py kerogen_relaxed.data --out Frameworks/kerogen/kerogen.cif
仅依赖标准库。
"""

import argparse

# 元素 → (伪原子标签, 原子质量)
ELEM_BY_MASS = {
    "H": ("H_ker", 1.008),
    "C": ("C_ker", 12.011),
    "O": ("O_ker", 15.999),
    "N": ("N_ker", 14.007),
    "S": ("S_ker", 32.065),
}


def parse_data(path):
    """解析 LAMMPS data，返回 (atom_rows, box)。atom_rows: [(type, x, y, z)...]。"""
    atoms = []
    box = None
    masses = {}          # type -> mass
    section = None
    ntypes = 0
    atom_style = "molecular"

    with open(path) as f:
        lines = f.readlines()

    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        # 段落头
        if s.lower().startswith("masses"):
            section = "masses"
            continue
        if s.lower().startswith("atoms"):
            section = "atoms"
            atom_style = "full" if "full" in s.lower() else "molecular"
            continue
        if s.lower().startswith(("bonds", "angles", "velocities", "dihedrals",
                                 "impropers", "pair coeffs", "bond coeffs", "angle coeffs")):
            section = None
            continue

        if section == "masses":
            p = s.split()
            masses[int(p[0])] = float(p[1])
        elif section == "atoms":
            p = s.split()
            if len(p) < 5:
                continue
            # molecular: id mol type x y z ; full: id mol type q x y z
            if atom_style == "full":
                tid, x, y, z = int(p[2]), float(p[4]), float(p[5]), float(p[6])
            else:
                tid, x, y, z = int(p[2]), float(p[3]), float(p[4]), float(p[5])
            atoms.append((tid, x, y, z))
        elif "xlo xhi" in s:
            box = [float(p) for p in s.split()[:2]]
        elif "ylo yhi" in s:
            box = box or []
            box += [float(p) for p in s.split()[:2]]
        elif "zlo zhi" in s:
            box = box or []
            box += [float(p) for p in s.split()[:2]]

    # 由质量反推元素（就近匹配）
    def mass_to_elem(m):
        best, bd = "C", 1e9
        for el, (_, mm) in ELEM_BY_MASS.items():
            if abs(mm - m) < bd:
                bd, best = abs(mm - m), el
        return best

    type_to_elem = {t: mass_to_elem(m) for t, m in masses.items()}
    if not type_to_elem:   # 兜底：固定 type_map H=1 C=2 O=3 N=4 S=5
        type_to_elem = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}

    return [(type_to_elem[t], x, y, z) for (t, x, y, z) in atoms], box


def write_cif(path, atom_rows, box):
    xlo, xhi, ylo, yhi, zlo, zhi = box
    a, b, c = xhi - xlo, yhi - ylo, zhi - zlo
    with open(path, "w") as f:
        f.write("data_kerogen\n")
        f.write("_audit_creation_method   lammps_to_raspa_cif.py\n")
        f.write(f"_cell_length_a   {a:.6f}\n")
        f.write(f"_cell_length_b   {b:.6f}\n")
        f.write(f"_cell_length_c   {c:.6f}\n")
        f.write("_cell_angle_alpha   90.0\n_cell_angle_beta   90.0\n_cell_angle_gamma   90.0\n")
        f.write("_symmetry_cell_setting   triclinic\n_symmetry_space_group_name_H-M   'P 1'\n")
        f.write("loop_\n_atom_site_label\n_atom_site_type_symbol\n")
        f.write("_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n")
        for el, x, y, z in atom_rows:
            label = ELEM_BY_MASS[el][0]
            fx = (x - xlo) / a
            fy = (y - ylo) / b
            fz = (z - zlo) / c
            f.write(f"{label}  {el}  {fx:.8f}  {fy:.8f}  {fz:.8f}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data", help="LAMMPS data（kerogen_relaxed.data）")
    ap.add_argument("--out", default="kerogen.cif")
    args = ap.parse_args()

    atom_rows, box = parse_data(args.data)
    write_cif(args.out, atom_rows, box)
    comp = {}
    for el, *_ in atom_rows:
        comp[el] = comp.get(el, 0) + 1
    print(f"[OK] {args.data} → {args.out}")
    print(f"     {len(atom_rows)} 原子，组成 {comp}，盒 {box[1]-box[0]:.2f} x {box[3]-box[2]:.2f} x {box[5]-box[4]:.2f} Angstrom")


if __name__ == "__main__":
    main()
