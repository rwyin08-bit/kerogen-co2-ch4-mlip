#!/usr/bin/env python3
"""
把 LAMMPS 平衡框架（kerogen_relaxed.data）仿射缩放到目标质量密度（默认 1.2 g/cm3），
输出新的 data 文件（盒移到 [0,L]、坐标按比例缩放、键/角/质量/系数原样保留）。

背景：原框架在 Dreiding LJ + 1 atm NPT 下自发弛豫到 1.035 g/cm3（偏松），导致 GCMC
对 CH4 高估 ~251%、CO2 高估。II 型干酪根成熟态密度应 ~1.2 g/cm3。缩放后再做恒容 NVT
弛豫（固定盒 = 1.2 g/cm3）即可得到物理合理的框架。

用法：
  python scale_to_density.py kerogen_relaxed.data --density 1.2 --out kerogen_relaxed_1.2.data
  （当前盒 35.4476 A / 1.035 g/cm3 → 目标 33.73 A / 1.2 g/cm3，缩放因子 (1.035/1.2)^(1/3)）
"""

import argparse

NA = 6.02214076e23
MONOMER_MASS_G_MOL = 3469.6
NMONOMERS = 8


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data", help="输入 LAMMPS data（kerogen_relaxed.data）")
    ap.add_argument("--density", type=float, default=1.2, help="目标密度 g/cm3")
    ap.add_argument("--out", default="kerogen_relaxed_1.2.data")
    ap.add_argument("--mass", type=float, default=MONOMER_MASS_G_MOL,
                    help="单分子质量 g/mol（默认 II-C 3469.6；I-A 3805.1）")
    ap.add_argument("--n", type=int, default=NMONOMERS, help="单体数（默认 8）")
    args = ap.parse_args()

    with open(args.data) as f:
        lines = f.readlines()

    # 解析当前盒长（取 xlo xhi）
    xlo = xhi = None
    for ln in lines:
        if "xlo xhi" in ln:
            p = ln.split()
            xlo, xhi = float(p[0]), float(p[1])
            break
    L_old = xhi - xlo
    mass_total_g = args.n * args.mass
    # 密度 g/cm3 = m_g / (NA * V_cm3)
    V_old_cm3 = (L_old * 1e-8) ** 3
    rho_old = mass_total_g / (NA * V_old_cm3)

    scale = (rho_old / args.density) ** (1.0 / 3.0)
    L_new = L_old * scale
    V_new_cm3 = (L_new * 1e-8) ** 3
    rho_new = mass_total_g / (NA * V_new_cm3)

    print(f"旧盒 {L_old:.4f} A，密度 {rho_old:.4f} g/cm3")
    print(f"缩放因子 {scale:.6f} → 新盒 {L_new:.4f} A，密度 {rho_new:.4f} g/cm3")

    out = []
    in_atoms = False
    for ln in lines:
        s = ln.rstrip("\n")
        # 盒长三行：替换为 [0, L_new]
        if "xlo xhi" in s:
            out.append(f"0.0 {L_new:.12f} xlo xhi")
            continue
        if "ylo yhi" in s:
            out.append(f"0.0 {L_new:.12f} ylo yhi")
            continue
        if "zlo zhi" in s:
            out.append(f"0.0 {L_new:.12f} zlo zhi")
            continue
        # Atoms 段：id mol type x y z [ix iy iz] —— 缩放 x/y/z（列 3,4,5），其余不变
        if s.startswith("Atoms"):
            in_atoms = True
            out.append(s)
            continue
        if in_atoms and (s.startswith(("Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"))):
            in_atoms = False
            out.append(s)
            continue
        if in_atoms and s.strip():
            p = s.split()
            # 至少 id mol type x y z（分子型还可能带 3 个镜像标志）
            if len(p) >= 6:
                try:
                    x = (float(p[3]) - xlo) * scale
                    y = (float(p[4]) - xlo) * scale
                    z = (float(p[5]) - xlo) * scale
                    p[3] = f"{x:.12f}"
                    p[4] = f"{y:.12f}"
                    p[5] = f"{z:.12f}"
                    out.append(" " + " ".join(p))
                    continue
                except ValueError:
                    pass
        out.append(s)

    with open(args.out, "w") as f:
        f.write("\n".join(out) + "\n")

    print(f"[OK] 已写 {args.out}")


if __name__ == "__main__":
    main()
