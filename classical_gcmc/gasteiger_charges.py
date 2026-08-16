#!/usr/bin/env python3
"""
对单个干酪根单体计算 Gasteiger-Marsili 部分电荷（RDKit 实现），输出逐原子电荷。

用途：经典 CO2/H2O 臂需要给干酪根框架补"静态部分电荷"（固定点电荷力场只含
静态四极/偶极，缺极化），与 MLIP 的极化吸附能形成对照。Gasteiger 是零成本
（无需 DFT）的合理首选，OpenBabel 的 Gasteiger 与本实现同源（Gasteiger-Marsili）。

输入：kerogen_II-C.xyz（481 原子，MedeA 导出，含元素 + 坐标）。
输出：
  1. `kerogen_II-C_gasteiger.charges` —— 每行 `原子序号 元素 电荷`（481 行）；
  2. 控制台汇总（分元素电荷统计 + 总电荷核对，中性单体应为 0）。

注意：xyz 无键连信息，用 RDKit rdDetermineBonds 按 3D 距离推断键 + 芳香性感知。
      Gasteiger 电荷主要由连通性/元素类型决定，对坐标微小扰动不敏感，
      故可用同一套单体电荷复制到 8 单体堆积框架。

用法：
  python gasteiger_charges.py [kerogen_II-C.xyz] [out.charges]
"""

import sys

import numpy as np


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    xyz = sys.argv[1] if len(sys.argv) > 1 else "../models/kerogens_xyz/kerogen_II-C.xyz"
    out = sys.argv[2] if len(sys.argv) > 2 else "kerogen_II-C_gasteiger.charges"

    from rdkit import Chem
    from rdkit.Chem import AllChem, rdDetermineBonds

    # 读 xyz
    symbols, coords = [], []
    with open(xyz, encoding="utf-8") as f:
        lines = f.read().splitlines()
    n = int(lines[0].split()[0])
    for ln in lines[2:2 + n]:
        parts = ln.split()
        symbols.append(parts[0])
        coords.append([float(x) for x in parts[1:4]])
    print(f"读入 {n} 原子：C={symbols.count('C')} H={symbols.count('H')} "
          f"O={symbols.count('O')} N={symbols.count('N')} S={symbols.count('S')}")

    # 建 RWMol（元素已知，无键）
    mol = Chem.RWMol()
    for s in symbols:
        mol.AddAtom(Chem.Atom(s))
    cf = Chem.Conformer(n)
    for i, c in enumerate(coords):
        cf.SetAtomPosition(i, c)
    mol.AddConformer(cf)

    # 推断键级 + 芳香性（DetermineBonds 按 3D 键长给单/双/芳香键，正确感知稠环芳香体系）
    rdDetermineBonds.DetermineBonds(mol)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    Chem.SetAromaticity(mol)
    Chem.SetHybridization(mol)

    n_bonds = mol.GetNumBonds()
    n_aro = sum(1 for b in mol.GetBonds() if b.GetIsAromatic())
    print(f"推断键数 = {n_bonds}（芳香键 {n_aro}）")

    # Gasteiger 电荷
    AllChem.ComputeGasteigerCharges(mol)
    q = [float(a.GetProp("_GasteigerCharge")) for a in mol.GetAtoms()]

    # 写文件
    with open(out, "w", encoding="utf-8") as f:
        for i, (s, c) in enumerate(zip(symbols, q), 1):
            f.write(f"{i}  {s}  {c:.6f}\n")

    # 汇总
    total = 0.0
    by_el = {}
    for s, c in zip(symbols, q):
        by_el.setdefault(s, []).append(c)
        total += c
    print("-" * 60)
    print(f"{'元素':>3} {'n':>4} {'q_min':>9} {'q_max':>9} {'q_mean':>9} {'Σq':>10}")
    for s in ["C", "H", "O", "N", "S"]:
        v = by_el[s]
        print(f"{s:>3} {len(v):>4} {min(v):>+9.4f} {max(v):>+9.4f} "
              f"{np.mean(v):>+9.4f} {sum(v):>+10.4f}")
    print("-" * 60)
    print(f"总电荷 = {total:+.4f}（中性单体应为 0）")
    print(f"[OK] {out}")


if __name__ == "__main__":
    main()
