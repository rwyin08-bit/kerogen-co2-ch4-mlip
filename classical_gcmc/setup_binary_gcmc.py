#!/usr/bin/env python3
"""
生成「CO2/CH4 竞争吸附经典臂」全套 RASPA 输入（阶段 2 经典基线）。

在带电 CO2 臂（setup_co2_arm.py）基础上，把 CH4 联合原子并入同一力场，输出
Frameworks/kerogen_binary/ 与 simulation_binary.input：
  - 框架 = 带电干酪根（Gasteiger 电荷，CO2 见库仑；CH4 无电荷只见 LJ）；
  - 力场 = Dreiding 干酪根 + TraPPE CO2（带电）+ TraPPE CH4（联合原子）；
  - 分子 = co2.def + methane.def；
  - 二元 GCMC：CO2:CH4 等摩尔（MolFraction 0.5/0.5），理想气体逸度。

TraPPE CH4 联合原子：eps/kB=148.0 K, sigma=3.73 A（Martin & Siepmann 1998）。
TraPPE CO2：C=+0.70/O=-0.35，LJ C 27.0/2.80、O 79.0/3.05（Potoff & Siepmann 2001）。

用法（WSL，前置已跑 setup_co2_arm.py）：
  python3 setup_binary_gcmc.py
之后循环压力跑 RASPA（run_binary_isotherm.py）。
"""

import os
import shutil
import sys

SRC_CO2 = "Frameworks/kerogen_co2"      # 带电框架 + CO2 def
SRC_CH4 = "Frameworks/kerogen"          # CH4 def + 力场参数
DST = "Frameworks/kerogen_binary"

PSEUDO_ATOMS = """#number of pseudo atoms
8
#type      print   as    chem  oxidation   mass        charge   polarization B-factor radii  connectivity anisotropic anisotropic-type   tinker-type
CH4        yes     C     C     0           16.04246    0.0      0.0          1.0      1.0    0            0           relative           0
H_ker      yes     H     H     0           1.008       0.0      0.0          1.0      1.0    0            0           relative           0
C_ker      yes     C     C     0           12.011      0.0      0.0          1.0      1.0    0            0           relative           0
O_ker      yes     O     O     0           15.999      0.0      0.0          1.0      1.0    0            0           relative           0
N_ker      yes     N     N     0           14.007      0.0      0.0          1.0      1.0    0            0           relative           0
S_ker      yes     S     S     0           32.065      0.0      0.0          1.0      1.0    0            0           relative           0
C_co2      yes     C     C     0           12.011      0.70       0.0          1.0      1.0    0            0           relative           0
O_co2      yes     O     O     0           15.999      -0.35      0.0          1.0      1.0    0            0           relative           0
"""

MIXING_RULES = """# general rule for shifted vs truncated
shifted
# general rule tailcorrections
no
# number of defined interactions
8
# type interaction, parameters.    IMPORTANT: define shortest matches first
CH4            lennard-jones    148.0     3.73         // TraPPE CH4 united-atom (Martin & Siepmann 1998)
H_ker          lennard-jones    7.65      2.846        // Dreiding H_
C_ker          lennard-jones    47.86     3.473        // Dreiding C_3
O_ker          lennard-jones    48.16     3.033        // Dreiding O_3
N_ker          lennard-jones    38.95     3.261        // Dreiding N_2
S_ker          lennard-jones    173.1     3.590        // Dreiding S_3
C_co2          lennard-jones    27.0      2.80         // TraPPE CO2 C (Potoff & Siepmann 2001)
O_co2          lennard-jones    79.0      3.05         // TraPPE CO2 O (Potoff & Siepmann 2001)
# general mixing rule for Lennard-Jones
Lorentz-Berthelot
"""

SIM_BINARY = """# RASPA 二元 GCMC —— CO2/CH4 等摩尔竞争吸附（经典力场·带电框架基线，阶段 2）
# 框架 = 带电干酪根（Gasteiger 电荷）；CO2 = TraPPE 3 位点带电；CH4 = TraPPE 联合原子（无电荷）。
# MolFraction 0.5/0.5 = 体相等摩尔；ExternalPressure = 总压，理想气体下分压 = 0.5*P。
# 选择性 S = (q_CO2/q_CH4) / (y_CO2/y_CH4)，y=0.5 时 S = q_CO2/q_CH4。

SimulationType                MonteCarlo
NumberOfCycles                20000
NumberOfInitializationCycles  5000
PrintEvery                    5000
RestartFile                   no

Forcefield                    Local
ChargeMethod                  Ewald
CutOffVDW                     12.8
CutOffCoulomb                 12.8
UseChargesFromCIFFile         yes

Framework 0
FrameworkName                 kerogen
UnitCells                     1 1 1
ExternalTemperature           333.0
ExternalPressure              10000000.0

Component 0 MoleculeName              co2
            MoleculeDefinition        Local
            MolFraction               0.5
            TranslationProbability    0.5
            RotationProbability       0.5
            ReinsertionProbability    0.5
            SwapProbability           1.0
            CreateNumberOfMolecules   0

Component 1 MoleculeName              methane
            MoleculeDefinition        Local
            MolFraction               0.5
            TranslationProbability    0.5
            RotationProbability       0.5
            ReinsertionProbability    0.5
            SwapProbability           1.0
            CreateNumberOfMolecules   0
"""


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    os.makedirs(DST, exist_ok=True)

    # 1) 带电框架（CO2 见库仑；CH4 无电荷只见 LJ）
    shutil.copyfile(os.path.join(SRC_CO2, "kerogen.cif"), os.path.join(DST, "kerogen.cif"))
    print(f"[OK] kerogen.cif（带电，来自 {SRC_CO2}）")

    # 2) 合并 pseudo_atoms.def（CH4 + 干酪根 5 + CO2 C/O = 8）
    with open(os.path.join(DST, "pseudo_atoms.def"), "w") as f:
        f.write(PSEUDO_ATOMS)
    print("[OK] pseudo_atoms.def（8 原子）")

    # 3) 合并 force_field_mixing_rules.def（8 相互作用）
    with open(os.path.join(DST, "force_field_mixing_rules.def"), "w") as f:
        f.write(MIXING_RULES)
    print("[OK] force_field_mixing_rules.def（8 相互作用）")

    # 4) 分子定义 co2.def + methane.def
    shutil.copyfile(os.path.join(SRC_CO2, "co2.def"), os.path.join(DST, "co2.def"))
    shutil.copyfile(os.path.join(SRC_CH4, "methane.def"), os.path.join(DST, "methane.def"))
    print("[OK] co2.def + methane.def")

    # 5) 二元 simulation 模板
    with open("simulation_binary.input", "w") as f:
        f.write(SIM_BINARY)
    print("[OK] simulation_binary.input（等摩尔 CO2:CH4）")


if __name__ == "__main__":
    main()
