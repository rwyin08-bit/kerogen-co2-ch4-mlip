#!/usr/bin/env python3
"""
经典带电 CO2 臂的零覆盖 Widom 插入 —— 亨利常数 + 等量吸附热 Q_st^0（纯 numpy）。

背景：RASPA Widom 插入在无定形干酪根（1.035 g/cm3 高密度）下单个随机试位几乎
总重叠，Rosenbluth 因子恒 0（NumberOfTrialPositionsWidom=1 时尤甚）。本脚本用与
CH4 臂（widom_henry.py --pot lj，Q_st=21.7）同一套 Python Widom 机器，补上
「干酪根逐原子 Gasteiger 电荷 + TraPPE 3 位点带电 CO2」的静电项，直接给出经典
CO2 零覆盖 Q_st，与 MLIP CO2 Q_st（BFGS 位点能 31.9 kJ/mol）对照 → 极化贡献。

力场（与 classical_gcmc/setup_co2_arm.py 完全一致）：
  干酪根：Dreiding 每元素 LJ + 逐原子 Gasteiger 电荷（Gasteiger-Marsili，RDKit）。
  CO2：TraPPE（Potoff & Siepmann 2001）3 位点刚性，C=+0.70/O=-0.35，C-O=1.16 A，
       LJ C(27.0 K, 2.80 A)/O(79.0 K, 3.05 A)。
  静电：实空间库仑 + 最小镜像，截断 rcut（默认 12.8 A，与 RASPA CutOffCoulomb 一致）。
       体系净电荷 0，硬截断在 12.8 A 的误差 ~几个 kJ/mol（可与 RASPA Ewald 的
       等温线温度依赖 Q_st 互验，见 caveat）。

公式（刚性框架 + 理想气体，无限稀释，T 用 K 单位，能量 U_K 用 k_B 单位 K）：
  <exp(-βU)> = (1/N) Σ_i exp(-U_K,i/T)
  K_H        = <exp(-βU)> · V_box / (R T) / m_kg          [mol/kg/Pa]
  Q_st^0     = R T - <U e^{-βU}>/<e^{-βU}>                 （U_K × R → J/mol）

用法：
  python widom_co2_charged.py --data ../classical_gcmc/kerogen_relaxed.data \
      --charges ../classical_gcmc/kerogen_II-C_gasteiger.charges \
      --monomers 8 --T 333.15 --ninsert 20000 --rcut 12.8
"""

import argparse
import math
import sys

import numpy as np

R_GAS = 8.314462618        # J/(mol K)
NA = 6.02214076e23
ANG3_TO_M3 = 1e-30
KCAL_TO_K = 4184.0 / R_GAS  # kcal/mol -> K
KJ_TO_K = 1000.0 / R_GAS    # kJ/mol -> K

# Dreiding 每元素 LJ（eps/kB K, sigma A）—— 与 setup_co2_arm.py / force_field_mixing_rules.def 一致
DREIDING = {
    "H": (7.65, 2.846), "C": (47.86, 3.473), "O": (48.16, 3.033),
    "N": (38.95, 3.261), "S": (173.1, 3.590),
}
# TraPPE CO2 LJ（eps/kB K, sigma A）+ 电荷 e
CO2_LJ = {"C": (27.0, 2.80), "O": (79.0, 3.05)}
CO2_CHARGE = {"C": +0.70, "O": -0.35}
CO_BOND = 1.16

MONOMER_MASS_G_MOL = 3469.6
TYPE_TO_ELEM = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}

# CO2 全原子线性（O=C=O，沿 x 轴；插入时随机旋转）
CO2_AA = np.array([[-CO_BOND, 0.0, 0.0],
                   [0.0, 0.0, 0.0],
                   [CO_BOND, 0.0, 0.0]], dtype=float)
CO2_SYMBOLS = ["O", "C", "O"]


def parse_relaxed_data(path):
    """解析 kerogen_relaxed.data → [(atom_id, type, x, y, z)...] + box[6]（文件顺序）。"""
    atoms, box = [], [0.0] * 6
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
            if section == "atoms":
                p = s.split()
                if len(p) < 6:
                    continue
                aid, tid = int(p[0]), int(p[2])
                xyz = p[3:6]
                try:
                    x, y, z = (float(xyz[0]), float(xyz[1]), float(xyz[2]))
                except ValueError:
                    x, y, z = (float(p[4]), float(p[5]), float(p[6]))
                atoms.append((aid, tid, x, y, z))
            elif "xlo xhi" in s:
                box[0], box[1] = float(s.split()[0]), float(s.split()[1])
            elif "ylo yhi" in s:
                box[2], box[3] = float(s.split()[0]), float(s.split()[1])
            elif "zlo zhi" in s:
                box[4], box[5] = float(s.split()[0]), float(s.split()[1])
    return atoms, box


def random_rotation_matrix(rng):
    """均匀随机 SO(3) 旋转（随机四元数法）。"""
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def insertion_energy_K(pos, elem_epsK, elem_sigma, elem_q, L, rcut,
                       gas_pos, gas_sym):
    """3 位点刚性 CO2 在 gas_pos 处的插入能（K 单位，含 LJ + 实空间库仑）。"""
    U = 0.0
    for gp, gsym in zip(gas_pos, gas_sym):
        g_eps, g_sig = CO2_LJ[gsym]
        g_q = CO2_CHARGE[gsym]
        d = pos - gp
        d -= L * np.round(d / L)              # 最小镜像
        r2 = np.einsum("ij,ij->i", d, d)
        m = r2 < rcut * rcut
        if m.any():
            r2m = r2[m]
            r = np.sqrt(r2m)
            # LJ
            sig_ij = (elem_sigma[m] + g_sig) * 0.5
            eps_ij = np.sqrt(elem_epsK[m] * g_eps)
            sr6 = (sig_ij * sig_ij / r2m) ** 3
            sr12 = sr6 * sr6
            U += float(np.sum(4.0 * eps_ij * (sr12 - sr6)))
            # 库仑：U/K = q_i q_j * e^2 / (4π ε0 r) / kB
            #    e^2/(4π ε0) = 1.439964 eV·A = 332.0637 kcal·A/mol
            #    转 K：× (4184/R) * (kcal→K)  → 用 q(e) * 1661.74 / r(A) 近似
            #    精确：U[K] = q_i q_j * (e^2/(4π ε0) / kB) / r = q_i q_j * 1660.56 / r(A)
            U += float(np.sum(elem_q[m] * g_q * 1660.56 / r))
    return U


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="../classical_gcmc/kerogen_relaxed.data")
    ap.add_argument("--charges", default="../classical_gcmc/kerogen_II-C_gasteiger.charges")
    ap.add_argument("--monomers", type=int, default=8)
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--ninsert", type=int, default=20000)
    ap.add_argument("--rcut", type=float, default=12.8)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)

    # 单体 Gasteiger 电荷
    q_mono = []
    with open(args.charges, encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) >= 3:
                q_mono.append(float(p[2]))
    n_mono = len(q_mono)
    assert n_mono == 481, f"单体电荷应 481 行，实际 {n_mono}"

    # 框架原子
    atoms, box = parse_relaxed_data(args.data)
    pos = np.array([(x, y, z) for (_, _, x, y, z) in atoms], dtype=float)
    elem_epsK = np.array([DREIDING[TYPE_TO_ELEM[t]][0] for (_, t, *_ ) in atoms])
    elem_sigma = np.array([DREIDING[TYPE_TO_ELEM[t]][1] for (_, t, *_ ) in atoms])
    elem_q = np.array([q_mono[(aid - 1) % n_mono] for (aid, *_ ) in atoms])
    xlo, xhi, ylo, yhi, zlo, zhi = box
    L = np.array([xhi - xlo, yhi - ylo, zhi - zlo])
    V_box = float(np.prod(L))
    m_kg = args.monomers * MONOMER_MASS_G_MOL / (NA * 1000.0)

    print(f"框架：{len(pos)} 原子（{args.monomers}×II-C，盒 {L[0]:.2f}x{L[1]:.2f}x{L[2]:.2f} A）")
    print(f"框架净电荷 = {elem_q.sum():+.4f}（应 ≈ 0）；CO2 净电荷 = 0")

    T = args.T
    beta = 1.0 / T
    n = args.ninsert

    U_K = np.empty(n)
    # 逐次插入（每次 3 位点 × 全框架近邻；向量化近邻裁剪）
    # 先把框架坐标中心平移到 0 附近便于最小镜像
    center = np.array([xlo, ylo, zlo])
    pos0 = pos - center
    for i in range(n):
        r = rng.uniform(0.0, L)
        R = random_rotation_matrix(rng)
        gas_pos = CO2_AA @ R.T + r
        U_K[i] = insertion_energy_K(pos0, elem_epsK, elem_sigma, elem_q, L, args.rcut,
                                    gas_pos, CO2_SYMBOLS)
        if (i + 1) % 5000 == 0:
            print(f"  插入 {i+1}/{n} ...", flush=True)

    boltz = np.exp(-U_K / T)
    avg_boltz = float(np.mean(boltz))
    U_biased_K = float(np.sum(U_K * boltz) / np.sum(boltz)) if boltz.sum() > 0 else 0.0

    # Q_st = RT - <U>_biased；U_K 为 k_B 单位（K），× R → J/mol
    q_st = (R_GAS * T - U_biased_K * R_GAS) / 1000.0
    mu_ex = -R_GAS * T * math.log(max(avg_boltz, 1e-300)) / 1000.0
    K_H = avg_boltz * V_box * ANG3_TO_M3 / (R_GAS * T) / m_kg

    print("=" * 68)
    print(f"经典带电 CO2 Widom  [T={T:.1f} K]  [rcut={args.rcut} A]  [N={n}]")
    print("-" * 68)
    print(f"<exp(-βU)>             = {avg_boltz:.5e}")
    print(f"过量化学势 μ_ex         = {mu_ex:+.2f} kJ/mol")
    print(f"亨利常数 K_H            = {K_H:.4e} mol/kg/Pa = {K_H*1e6:.4f} mmol/g/MPa")
    print(f"玻尔兹曼平均插入能 <U>   = {U_biased_K:.1f} K = {U_biased_K*R_GAS/1000:.2f} kJ/mol")
    print(f"零覆盖等量吸附热 Q_st^0  = {q_st:+.2f} kJ/mol")
    print("-" * 68)
    print(f"对照：MLIP（MACE-MP-0）CO2 O 位点 Q_st^0 = 31.9 kJ/mol")
    print(f"      → 极化/电荷转移贡献 ≈ 31.9 - ({q_st:+.1f}) = {31.9 - q_st:+.1f} kJ/mol")
    print(f"      CH4 经典臂 Q_st^0 = 21.7 kJ/mol（widom_henry.py --pot lj）")
    print("=" * 68)
    print("caveat：实空间库仑截断（非 Ewald），净中性体系下 Q_st 误差 ~几 kJ/mol；")
    print("        可与 RASPA 带电 GCMC 等温线的温度依赖（Clausius-Clapeyron）互验。")


if __name__ == "__main__":
    main()
