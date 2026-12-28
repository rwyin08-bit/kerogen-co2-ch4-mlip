#!/usr/bin/env python3
"""
零样本 MLIP 的 Widom 插入亨利常数核验（阶段 0 关键验收）。

对刚性干酪根框架做 Widom 插入，算 CH4 的亨利常数 K_H 与零覆盖等量吸附热 Q_st。
同一套 Widom 机器、可切换两种势，直接隔离"势能"对吸附的影响——这正是论文要
论证的核心（经典固定电荷力场 vs 零样本 MLIP 在吸附上的差异）：

  --pot lj    经典 LJ（TraPPE 联合原子 CH4 + Dreiding 干酪根框架），纯 numpy，
              可本地跑，与 RASPA 经典基线互验。
  --pot mace  MACE-MP-0 零样本（全原子 CH4），需安装 mace-torch + ase。

输出：插入能分布、过量化学势 μ_ex(kJ/mol)、亨利常数 K_H(mol/kg/Pa)、
      指定压力下的亨利区吸附量(mmol/g)、零覆盖等量吸附热 Q_st(kJ/mol)。

原理（刚性框架 + 理想气体，无限稀释）：
  <exp(-βΔU)> = (1/N_ins) Σ_i exp(-βΔU_i)          （在整盒均匀插入）
  μ_ex        = -R T ln<exp(-βΔU)>                  （J/mol → /1000 得 kJ/mol）
  K_H         = <exp(-βΔU)> · V_box / (R T) / m_kg  （mol/kg/Pa）
  Q_st^0      = R T - <ΔU e^{-βΔU}>/<e^{-βΔU}>       （kJ/mol，刚性近似）

用法：
  python widom_henry.py --framework ../models/kerogen_box.data --pot lj \
      --monomers 8 --T 333 --ninsert 2000
  python widom_henry.py --framework kerogen_relaxed.data --pot mace --model MACE-MP-0
"""

import argparse
import math
import sys

import numpy as np

# ---- 物理常数 ----
R_GAS = 8.314462618        # J/(mol K)
NA = 6.02214076e23
ANG3_TO_M3 = 1e-30         # 1 A^3
KCAL_TO_K = 4184.0 / R_GAS  # 1 kcal/mol -> K（即 eps/kB）

# Dreiding 每元素 LJ（eps/kB K, sigma A）——与 classical_gcmc 的 RASPA 力场一致
DREIDING = {
    "H": (7.65, 2.846), "C": (47.86, 3.473), "O": (48.16, 3.033),
    "N": (38.95, 3.261), "S": (173.1, 3.590),
}
CH4_TRAPPE = (148.0, 3.73)   # TraPPE 联合原子 CH4（eps/kB K, sigma A）

MONOMER_MASS_G_MOL = 3469.6  # Ungerer II-C 单体分子量

# CH4 全原子四面体（MACE 用）：C 在原点，4 H 于四面体顶点，C-H = 1.087 A
CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_AA_SYMBOLS = ["C", "H", "H", "H", "H"]

# CO2 全原子线性：O=C=O，C-O = 1.16 A（TraPPE 键长）。MACE 模式全原子（含四极矩/极化）。
CO_BOND = 1.16
CO2_AA = np.array([
    [-CO_BOND, 0.0, 0.0],
    [0.0, 0.0, 0.0],
    [CO_BOND, 0.0, 0.0],
], dtype=float)
CO2_AA_SYMBOLS = ["O", "C", "O"]

GASES = {
    "ch4": (CH4_AA, CH4_AA_SYMBOLS),
    "co2": (CO2_AA, CO2_AA_SYMBOLS),
}


# ---------------------------------------------------------------- 结构解析
def parse_lammps_data(path):
    """解析 LAMMPS data，返回 (positions[N,3], elements[N], box[6], epsK[N], sigma[N])。

    epsK/sigma 优先取 Pair Coeffs（lj/cut，kcal/mol + A），否则回退 Dreiding 表。
    """
    masses, pair, atoms = {}, {}, []
    box = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    section = None
    atom_style = "molecular"
    with open(path) as f:
        lines = f.readlines()

    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        low = s.lower()
        if low.startswith("masses"):
            section = "masses"; continue
        if low.startswith("pair coeffs"):
            section = "pair"; continue
        if low.startswith("atoms"):
            section = "atoms"
            atom_style = "full" if "full" in low else "molecular"; continue
        if low.startswith(("bonds", "angles", "velocities", "dihedrals",
                           "impropers", "bond coeffs", "angle coeffs")):
            section = None; continue

        if section == "masses":
            p = s.split(); masses[int(p[0])] = float(p[1])
        elif section == "pair":
            p = s.split(); pair[int(p[0])] = (float(p[1]), float(p[2]))
        elif section == "atoms":
            p = s.split()
            if len(p) < 5:
                continue
            if atom_style == "full":
                tid, x, y, z = int(p[2]), float(p[4]), float(p[5]), float(p[6])
            else:
                tid, x, y, z = int(p[2]), float(p[3]), float(p[4]), float(p[5])
            atoms.append((tid, x, y, z))
        elif "xlo xhi" in s:
            box[0], box[1] = float(s.split()[0]), float(s.split()[1])
        elif "ylo yhi" in s:
            box[2], box[3] = float(s.split()[0]), float(s.split()[1])
        elif "zlo zhi" in s:
            box[4], box[5] = float(s.split()[0]), float(s.split()[1])

    def mass_to_elem(m):
        best, bd = "C", 1e9
        for el in DREIDING:
            mm = {"H": 1.008, "C": 12.011, "O": 15.999, "N": 14.007, "S": 32.065}[el]
            if abs(mm - m) < bd:
                bd, best = abs(mm - m), el
        return best

    type_to_elem = {t: mass_to_elem(m) for t, m in masses.items()}
    if not type_to_elem:   # 兜底固定 type_map
        type_to_elem = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}

    pos = np.array([(x, y, z) for (_, x, y, z) in atoms], dtype=float)
    elems = [type_to_elem[t] for (t, _, _, _) in atoms]
    epsK = np.zeros(len(elems))
    sigma = np.zeros(len(elems))
    for i, el in enumerate(elems):
        t = next(k for k, v in type_to_elem.items() if v == el)
        if t in pair:
            eps_kcal, sg = pair[t]
            epsK[i] = eps_kcal * KCAL_TO_K
            sigma[i] = sg
        else:
            epsK[i], sigma[i] = DREIDING[el]

    return pos, elems, box, epsK, sigma


def parse_xyz(path):
    """解析 .xyz（首两行头 + '元素 x y z'），返回 (pos, elems, box, epsK, sigma)。"""
    with open(path) as f:
        lines = f.readlines()
    elems, pos = [], []
    for line in lines[2:]:
        p = line.split()
        if len(p) < 4:
            continue
        elems.append(p[0]); pos.append([float(p[1]), float(p[2]), float(p[3])])
    pos = np.array(pos, dtype=float)
    epsK = np.array([DREIDING[el][0] for el in elems])
    sigma = np.array([DREIDING[el][1] for el in elems])
    box = np.array([pos[:, 0].min(), pos[:, 0].max(),
                    pos[:, 1].min(), pos[:, 1].max(),
                    pos[:, 2].min(), pos[:, 2].max()])
    return pos, elems, box, epsK, sigma


def _isfloat(x):
    try:
        float(x); return True
    except ValueError:
        return False


def load_framework(path):
    if path.lower().endswith((".data", ".lmp", ".lammps")):
        return parse_lammps_data(path)
    if path.lower().endswith(".xyz"):
        return parse_xyz(path)
    # .cif 等交给 ASE（仅 MACE 模式需要）
    raise SystemExit(f"[ERR] 不支持的结构格式（LJ 模式仅支持 .data/.xyz）：{path}")


# ---------------------------------------------------------------- 随机旋转
def random_rotation_matrix(rng):
    """均匀随机 SO(3) 旋转矩阵（随机四元数法，严格正交）。

    注意：旧版用 Arvo 公式系数写错（I + 2S² + 2cosθ·S），R·Rᵀ≈16I、非正交，
    会把 CH4 扭成畸形分子导致插入能暴涨。四元数法保证 |R|=1 且 C-H 键长不变。
    """
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


# ---------------------------------------------------------------- LJ 势
def lj_insertion_energies(pos, epsK, sigma, r_ins, rcut, gas_epsK, gas_sigma, box):
    """联合原子 CH4 在 r_ins 处的插入能 U/kB（K 单位）。返回标量。"""
    L = np.array([box[1] - box[0], box[3] - box[2], box[5] - box[4]])
    d = pos - r_ins
    d -= L * np.round(d / L)                      # 最小镜像
    r2 = np.einsum("ij,ij->i", d, d)
    m = r2 < rcut * rcut
    if not m.any():
        return 0.0
    sig_ij = (sigma[m] + gas_sigma) * 0.5
    eps_ij = np.sqrt(epsK[m] * gas_epsK)
    inv_r2 = 1.0 / r2[m]
    sr6 = (sig_ij * sig_ij * inv_r2) ** 3
    sr12 = sr6 * sr6
    return float(np.sum(4.0 * eps_ij * (sr12 - sr6)))


# ---------------------------------------------------------------- MACE 势
# mace-torch >=0.3 里模型名改为 small/medium/large（"MACE-MP-0" 已不是合法名）。
# 用户友好的旧名 → 合法名（MACE-MP-0 = medium，即 2024 Batatia 论文的规范模型）。
MACE_MODEL_ALIAS = {
    "MACE-MP-0": "medium",
    "MACE-MP-0-medium": "medium",
    "MACE-MP-0-small": "small",
    "MACE-MP-0-large": "large",
}


def resolve_mace_model(model_name):
    return MACE_MODEL_ALIAS.get(model_name, model_name)


def make_mace_energy_func(framework_ase, model_name):
    """返回 f(ase_atoms) -> 能量(eV)。若 mace 未安装则给出明确报错。"""
    try:
        from mace.calculators import mace_mp
    except ImportError as e:
        raise SystemExit(
            "[ERR] 需要 mace-torch（pip install mace-torch）才能用 --pot mace。"
            f"\n      原始错误：{e}") from e
    calc = mace_mp(model=resolve_mace_model(model_name),
                   default_dtype="float32", device="cpu")
    # 预计算孤立框架能量（框架固定，只算一次）
    framework_ase.calc = calc
    E_host = framework_ase.get_potential_energy()
    from ase import Atoms

    def energy(atoms_subset):
        a = Atoms(symbols=atoms_subset.get_chemical_symbols(),
                  positions=atoms_subset.positions, cell=atoms_subset.cell,
                  pbc=True)
        a.calc = calc
        return a.get_potential_energy()

    return energy, E_host


# ---------------------------------------------------------------- 主流程
def run_widom(args):
    rng = np.random.default_rng(args.seed)
    box_len = None
    gas_aa, gas_sym = GASES[args.gas]

    if args.pot == "lj":
        if args.gas != "ch4":
            raise SystemExit(
                "[ERR] --pot lj 仅支持联合原子 CH4（TraPPE 单点）。CO2 含四极矩，"
                "必须用 --pot mace 全原子，或另行建立带点电荷的经典 CO2 模型。")
        pos, elems, box, epsK, sigma = load_framework(args.framework)
        box_len = np.array([box[1] - box[0], box[3] - box[2], box[5] - box[4]])
        V_box = float(np.prod(box_len))
        gas_epsK, gas_sigma = CH4_TRAPPE
        rcut = args.rcut
        gas_is_aa = False
    elif args.pot == "mace":
        try:
            from ase.io import read
        except ImportError as e:
            raise SystemExit("[ERR] 需要 ase（pip install ase）才能读 .cif/.data。") from e
        framework_ase = read(args.framework)
        energy_fn, E_host = make_mace_energy_func(framework_ase, args.model)
        # MACE-MP-0 截断 ~5-6 A；Widom 用整盒，故插入点取盒内均匀 + 随机取向
        cell = np.array(framework_ase.cell.diagonal())
        box_len = cell
        V_box = float(framework_ase.get_volume())
        rcut = args.rcut          # 用于局部近邻裁剪
        gas_is_aa = True
        # 预计算框架坐标/元素（局部裁剪用）
        pos = framework_ase.positions
        elems = framework_ase.get_chemical_symbols()
    else:
        raise SystemExit(f"[ERR] 未知 --pot：{args.pot}（可选 lj / mace）")

    T = args.T
    beta = 1.0 / T                 # 能量用 K 单位时 beta=1/T；MACE 下面单独换算

    # 框架质量（kg）：默认 II-C 3469.6 g/mol；I-A 对照用 --mass 3805.1
    mass_g_mol = args.mass if args.mass > 0 else MONOMER_MASS_G_MOL
    m_kg = args.monomers * mass_g_mol / (NA * 1000.0)

    n = args.ninsert
    # LJ 模式：能量用 K 单位，exp(-U_K/T)
    if args.pot == "lj":
        U_K = np.empty(n)
        for i in range(n):
            r = rng.uniform([box[0], box[2], box[4]], [box[1], box[3], box[5]])
            U_K[i] = lj_insertion_energies(pos, epsK, sigma, r, rcut,
                                           gas_epsK, gas_sigma, box)
        boltz = np.exp(-U_K / T)
        avg_boltz = float(np.mean(boltz))
        U_biased = float(np.sum(U_K * boltz) / np.sum(boltz)) if boltz.sum() > 0 else 0.0
        # μ_ex 用 R（J/mol）
        mu_ex = -R_GAS * T * math.log(max(avg_boltz, 1e-300)) / 1000.0
        q_st = (R_GAS * T - U_biased * R_GAS) / 1000.0   # U_K 是 k_B 单位 → ×R 转 J/mol
    else:
        # MACE 模式：能量 eV，需转 K：U_K = U_eV / kB(K/eV)
        K_PER_EV = 11604.518
        from ase import Atoms
        cell = framework_ase.cell.diagonal()
        # 孤立气体分子自能（MACE 能量零点=孤立原子，内部键能是常数偏移）。
        # Widom 的 ΔU 应只含"插入分子与框架的相互作用"，故须扣掉气体自能。
        gas_iso = Atoms(symbols=gas_sym, positions=gas_aa,
                        cell=[20.0, 20.0, 20.0], pbc=True)
        E_gas = energy_fn(gas_iso)
        U_K = np.empty(n)
        for i in range(n):
            center = rng.uniform([0, 0, 0], cell)
            R = random_rotation_matrix(rng)
            gas_pos = gas_aa @ R.T + center
            # 局部裁剪：只取插入点 rcut+2 A 内的框架原子
            d = pos - center
            d -= cell * np.round(d / cell)
            dist2 = np.einsum("ij,ij->i", d, d)
            m = dist2 < (rcut + 2.0) ** 2
            if not m.any():
                U_K[i] = 0.0          # 局部无框架原子 → 相互作用能 = 0
                continue
            sub_pos = np.vstack([pos[m], gas_pos])
            sub_sym = [elems[k] for k in np.where(m)[0]] + list(gas_sym)
            sub = Atoms(symbols=sub_sym, positions=sub_pos, cell=framework_ase.cell, pbc=True)
            E_tot = energy_fn(sub)
            # 局部框架能量（近似：直接用 E_host 缩放不可行，改取局部框架能）
            sub_host = Atoms(symbols=[elems[k] for k in np.where(m)[0]],
                             positions=pos[m], cell=framework_ase.cell, pbc=True)
            E_local_host = energy_fn(sub_host)
            dU_eV = E_tot - E_local_host - E_gas
            U_K[i] = dU_eV * K_PER_EV
        boltz = np.exp(-U_K / T)
        avg_boltz = float(np.mean(boltz))
        U_biased = float(np.sum(U_K * boltz) / np.sum(boltz)) if boltz.sum() > 0 else 0.0
        mu_ex = -R_GAS * T * math.log(max(avg_boltz, 1e-300)) / 1000.0
        q_st = (R_GAS * T - U_biased * R_GAS) / 1000.0

    K_H = avg_boltz * V_box * ANG3_TO_M3 / (R_GAS * T) / m_kg     # mol/kg/Pa

    rho = m_kg * 1000.0 / (V_box * ANG3_TO_M3 * 1e6)             # g/cm3

    # 输出
    print("=" * 64)
    print(f"Widom 插入亨利常数核验  [pot={args.pot}]  [gas={args.gas}]  [T={T:.1f} K]")
    print(f"框架：{args.framework}（{len(pos)} 原子，盒 {box_len[0]:.2f} x "
          f"{box_len[1]:.2f} x {box_len[2]:.2f} A，{args.monomers}×II-C，"
          f"密度 {rho:.3f} g/cm3）")
    if rho < 1.0:
        print("[警告] 框架密度 < 1 g/cm3 —— 这是未压缩的低密度盒子！")
        print("        亨利常数必须用平衡后 ~1.2 g/cm3 的 kerogen_relaxed.data 重算。")
    print("-" * 64)
    print(f"插入次数 N_ins          = {n}")
    print(f"<exp(-βΔU)>             = {avg_boltz:.5e}")
    print(f"过量化学势 μ_ex          = {mu_ex:+.2f} kJ/mol")
    print(f"亨利常数 K_H             = {K_H:.4e} mol/kg/Pa = {K_H*1e6:.4f} mmol/g/MPa")
    print(f"零覆盖等量吸附热 Q_st^0  = {q_st:+.2f} kJ/mol")
    if args.p_ref > 0:
        q_mmol_g = K_H * (args.p_ref * 1e6)       # 1 mol/kg = 1 mmol/g
        print(f"P = {args.p_ref:.2f} MPa 亨利区吸附量 = {q_mmol_g:.5f} mmol/g")
    print("=" * 64)
    if args.gas == "co2":
        print("参考量级（CO2/干酪根 333 K）：Q_st ≈ 20~35 kJ/mol（四极矩+极化应高于 CH4 的 12~20）")
    else:
        print("参考量级（CH4/干酪根 333 K）：μ_ex ≈ -10 ~ -15 kJ/mol；Q_st ≈ 12~20 kJ/mol")

    if args.csv:
        import os
        header = "pot,T_K,ninsert,avg_boltz,mu_ex_kJ_mol,K_H_mol_kg_Pa,Q_st_kJ_mol,rho_g_cm3\n"
        fresh = not os.path.exists(args.csv) or os.path.getsize(args.csv) == 0
        with open(args.csv, "a", encoding="utf-8") as f:
            if fresh:
                f.write(header)
            f.write(f"{args.pot},{T:.1f},{n},{avg_boltz:.5e},"
                    f"{mu_ex:.4f},{K_H:.4e},{q_st:.3f},{rho:.4f}\n")
        print(f"[OK] 结果已追加到 {args.csv}")


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--framework", required=True, help="框架结构 .data/.xyz（lj）或任意 ASE 可读格式（mace）")
    ap.add_argument("--pot", default="lj", choices=["lj", "mace"], help="势能：lj=经典 LJ（numpy，可本地）；mace=MACE-MP-0")
    ap.add_argument("--gas", default="ch4", choices=["ch4", "co2"],
                    help="吸附气体（lj 仅支持 ch4；mace 支持 ch4/co2 全原子）")
    ap.add_argument("--model", default="medium",
                    help="MACE 模型名（--pot mace 时）；MACE-MP-0=medium，也可传 small/large")
    ap.add_argument("--monomers", type=int, default=8, help="框架内单体数")
    ap.add_argument("--mass", type=float, default=-1.0,
                    help="单体分子量 g/mol（默认 -1 = II-C 3469.6；I-A 用 3805.1）")
    ap.add_argument("--T", type=float, default=333.15, help="温度 K")
    ap.add_argument("--ninsert", type=int, default=2000, help="插入次数")
    ap.add_argument("--rcut", type=float, default=12.8, help="LJ 截断 / MACE 局部裁剪半径 A")
    ap.add_argument("--p-ref", type=float, default=0.1, help="报告该压力(MPa)下的亨利区吸附量（0=不报告）")
    ap.add_argument("--csv", default=None, help="把结果追加写入 CSV（供 run_all.sh 汇总）")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    run_widom(args)


if __name__ == "__main__":
    main()
