#!/usr/bin/env python3
"""
Python GCMC（刚性框架 + 理想气体储层）—— 完整吸附等温线。

与 RASPA 经典基线、Widom 亨利常数同一条链，双势可切：
  --pot lj    联合原子 CH4（TraPPE）+ Dreiding 框架。纯 numpy，本地可跑，
              是与 RASPA 经典 GCMC 的独立互验（同一物理、不同实现）。
  --pot mace  MACE-MP-0 全原子 CH4（刚体，随机取向）。需 mace-torch + ase，
              用局部区域能算 ΔU（短程势近似）。

原理（标准 GCMC 接受准则，理想气体 μ 消掉 de Broglie 波长 Λ）：
  插入 acc = min(1, [V·P/((N+1)·kT)] · exp(-βΔU))
  删除 acc = min(1, [N·kT/(V·P)]     · exp(-βΔU))
  平动 acc = min(1, exp(-βΔU))

输出（与 run_isotherm.py 同列）：mlip_CH4_T333.csv
  T_K, P_MPa, loading_mol_uc, loading_mmol_g
  注：loading_mol_uc 列实际是"分子/晶胞"（与 classical 口径一致）。

用法：
  python gcmc_mc.py --framework ../models/kerogen_box.data --pot lj \
      --monomers 8 --T 333 --pmin 0.1 --pmax 30 --npoints 8
  python gcmc_mc.py --framework ../classical_gcmc/Frameworks/kerogen/kerogen.cif \
      --pot mace --model MACE-MP-0 --monomers 8 --T 333
"""

import argparse
import math
import sys

import numpy as np

from widom_henry import (load_framework, random_rotation_matrix,
                         CH4_TRAPPE, CH4_AA, CH4_AA_SYMBOLS,
                         MONOMER_MASS_G_MOL, resolve_mace_model)

K_B = 1.380649e-23          # J/K
KB_EV = 8.617333262e-5      # kB / e  (eV/K)
ANG3_TO_M3 = 1e-30


# ---------------------------------------------------------------- LJ 势（联合原子）
def ch4_lj_K(r, ch4_others, pos_fw, epsK_fw, sigma_fw, rcut, box, hardcore=1.0):
    """联合原子 CH4 在 r 处与框架 + 其它 CH4 的相互作用能 U/kB（K 单位）。

    硬核 hardcore：任何框架原子 <1.0 A 视为重叠，返回 inf（自动拒绝）。
    """
    epsK_c, sig_c = CH4_TRAPPE
    L = np.array([box[1] - box[0], box[3] - box[2], box[5] - box[4]])
    U = 0.0

    d = pos_fw - r
    d -= L * np.round(d / L)
    r2 = np.einsum("ij,ij->i", d, d)
    if np.any(r2 < hardcore * hardcore):
        return math.inf
    m = r2 < rcut * rcut
    if m.any():
        sig_ij = (sigma_fw[m] + sig_c) * 0.5
        eps_ij = np.sqrt(epsK_fw[m] * epsK_c)
        inv = 1.0 / r2[m]
        sr6 = (sig_ij * sig_ij * inv) ** 3
        U += float(np.sum(4.0 * eps_ij * (sr6 * sr6 - sr6)))

    if len(ch4_others) > 0:
        do = ch4_others - r
        do -= L * np.round(do / L)
        ro2 = np.einsum("ij,ij->i", do, do)
        mo = ro2 < rcut * rcut
        if mo.any():
            inv_o = 1.0 / ro2[mo]
            sr6o = (sig_c * sig_c * inv_o) ** 3
            U += float(np.sum(4.0 * epsK_c * (sr6o * sr6o - sr6o)))
    return U


def _mc_step_lj(ch4, pos_fw, epsK_fw, sigma_fw, box, T, P_pa, V_m3, rcut, disp, rng):
    N = len(ch4)
    kT_J = K_B * T
    move = rng.random()
    if move < 0.3333:                                   # 插入
        r = rng.uniform([box[0], box[2], box[4]], [box[1], box[3], box[5]])
        dU = ch4_lj_K(r, ch4, pos_fw, epsK_fw, sigma_fw, rcut, box)
        if math.isinf(dU):
            return ch4
        acc = (V_m3 * P_pa) / ((N + 1) * kT_J) * math.exp(-dU / T)
        if rng.random() < min(1.0, acc):
            ch4 = np.vstack([ch4, r])
    elif move < 0.6666:                                 # 删除
        if N > 0:
            i = rng.integers(N)
            others = np.delete(ch4, i, axis=0)
            dU = -ch4_lj_K(ch4[i], others, pos_fw, epsK_fw, sigma_fw, rcut, box)
            acc = (N * kT_J) / (V_m3 * P_pa) * math.exp(-dU / T)
            if rng.random() < min(1.0, acc):
                ch4 = others
    else:                                               # 平动
        if N > 0:
            i = rng.integers(N)
            new_r = ch4[i] + rng.normal(0, disp, 3)
            others = np.delete(ch4, i, axis=0)
            dU_new = ch4_lj_K(new_r, others, pos_fw, epsK_fw, sigma_fw, rcut, box)
            if math.isinf(dU_new):
                return ch4
            dU_old = ch4_lj_K(ch4[i], others, pos_fw, epsK_fw, sigma_fw, rcut, box)
            if rng.random() < math.exp(-(dU_new - dU_old) / T):
                ch4 = np.copy(ch4)
                ch4[i] = new_r
    return ch4


# ---------------------------------------------------------------- MACE 势（全原子）
def make_mace_energy_func(framework_ase, model_name):
    try:
        from mace.calculators import mace_mp
        from ase import Atoms
    except ImportError as e:
        raise SystemExit(f"[ERR] 需要 mace-torch + ase。原始错误：{e}") from e
    calc = mace_mp(model=resolve_mace_model(model_name),
                   default_dtype="float32", device="cpu")

    def energy(symbols, positions):
        a = Atoms(symbols=symbols, positions=positions,
                  cell=framework_ase.cell, pbc=True)
        a.calc = calc
        return a.get_potential_energy()

    return energy


def _overlaps(new_xyz, pos_fw, others, cell, hardcore=1.0):
    """CH4 各原子（new_xyz: 5×3）是否与框架/其它 CH4 原子 < hardcore Å 严重重叠。

    MACE 在训练域外的极短距离会外推虚假深阱（dU→−∞），故插入/平动前先硬核拒绝，
    与 LJ 臂的 hardcore=1.0 一致。
    """
    for xyz in (pos_fw, others):
        if len(xyz) == 0:
            continue
        d = new_xyz[:, None, :] - xyz[None, :, :]      # (5, M, 3)
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if np.any(r2 < hardcore * hardcore):
            return True
    return False


def _boltzmann(dU, T, cap=50.0):
    """exp(-dU/T) 防溢出：-dU/T > cap 时截断（物理上该步必接受）。"""
    x = -dU / T
    if x > cap:
        return math.exp(cap)
    return math.exp(x)


def _mc_step_mace(ch4, pos_fw, elems_fw, cell, energy_fn, E_CH4, T, P_pa, V_m3, rcut, disp, rng):
    """ch4: (M,5,3) 全原子坐标。用局部区域能近似 ΔU。"""
    K_PER_EV = 1.0 / KB_EV
    N = len(ch4)
    kT_J = K_B * T
    center = np.mean(ch4, axis=1) if N else np.zeros((0, 3))
    move = rng.random()

    def local_dU(i_ch4, new_xyz, old_xyz):
        """把第 i 个 CH4 从 old 移到 new，ΔU(eV)，只算局部区域。"""
        others = np.delete(ch4, i_ch4, axis=0).reshape(-1, 3) if N > 1 else np.zeros((0, 3))
        center_i = new_xyz.mean(axis=0)
        d = pos_fw - center_i
        d -= cell * np.round(d / cell)
        m = np.einsum("ij,ij->i", d, d) < (rcut + 2.0) ** 2
        sub_pos = np.vstack([pos_fw[m], new_xyz, others])
        sub_sym = [elems_fw[k] for k in np.where(m)[0]] + CH4_AA_SYMBOLS + \
                  ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
        sub_host = np.vstack([pos_fw[m], old_xyz, others])
        sub_sym_host = [elems_fw[k] for k in np.where(m)[0]] + CH4_AA_SYMBOLS + \
                       ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
        return (energy_fn(sub_sym, sub_pos) - energy_fn(sub_sym_host, sub_host)) * K_PER_EV

    if move < 0.3333:                                   # 插入
        c = rng.uniform([0, 0, 0], cell)
        R = random_rotation_matrix(rng)
        new_xyz = CH4_AA @ R.T + c
        others = ch4.reshape(-1, 3)
        if _overlaps(new_xyz, pos_fw, others, cell):
            return ch4
        d = pos_fw - c
        d -= cell * np.round(d / cell)
        m = np.einsum("ij,ij->i", d, d) < (rcut + 2.0) ** 2
        sub_pos = np.vstack([pos_fw[m], new_xyz, others])
        sub_sym = [elems_fw[k] for k in np.where(m)[0]] + CH4_AA_SYMBOLS + \
                  ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
        sub_host_pos = np.vstack([pos_fw[m], others])
        sub_host_sym = [elems_fw[k] for k in np.where(m)[0]] + \
                       ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
        if len(sub_host_sym) == 0:      # 无框架原子也无其它 CH4 → 相互作用=0
            dU = 0.0
        else:
            dU = (energy_fn(sub_sym, sub_pos) - energy_fn(sub_host_sym, sub_host_pos)
                  - E_CH4) * K_PER_EV   # 扣掉新插入 CH4 的自能
        acc = (V_m3 * P_pa) / ((N + 1) * kT_J) * _boltzmann(dU, T)
        if rng.random() < min(1.0, acc):
            ch4 = np.vstack([ch4, new_xyz[None, :, :]])
    elif move < 0.6666:                                 # 删除
        if N > 0:
            i = rng.integers(N)
            others = np.delete(ch4, i, axis=0).reshape(-1, 3)
            c = ch4[i].mean(axis=0)
            d = pos_fw - c
            d -= cell * np.round(d / cell)
            m = np.einsum("ij,ij->i", d, d) < (rcut + 2.0) ** 2
            sub_pos = np.vstack([pos_fw[m], ch4[i], others])
            sub_sym = [elems_fw[k] for k in np.where(m)[0]] + CH4_AA_SYMBOLS + \
                      ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
            sub_host_pos = np.vstack([pos_fw[m], others])
            sub_host_sym = [elems_fw[k] for k in np.where(m)[0]] + \
                           ["C", "H", "H", "H", "H"] * max(0, len(others) // 5)
            if len(sub_host_sym) == 0:
                dU = 0.0
            else:
                dU = (energy_fn(sub_host_sym, sub_host_pos) - energy_fn(sub_sym, sub_pos)
                      + E_CH4) * K_PER_EV   # 加回被删 CH4 的自能
            acc = (N * kT_J) / (V_m3 * P_pa) * _boltzmann(dU, T)
            if rng.random() < min(1.0, acc):
                ch4 = others.reshape(-1, 5, 3)
    else:                                               # 平动 + 转动
        if N > 0:
            i = rng.integers(N)
            c_new = ch4[i].mean(axis=0) + rng.normal(0, disp, 3)
            R = random_rotation_matrix(rng)
            new_xyz = CH4_AA @ R.T + c_new
            others_i = np.delete(ch4, i, axis=0).reshape(-1, 3)
            if _overlaps(new_xyz, pos_fw, others_i, cell):
                return ch4
            dU = local_dU(i, new_xyz, ch4[i])
            if rng.random() < _boltzmann(dU, T):
                ch4 = np.copy(ch4)
                ch4[i] = new_xyz
    return ch4


# ---------------------------------------------------------------- 主流程
def run(args):
    rng = np.random.default_rng(args.seed)
    mass_per_uc = args.monomers * MONOMER_MASS_G_MOL

    if args.pot == "lj":
        pos_fw, elems, box, epsK_fw, sigma_fw = load_framework(args.framework)
        L = np.array([box[1] - box[0], box[3] - box[2], box[5] - box[4]])
        V_m3 = float(np.prod(L)) * ANG3_TO_M3
        n_fw = len(pos_fw)
        step_fn = lambda ch4, P_pa: _mc_step_lj(
            ch4, pos_fw, epsK_fw, sigma_fw, box, args.T, P_pa, V_m3,
            args.rcut, args.disp, rng)
    elif args.pot == "mace":
        try:
            from ase.io import read
        except ImportError as e:
            raise SystemExit("[ERR] 需要 ase。") from e
        framework_ase = read(args.framework)
        energy_fn = make_mace_energy_func(framework_ase, args.model)
        pos_fw = framework_ase.positions
        elems_fw = framework_ase.get_chemical_symbols()
        cell = np.array(framework_ase.cell.diagonal())
        V_m3 = float(framework_ase.get_volume()) * ANG3_TO_M3
        n_fw = len(pos_fw)
        E_CH4 = energy_fn(CH4_AA_SYMBOLS, CH4_AA)   # 孤立 CH4 自能（须从 ΔU 扣除）
        step_fn = lambda ch4, P_pa: _mc_step_mace(
            ch4, pos_fw, elems_fw, cell, energy_fn, E_CH4, args.T, P_pa, V_m3,
            args.rcut, args.disp, rng)
    else:
        raise SystemExit(f"[ERR] 未知 --pot：{args.pot}")

    m_kg = args.monomers * MONOMER_MASS_G_MOL / (6.02214076e23 * 1000.0)
    rho = m_kg * 1000.0 / (V_m3 * 1e6)                 # g/cm3
    print(f"GCMC [pot={args.pot}]  T={args.T:.1f} K  {n_fw} 原子  "
          f"{args.monomers}×II-C  密度 {rho:.3f} g/cm3")
    if rho < 1.0:
        print("[警告] 密度 < 1 g/cm3 —— 未压缩盒子，请用平衡后的 ~1.2 g/cm3 框架！")

    pressures = [args.pmin + (args.pmax - args.pmin) * i / (args.npoints - 1)
                 for i in range(args.npoints)]
    print(f"{'P(MPa)':>8} {'<N>':>10} {'mmol/g':>10}")
    rows = []
    for p in pressures:
        P_pa = p * 1e6
        ch4 = np.zeros((0, 3)) if args.pot == "lj" else np.zeros((0, 5, 3))
        for _ in range(args.n_eq):
            ch4 = step_fn(ch4, P_pa)
        N_sum = 0.0
        for _ in range(args.n_prod):
            ch4 = step_fn(ch4, P_pa)
            N_sum += len(ch4)
        N_avg = N_sum / args.n_prod
        mmol_g = N_avg * 1000.0 / mass_per_uc
        rows.append([args.T, p, N_avg, mmol_g])
        print(f"{p:8.2f} {N_avg:10.3f} {mmol_g:10.4f}")

    import csv
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["T_K", "P_MPa", "loading_mol_uc", "loading_mmol_g"])
        w.writerows(rows)
    print(f"[OK] 等温线已写入 {args.out}（框架 {mass_per_uc:.1f} g/mol = {args.monomers}×II-C）")


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--framework", required=True)
    ap.add_argument("--pot", default="lj", choices=["lj", "mace"])
    ap.add_argument("--model", default="medium")
    ap.add_argument("--monomers", type=int, default=8)
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--pmin", type=float, default=0.1)
    ap.add_argument("--pmax", type=float, default=30.0)
    ap.add_argument("--npoints", type=int, default=8)
    ap.add_argument("--n-eq", type=int, default=20000, help="每压力点平衡 MC 步")
    ap.add_argument("--n-prod", type=int, default=100000, help="每压力点生产 MC 步")
    ap.add_argument("--rcut", type=float, default=12.8)
    ap.add_argument("--disp", type=float, default=0.5, help="平动步长 A")
    ap.add_argument("--out", default="mlip_CH4_T333.csv")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
