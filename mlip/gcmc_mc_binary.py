#!/usr/bin/env python3
"""
二元 CO2/CH4 等摩尔 MACE GCMC —— MLIP 竞争吸附**概念验证**（评审 #7b）。

背景：论文 §3.3 的经典二元 GCMC（带电框架 + TraPPE CO2/CH4）给出选择性 S=1.8~5.2，
而 MLIP 竞争 GCMC 因需 §4.3 的色散修正势而"留待未来工作"。评审 #7b 追问：既断言
"选择性差距几乎全来自 MLIP 缺 CH4 色散"，为何不至少跑一个降规模的 MLIP 二元 GCMC
来方向性验证？本脚本就是这一概念验证——用与单组分 gcmc_mc.py 相同的 MACE 局域区
能近似（rcut+2 Å 子簇），做 CO2/CH4 二元 GCMC，直接给出 MLIP 侧的 q_CO2、q_CH4 与
选择性 S。预期（并需如实报告）：MLIP 因缺色散而低估 CH4（单组分等温线已塌缩），
故其 S 应系统性高于经典基线——这正是"色散缺口主导选择性"的方向性证据，而非定量结果。

与经典口径一致（run_binary_isotherm.py / simulation_binary.input）：体相等摩尔
MolFraction 0.5/0.5，ExternalPressure=总压，理想气体下分压 f_i = y_i*P_total（y=0.5）。
选择性 S = (q_CO2/q_CH4)/(y_CO2/y_CH4) = q_CO2/q_CH4（等摩尔）。

MC 移动：插入 CO2、插入 CH4、删除 CO2、删除 CH4、平动+转动、身份交换（swap）。
插入/删除用各自分压 f_i 的化学势前缀，ΔU 用 MACE 局域区能差（eV→K）。

用法（mlip/ 目录）：
  python gcmc_mc_binary.py --framework ../classical_gcmc/Frameworks/kerogen/kerogen.cif \
      --monomers 8 --T 333 --pmax 30 --npoints 4 --n-eq 2000 --n-prod 6000

输出：mlip_binary_CO2_CH4.csv（与 classical_binary_CO2_CH4_1.2.csv 同列）。
"""

import argparse
import math
import sys

import numpy as np

from widom_henry import (random_rotation_matrix, CO2_AA, CO2_AA_SYMBOLS,
                         CH4_AA, CH4_AA_SYMBOLS, MONOMER_MASS_G_MOL, resolve_mace_model)

K_B = 1.380649e-23          # J/K
KB_EV = 8.617333262e-5      # kB / e  (eV/K)
ANG3_TO_M3 = 1e-30
K_PER_EV = 1.0 / KB_EV      # eV -> K

SPECIES = {
    "co2": (CO2_AA, CO2_AA_SYMBOLS),
    "ch4": (CH4_AA, CH4_AA_SYMBOLS),
}


def make_energy_fn(cell, model_name):
    from mace.calculators import mace_mp
    from ase import Atoms
    calc = mace_mp(model=resolve_mace_model(model_name),
                   default_dtype="float32", device="cpu")

    def energy(symbols, positions):
        if len(symbols) == 0:
            return 0.0
        a = Atoms(symbols=symbols, positions=positions, cell=cell, pbc=True)
        a.calc = calc
        return a.get_potential_energy()

    return energy


def subcluster_energy(center, mol_xyz, mol_sym, others_xyz, others_sym,
                      pos_fw, elems_fw, cell, rcut, energy_fn):
    """framework 中距 center rcut+2 Å 内的子簇 + mol + others 的能量(eV)。"""
    d = pos_fw - center
    d -= cell * np.round(d / cell)
    m = np.einsum("ij,ij->i", d, d) < (rcut + 2.0) ** 2
    idx = np.where(m)[0]
    sub_pos = np.vstack([pos_fw[idx], mol_xyz, others_xyz])
    sub_sym = [elems_fw[k] for k in idx] + list(mol_sym) + list(others_sym)
    return energy_fn(sub_sym, sub_pos)


def all_adsorbate_atoms(co2, ch4):
    """合并除目标分子外的全部吸附质原子，返回 (xyz, symbols)。"""
    parts, syms = [], []
    if len(co2):
        parts.append(co2.reshape(-1, 3))
        syms += CO2_AA_SYMBOLS * len(co2)
    if len(ch4):
        parts.append(ch4.reshape(-1, 3))
        syms += CH4_AA_SYMBOLS * len(ch4)
    if not parts:
        return np.zeros((0, 3)), []
    return np.vstack(parts), syms


def _overlaps(new_xyz, pos_fw, others, cell, hardcore=1.0):
    for xyz in (pos_fw, others):
        if len(xyz) == 0:
            continue
        d = new_xyz[:, None, :] - xyz[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if np.any(r2 < hardcore * hardcore):
            return True
    return False


def _boltzmann(dU, T, cap=50.0):
    x = -dU / T
    if x > cap:
        return math.exp(cap)
    return math.exp(x)


def _mc_step_binary(co2, ch4, pos_fw, elems_fw, cell, energy_fn, E_gas,
                    T, P_pa, V_m3, y_co2, rcut, disp, rng):
    """二元 MACE GCMC 单步。co2:(M,3,3), ch4:(M,5,3)。返回新 (co2, ch4)。"""
    N_co2 = len(co2)
    N_ch4 = len(ch4)
    N_tot = N_co2 + N_ch4
    kT_J = K_B * T
    f_co2 = y_co2 * P_pa
    f_ch4 = (1.0 - y_co2) * P_pa

    move = rng.random()

    # ---- 插入 CO2 --------------------------------------------------------
    if move < 1.0 / 6.0:
        c = rng.uniform([0, 0, 0], cell)
        R = random_rotation_matrix(rng)
        mol = CO2_AA @ R.T + c
        others_xyz, others_sym = all_adsorbate_atoms(co2, ch4)
        if _overlaps(mol, pos_fw, others_xyz, cell):
            return co2, ch4
        E_with = subcluster_energy(c, mol, CO2_AA_SYMBOLS, others_xyz, others_sym,
                                   pos_fw, elems_fw, cell, rcut, energy_fn)
        E_without = subcluster_energy(c, np.zeros((0, 3)), [], others_xyz, others_sym,
                                      pos_fw, elems_fw, cell, rcut, energy_fn)
        dU = (E_with - E_without - E_gas["co2"]) * K_PER_EV
        acc = (V_m3 * f_co2) / ((N_co2 + 1) * kT_J) * _boltzmann(dU, T)
        if rng.random() < min(1.0, acc):
            co2 = np.vstack([co2, mol[None, :, :]]) if N_co2 else mol[None, :, :]

    # ---- 插入 CH4 --------------------------------------------------------
    elif move < 2.0 / 6.0:
        c = rng.uniform([0, 0, 0], cell)
        R = random_rotation_matrix(rng)
        mol = CH4_AA @ R.T + c
        others_xyz, others_sym = all_adsorbate_atoms(co2, ch4)
        if _overlaps(mol, pos_fw, others_xyz, cell):
            return co2, ch4
        E_with = subcluster_energy(c, mol, CH4_AA_SYMBOLS, others_xyz, others_sym,
                                   pos_fw, elems_fw, cell, rcut, energy_fn)
        E_without = subcluster_energy(c, np.zeros((0, 3)), [], others_xyz, others_sym,
                                      pos_fw, elems_fw, cell, rcut, energy_fn)
        dU = (E_with - E_without - E_gas["ch4"]) * K_PER_EV
        acc = (V_m3 * f_ch4) / ((N_ch4 + 1) * kT_J) * _boltzmann(dU, T)
        if rng.random() < min(1.0, acc):
            ch4 = np.vstack([ch4, mol[None, :, :]]) if N_ch4 else mol[None, :, :]

    # ---- 删除 CO2 --------------------------------------------------------
    elif move < 3.0 / 6.0:
        if N_co2 > 0:
            i = rng.integers(N_co2)
            mol = co2[i]
            others = np.delete(co2, i, axis=0)
            others_xyz, others_sym = all_adsorbate_atoms(others, ch4)
            c = mol.mean(axis=0)
            E_with = subcluster_energy(c, mol, CO2_AA_SYMBOLS, others_xyz, others_sym,
                                       pos_fw, elems_fw, cell, rcut, energy_fn)
            E_without = subcluster_energy(c, np.zeros((0, 3)), [], others_xyz, others_sym,
                                          pos_fw, elems_fw, cell, rcut, energy_fn)
            dU = (E_without - E_with + E_gas["co2"]) * K_PER_EV
            acc = (N_co2 * kT_J) / (V_m3 * f_co2) * _boltzmann(dU, T)
            if rng.random() < min(1.0, acc):
                co2 = others

    # ---- 删除 CH4 --------------------------------------------------------
    elif move < 4.0 / 6.0:
        if N_ch4 > 0:
            i = rng.integers(N_ch4)
            mol = ch4[i]
            others = np.delete(ch4, i, axis=0)
            others_xyz, others_sym = all_adsorbate_atoms(co2, others)
            c = mol.mean(axis=0)
            E_with = subcluster_energy(c, mol, CH4_AA_SYMBOLS, others_xyz, others_sym,
                                       pos_fw, elems_fw, cell, rcut, energy_fn)
            E_without = subcluster_energy(c, np.zeros((0, 3)), [], others_xyz, others_sym,
                                          pos_fw, elems_fw, cell, rcut, energy_fn)
            dU = (E_without - E_with + E_gas["ch4"]) * K_PER_EV
            acc = (N_ch4 * kT_J) / (V_m3 * f_ch4) * _boltzmann(dU, T)
            if rng.random() < min(1.0, acc):
                ch4 = others

    # ---- 平动 + 转动（随机挑一个分子）----------------------------------
    elif move < 5.0 / 6.0:
        if N_tot > 0:
            pick_co2 = rng.random() < (N_co2 / N_tot)
            if pick_co2:
                i = rng.integers(N_co2)
                mol_old = co2[i]
                c_new = mol_old.mean(axis=0) + rng.normal(0, disp, 3)
                R = random_rotation_matrix(rng)
                mol_new = CO2_AA @ R.T + c_new
                others = np.delete(co2, i, axis=0)
                others_xyz, others_sym = all_adsorbate_atoms(others, ch4)
                if _overlaps(mol_new, pos_fw, others_xyz, cell):
                    return co2, ch4
                E_new = subcluster_energy(c_new, mol_new, CO2_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                E_old = subcluster_energy(mol_old.mean(axis=0), mol_old, CO2_AA_SYMBOLS,
                                          others_xyz, others_sym, pos_fw, elems_fw, cell,
                                          rcut, energy_fn)
                dU = (E_new - E_old) * K_PER_EV
                if rng.random() < _boltzmann(dU, T):
                    co2 = np.copy(co2)
                    co2[i] = mol_new
            else:
                i = rng.integers(N_ch4)
                mol_old = ch4[i]
                c_new = mol_old.mean(axis=0) + rng.normal(0, disp, 3)
                R = random_rotation_matrix(rng)
                mol_new = CH4_AA @ R.T + c_new
                others = np.delete(ch4, i, axis=0)
                others_xyz, others_sym = all_adsorbate_atoms(co2, others)
                if _overlaps(mol_new, pos_fw, others_xyz, cell):
                    return co2, ch4
                E_new = subcluster_energy(c_new, mol_new, CH4_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                E_old = subcluster_energy(mol_old.mean(axis=0), mol_old, CH4_AA_SYMBOLS,
                                          others_xyz, others_sym, pos_fw, elems_fw, cell,
                                          rcut, energy_fn)
                dU = (E_new - E_old) * K_PER_EV
                if rng.random() < _boltzmann(dU, T):
                    ch4 = np.copy(ch4)
                    ch4[i] = mol_new

    # ---- 身份交换（CO2 ↔ CH4，同中心，等摩尔无 fugacity 前缀）----------
    else:
        if N_tot > 0:
            pick_co2 = rng.random() < (N_co2 / N_tot)
            if pick_co2:
                i = rng.integers(N_co2)
                mol_old = co2[i]
                c = mol_old.mean(axis=0)
                R = random_rotation_matrix(rng)
                mol_new = CH4_AA @ R.T + c
                others = np.delete(co2, i, axis=0)
                others_xyz, others_sym = all_adsorbate_atoms(others, ch4)
                if _overlaps(mol_new, pos_fw, others_xyz, cell):
                    return co2, ch4
                E_new = subcluster_energy(c, mol_new, CH4_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                E_old = subcluster_energy(c, mol_old, CO2_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                dU = (E_new - E_old - E_gas["ch4"] + E_gas["co2"]) * K_PER_EV
                if rng.random() < _boltzmann(dU, T):
                    co2 = others
                    ch4 = np.vstack([ch4, mol_new[None, :, :]]) if N_ch4 else mol_new[None, :, :]
            else:
                i = rng.integers(N_ch4)
                mol_old = ch4[i]
                c = mol_old.mean(axis=0)
                R = random_rotation_matrix(rng)
                mol_new = CO2_AA @ R.T + c
                others = np.delete(ch4, i, axis=0)
                others_xyz, others_sym = all_adsorbate_atoms(co2, others)
                if _overlaps(mol_new, pos_fw, others_xyz, cell):
                    return co2, ch4
                E_new = subcluster_energy(c, mol_new, CO2_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                E_old = subcluster_energy(c, mol_old, CH4_AA_SYMBOLS, others_xyz,
                                          others_sym, pos_fw, elems_fw, cell, rcut, energy_fn)
                dU = (E_new - E_old - E_gas["co2"] + E_gas["ch4"]) * K_PER_EV
                if rng.random() < _boltzmann(dU, T):
                    ch4 = others
                    co2 = np.vstack([co2, mol_new[None, :, :]]) if N_co2 else mol_new[None, :, :]

    return co2, ch4


def run(args):
    from ase.io import read
    rng = np.random.default_rng(args.seed)
    framework_ase = read(args.framework)
    pos_fw = framework_ase.positions
    elems_fw = framework_ase.get_chemical_symbols()
    cell = np.array(framework_ase.cell.diagonal())
    V_m3 = float(framework_ase.get_volume()) * ANG3_TO_M3
    n_fw = len(pos_fw)

    energy_fn = make_energy_fn(framework_ase.cell.array, args.model)
    E_gas = {
        "co2": energy_fn(CO2_AA_SYMBOLS, CO2_AA),
        "ch4": energy_fn(CH4_AA_SYMBOLS, CH4_AA),
    }

    mass_per_uc = args.monomers * MONOMER_MASS_G_MOL
    m_kg = mass_per_uc / (6.02214076e23 * 1000.0)
    rho = m_kg * 1000.0 / (V_m3 * 1e6)

    print(f"二元 MACE GCMC  T={args.T:.1f} K  {n_fw} 原子  "
          f"{args.monomers}×II-C  密度 {rho:.3f} g/cm3  y_CO2={args.y_co2}")
    print(f"E_CO2={E_gas['co2']:.4f} eV  E_CH4={E_gas['ch4']:.4f} eV")
    print(f"{'P(MPa)':>8} {'<N_CO2>':>10} {'<N_CH4>':>10} "
          f"{'CO2_mmol/g':>11} {'CH4_mmol/g':>11} {'S':>9}")

    import csv
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["T_K", "P_MPa", "CO2_mol_uc", "CH4_mol_uc",
                    "CO2_mmol_g", "CH4_mmol_g", "selectivity_CO2_CH4"])

    if args.npoints <= 1:
        pressures = [args.pmin]
    else:
        pressures = [args.pmin + (args.pmax - args.pmin) * i / (args.npoints - 1)
                     for i in range(args.npoints)]
    for p in pressures:
        P_pa = p * 1e6
        co2 = np.zeros((0, 3, 3))
        ch4 = np.zeros((0, 5, 3))
        for _ in range(args.n_eq):
            co2, ch4 = _mc_step_binary(
                co2, ch4, pos_fw, elems_fw, cell, energy_fn, E_gas,
                args.T, P_pa, V_m3, args.y_co2, args.rcut, args.disp, rng)
        Nc_sum = 0.0
        Nh_sum = 0.0
        for _ in range(args.n_prod):
            co2, ch4 = _mc_step_binary(
                co2, ch4, pos_fw, elems_fw, cell, energy_fn, E_gas,
                args.T, P_pa, V_m3, args.y_co2, args.rcut, args.disp, rng)
            Nc_sum += len(co2)
            Nh_sum += len(ch4)
        Nc = Nc_sum / args.n_prod
        Nh = Nh_sum / args.n_prod
        co2_mmol = Nc * 1000.0 / mass_per_uc
        ch4_mmol = Nh * 1000.0 / mass_per_uc
        S = (co2_mmol / ch4_mmol) if ch4_mmol > 1e-12 else float("inf")
        row = [args.T, p, Nc, Nh, co2_mmol, ch4_mmol, S]
        with open(args.out, "a", newline="") as f:
            csv.writer(f).writerow(row)
        print(f"{p:8.2f} {Nc:10.3f} {Nh:10.3f} {co2_mmol:11.5f} "
              f"{ch4_mmol:11.5f} {S:9.2f}", flush=True)

    print(f"[OK] {args.out}")


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--framework", required=True)
    ap.add_argument("--model", default="medium")
    ap.add_argument("--monomers", type=int, default=8)
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--pmin", type=float, default=0.1)
    ap.add_argument("--pmax", type=float, default=30.0)
    ap.add_argument("--npoints", type=int, default=4)
    ap.add_argument("--y-co2", type=float, default=0.5, help="体相 CO2 摩尔分数（等摩尔=0.5）")
    ap.add_argument("--n-eq", type=int, default=2000, help="每压力点平衡 MC 步")
    ap.add_argument("--n-prod", type=int, default=6000, help="每压力点生产 MC 步")
    ap.add_argument("--rcut", type=float, default=6.0, help="MACE 局域区半径 A（局域能近似）")
    ap.add_argument("--disp", type=float, default=0.5, help="平动步长 A")
    ap.add_argument("--out", default="mlip_binary_CO2_CH4.csv")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
