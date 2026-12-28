#!/usr/bin/env python3
"""
同类位点 / 同口径对照：经典（TraPPE CO2 + Dreiding 干酪根 + Gasteiger 电荷 + 实空间库仑）
在**与 MLIP 完全相同的 O/N/S 位点**做位点分辨 BFGS 弛豫，得到经典位点极小值 ΔU(CO2)。

目的（对应审稿意见 P0）：把 5.8 kJ/mol 的"极化"上界转成可辩护区间。
现有 5.8 = Q_st(MLIP 最深 O 位点极小) − Q_st(经典 Widom 全位点系综平均) 混入了
"极小值 vs 平均"的定义性偏差。本脚本在同一个 O 位点做经典位点极小值，使
"MLIP 位点极小 vs 经典位点极小"成为真正的同类位点对比：

    极化 = Q_st(MLIP, 最深 O 位点) − Q_st(经典, 同一 O 位点)

预期：经典位点极小值应深于 28.4（系综平均），故真实的极化项 < 5.8 kJ/mol。

关键实现与 mlip/gas_hetero_binding.py **逐字对齐**，保证同种子/同起始方向/同几何：
  - 位点索引：hetero_idx 遍历 O/N/S，site k（1 基）== gas_hetero_binding 的 site 列。
  - 起始中心：seed = 1000+k，offset = 3.0 A，ntry = 20（与 MLIP 同）。
  - CO2 几何：O–C–O，C–O = 1.16 A（TraPPE 与 MACE 同）。
  - 冻结单体、只弛豫气体，BFGS（fmax=0.03 eV/A，<=150 步，同 MLIP）。

经典势（参数取自论文 Table 1，与 RASPA2/LAMMPS 臂一致）：
  - TraPPE CO2：C σ=2.80 ε/kB=27.0 q=+0.70；O σ=3.05 ε/kB=79.0 q=−0.35。
  - Dreiding 干酪根：H 2.846/7.65，C 3.473/47.86，O 3.033/48.16，N 3.261/38.95，
    S 3.590/173.1（σ A / ε/kB K）。
  - Lorentz–Berthelot 混合；Gasteiger–Marsili 电荷（干酪根逐原子）。
  - 库仑与 LJ 均用 12.8 A 实空间硬截断（对齐 Widom 交叉验证臂，非 Ewald，无尾修正）。

注意：CH4 的同类位点对照受"经典联合原子 TraPPE CH4 vs MLIP 全原子"阻碍，
本脚本只做 CO2（两者同为全原子 1.16 A，可干净对齐）；CH4 的 7.7 kJ/mol
色散过结合需另用全原子经典 CH4（如 OPLS/TraPPE-EH）或改用两臂皆系综平均处理。

用法（仅依赖 numpy + ase，无需 mace）：
  python mlip/classical_site_bfgs.py \
      --structure models/kerogens_xyz/kerogen_II-C.xyz \
      --charges classical_gcmc/kerogen_II-C_gasteiger.charges \
      --out results/classical_co2_sites.csv

输出：每位点 ΔU(CO2)（kJ/mol）+ 最深 O 位点 Q_st 与 MLIP 34.2 的对照。
【本脚本只生成结果，不内含任何预填数值——需运行后把输出填回论文 §3.2/§4.2(vii)。】
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

R_GAS = 8.314462618          # J/(mol K)
KB_EV = 8.617333262145e-5    # eV/K
K_COULOMB = 14.399645478     # eV·Å/e²  (e²/(4π ε0))

# ---- 力场参数（Table 1） ----
# (σ Å, ε/kB K)
DREIDING = {
    "H": (2.846, 7.65),
    "C": (3.473, 47.86),
    "O": (3.033, 48.16),
    "N": (3.261, 38.95),
    "S": (3.590, 173.1),
}
# TraPPE CO2 (σ Å, ε/kB K, q e)
TRAPPE_CO2 = {
    "C": (2.80, 27.0, +0.70),
    "O": (3.05, 79.0, -0.35),
}
CO_BOND = 1.16
CO2_AA = np.array([[-CO_BOND, 0.0, 0.0],
                   [0.0, 0.0, 0.0],
                   [CO_BOND, 0.0, 0.0]], dtype=float)  # O, C, O
CO2_SYMBOLS = ["O", "C", "O"]
CO2_CHARGES = np.array([TRAPPE_CO2["O"][2], TRAPPE_CO2["C"][2], TRAPPE_CO2["O"][2]])

# 全原子 CH4（仅用于复现 MLIP 的重叠检查，保证起始中心与 gas_hetero_binding.py 完全一致）
CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)


def random_rotation_matrix(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def host_gas_energy(gas_pos, host_pos, host_sig, host_eps, host_q,
                    gas_sig, gas_eps, gas_q, cell, cutoff):
    """host–gas 相互作用能（LJ + 库仑），最小镜像 + 硬截断。返回 eV。

    这是 ΔU 本身：ΔU = E(host+gas)−E(host)−E(gas) = host–gas 相互作用
    （host–host 冻结为常数、刚性气体自能相消）。
    """
    d = gas_pos[:, None, :] - host_pos[None, :, :]          # (ng, nh, 3)
    d -= cell * np.round(d / cell)                           # 最小镜像
    r2 = np.einsum("ijk,ijk->ij", d, d)
    r = np.sqrt(r2)
    m = (r > 1e-6) & (r < cutoff)

    sig_ij = (gas_sig[:, None] + host_sig[None, :]) / 2.0   # (ng, nh)
    eps_ij_K = np.sqrt(gas_eps[:, None] * host_eps[None, :])
    eps_ij = eps_ij_K * KB_EV

    sr = sig_ij / np.where(m, r, 1.0)
    lj = 4.0 * eps_ij * (sr**12 - sr**6)
    coul = K_COULOMB * (gas_q[:, None] * host_q[None, :]) / np.where(m, r, 1.0)
    return float(np.sum(np.where(m, lj + coul, 0.0)))


def host_gas_energy_forces(gas_pos, host_pos, host_sig, host_eps, host_q,
                           gas_sig, gas_eps, gas_q, cell, cutoff):
    """host–gas 相互作用能 + 气体原子解析力（LJ + 库仑，最小镜像 + 硬截断）。"""
    d = gas_pos[:, None, :] - host_pos[None, :, :]          # (ng, nh, 3)
    d -= cell * np.round(d / cell)
    r2 = np.einsum("ijk,ijk->ij", d, d)
    r = np.sqrt(r2)
    m = (r > 1e-6) & (r < cutoff)

    sig_ij = (gas_sig[:, None] + host_sig[None, :]) / 2.0
    eps_ij = np.sqrt(gas_eps[:, None] * host_eps[None, :]) * KB_EV

    sr = sig_ij / np.where(m, r, 1.0)
    lj = 4.0 * eps_ij * (sr**12 - sr**6)
    coul = K_COULOMB * (gas_q[:, None] * host_q[None, :]) / np.where(m, r, 1.0)
    E = float(np.sum(np.where(m, lj + coul, 0.0)))

    r_inv = np.where(m, 1.0 / r, 0.0)
    # dE/dr：LJ = 4ε r⁻¹(−12 s¹² + 6 s⁶)；库仑 = −k qᵢqⱼ r⁻²
    dlj_dr = 4.0 * eps_ij * r_inv * (-12.0 * sr**12 + 6.0 * sr**6)
    dcoul_dr = -K_COULOMB * (gas_q[:, None] * host_q[None, :]) * r_inv * r_inv
    dE_dr = np.where(m, dlj_dr + dcoul_dr, 0.0)             # (ng, nh)
    # 气体原子 i 受力 = −dE/dr · (r⃗/r)
    F = np.sum(-dE_dr[..., None] * d * r_inv[..., None], axis=1)   # (ng, 3)
    return E, F


def forces_numerical(gas_pos, *args, h=1e-3):
    """中心差分求 3 个气体原子的受力（−dE/dr）。用于校验解析力。"""
    f = np.zeros_like(gas_pos)
    for a in range(gas_pos.shape[0]):
        for c in range(3):
            gp, gm = gas_pos.copy(), gas_pos.copy()
            gp[a, c] += h
            gm[a, c] -= h
            f[a, c] = -(host_gas_energy(gp, *args) - host_gas_energy(gm, *args)) / (2*h)
    return f


def relax_co2_classical(host_pos, host_sym, host_q, cell, center, rng,
                        fmax=0.03, steps=150, cutoff=12.8, nrot=8):
    """在 center 处用经典势弛豫 CO2（冻结 host），返回 ΔU(kJ/mol)；失败 None。"""
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
    from ase.calculators.calculator import Calculator

    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    gas_sig = np.array([TRAPPE_CO2[s][0] for s in CO2_SYMBOLS])
    gas_eps = np.array([TRAPPE_CO2[s][1] for s in CO2_SYMBOLS])
    gas_q = CO2_CHARGES
    n_host = len(host_pos)
    energy_args = (host_pos, host_sig, host_eps, host_q, gas_sig, gas_eps, gas_q,
                   cell, cutoff)

    class _Calc(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=None, system_changes=None):
            super().calculate(atoms, properties, system_changes)
            gas = atoms.positions[n_host:]
            e, fg = host_gas_energy_forces(gas, *energy_args)
            f = np.zeros_like(atoms.positions)
            f[n_host:] = fg
            self.results["energy"] = e
            self.results["forces"] = f

    for _ in range(nrot):
        R = random_rotation_matrix(rng)
        gas_pos = CO2_AA @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0**2:
            continue
        full = Atoms(symbols=list(host_sym) + CO2_SYMBOLS,
                     positions=np.vstack([host_pos, gas_pos]), cell=cell, pbc=True)
        full.set_constraint(FixAtoms(indices=list(range(n_host))))
        full.calc = _Calc()
        opt = BFGS(full)
        try:
            opt.run(fmax=fmax, steps=steps)
        except Exception:
            continue
        dU_eV = full.get_potential_energy()          # 已是 host–gas 相互作用 = ΔU
        return dU_eV * 96.485
    return None


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--structure", default="../models/kerogens_xyz/kerogen_II-C.xyz")
    ap.add_argument("--charges", default="../classical_gcmc/kerogen_II-C_gasteiger.charges")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--cutoff", type=float, default=12.8)
    ap.add_argument("--max-sites", type=int, default=0)
    ap.add_argument("--out", default="results/classical_co2_sites.csv")
    args = ap.parse_args()

    from ase.io import read

    host = read(args.structure)
    host.positions -= host.positions.mean(axis=0)
    lo = host.positions.min(axis=0) - args.margin
    hi = host.positions.max(axis=0) + args.margin
    cell = hi - lo
    host.positions -= lo
    host.set_cell(cell)
    host.set_pbc(True)
    host_pos = host.positions.copy()
    symbols = host.get_chemical_symbols()
    n_host = len(host_pos)

    # 读 Gasteiger 电荷（同 xyz 原子顺序）
    if not os.path.isfile(args.charges):
        print(f"[ERR] 电荷文件不存在：{args.charges}\n"
              f"      先运行 classical_gcmc/gasteiger_charges.py 生成。")
        return
    host_q = []
    with open(args.charges, encoding="utf-8") as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 3:
                host_q.append(float(p[2]))
    host_q = np.array(host_q)
    assert len(host_q) == n_host, f"电荷数 {len(host_q)} != 原子数 {n_host}"

    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]
    if args.max_sites > 0:
        hetero_idx = hetero_idx[:args.max_sites]
    print(f"杂原子位点：O={sum(symbols[i]=='O' for i in hetero_idx)}  "
          f"N={sum(symbols[i]=='N' for i in hetero_idx)}  "
          f"S={sum(symbols[i]=='S' for i in hetero_idx)}（共 {len(hetero_idx)}）")

    os.makedirs(os.path.dirname(args.out), exist_ok=True) if os.path.dirname(args.out) else None
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "dU_CO2_kJ_mol"])
        f.flush()

    rows = []
    for k, j in enumerate(hetero_idx):
        el = symbols[j]
        site_rng = np.random.default_rng(1000 + k)   # 与 MLIP 同种子
        center = None
        for _ in range(args.ntry):
            direction = site_rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            c = (host_pos[j] + direction * args.offset) % cell
            # 与 MLIP 逐字一致：同一方向下 CH4 与 CO2 都须无重叠（同 seed→同 center）
            ok = True
            for aa in (CH4_AA, CO2_AA):
                R = random_rotation_matrix(site_rng)
                gp = aa @ R.T + c
                d = gp[:, None, :] - host_pos[None, :, :]
                d -= cell * np.round(d / cell)
                r2 = np.einsum("ijk,ijk->ij", d, d)
                if r2.min() < 2.0**2:
                    ok = False
                    break
            if ok:
                center = c
                break
        if center is None:
            print(f"  {k+1:2d} {el}: 无重叠起始方向，跳过", flush=True)
            continue

        dU = relax_co2_classical(host_pos, symbols, host_q, cell, center, site_rng,
                                 args.fmax, args.steps, args.cutoff)
        if dU is None:
            print(f"  {k+1:2d} {el}: 弛豫失败，跳过", flush=True)
            continue
        rows.append((k + 1, el, dU))
        print(f"  {k+1:2d} {el}:  ΔU_CO2(经典)={dU:+7.2f} kJ/mol", flush=True)
        with open(args.out, "a", newline="") as f:
            csv.writer(f).writerow([k + 1, el, f"{dU:.4f}"])

    if not rows:
        print("[ERR] 无有效位点")
        return
    print(f"[OK] {args.out}")

    # 最深 O 位点对照
    o_rows = [r for r in rows if r[1] == "O"]
    if o_rows:
        dU_deep = min(r[2] for r in o_rows)
        qst_class = -dU_deep + R_GAS * args.T / 1000.0
        print("=" * 70)
        print(f"经典最深 O 位点  ΔU(CO2) = {dU_deep:+.2f} kJ/mol")
        print(f"经典最深 O 位点  Q_st⁰   = {qst_class:.1f} kJ/mol  (T={args.T:.1f} K)")
        print(f"MLIP 最深 O 位点  Q_st⁰   = 34.2 kJ/mol（gas_hetero_binding, site 16）")
        print(f"=> 同类位点极化 = 34.2 − {qst_class:.1f} = {34.2 - qst_class:+.1f} kJ/mol")
        print("   （对比：原 5.8 kJ/mol 是 MLIP 位点极小 vs 经典系综平均 28.4 的上界）")
        print("=" * 70)


if __name__ == "__main__":
    main()
