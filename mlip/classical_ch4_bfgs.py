#!/usr/bin/env python3
"""
同类位点 / 同口径对照：经典**全原子** CH4（OPLS-AA）在**与 MLIP 完全相同的 O/N/S 位点**
做位点分辨 BFGS 弛豫，得到经典位点极小值 ΔU(CH4)，用于钉死 CH4 的色散过结合。

动机（对应 CO2 同类位点脚本之后遗留的 caveat）：论文里 CH4 的「+7.7 kJ/mol 色散过结合」
= 经典系综平均 22.9（联合原子 TraPPE）− MLIP 位点极小 15.2，同样是「系综 vs 位点极小」+
「联合原子 vs 全原子」的双重非同口径。本脚本用**全原子 OPLS-AA CH4**（与 MLIP 全原子同
几何），在相同 15 个杂原子位点做位点极小值，使「经典位点极小 vs MLIP 位点极小」成为真正
同类位点对比：

    经典 CH4 色散过结合 = Q_st(经典 OPLS-AA, 位点极小) − Q_st(MLIP, 同位点)

关键实现与 mlip/classical_site_bfgs.py **逐字对齐**（同种子/同起始方向/同几何/同重叠检查）：
  - 位点索引：hetero_idx 遍历 O/N/S，site k（1 基）== gas_hetero_binding 的 site 列。
  - 起始中心：seed = 1000+k，offset = 3.0 A，ntry = 20（与 MLIP 同）。
  - CH4 几何：全原子四面体 C + 4H，C–H = 1.087 A（与 MLIP 的 CH4_AA 一致）。
  - 冻结单体、只弛豫气体，BFGS（fmax=0.03 eV/A，<=150 步，同 MLIP）。

经典势（未带电臂，与论文 Table 1「CH4 臂无电荷」一致）：
  - OPLS-AA CH4（Jorgensen 1996, JACS 118:11225, Table 1）：
      C  σ=3.500 A  ε=0.066 kcal/mol (=33.2 K)
      H  σ=2.500 A  ε=0.030 kcal/mol (=15.1 K)
      （CH4 净电荷 0；未带电臂不设库仑，纯 LJ 色散+排斥）
  - Dreiding 干酪根：H 2.846/7.65，C 3.473/47.86，O 3.033/48.16，N 3.261/38.95，
    S 3.590/173.1（σ A / ε/kB K）。
  - Lorentz–Berthelot 混合；12.8 A 实空间硬截断（对齐经典臂，无尾修正）。

用法（仅依赖 numpy + ase，无需 mace）：
  python mlip/classical_ch4_bfgs.py \
      --structure models/kerogens_xyz/kerogen_II-C.xyz \
      --out results/classical_ch4_sites.csv

输出：每位点 ΔU(CH4)（kJ/mol）+ 与 MLIP（hetero_ch4_co2_sites.csv）逐位点对照 +
最深 O 位点 Q_st 与色散过结合。
【本脚本只生成结果，不内含任何预填数值——需运行后把输出填回论文 §3.1/§4.2(vii)。】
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

# ---- 力场参数 ----
# (σ Å, ε/kB K)
DREIDING = {
    "H": (2.846, 7.65),
    "C": (3.473, 47.86),
    "O": (3.033, 48.16),
    "N": (3.261, 38.95),
    "S": (3.590, 173.1),
}
# OPLS-AA 全原子 CH4（Jorgensen 1996 JACS 118:11225 Table 1）
# ε: 0.066 / 0.030 kcal/mol × 503.217 K = 33.2 / 15.1 K
OPLS_CH4 = {
    "C": (3.500, 33.2),
    "H": (2.500, 15.1),
}

# 全原子 CH4 几何（与 MLIP gas_hetero_binding.py 的 CH4_AA 逐字一致）
CH_BOND = 1.087
CH4_AA = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0],
], dtype=float)
CH4_AA[1:] *= CH_BOND / math.sqrt(3.0)
CH4_SYMBOLS = ["C", "H", "H", "H", "H"]
CH4_CHARGES = np.zeros(5)      # 未带电臂：纯 LJ

# 全原子 CO2（仅用于复现 MLIP 的重叠检查，保证起始中心与 gas_hetero_binding.py 完全一致）
CO_BOND = 1.16
CO2_AA = np.array([[-CO_BOND, 0.0, 0.0],
                   [0.0, 0.0, 0.0],
                   [CO_BOND, 0.0, 0.0]], dtype=float)  # O, C, O


def random_rotation_matrix(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def host_gas_energy_forces(gas_pos, host_pos, host_sig, host_eps, host_q,
                           gas_sig, gas_eps, gas_q, cell, cutoff):
    """host–gas 相互作用能 + 气体原子解析力（LJ + 库仑，最小镜像 + 硬截断）。

    ΔU = E(host+gas)−E(host)−E(gas) = host–gas 相互作用。
    未带电臂 host_q/gas_q 均为 0，故库仑项恒 0，退化为纯 LJ。
    """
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
    dlj_dr = 4.0 * eps_ij * r_inv * (-12.0 * sr**12 + 6.0 * sr**6)
    dcoul_dr = -K_COULOMB * (gas_q[:, None] * host_q[None, :]) * r_inv * r_inv
    dE_dr = np.where(m, dlj_dr + dcoul_dr, 0.0)
    F = np.sum(-dE_dr[..., None] * d * r_inv[..., None], axis=1)   # (ng, 3)
    return E, F


def relax_ch4_classical(host_pos, host_sym, cell, center, rng,
                        fmax=0.03, steps=150, cutoff=12.8, nrot=8):
    """在 center 处用经典势（OPLS-AA CH4 + Dreiding 干酪根，未带电）弛豫 CH4，
    返回 ΔU(kJ/mol)；失败 None。"""
    from ase import Atoms
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
    from ase.calculators.calculator import Calculator

    host_sig = np.array([DREIDING[s][0] for s in host_sym])
    host_eps = np.array([DREIDING[s][1] for s in host_sym])
    host_q = np.zeros(len(host_pos))            # 未带电臂
    gas_sig = np.array([OPLS_CH4[s][0] for s in CH4_SYMBOLS])
    gas_eps = np.array([OPLS_CH4[s][1] for s in CH4_SYMBOLS])
    gas_q = CH4_CHARGES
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
        gas_pos = CH4_AA @ R.T + center
        d = gas_pos[:, None, :] - host_pos[None, :, :]
        d -= cell * np.round(d / cell)
        r2 = np.einsum("ijk,ijk->ij", d, d)
        if r2.min() < 2.0**2:
            continue
        full = Atoms(symbols=list(host_sym) + CH4_SYMBOLS,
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
    ap.add_argument("--mlip-sites", default="results/hetero_ch4_co2_sites.csv")
    ap.add_argument("--T", type=float, default=333.15)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=20)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--cutoff", type=float, default=12.8)
    ap.add_argument("--max-sites", type=int, default=0)
    ap.add_argument("--out", default="results/classical_ch4_sites.csv")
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

    # 读 MLIP 的 CH4 位点值（供逐位点对照）
    mlip_ch4 = {}
    mlip_path = args.mlip_sites
    if os.path.isfile(mlip_path):
        with open(mlip_path) as f:
            for row in csv.DictReader(f):
                mlip_ch4[int(row["site"])] = float(row["dU_CH4_kJ_mol"])

    hetero_idx = [i for i, s in enumerate(symbols) if s in ("O", "N", "S")]
    if args.max_sites > 0:
        hetero_idx = hetero_idx[:args.max_sites]
    print(f"杂原子位点：O={sum(symbols[i]=='O' for i in hetero_idx)}  "
          f"N={sum(symbols[i]=='N' for i in hetero_idx)}  "
          f"S={sum(symbols[i]=='S' for i in hetero_idx)}（共 {len(hetero_idx)}）")

    os.makedirs(os.path.dirname(args.out), exist_ok=True) if os.path.dirname(args.out) else None
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "dU_CH4_kJ_mol"])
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

        dU = relax_ch4_classical(host_pos, symbols, cell, center, site_rng,
                                 args.fmax, args.steps, args.cutoff)
        if dU is None:
            print(f"  {k+1:2d} {el}: 弛豫失败，跳过", flush=True)
            continue
        rows.append((k + 1, el, dU))
        ml = mlip_ch4.get(k + 1, float("nan"))
        print(f"  {k+1:2d} {el}:  ΔU_CH4(经典OPLS)={dU:+7.2f}  "
              f"MLIP={ml:+7.2f}  Δ(经典−MLIP)={dU-ml:+7.2f} kJ/mol", flush=True)
        with open(args.out, "a", newline="") as f:
            csv.writer(f).writerow([k + 1, el, f"{dU:.4f}"])

    if not rows:
        print("[ERR] 无有效位点")
        return
    print(f"[OK] {args.out}")

    # 逐位点 & 最深 O 位点对照
    diffs = [r[2] - mlip_ch4[r[0]] for r in rows if r[0] in mlip_ch4]
    o_rows = [r for r in rows if r[1] == "O"]
    print("=" * 70)
    if diffs:
        print(f"经典 OPLS-AA − MLIP  ΔU(CH4)  均值 = {np.mean(diffs):+.2f} kJ/mol"
              f"  (n={len(diffs)})")
    if o_rows:
        dU_class = min(r[2] for r in o_rows)
        site_class = [r[0] for r in o_rows if r[2] == dU_class][0]
        qst_class = -dU_class + R_GAS * args.T / 1000.0
        ml_o = {s: mlip_ch4[s] for s in mlip_ch4 if any(r[0] == s and r[1] == "O" for r in o_rows)}
        if ml_o:
            site_ml = min(ml_o, key=ml_o.get)
            qst_ml = -ml_o[site_ml] + R_GAS * args.T / 1000.0
            print(f"经典最深 O 位点(site {site_class}) ΔU(CH4)={dU_class:+.2f} → Q_st⁰={qst_class:.1f} kJ/mol")
            print(f"MLIP  最深 O 位点(site {site_ml})   ΔU(CH4)={ml_o[site_ml]:+.2f} → Q_st⁰={qst_ml:.1f} kJ/mol")
            print(f"=> 经典 CH4 色散过结合(同类位点) = {qst_class:.1f} − {qst_ml:.1f} = {qst_class-qst_ml:+.1f} kJ/mol")
    print("=" * 70)


if __name__ == "__main__":
    main()
