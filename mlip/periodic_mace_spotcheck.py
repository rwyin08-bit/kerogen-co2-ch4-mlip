#!/usr/bin/env python3
"""
审稿加固（#49）—— 周期框架 MACE 抽查：把孤立单体「最深 O 位点」在 1.2 g/cm³ 周期框架里重算。

背景：gas_hetero_binding.py 在**孤立单体**（481 原子，bbox+8A margin 周期盒）上算每个
O/N/S 位点的 MACE 结合能；而 RASPA 经典 GCMC 用的是 8 单体密排周期框架（33.74 A）。
周期框架里相邻单体会进入位点的 r_max（~5.5 A）内（periodic_spot_check.py 已证：每位点
min_d_other≈2.4-2.9 A），可能改变 MACE 结合能。

本脚本对指定位点（默认 site 16，最深 O，孤立值 ΔU_CO2=-31.48 / Q_st=34.2）：
  1. 用精确键连+拓扑指纹在盒子里定位该位点的 8 份拷贝（见 periodic_spot_check.py）；
  2. 每份拷贝取 r_cut=10 A 内的**局域簇**（含本单体+相邻单体原子），重贴 margin 周期盒；
  3. 用与 gas_hetero_binding.py 完全相同的协议（同 seed、同 offset=3 A、BFGS 冻结簇、
     8 个随机取向）弛豫 CO2 / CH4，报 ΔU。
  4. 与孤立值对比：若周期值≈孤立值，则 34.2 在周期极限下稳健；否则报周期修正值。

局域簇 r_cut=10 A 已充分：local_cutoff_scan.py（#48）证 MACE 结合能在 r≈6 A 即收敛，
且 ΔU 只取决于气体 r_max 内的簇原子，故 10 A 簇 ≡ 全 3848 原子周期盒（截断外原子无贡献）。

用法（mlip/ 目录）：
  python periodic_mace_spotcheck.py --site 16 --gases co2,ch4 \
      --sci ../models/kerogen_II-C.sci \
      --box ../classical_gcmc/kerogen_relaxed_1.2_relaxed.data
"""

import argparse
import csv
import os
import sys
from collections import Counter, deque

import numpy as np

from periodic_spot_check import (
    parse_sci, parse_data, build_adj, connected_components, topo_signature, min_image,
)
from gas_hetero_binding import (
    CH4_AA, CH4_AA_SYMBOLS, CO2_AA, CO2_AA_SYMBOLS, GASES,
    relax_one, relax_one_rigid, random_rotation_matrix,
)

R_GAS = 8.314462618


def locate_site_copies(sci_e, sci_b, box_e, box_b, comp, n_mono, site):
    """返回 site（1-based 杂原子编号）在盒中的 8 个 0-based 原子索引。"""
    het = [i for i, s in enumerate(sci_e) if s in ("O", "N", "S")]
    root = het[site - 1]
    sci_adj = build_adj(n_mono, [(i, j) for i, j, _ in sci_b])
    sig = topo_signature(sci_adj, sci_e, root)

    n = len(box_e)
    adj = build_adj(n, box_b)
    by_comp = {}
    for i in range(n):
        by_comp.setdefault(comp[i], []).append(i)
    by_comp = {c: sorted(lst) for c, lst in by_comp.items()}
    local_idx = {i: pos for c, lst in by_comp.items() for pos, i in enumerate(lst)}

    hits = []
    for c, lst in by_comp.items():
        sub_e = [box_e[i] for i in lst]
        sub_adj = [[] for _ in range(n_mono)]
        for i, j in box_b:
            if comp[i] == comp[j] == c:
                sub_adj[local_idx[i]].append(local_idx[j])
                sub_adj[local_idx[j]].append(local_idx[i])
        for pos in range(n_mono):
            if topo_signature(sub_adj, sub_e, pos) == sig:
                hits.append(lst[pos])
    return sorted(hits)


def build_cluster(box_c, box_e, L, site_idx, r_cut, margin):
    """取 site_idx 周围 r_cut 内的局域簇，把 site 置于 (r_cut+margin) 立方盒中心，
    返回 (cluster_pos, cluster_sym, cell, site_pos)。"""
    d = box_c - box_c[site_idx]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=1)
    mask = r < r_cut
    clu = box_c[mask]
    sym = [box_e[i] for i in range(len(box_e)) if mask[i]]
    p_site = box_c[site_idx]

    half = r_cut + margin
    cell = np.array([2 * half, 2 * half, 2 * half])
    center = np.array([half, half, half])
    clu_pos = (clu - p_site) + center      # site → 盒中心
    site_pos = center
    return clu_pos, sym, cell, site_pos


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--site", type=int, default=16)
    ap.add_argument("--gases", default="co2,ch4")
    ap.add_argument("--sci", default="../models/kerogen_II-C.sci")
    ap.add_argument("--box", default="../classical_gcmc/kerogen_relaxed_1.2_relaxed.data")
    ap.add_argument("--r-cut", type=float, default=10.0)
    ap.add_argument("--margin", type=float, default=8.0)
    ap.add_argument("--offset", type=float, default=3.0)
    ap.add_argument("--ntry", type=int, default=40)
    ap.add_argument("--fmax", type=float, default=0.03)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--nrot", type=int, default=8)
    ap.add_argument("--copies", default="", help="只跑指定拷贝（0-based，逗号分隔）")
    ap.add_argument("--out", default="results/periodic_mace_spotcheck.csv")
    args = ap.parse_args()

    sci_e, sci_c, sci_b = parse_sci(args.sci)
    n_mono = len(sci_e)
    box_e, box_c, box_b, L = parse_data(args.box)
    n = len(box_e)
    adj = build_adj(n, box_b)
    comp = np.array(connected_components(n, adj))

    copies = locate_site_copies(sci_e, sci_b, box_e, box_b, comp, n_mono, args.site)
    el = sci_e[[i for i, s in enumerate(sci_e) if s in ("O", "N", "S")][args.site - 1]]
    print(f"[locate] site {args.site} ({el}) 盒内 {len(copies)} 份拷贝: {copies}", flush=True)
    assert len(copies) == 8, f"期望 8 份，找到 {len(copies)}"

    gases = [g.strip() for g in args.gases.split(",") if g.strip()]
    only = [int(x) for x in args.copies.split(",") if x.strip()] if args.copies else None

    from mace.calculators import mace_mp
    calc = mace_mp(model="medium", default_dtype="float32", device="cpu")

    # 各气体孤立能量（用 margin 盒，与 gas_hetero_binding 一致——先取第一个簇的 cell）
    E_gas = {}
    for g in gases:
        from ase import Atoms
        aa, sym = GASES[g]
        iso = Atoms(symbols=sym, positions=aa, cell=np.eye(3) * 40.0, pbc=True)
        iso.calc = calc
        E_gas[g] = iso.get_potential_energy()
    print(f"E_CH4={E_gas.get('ch4', float('nan')):.4f}  "
          f"E_CO2={E_gas.get('co2', float('nan')):.4f}", flush=True)

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "copy", "n_cluster", "gas", "dU_kJ_mol"])
        f.flush()

    # 与孤立协议一致：同 seed → 同方向搜索。site 的 seed = 1000+(site-1)
    seed = 1000 + (args.site - 1)

    for ci, site_idx in enumerate(copies):
        if only is not None and ci not in only:
            continue
        clu_pos, clu_sym, cell, site_pos = build_cluster(
            box_c, box_e, L, site_idx, args.r_cut, args.margin)
        n_clu = len(clu_pos)
        site_rng = np.random.default_rng(seed)

        # 找无重叠起始方向（对 CH4+CO2 都无重叠）
        center = None
        for _ in range(args.ntry):
            direction = site_rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            c = (site_pos + direction * args.offset) % cell
            ok = True
            for aa in (CH4_AA, CO2_AA):
                R = random_rotation_matrix(site_rng)
                gp = aa @ R.T + c
                d = gp[:, None, :] - clu_pos[None, :, :]
                d -= cell * np.round(d / cell)
                r2 = np.einsum("ijk,ijk->ij", d, d)
                if r2.min() < 2.0 ** 2:
                    ok = False
                    break
            if ok:
                center = c
                break
        if center is None:
            print(f"[copy {ci}] site {args.site} {el}: 无重叠起始方向，跳过", flush=True)
            continue

        # 簇能量
        from ase import Atoms
        clu_atoms = Atoms(symbols=clu_sym, positions=clu_pos, cell=cell, pbc=True)
        clu_atoms.calc = calc
        E_cluster = clu_atoms.get_potential_energy()

        for g in gases:
            aa, sym = GASES[g]
            # 刚性气体（冻结簇 + 气体全图 FixBondLengths）：防止 CH4 的 H 在密排挤压下
            # 坍缩进冻结宿主触发 MACE 短程伪深阱。与论文 §4.2(vii)「刚性吸附质」一致。
            dU = relax_one_rigid(clu_pos, cell, n_clu, clu_sym, aa, sym, center, site_rng,
                                 calc, E_cluster, E_gas[g], args.fmax, args.steps, args.nrot)
            if dU is None:
                print(f"[copy {ci}] site {args.site} {el} {g}: 弛豫失败", flush=True)
                dU = float("nan")
            else:
                print(f"[copy {ci}] site {args.site} {el} n={n_clu} {g}: "
                      f"ΔU={dU:+7.2f} kJ/mol", flush=True)
            with open(args.out, "a", newline="") as f:
                w = csv.writer(f)
                w.writerow([args.site, el, ci, n_clu, g, f"{dU:.4f}"])
                f.flush()

    print(f"[OK] {args.out}", flush=True)


if __name__ == "__main__":
    main()
