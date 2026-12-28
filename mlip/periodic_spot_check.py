#!/usr/bin/env python3
"""
审稿加固（#49）：周期框架抽查 —— 孤立单体「最深 O 位点 34.2 kJ/mol」是否代表周期框架。

MACE-MP-0 有有限截断 r_max（~5-6 A）。孤立单体计算（gas_hetero_binding.py）里，每个位点
只"看见"本单体原子；而 RASPA 用的 1.2 g/cm³ 周期框架是 8 个单体密排（33.74 A 盒），
相邻单体的原子可能进入某位点的 r_max 截断内，从而改变 MACE 结合能。

本脚本不重算 MACE（太贵），而是做**严格的几何判定**：
  1. 读 .sci（481 原子 + 541 条精确键，位点 k = 第 k 个杂原子）。
  2. 读 1.2 g/cm³ 周期框架（kerogen_relaxed_1.2_relaxed.data，3848 原子 + 4328 键）。
  3. 用 .data 的**精确键连**把盒子切成 8 个单体（连通分量），并用拓扑指纹
     （键图上 BFS 的 (图距, 元素) 多重集）把每个单体里的位点 k 无歧义定位出来。
  4. 对每个位点 k 的 8 份拷贝，算其到**其它单体原子**的最小镜像距离 d_other。
     - 若 d_other > r_max+margin，则孤立单体值在周期极限下**精确**（无密排侵入）；
     - 否则该位点受周期密排影响，孤立单体值只是近似。

输出：每个位点的 min d_other（8 拷贝的最小值）+ 判定结论，写 results/periodic_spot_check.csv。

用法（mlip/ 目录）：
  python periodic_spot_check.py --sci ../models/kerogen_II-C.sci \
      --box ../classical_gcmc/kerogen_relaxed_1.2_relaxed.data
"""

import argparse
import csv
import os
import sys
from collections import Counter, deque

import numpy as np


# ---------------------------------------------------------------- .sci 解析
def parse_sci(path):
    """返回 (elements[], coords[N,3], bonds[(i,j,order)...])。"""
    def block(lines, colname):
        n, i = len(lines), 0
        while i < n and lines[i].strip() != f"@Columns {colname}":
            i += 1
        while i < n and lines[i].strip() != "@end":
            i += 1
        i += 1
        while i < n and lines[i].strip() != "@data":
            i += 1
        i += 1
        s = i
        while i < n and lines[i].strip() != "@end":
            i += 1
        return lines[s:i]

    lines = open(path, encoding="utf-8").read().splitlines()
    E = {6: "C", 1: "H", 8: "O", 7: "N", 16: "S"}
    elems, coords = [], []
    for ln in block(lines, "Atom"):
        p = ln.split()
        if len(p) < 5:
            continue
        elems.append(E[int(p[0])])
        coords.append([float(p[1].lstrip("{")), float(p[2]), float(p[3].rstrip("}"))])
    bonds = []
    for ln in block(lines, "Bond"):
        p = ln.split()
        if len(p) < 4:
            continue
        bonds.append((int(p[0]), int(p[1]), int(p[3])))
    return elems, np.array(coords), bonds


# ---------------------------------------------------------------- LAMMPS data 解析
def parse_data(path):
    """返回 (elems[], coords[N,3], bonds[(i,j)...], box_L)。原子按文件顺序。"""
    TYPE = {1: "H", 2: "C", 3: "O", 4: "N", 5: "S"}
    atoms, bonds = [], []
    id2idx = {}
    section = None
    box = []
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
            if low.startswith("bonds"):
                section = "bonds"; continue
            if low.startswith(("angles", "velocities", "dihedrals", "impropers",
                               "pair coeffs", "bond coeffs", "angle coeffs")):
                section = None; continue
            if "xlo xhi" in low:
                box.append(float(s.split()[1])); continue
            if section == "atoms":
                p = s.split()
                if len(p) >= 5:
                    aid = int(p[0])
                    id2idx[aid] = len(atoms)
                    tid = int(p[2])
                    atoms.append((TYPE[tid], float(p[3]), float(p[4]), float(p[5])))
            elif section == "bonds":
                p = s.split()
                if len(p) >= 4:
                    bonds.append((id2idx[int(p[2])], id2idx[int(p[3])]))
    elems = [a[0] for a in atoms]
    coords = np.array([a[1:] for a in atoms])
    L = max(box) if box else None
    return elems, coords, bonds, L


def topo_signature(adj, elems, root):
    """键图 BFS：返回 root 的 (图距, 元素) 多重集签名（canonical 排序 tuple）。"""
    n = len(elems)
    dist = [-1] * n
    dist[root] = 0
    q = deque([root])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if dist[v] < 0:
                dist[v] = dist[u] + 1
                q.append(v)
    sig = tuple(sorted((dist[i], elems[i]) for i in range(n) if dist[i] >= 0))
    return sig


def build_adj(n, bonds):
    adj = [[] for _ in range(n)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)
    return adj


def connected_components(n, adj):
    comp = [-1] * n
    cid = 0
    for s in range(n):
        if comp[s] >= 0:
            continue
        q = deque([s]); comp[s] = cid
        while q:
            u = q.popleft()
            for v in adj[u]:
                if comp[v] < 0:
                    comp[v] = cid; q.append(v)
        cid += 1
    return comp


def min_image(d, L):
    return d - L * np.round(d / L)


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    ap = argparse.ArgumentParser()
    ap.add_argument("--sci", default="../models/kerogen_II-C.sci")
    ap.add_argument("--box", default="../classical_gcmc/kerogen_relaxed_1.2_relaxed.data")
    ap.add_argument("--rmax", type=float, default=5.5, help="MACE r_max 保守界")
    ap.add_argument("--out", default="results/periodic_spot_check.csv")
    args = ap.parse_args()

    sci_e, sci_c, sci_b = parse_sci(args.sci)
    n_mono = len(sci_e)
    het_idx = [i for i, s in enumerate(sci_e) if s in ("O", "N", "S")]
    print(f"[sci] {n_mono} atoms, {len(sci_b)} bonds, {len(het_idx)} heteroatoms", flush=True)

    box_e, box_c, box_b, L = parse_data(args.box)
    n = len(box_e)
    print(f"[box] {n} atoms, {len(box_b)} bonds, L={L:.3f} A", flush=True)
    assert n == 8 * n_mono and len(box_b) == 8 * len(sci_b), "盒子与 8×单体不一致"

    # 键图 + 连通分量（8 个单体）
    adj = build_adj(n, box_b)
    comp = np.array(connected_components(n, adj))
    sizes = Counter(comp.tolist())
    print(f"[box] 连通分量数 = {len(sizes)}, 大小分布 = {dict(sorted(sizes.items()))}", flush=True)
    assert len(sizes) == 8 and all(v == n_mono for v in sizes.values()), "未能切成 8×481"

    # .sci 位点拓扑签名
    sci_adj = build_adj(n_mono, [(i, j) for i, j, _ in sci_b])
    sci_sig = {k + 1: topo_signature(sci_adj, sci_e, j) for k, j in enumerate(het_idx)}

    # 盒子每个单体的位点定位：在每个单体内部，找拓扑签名匹配 sci 的原子
    # box 原子 0-based 索引 -> (单体 id, 单体内 0-based 索引)
    by_comp = {}
    for i in range(n):
        by_comp.setdefault(comp[i], []).append(i)
    by_comp = {c: sorted(lst) for c, lst in by_comp.items()}
    local_idx = {i: pos for c, lst in by_comp.items() for pos, i in enumerate(lst)}

    # 每个单体里的拓扑签名
    box_sig = {}   # (comp, local_idx) -> sig
    for c, lst in by_comp.items():
        sub_e = [box_e[i] for i in lst]
        sub_adj = [[] for _ in range(n_mono)]
        for i, j in box_b:
            ci, cj = comp[i], comp[j]
            if ci == c == cj:
                sub_adj[local_idx[i]].append(local_idx[j])
                sub_adj[local_idx[j]].append(local_idx[i])
        for pos in range(n_mono):
            box_sig[(c, pos)] = topo_signature(sub_adj, sub_e, pos)

    # 定位每个位点 k 的 8 份拷贝
    site_copies = {}   # k -> [box 0-based indices]
    for k, sig in sci_sig.items():
        hits = [box_i for (c, pos), s in box_sig.items()
                if s == sig and (box_i := by_comp[c][pos]) is not None]
        site_copies[k] = sorted(hits)

    rows = []
    for k in range(1, len(het_idx) + 1):
        el = sci_e[het_idx[k - 1]]
        copies = site_copies[k]
        d_others = []
        for bi in copies:
            d = box_c[bi] - box_c
            d = min_image(d, L)
            r = np.linalg.norm(d, axis=1)
            mask = (comp != comp[bi])           # 其它单体
            d_others.append(r[mask].min())
        dmin = min(d_others) if d_others else float("inf")
        # 也统计 6 A / 8 A 内其它单体原子数（取 8 拷贝平均）
        n6 = n8 = 0
        for bi in copies:
            d = box_c[bi] - box_c
            d = min_image(d, L)
            r = np.linalg.norm(d, axis=1)
            mask = (comp != comp[bi])
            n6 += int((r[mask] < 6.0).sum())
            n8 += int((r[mask] < 8.0).sum())
        verdict = "isolated(exact)" if dmin > args.rmax else "packed(approx)"
        rows.append([k, el, len(copies), f"{dmin:.2f}", n6, n8, verdict])

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["site", "element", "n_copies", "min_d_other_A",
                    "n_other_within_6A", "n_other_within_8A", "verdict"])
        w.writerows(rows)

    print(f"\n{'site':>4} {'el':>2} {'n':>2} {'min_d_other':>12} {'n<6A':>5} {'n<8A':>5}  verdict")
    for r in rows:
        print(f"{r[0]:>4} {r[1]:>2} {r[2]:>2} {r[3]:>12} {r[4]:>5} {r[5]:>5}  {r[6]}")
    iso = [r for r in rows if r[6] == "isolated(exact)"]
    packed = [r for r in rows if r[6] != "isolated(exact)"]
    print(f"\n[结论] 位点中 {len(iso)} 个在周期框架下精确（min_d_other>{args.rmax} A），"
          f"{len(packed)} 个受密排影响。")
    s16 = next(r for r in rows if r[0] == 16)
    print(f"[site16 最深O] min_d_other={s16[3]} A -> {s16[6]}")
    print(f"[OK] {args.out}", flush=True)


if __name__ == "__main__":
    main()
