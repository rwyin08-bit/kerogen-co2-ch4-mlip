# -*- coding: utf-8 -*-
"""
从 kerogen_II-C.sci 的显式键连接表，对 20 个杂原子位点做官能团分类。

SCI 键级编码（MedeA/MOPAC 导出）：0=单键, 1=芳香键, 2=双键。
分类规则：
  O: 2×单键连 C → ether(C-O-C)；1×双键连 C → carbonyl(C=O)；
     1×单键连 C + 1×单键连 H → hydroxyl(C-O-H)。
     若某 C 同时连一个 hydroxyl O 和一个 carbonyl O → 这两个 O 构成 carboxyl(-COOH)。
  N: 2×芳香键连 C → pyridinic；2×单键连 C + 1×单键连 H → pyrrolic(N-H)。
  S: 2×单键连 C → thioether(脂肪 C-S-C)；2×芳香键连 C → thiophene(芳香)。
输出：位点号、原子号(1-based)、元素、官能团、相邻原子。
"""
import re

sci = open("../models/kerogen_II-C.sci", encoding="utf-8").read()

am = re.search(r"@Columns Atom.*?@end\n@data\n(.*?)@end", sci, re.S)
atoms = []
for ln in am.group(1).strip().split("\n"):
    m = re.match(r"(\d+)\s+\{[^}]*\}\s+(\S+)", ln)
    if m:
        atoms.append((int(m.group(1)), m.group(2)))

bm = re.search(r"@Columns Bond.*?@end\n@data\n(.*?)@end", sci, re.S)
bonds = []
for ln in bm.group(1).strip().split("\n"):
    p = ln.split()
    if len(p) >= 4:
        bonds.append((int(p[0]), int(p[1]), int(p[3])))

EL = {6: "C", 7: "N", 8: "O", 16: "S", 1: "H"}
adj = {i: [] for i in range(len(atoms))}
for a, b, o in bonds:
    adj[a].append((b, o))
    adj[b].append((a, o))

def classify(i, el):
    nbrs = adj[i]  # (idx, order)
    if el == "O":
        c = [(j, o) for j, o in nbrs if EL[atoms[j][0]] == "C"]
        h = [j for j, o in nbrs if EL[atoms[j][0]] == "H"]
        if h and len(c) == 1:
            # 羟基：判断其碳是否还连一个双键 O（羧基）
            cj = c[0][0]
            co = [j for j, o in adj[cj] if EL[atoms[j][0]] == "O" and o == 2]
            if co:
                return "carboxyl (O-H)"
            return "hydroxyl (C-O-H)"
        if any(o == 2 for _, o in c):
            # 羰基：判断其碳是否还连一个羟基 O（羧基）
            cj = [j for j, o in c if o == 2][0]
            coh = [j for j, o in adj[cj] if EL[atoms[j][0]] == "O" and o == 0 and any(EL[atoms[k][0]] == "H" for k, _ in adj[j])]
            if coh:
                return "carboxyl (C=O)"
            return "carbonyl (C=O)"
        if len(c) == 2:
            return "ether (C-O-C)"
        return "O-other"
    if el == "N":
        c = [(j, o) for j, o in nbrs if EL[atoms[j][0]] == "C"]
        h = [j for j, o in nbrs if EL[atoms[j][0]] == "H"]
        if h:
            return "pyrrolic (N-H)"
        if len(c) == 2 and all(o == 1 for _, o in c):
            return "pyridinic (aromatic N)"
        return "N-other"
    if el == "S":
        c = [(j, o) for j, o in nbrs if EL[atoms[j][0]] == "C"]
        if len(c) == 2 and all(o == 1 for _, o in c):
            return "thiophene (aromatic C-S-C)"
        if len(c) == 2:
            return "thioether (aliphatic C-S-C)"
        return "S-other"
    return "?"

hetero = [(i, EL[atoms[i][0]]) for i in range(len(atoms)) if atoms[i][0] in (8, 7, 16)]

print(f"{'site':>4} {'atom':>5} {'el':>2}  {'functional group':<28}  neighbours")
print("-" * 78)
for k, (i, el) in enumerate(hetero, start=1):
    fg = classify(i, el)
    nbrs = ", ".join(f"{EL[atoms[j][0]]}{j+1}(o{o})" for j, o in adj[i])
    print(f"{k:>4} {i+1:>5} {el:>2}  {fg:<28}  {nbrs}")

# 汇总
from collections import Counter
cnt = Counter(classify(i, el) for i, el in hetero)
print("-" * 78)
print("汇总：")
for k, v in sorted(cnt.items()):
    print(f"  {k:<28} {v}")
