#!/usr/bin/env python3
import math, sys

def atoms(path):
    a = []
    sec = None
    for ln in open(path, errors="ignore"):
        s = ln.strip()
        if s.lower().startswith("atoms"):
            sec = "atoms"; continue
        if sec and s.lower().startswith(("bonds", "angles", "velocities", "dihedrals", "impropers")):
            sec = None; continue
        if sec == "atoms":
            p = s.split()
            if len(p) >= 6:
                try:
                    a.append((int(p[0]), float(p[3]), float(p[4]), float(p[5])))
                except ValueError:
                    pass
    return sorted(a)

a1 = atoms(sys.argv[1])
a2 = atoms(sys.argv[2])
assert len(a1) == len(a2), f"atom count mismatch {len(a1)} vs {len(a2)}"
d = 0.0
mx = 0.0
for (i1, x1, y1, z1), (i2, x2, y2, z2) in zip(a1, a2):
    dd = math.sqrt((x1-x2)**2 + (y1-y2)**2 + (z1-z2)**2)
    d += dd*dd
    mx = max(mx, dd)
rms = math.sqrt(d / len(a1))
print(f"n={len(a1)}  RMS displacement = {rms:.4f} A  max = {mx:.4f} A")
