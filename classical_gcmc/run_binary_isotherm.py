#!/usr/bin/env python3
"""
循环运行 RASPA 得到 CO2/CH4 等摩尔二元 GCMC 吸附等温线 + 选择性（阶段 2 经典基线）。

前置：已运行 setup_binary_gcmc.py，产出 Frameworks/kerogen_binary/ 与 simulation_binary.input。

流程：
  1. 对每个压力点，改写 simulation.input 的 ExternalPressure（由 simulation_binary.input 模板铺出）；
  2. 调用 raspa（mpirun -np N；输出重定向到文件，避开 OpenMPI pipe 卡死）；
  3. 从 Output/System_0/output_*.data 解析每个组分的平均绝对吸附量（molecules/uc）；
  4. 换算 mmol/g 与选择性 S = (q_CO2/q_CH4) / (y_CO2/y_CH4)，等摩尔下 S = q_CO2/q_CH4。

RASPA 二元输出格式（statistics.c "Loadings per component"）：
  Component 0 (co2), current number of integer/fractional/reaction molecules: ...
      absolute adsorption:  X.XXXXX (avg. Y.YYYYY) [mol/uc], ...
  Component 1 (methane), current number ...
      absolute adsorption:  X.XXXXX (avg. Y.YYYYY) [mol/uc], ...
解析：跟踪 "Component N (name)" 标记，把其后每个 "absolute adsorption" 的 (avg.) 存进
dict[N]，文件末尾保留生产期平均。

用法：
  python run_binary_isotherm.py --T 333 --pmin 0.1 --pmax 30 --npoints 8 --monomers 8 --mpi 8
"""

import argparse
import subprocess
import csv
import re
import shutil
import os
import sys

MONOMER_MASS_G_MOL = 3469.6   # Ungerer II-C 单体分子量

SIM_TEMPLATE = "simulation_binary.input"
SIM_INPUT = "simulation.input"
FRAMEWORK_DIR = "Frameworks/kerogen_binary"
LOCAL_FILES = ["pseudo_atoms.def", "force_field_mixing_rules.def",
               "co2.def", "methane.def", "kerogen.cif"]
# 组分顺序须与 simulation_binary.input 一致：0=co2, 1=methane
COMPONENT_NAMES = {0: "co2", 1: "methane"}


def run_one_pressure(pressure_pa, temperature, mpi=1):
    with open(SIM_INPUT) as f:
        txt = f.read()
    txt = re.sub(r"ExternalTemperature\s+\S+", f"ExternalTemperature {temperature}", txt)
    txt = re.sub(r"ExternalPressure\s+\S+", f"ExternalPressure {pressure_pa}", txt)
    with open(SIM_INPUT, "w") as f:
        f.write(txt)

    shutil.rmtree("Output", ignore_errors=True)
    cmd = ["mpirun", "-np", str(mpi), "raspa"] if mpi > 1 else ["raspa"]
    # 不能用 capture_output=True——OpenMPI mpirun 走 pipe 会卡死，须重定向到文件
    with open("raspa.log", "w") as logf:
        r = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        with open("raspa.log", errors="ignore") as f:
            tail = f.read()[-800:]
        print("[ERR] raspa 失败：", tail, file=sys.stderr)
        return None

    outdir = "Output/System_0"
    if not os.path.isdir(outdir):
        print("[ERR] 无输出目录 Output/System_0", file=sys.stderr)
        return None
    files = [f for f in os.listdir(outdir) if f.endswith(".data")]
    if not files:
        print("[ERR] 无 output_*.data", file=sys.stderr)
        return None
    return parse_component_loadings(os.path.join(outdir, files[-1]))


def parse_component_loadings(path):
    """解析二元 output_*.data，返回 {component_id: avg loading (mol/uc)}。"""
    result = {}
    current = None
    with open(path, errors="ignore") as f:
        for line in f:
            m = re.search(r"^Component\s+(\d+)\s+\((\w+)\)", line)
            if m:
                current = int(m.group(1))
                continue
            if "absolute adsorption" in line and "mol/uc" in line and current is not None:
                m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)\s*\(avg\.\s*([\d.eE+-]+)\)", line)
                if m:
                    result[current] = float(m.group(2))
                else:
                    m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)", line)
                    if m:
                        result[current] = float(m.group(1))
    return result


def stage_local_files():
    for name in LOCAL_FILES:
        src = os.path.join(FRAMEWORK_DIR, name)
        if os.path.isfile(src):
            shutil.copyfile(src, name)
        else:
            print(f"[WARN] 缺 {src}", file=sys.stderr)
    if os.path.isfile(SIM_TEMPLATE):
        shutil.copyfile(SIM_TEMPLATE, SIM_INPUT)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=333.15, help="温度 K")
    ap.add_argument("--pmin", type=float, default=0.1, help="最小压力 MPa")
    ap.add_argument("--pmax", type=float, default=30.0, help="最大压力 MPa")
    ap.add_argument("--npoints", type=int, default=8, help="压力点数")
    ap.add_argument("--monomers", type=int, default=8, help="框架内单体数")
    ap.add_argument("--mpi", type=int, default=1, help="RASPA mpirun -np N")
    ap.add_argument("--out", default="classical_binary_CO2_CH4.csv")
    args = ap.parse_args()

    if not os.path.isfile(os.path.join(FRAMEWORK_DIR, "kerogen.cif")):
        print("[ERR] 缺 Frameworks/kerogen_binary/kerogen.cif，请先运行 setup_binary_gcmc.py", file=sys.stderr)
        sys.exit(1)

    stage_local_files()

    mass_per_uc = args.monomers * MONOMER_MASS_G_MOL
    pressures = [args.pmin + (args.pmax - args.pmin) * i / max(1, args.npoints - 1)
                 for i in range(args.npoints)]

    rows = []
    for p in pressures:
        loadings = run_one_pressure(p * 1e6, args.T, mpi=args.mpi)
        if not loadings:
            rows.append([args.T, p, None, None, None])
            print(f"P={p:.2f} MPa  FAILED")
            continue
        q_co2 = loadings.get(0, 0.0)
        q_ch4 = loadings.get(1, 0.0)
        co2_mmol_g = q_co2 * 1000.0 / mass_per_uc
        ch4_mmol_g = q_ch4 * 1000.0 / mass_per_uc
        # 等摩尔 y=0.5 → S = q_CO2/q_CH4
        sel = co2_mmol_g / ch4_mmol_g if ch4_mmol_g > 1e-12 else float("nan")
        rows.append([args.T, p, q_co2, q_ch4, co2_mmol_g, ch4_mmol_g, sel])
        print(f"P={p:.2f} MPa  CO2={co2_mmol_g:.4f} CH4={ch4_mmol_g:.4f} mmol/g  S(CO2/CH4)={sel:.3f}")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["T_K", "P_MPa", "CO2_mol_uc", "CH4_mol_uc",
                    "CO2_mmol_g", "CH4_mmol_g", "selectivity_CO2_CH4"])
        w.writerows(rows)
    print(f"[OK] 二元等温线已写入 {args.out}（框架质量 {mass_per_uc:.1f} g/mol）")


if __name__ == "__main__":
    main()
