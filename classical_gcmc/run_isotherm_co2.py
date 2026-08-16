#!/usr/bin/env python3
"""
循环运行 RASPA 得到 CO2 吸附等温线（经典力场·带电荷基线）。

前置：已运行 setup_co2_arm.py，产出 Frameworks/kerogen_co2/ 下：
  kerogen.cif（含逐原子 Gasteiger 电荷）/ pseudo_atoms.def / force_field_mixing_rules.def / co2.def

与 run_isotherm.py（CH4）结构一致，仅替换：
  - 分子定义 co2.def（TraPPE 3 位点带电）
  - simulation_co2.input（UseChargesFromCIFFile yes）
  - 框架 kerogen.cif（带电）

用法：
  python run_isotherm_co2.py --T 333 --pmin 0.1 --pmax 30 --npoints 8 --monomers 8
"""

import argparse
import subprocess
import csv
import re
import shutil
import os
import sys

MONOMER_MASS_G_MOL = 3469.6   # Ungerer II-C 单体分子量

SIM_TEMPLATE = "simulation_co2.input"
SIM_INPUT = "simulation.input"     # RASPA 只读 simulation.input
FRAMEWORK_DIR = "Frameworks/kerogen_co2"
LOCAL_FILES = ["pseudo_atoms.def", "force_field_mixing_rules.def", "co2.def", "kerogen.cif"]


def run_one_pressure(pressure_pa, temperature, mpi=1):
    """改写 simulation.input（由 simulation_co2.input 模板铺出）并运行一次 RASPA。"""
    with open(SIM_INPUT) as f:
        txt = f.read()
    txt = re.sub(r"ExternalTemperature\s+\S+", f"ExternalTemperature {temperature}", txt)
    txt = re.sub(r"ExternalPressure\s+\S+", f"ExternalPressure {pressure_pa}", txt)
    with open(SIM_INPUT, "w") as f:
        f.write(txt)

    shutil.rmtree("Output", ignore_errors=True)
    cmd = ["mpirun", "-np", str(mpi), "raspa"] if mpi > 1 else ["raspa"]
    # 注意：不能用 capture_output=True——OpenMPI mpirun 的 stdout 走 pipe 时会卡死
    # （I/O 转发 + pipe 缓冲），须重定向到文件。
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
    return parse_average_loading(os.path.join(outdir, files[-1]))


def parse_average_loading(path):
    """从 RASPA2 output_*.data 解析平均绝对吸附量（molecules/unit cell）。"""
    last = None
    with open(path, errors="ignore") as f:
        for line in f:
            if "absolute adsorption" in line and "mol/uc" in line:
                m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)\s*\(avg\.\s*([\d.eE+-]+)\)", line)
                if m:
                    last = float(m.group(2))
                else:
                    m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)", line)
                    if m:
                        last = float(m.group(1))
    return last


def stage_local_files():
    """把 Frameworks/kerogen_co2/ 的 4 个文件铺到 CWD 供 RASPA 命中，并把 CO2 模板铺成 simulation.input。"""
    for name in LOCAL_FILES:
        src = os.path.join(FRAMEWORK_DIR, name)
        if os.path.isfile(src):
            shutil.copyfile(src, name)
        else:
            print(f"[WARN] 缺 {src}，RASPA 将回退查找", file=sys.stderr)
    # RASPA 只读 simulation.input：由 CO2 模板铺出（覆盖 CH4 的 simulation.input，
    # 如需恢复 CH4 臂，重跑 run_isotherm.py 前先 cp simulation_ch4.input simulation.input）
    if os.path.isfile(SIM_TEMPLATE):
        shutil.copyfile(SIM_TEMPLATE, SIM_INPUT)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=333.15, help="温度 K")
    ap.add_argument("--pmin", type=float, default=0.1, help="最小压力 MPa")
    ap.add_argument("--pmax", type=float, default=30.0, help="最大压力 MPa")
    ap.add_argument("--npoints", type=int, default=8, help="压力点数")
    ap.add_argument("--monomers", type=int, default=8, help="框架内单体数（=建盒时的 --n）")
    ap.add_argument("--mpi", type=int, default=1, help="RASPA 用 mpirun -np N（>1 并行）")
    ap.add_argument("--out", default="classical_CO2.csv")
    args = ap.parse_args()

    if not os.path.isfile(os.path.join(FRAMEWORK_DIR, "kerogen.cif")):
        print("[ERR] 缺 Frameworks/kerogen_co2/kerogen.cif，请先运行 setup_co2_arm.py", file=sys.stderr)
        sys.exit(1)

    stage_local_files()

    mass_per_uc = args.monomers * MONOMER_MASS_G_MOL
    pressures = [args.pmin + (args.pmax - args.pmin) * i / (args.npoints - 1)
                 for i in range(args.npoints)]

    rows = []
    for p in pressures:
        loading = run_one_pressure(p * 1e6, args.T, mpi=args.mpi)
        if loading is None:
            rows.append([args.T, p, None, None])
            print(f"P={p:.2f} MPa  FAILED")
            continue
        mmol_g = loading * 1000.0 / mass_per_uc
        rows.append([args.T, p, loading, mmol_g])
        print(f"P={p:.2f} MPa  loading={loading:.3f} mol/uc  = {mmol_g:.4f} mmol/g")

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["T_K", "P_MPa", "loading_mol_uc", "loading_mmol_g"])
        w.writerows(rows)
    print(f"[OK] 等温线已写入 {args.out}（框架质量 {mass_per_uc:.1f} g/mol = {args.monomers}×II-C）")


if __name__ == "__main__":
    main()
