#!/usr/bin/env python3
"""
循环运行 RASPA 得到 CH4 吸附等温线（经典力场基线）。

前置：已在 classical_gcmc/ 目录下，且 Frameworks/kerogen/ 已就绪：
  - kerogen.cif（lammps_to_raspa_cif.py 从 kerogen_relaxed.data 生成）
  - pseudo_atoms.def / force_field_mixing_rules.def / methane.def

流程：
  1. 对每个压力点，改写 simulation.input 的 ExternalPressure；
  2. 调用 raspa（需在 PATH；多核用 mpirun -np N raspa）；
  3. 从 Output/System_0/output_*.data 解析平均绝对吸附量（分子/晶胞）；
  4. 换算 mmol/g 并汇总 CSV。

用法：
  python run_isotherm.py --T 333 --pmin 0.1 --pmax 30 --npoints 8 --monomers 8
"""

import argparse
import subprocess
import csv
import re
import shutil
import os
import sys

MONOMER_MASS_G_MOL = 3469.6   # Ungerer II-C 单体分子量


def run_one_pressure(pressure_pa, temperature, mpi=1):
    """改写 simulation.input 并运行一次 RASPA。返回平均绝对吸附量（分子/晶胞）。"""
    with open("simulation.input") as f:
        txt = f.read()
    txt = re.sub(r"ExternalTemperature\s+\S+", f"ExternalTemperature {temperature}", txt)
    txt = re.sub(r"ExternalPressure\s+\S+", f"ExternalPressure {pressure_pa}", txt)
    with open("simulation.input", "w") as f:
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
    """从 RASPA2 output_*.data 解析平均绝对吸附量（molecules/unit cell）。

    RASPA2 把吸附量写在一行（不是列式表头）：
      absolute adsorption:  38.00000 (avg.  38.00000) [mol/uc],   1.369 [mol/kg], ...
    取 "(avg. ...)" 里的生产期平均（无 avg 时退回第一个数）。注意这里的 [mol/uc]
    实为 [molecules/unit cell]（RASPA 标签沿用 mol/uc）。
    """
    last = None
    with open(path, errors="ignore") as f:
        for line in f:
            if "absolute adsorption" in line and "mol/uc" in line:
                # 输出文件按 PrintEvery 追加多段，第一段是初始 0.000 快照，最后一段才是收敛平均。
                # 遍历到底，保留最后一段的值（优先取 "(avg. ...)" 生产期平均）。
                m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)\s*\(avg\.\s*([\d.eE+-]+)\)", line)
                if m:
                    last = float(m.group(2))
                else:
                    m = re.search(r"absolute adsorption:\s*([\d.eE+-]+)", line)
                    if m:
                        last = float(m.group(1))
    return last


def stage_local_files(src_dir="Frameworks/kerogen"):
    """把 src_dir 里 RASPA 需要的 4 个文件铺到 CWD。

    RASPA2 查找顺序：先 CWD（./pseudo_atoms.def、./methane.def、./kerogen.cif …），
    找不到才回退 $RASPA_DIR/share/raspa/{forcefield,molecules,structures/cif}/。
    本项目力场/分子定义放在 Frameworks/kerogen/，故需复制到 CWD 让其命中。
    """
    for name in ["pseudo_atoms.def", "force_field_mixing_rules.def",
                 "methane.def", "kerogen.cif"]:
        src = os.path.join(src_dir, name)
        if os.path.isfile(src):
            # 用 copyfile 而非 copy：DrvFs（/mnt/d）不支持 chmod，copy 的 copymode 会 PermissionError
            shutil.copyfile(src, name)
        else:
            print(f"[WARN] 缺 {src}，RASPA 将回退到 RASPA_DIR 查找", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=333.15, help="温度 K")
    ap.add_argument("--pmin", type=float, default=0.1, help="最小压力 MPa")
    ap.add_argument("--pmax", type=float, default=30.0, help="最大压力 MPa")
    ap.add_argument("--npoints", type=int, default=8, help="压力点数")
    ap.add_argument("--monomers", type=int, default=8, help="框架内单体数（=建盒时的 --n）")
    ap.add_argument("--mass", type=float, default=MONOMER_MASS_G_MOL,
                    help="单分子质量 g/mol（默认 II-C 3469.6；I-A 3805.1）")
    ap.add_argument("--framework-dir", default="Frameworks/kerogen",
                    help="RASPA 框架目录（I-A 用 Frameworks/kerogen_IA）")
    ap.add_argument("--mpi", type=int, default=1, help="RASPA 用 mpirun -np N（>1 并行）")
    ap.add_argument("--out", default="classical_CH4.csv")
    args = ap.parse_args()

    if not os.path.isfile(os.path.join(args.framework_dir, "kerogen.cif")):
        print(f"[ERR] 缺 {args.framework_dir}/kerogen.cif，请先运行 lammps_to_raspa_cif.py", file=sys.stderr)
        sys.exit(1)

    # RASPA 先查 CWD，把力场/分子/框架文件铺到 CWD 让其命中（否则回退 RASPA_DIR 会找不到）
    stage_local_files(args.framework_dir)

    mass_per_uc = args.monomers * args.mass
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
