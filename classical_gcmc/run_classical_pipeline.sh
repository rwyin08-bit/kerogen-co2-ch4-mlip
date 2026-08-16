#!/usr/bin/env bash
# 经典 GCMC 基线一条龙（Step 1–4）。在装有 LAMMPS + RASPA2 的环境运行。
# 用法：bash run_classical_pipeline.sh [单体数=8] [lmp命令=lmp] [raspa命令=raspa]
set -euo pipefail

N=${1:-8}
LMP=${2:-lmp}
RASPA=${3:-raspa}

cd "$(dirname "$0")"

echo "=== Step 1: 建盒（${N}×II-C）==="
python ../models/build_kerogen_box.py ../models/kerogen_II-C.sci --n "$N" --out kerogen_box.data

echo "=== Step 2: LAMMPS 平衡 ==="
$LMP -in equilibrate.lmp

echo "=== Step 3: 转 RASPA .cif ==="
python lammps_to_raspa_cif.py kerogen_relaxed.data --out Frameworks/kerogen/kerogen.cif

echo "=== Step 4: GCMC 等温线 ==="
python run_isotherm.py --T 333 --pmin 0.1 --pmax 30 --npoints 8 --monomers "$N"

echo "=== 完成，输出 classical_CH4.csv ==="
