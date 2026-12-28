#!/bin/bash
# =============================================================================
# Type I 对照模型（Ungerer I-A，评审 #8a）全流程：平衡 → 压实 1.2 → GCMC CH4。
# 协议与 II-C 完全一致（equilibrate.lmp / scale_to_density.py / relax_density.in /
# run_isotherm.py），仅换 I-A 结构与分子量（3805.1 g/mol × 8）。
#
# 在 WSL2 下运行：
#   cd /mnt/d/claude\ code/paper/05_Molecular_Simulation_Adsorption/project/classical_gcmc
#   bash run_IA_pipeline.sh
# =============================================================================
set -uo pipefail
# 非交互式 wsl.exe bash 不 source ~/.bashrc，~/.local/bin（lmp/raspa）不在 PATH，
# 这里显式补上（交互式终端里幂等，无副作用）。
export PATH="$HOME/.local/bin:$PATH"
cd "/mnt/d/claude code/paper/05_Molecular_Simulation_Adsorption/project/classical_gcmc" || exit 1

MPIRUN="$(command -v mpirun)"
LMP="$(command -v lmp)"

echo "=== [1/5] LAMMPS 平衡 I-A (NPT 压缩 + 退火) ==="
"$MPIRUN" -np 8 "$LMP" -in equilibrate_IA.lmp > ia_equil.log 2>&1
[ -f kerogen_IA_relaxed.data ] || { echo "[FAIL] equilibrate"; tail -30 ia_equil.log; exit 1; }
echo "[OK] kerogen_IA_relaxed.data"

echo "=== [2/5] 仿射缩放到 1.2 g/cm3 (I-A 3805.1 g/mol) ==="
python3 scale_to_density.py kerogen_IA_relaxed.data --density 1.2 --mass 3805.1 --n 8 \
  --out kerogen_IA_relaxed_1.2.data

echo "=== [3/5] 恒容 NVT 弛豫 (固定盒 1.2 g/cm3) ==="
"$MPIRUN" -np 8 "$LMP" -in relax_density.in \
  -var infile  kerogen_IA_relaxed_1.2.data \
  -var outfile kerogen_IA_relaxed_1.2_relaxed.data > ia_relax.log 2>&1
[ -f kerogen_IA_relaxed_1.2_relaxed.data ] || { echo "[FAIL] relax"; tail -30 ia_relax.log; exit 1; }
echo "[OK] kerogen_IA_relaxed_1.2_relaxed.data"

echo "=== [4/5] 生成 IA cif + 框架目录 ==="
mkdir -p Frameworks/kerogen_IA
python3 lammps_to_raspa_cif.py kerogen_IA_relaxed_1.2_relaxed.data \
  --out Frameworks/kerogen_IA/kerogen.cif
cp Frameworks/kerogen/pseudo_atoms.def \
   Frameworks/kerogen/force_field_mixing_rules.def \
   Frameworks/kerogen/methane.def Frameworks/kerogen_IA/

echo "=== [5/5] CH4 等温线 (I-A 对照) ==="
cp simulation_ch4.input simulation.input
python3 run_isotherm.py --T 333.15 --pmin 0.1 --pmax 30 --npoints 8 \
  --monomers 8 --mass 3805.1 --framework-dir Frameworks/kerogen_IA --mpi 2 \
  --out classical_CH4_IA.csv

echo "[DONE] classical_CH4_IA.csv"
