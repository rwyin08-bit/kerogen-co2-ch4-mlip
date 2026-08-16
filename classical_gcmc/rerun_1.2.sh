#!/bin/bash
# =============================================================================
# 1.2 g/cm³ 密度修正后的全量重算（task #21）
#   前置：kerogen_relaxed_1.2_relaxed.data 已由 relax_1.2.in（LAMMPS NVT）产出。
#   在 WSL 下运行（raspa 只在 WSL）：
#     cd /mnt/d/claude\ code/paper/05_Molecular_Simulation_Adsorption/project/classical_gcmc
#     bash rerun_1.2.sh            # 全部（含慢的等温线）
#     bash rerun_1.2.sh --fast     # 只跑转换 + Widom Q_st（快，先验证密度修正）
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"

DATA="kerogen_relaxed_1.2_relaxed.data"
CHARGES="kerogen_II-C_gasteiger.charges"
FAST=0
[ "${1:-}" = "--fast" ] && FAST=1

if [ ! -f "$DATA" ]; then
  echo "[ERR] 缺 $DATA（LAMMPS NVT 弛豫未完成）"
  exit 1
fi

echo "############################################################"
echo "# 1) 无电荷 CH4 .cif（lammps_to_raspa_cif.py）"
echo "############################################################"
python3 lammps_to_raspa_cif.py "$DATA" --out Frameworks/kerogen/kerogen.cif

echo "############################################################"
echo "# 2) 带电 CO2 .cif（setup_co2_arm.py，Gasteiger 电荷）"
echo "############################################################"
python3 setup_co2_arm.py --data "$DATA" --charges "$CHARGES" --raspa-dir Frameworks/kerogen_co2

echo "############################################################"
echo "# 3) CH4 经典 LJ Widom Q_st（验证 251% 高估是否下降）"
echo "############################################################"
python3 ../mlip/widom_henry.py --framework "$DATA" --pot lj --gas ch4 \
  --ninsert 20000 --seed 1 --p-ref 0.1

echo "############################################################"
echo "# 4) CO2 带电经典 Widom Q_st（重确认极化贡献）"
echo "############################################################"
python3 ../analysis/widom_co2_charged.py --data "$DATA" --charges "$CHARGES" \
  --ninsert 20000 --seed 1

if [ "$FAST" = "1" ]; then
  echo "[DONE] --fast 模式结束（转换 + Widom 完成，等温线未跑）"
  exit 0
fi

echo "############################################################"
echo "# 5) CH4 等温线（RASPA GCMC，8 压力点，较慢）"
echo "############################################################"
python3 run_isotherm.py --mpi 8 --out classical_CH4_1.2.csv

echo "############################################################"
echo "# 6) CO2 等温线（RASPA GCMC 带电，8 压力点，较慢）"
echo "############################################################"
python3 run_isotherm_co2.py --mpi 8 --out classical_CO2_1.2.csv

echo "[DONE] 全量重算完成：classical_CH4_1.2.csv / classical_CO2_1.2.csv"
