#!/usr/bin/env bash
# =============================================================================
# 阶段 0 三臂对照一条龙（CH4 单组分）
#
# 臂 1 经典 GCMC（RASPA）            → classical_CH4.csv     （完整等温线）
# 臂 2 经典互验（Python LJ GCMC）    → classical_CH4_lj.csv  （独立实现，互验 RASPA）
# 臂 3 零样本 MLIP（MACE-MP-0）      → mlip_CH4_T333.csv     （Widom + GCMC）
# 臂 4 实验（Li 2018 重建）          → 三方/两方对比 + 图
#
# 用法：
#   bash run_all.sh [单体数=8] [lmp命令=lmp] [raspa命令=raspa] [--mace]
#   --mace：额外跑 MACE-MP-0 零样本（Widom + GCMC 等温线，需 mace-torch + ase）
#
# 依赖：LAMMPS、RASPA2、（可选）mace-torch + ase
# 产物：classical_CH4.csv、classical_CH4_lj.csv、henry_summary.csv、
#       mlip_CH4_T333.csv（--mace 时）、three_way_compare.png
# =============================================================================
set -euo pipefail

N=${1:-8}
LMP=${2:-lmp}
RASPA=${3:-raspa}
DO_MACE=0
for a in "$@"; do [ "$a" = "--mace" ] && DO_MACE=1; done

cd "$(dirname "$0")"
DATA=classical_gcmc/kerogen_relaxed.data          # 平衡后 ~1.2 g/cm3（LJ 用）
CIF=classical_gcmc/Frameworks/kerogen/kerogen.cif # 平衡后（MACE/ASE 用）
HENRY=henry_summary.csv
rm -f "$HENRY"

echo "===== [1/5] 臂 1：经典 GCMC（RASPA，建盒→平衡→转cif→等温线）====="
bash classical_gcmc/run_classical_pipeline.sh "$N" "$LMP" "$RASPA"

echo
echo "===== [2/5] 臂 2：Widom 亨利常数（经典 LJ，与 RASPA 互验）====="
python mlip/widom_henry.py --framework "$DATA" --pot lj \
    --monomers "$N" --T 333 --ninsert 2000 --csv "$HENRY"

echo
echo "===== [3/5] 臂 2：独立经典 GCMC（Python LJ，互验 RASPA）====="
python mlip/gcmc_mc.py --framework "$DATA" --pot lj --monomers "$N" --T 333 \
    --pmin 0.1 --pmax 30 --npoints 8 --out classical_CH4_lj.csv

if [ "$DO_MACE" = "1" ]; then
  echo
  echo "===== [4/5] 臂 3：MACE-MP-0 零样本（Widom + GCMC 等温线）====="
  python mlip/widom_henry.py --framework "$CIF" --pot mace --model medium \
      --monomers "$N" --T 333 --ninsert 500 --csv "$HENRY"
  python mlip/gcmc_mc.py --framework "$CIF" --pot mace --model medium \
      --monomers "$N" --T 333 --pmin 0.1 --pmax 30 --npoints 8 \
      --n-eq 5000 --n-prod 50000 --out mlip_CH4_T333.csv
fi

echo
echo "===== [5/5] 臂 4：对比（经典/MLIP vs 实验）====="
if [ -f mlip_CH4_T333.csv ]; then
  python analysis/three_way_compare.py --mlip mlip_CH4_T333.csv \
      --classical classical_CH4.csv \
      --exp data/experimental/CH4_isotherm_reference.csv --plot
else
  python analysis/three_way_compare.py --classical classical_CH4.csv \
      --exp data/experimental/CH4_isotherm_reference.csv --plot
fi

echo
echo "===== 完成 ====="
echo "产物：classical_CH4.csv / classical_CH4_lj.csv（等温线）、"
echo "      $HENRY（亨利常数）、mlip_CH4_T333.csv（--mace 时）、three_way_compare.png"
[ -f "$HENRY" ] && { echo "--- 亨利常数汇总 ---"; cat "$HENRY"; }
