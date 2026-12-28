#!/usr/bin/env bash
# 密度敏感性扫描（评审 #1b，修正版）：1.035 / 1.1 / 1.2 / 1.3 g/cm³ × CH4 GCMC。
#
# 修正要点（上一版漏洞）：仿射缩放对分数坐标几何不变，仅缩盒；压缩引入的短键/重叠
# 与人工孔隙必须靠「能量最小化 + 恒容 NVT 弛豫」消除，否则 1.2 点会虚高 5.6×。
# 本版对每个压缩密度（1.1 / 1.3）补 LAMMPS 弛豫（协议与 relax_1.2.in 完全一致），
# 1.035 直接用已 NPT 平衡的 kerogen_relaxed.data，1.2 直接用已弛豫的
# kerogen_relaxed_1.2_relaxed.data（= 已发表 0.178 mmol/g 的框架）。
#
# 在 WSL 下运行：
#   cd /mnt/d/claude\ code/paper/05_Molecular_Simulation_Adsorption/project/classical_gcmc
#   bash density_scan.sh
set -uo pipefail
cd "$(dirname "$0")"
BASE="$(pwd)"
mkdir -p scan

MPIRUN="$(command -v mpirun)"
LMP="$(command -v lmp)"

# ---- 1) 对 1.1 / 1.3 做 仿射缩放 → LAMMPS 弛豫（顺序，各 ~14 min @ 8 procs）----
relax() {
  local density="$1" tag="$2"
  echo "[$(date +%T)] 缩放 $density g/cm³ ..."
  python3 scale_to_density.py kerogen_relaxed.data --density "$density" \
    --out "scan/kerogen_relaxed_${tag}.data" > "scan/scale_${tag}.log" 2>&1 \
    || { echo "SCALE FAIL $density"; exit 1; }
  echo "[$(date +%T)] 弛豫 $density g/cm³ (LAMMPS min + NVT 50ps @ 8 procs) ..."
  "$MPIRUN" -np 8 "$LMP" -in relax_density.in \
    -var infile  "scan/kerogen_relaxed_${tag}.data" \
    -var outfile "scan/kerogen_relaxed_${tag}_relaxed.data" \
    > "scan/relax_${tag}.log" 2>&1 \
    || { echo "RELAX FAIL $density"; tail -20 "scan/relax_${tag}.log"; exit 1; }
  [ -f "scan/kerogen_relaxed_${tag}_relaxed.data" ] \
    || { echo "RELAX OUTPUT MISSING $density"; exit 1; }
}
relax 1.1 1_1
relax 1.3 1_3

# ---- 2) 各密度 → .cif（1.035 / 1.2 复用已验证框架）----
python3 lammps_to_raspa_cif.py kerogen_relaxed.data                --out scan/cif_1_035.cif
python3 lammps_to_raspa_cif.py scan/kerogen_relaxed_1_1_relaxed.data --out scan/cif_1_1.cif
python3 lammps_to_raspa_cif.py kerogen_relaxed_1.2_relaxed.data    --out scan/cif_1_2.cif
python3 lammps_to_raspa_cif.py scan/kerogen_relaxed_1_3_relaxed.data --out scan/cif_1_3.cif

# ---- 3) 每密度独立沙箱并行跑 CH4 等温线（4 × --mpi 2 = 8 核）----
PIDS=()
for D in 1.035 1.1 1.2 1.3; do
  tag="${D/./_}"
  SB="scan/rho_${tag}"
  rm -rf "$SB"; mkdir -p "$SB/Frameworks/kerogen"
  cp "scan/cif_${tag}.cif" "$SB/Frameworks/kerogen/kerogen.cif"
  cp Frameworks/kerogen/pseudo_atoms.def \
     Frameworks/kerogen/force_field_mixing_rules.def \
     Frameworks/kerogen/methane.def "$SB/Frameworks/kerogen/"
  cp simulation_ch4.input "$SB/simulation.input"
  (
    cd "$SB" || exit 1
    python3 "$BASE/run_isotherm.py" --T 333.15 --pmin 0.1 --pmax 30 \
      --npoints 8 --monomers 8 --mpi 2 --out "../classical_CH4_${tag}.csv" \
      > "../run_${tag}.log" 2>&1
  ) &
  PIDS+=($!)
done

rc=0
for p in "${PIDS[@]}"; do
  wait "$p" || rc=1
done
echo "=== ALL 4 DENSITIES DONE (rc=$rc) ==="
exit $rc
