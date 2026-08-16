#!/usr/bin/env bash
# =============================================================================
# WSL2 (Ubuntu) 内一键装 LAMMPS + RASPA2 + Python 依赖
#
# 前置：你已在 Windows 管理员终端跑过 `wsl --install` 并重启，Ubuntu 首次启动设好账号。
# 运行（在 Ubuntu 终端里）：
#   bash "/mnt/d/claude code/paper/05_Molecular_Simulation_Adsorption/project/setup/wsl2_setup.sh"
#
# 装完会得到两个命令：`lmp`（LAMMPS，MOLECULE 包）和 `raspa`（RASPA2 的 simulate 软链）。
# 之后在 project/ 下跑： bash run_all.sh 8 lmp raspa
# =============================================================================
set -euo pipefail

echo "===== [0/4] 更新 apt + 装依赖 ====="
sudo apt-get update -y
sudo apt-get install -y \
    build-essential gfortran cmake git \
    autoconf automake libtool \
    libopenmpi-dev openmpi-bin \
    python3 python3-pip python3-numpy python-is-python3 \
    ffmpeg

# 本地 bin（软链 lmp/raspa 用）
mkdir -p "$HOME/.local/bin"
case ":$PATH:" in
  *":$HOME/.local/bin:"*) ;;
  *) echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc" ;;
esac
export PATH="$HOME/.local/bin:$PATH"

# ---------------------------------------------------------------------------
echo "===== [1/4] 编译 LAMMPS（stable，MOLECULE 包）====="
if [ -x "$HOME/lammps-src/build/lmp" ]; then
  echo "LAMMPS 已编译，跳过"
else
  if [ ! -d "$HOME/lammps-src" ]; then
    git clone --depth 1 -b stable https://github.com/lammps/lammps.git "$HOME/lammps-src"
  fi
  cd "$HOME/lammps-src"
  mkdir -p build && cd build
  cmake -D CMAKE_BUILD_TYPE=Release \
        -D PKG_MOLECULE=yes \
        -D BUILD_MPI=yes \
        -D BUILD_OMP=yes \
        ../cmake
  cmake --build . -j "$(nproc)"
fi
ln -sf "$HOME/lammps-src/build/lmp" "$HOME/.local/bin/lmp"
echo "lmp -> $HOME/.local/bin/lmp"
"$HOME/.local/bin/lmp" -h 2>&1 | head -3 || true

# ---------------------------------------------------------------------------
echo "===== [2/4] 编译 RASPA2（autotools，simulate→raspa 软链）====="
if [ ! -d "$HOME/raspa2" ]; then
  git clone https://github.com/iRASPA/RASPA2.git "$HOME/raspa2"
fi
cd "$HOME/raspa2"
rm -rf autom4te.cache
mkdir -p m4
aclocal
autoreconf -i
automake --add-missing
autoconf
# GCC 14+/15（Ubuntu 26.04）默认 C23，会导致 RASPA2 编译失败：
#   1. framework.c 里 printf(stderr,...) 类型不匹配（硬错误）；
#   2. 老式 `FOO();` 声明与带原型定义冲突（C23 把 `()` 当 `(void)`）。
# 修：①printf→fprintf；②-std=gnu11（既允许 for(int i) C99 声明，又保留 () 的 K&R 语义）。
#    ⚠ 不要用 -std=gnu89（会反过来拒绝 for(int i) 声明）。
sed -i 's/\bprintf(stderr/fprintf(stderr/' src/framework.c
./configure --prefix="$HOME/raspa2/install" \
    CFLAGS="-O2 -std=gnu11 -Wno-error=incompatible-pointer-types"
make -j "$(nproc)"
make install

# 找 simulate 二进制（RASPA2 版本不同位置略异，robust 搜索）并软链成 raspa
SIM="$(find "$HOME/raspa2" -maxdepth 4 -type f -name simulate 2>/dev/null | head -1)"
if [ -z "$SIM" ]; then
  SIM="$(find "$HOME/raspa2" -maxdepth 4 -type f -executable -name 'simulate*' 2>/dev/null | head -1)"
fi
if [ -n "$SIM" ]; then
  ln -sf "$SIM" "$HOME/.local/bin/raspa"
  echo "raspa -> $SIM"
else
  echo "[WARN] 未自动找到 simulate 二进制，请手动软链："
  echo "       find ~/raspa2 -name simulate -type f"
  echo "       ln -s <上面路径> ~/.local/bin/raspa"
fi

# ---------------------------------------------------------------------------
echo "===== [3/4] Python 依赖（ase，供 lammps_to_raspa_cif / mace 可选）====="
python3 -m pip install --user --upgrade ase numpy 2>&1 | tail -3 || true

# ---------------------------------------------------------------------------
echo "===== [4/4] 完成 ====="
echo "已装：lmp / raspa（软链在 ~/.local/bin，已写入 PATH）"
echo ""
echo "下一步（在 WSL 内，进入项目目录跑三臂）:"
echo '  cd "/mnt/d/claude code/paper/05_Molecular_Simulation_Adsorption/project"'
echo '  bash run_all.sh 8 lmp raspa          # 经典 GCMC + LJ 互验 + 两方对比'
echo '  bash run_all.sh 8 lmp raspa --mace   # 额外 MACE 零样本（需再 pip install mace-torch）'
