#!/usr/bin/env bash
# =============================================================================
# RASPA2 在 GCC 14+/15 (Ubuntu 26.04) 下编译失败的修复 + 重编 + 装 raspa 软链
#
# 两个已知问题（都是新版 GCC 默认 C23 导致）：
#   1. framework.c 里 printf(stderr,...) 应写 fprintf(stderr,...)，类型不匹配硬错误；
#   2. 大量 K&R 老式 `FOO();` 声明与带原型定义冲突（C23 把 `()` 当 `(void)`），
#      同时代码里又有 C99 的 `for(int i=...)` 声明（gnu89 反而不允许）。
#   → 正解：CFLAGS 用 -std=gnu11（两者都兼容），并 -Wno-error=incompatible-pointer-types 兜底。
#
# 运行：bash fix_raspa2.sh（在 WSL Ubuntu 内，需已 clone ~/raspa2）
# =============================================================================
set -euo pipefail
cd "$HOME/raspa2"

echo "==> 修 printf(stderr 笔误"
sed -i 's/\bprintf(stderr/fprintf(stderr/' src/framework.c
grep -n 'printf(stderr' src/framework.c | grep -v 'fprintf' || echo "  无残留 standalone printf"

echo "==> 用 gnu11 重新 configure"
./configure --prefix="$HOME/raspa2/install" \
    CFLAGS="-O2 -std=gnu11 -Wno-error=incompatible-pointer-types"

echo "==> make clean + make -j$(nproc)"
make clean >/dev/null 2>&1 || true
make -j"$(nproc)"

echo "==> make install"
make install

echo "==> 软链 simulate -> raspa"
SIM="$(find "$HOME/raspa2" -type f -name simulate 2>/dev/null | head -1)"
if [ -z "$SIM" ]; then
  echo "[ERR] 未找到 simulate 二进制"
  exit 1
fi
mkdir -p "$HOME/.local/bin"
ln -sf "$SIM" "$HOME/.local/bin/raspa"
echo "raspa -> $SIM"
"$HOME/.local/bin/raspa" --help 2>&1 | head -3 || true
echo "==> 完成"
