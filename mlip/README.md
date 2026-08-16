# 零样本 MLIP 对标（阶段 0 · 第二臂）

经典 GCMC 基线（`classical_gcmc/`）之外的第二条对照臂：**直接用零样本通用机器学习势**
（MACE-MP-0 / NEP89 / ORB）算 CH4 吸附，与经典力场、实验三方对比，量化"通用势在页岩
吸附上到底差多少"。

## 为什么要先做零样本（而不是直接精训）

1. **成本最低**：无需 DFT 标注、无需 DP-GEN 采样，下载预训练模型即跑，可立刻产出论文第一张图。
2. **隔离势能的影响**：经典力场（固定电荷 LJ）和 MLIP 用**同一套框架、同一套 Widom 机器**，
   算出的差异只来自势能描述——这正是论文要论证的"经典力场缺极化"的直接证据。
3. **防"误差抵消伪准确"**（项目 README 坑 #1）：只用亨利常数 + 等量吸附热两个独立量核验，
   不看等温线单点吻合。

## 两条路线

| 路线 | 产出 | 成本 | 脚本 |
|---|---|---|---|
| **A. Widom 亨利常数**（首选） | μ_ex、K_H、零覆盖 Q_st | 低（单点能） | `widom_henry.py` |
| **B. 完整等温线**（首选） | 全压力区间吸附量 | 高（MC 采样） | `gcmc_mc.py`（Python，`--pot lj/mace`） |
| B'. 完整等温线（备选） | 全压力区间吸附量 | 高（MC 采样） | `gcmc_mace.lmp`（LAMMPS fix gcmc） |

### 路线 A：Widom 亨利常数（关键验收，先跑这个）

同一套代码、两种势，直接对比：

```bash
# 经典 LJ（纯 numpy，本地可跑，与 RASPA 经典基线互验；--pot lj 读 .data/.xyz）
python widom_henry.py --framework ../classical_gcmc/kerogen_relaxed.data \
    --pot lj --monomers 8 --T 333 --ninsert 2000

# MACE-MP-0 零样本（全原子 CH4，需 mace-torch + ase；--pot mace 读任意 ASE 格式）
python widom_henry.py --framework ../classical_gcmc/Frameworks/kerogen/kerogen.cif \
    --pot mace --model medium --monomers 8 --T 333 --ninsert 500
```

> **框架必须用平衡后的 `kerogen_relaxed.data`（~1.2 g/cm3）**，不是低密度 `kerogen_box.data`。
> 脚本会自动打印密度，<1 g/cm3 会告警。`--pot lj` 直接读 `kerogen_relaxed.data`（含 epsK/sigma）；
> `--pot mace` 需先 `classical_gcmc/lammps_to_raspa_cif.py` 把 `kerogen_relaxed.data` 转 `.cif`
> （含元素符号，ASE 可读）。

输出对照（CH4/干酪根 333 K 参考量级）：

| 量 | 经典 LJ | MACE-MP-0 | 实验/文献 |
|---|---|---|---|
| μ_ex (kJ/mol) | ~ −10 ~ −15 | 待测 | — |
| Q_st (kJ/mol) | 12 ~ 20 | 待测 | 12 ~ 20（含水页岩 12~15，纯干酪根 ~20） |

**判定**：CH4 非极性，经典 LJ 应与 MACE 接近（偏差 < 10% → 工具链正确）。若 MACE 与
经典在 CH4 上就明显偏离，说明二者之一的势或框架有问题，先解决再谈 CO2/H2O。

### 路线 B：完整等温线（Python GCMC，首选）

`gcmc_mc.py` 与 `widom_henry.py` 同一套框架/势，只需 mace-torch + ase（MACE 模式）
或纯 numpy（LJ 模式），**直接产出与 RASPA 同列的 `mlip_CH4_T333.csv`**：

```bash
# 经典 LJ（纯 numpy，本地可跑，独立互验 RASPA 经典 GCMC）
python gcmc_mc.py --framework ../classical_gcmc/kerogen_relaxed.data --pot lj \
    --monomers 8 --T 333 --pmin 0.1 --pmax 30 --npoints 8 --out classical_CH4_lj.csv

# MACE-MP-0 零样本（全原子 CH4 刚体，随机取向；局部区域能算 ΔU，短程势近似）
python gcmc_mc.py --framework ../classical_gcmc/Frameworks/kerogen/kerogen.cif \
    --pot mace --model medium --monomers 8 --T 333 \
    --pmin 0.1 --pmax 30 --npoints 8 --n-eq 5000 --n-prod 50000 --out mlip_CH4_T333.csv
```

输出列 `T_K, P_MPa, loading_mol_uc, loading_mmol_g`，与 `run_isotherm.py` 口径一致。
跑完用 `../analysis/three_way_compare.py` 与经典基线、实验三方对比。

### 路线 B'：完整等温线（LAMMPS fix gcmc，备选）

需要 LAMMPS MACE 包时才用（`gcmc_mc.py` 跑不动或想用 LAMMPS 官方 GCMC）：

```bash
lmp -in gcmc_mace.lmp -var P 1e6      # 逐压力点跑，汇总成等温线
```

输出吸附量由 `f_ads` 向量给出（`f_ads[1]`=插入数，`f_ads[2]`=删除数，净吸附=差）。

## 三种零样本势怎么选

| 势 | 引擎 | 优势 | 注意 |
|---|---|---|---|
| **MACE-MP-0** | ASE / LAMMPS | 生态最好、ASE 集成干净、体相+界面训练广 | 全原子，需转 lammps 格式 |
| **NEP89** | GPUMD | 极快、含多元素 | 需要 GPUMD，ASE 集成弱 |
| **ORB-v3** | ASE | 长程/色散处理好 | 推理较重 |

阶段 0 建议 **MACE-MP-0 为主**（ASE 一条链最顺），NEP89 若时间允许并行验证。

## 安装与转换

```bash
# MACE（含预训练模型）
pip install mace-torch ase

# MACE-MP-0 转 LAMMPS 格式（供 fix gcmc 用）
#   下载 MACE-MP-0.model 后：
python -m mace.calculators.foundations_models --name MACE-MP-0
#   或参考 mace 官方 lammps 转换脚本，产出 MACE-MP-0.model-lammps.pt
```

## 下一步（阶段 1，零样本摸清后）

- 若 MACE 在 CH4 上与经典/实验吻合 → 工具链可信，转入 **CO2/H2O 多组分**（这时
  经典力场因缺极化会系统性低估 CO2 四极-官能团作用，MLIP 的优势才显出来）。
- 若 MACE 偏差大 → 用 DP-GEN（`dpgen_param.json`）+ DFT（`deepmd_input.json` 已备好）
  对 kerogen–气体/气体–气体/水–kerogen 三类相互作用精训。
