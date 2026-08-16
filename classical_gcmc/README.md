# 经典力场 GCMC 基线（阶段 0 · CH4 单组分）

用 Ungerer II-C 干酪根结构跑通"经典力场 CH4 吸附等温线"，作为三方对照里的经典基线。

## 完整流程（4 步，全部在 HPC/本地装有 RASPA2 + LAMMPS 的环境跑）

```bash
# Step 1 建盒（低密度初始构型，含 Dreiding 键/角/LJ，自包含 LAMMPS data）
cd ../models
python build_kerogen_box.py kerogen_II-C.sci --n 8 --out kerogen_box.data
#   → kerogen_box.data（8×II-C = 3848 原子，盒 ~124.6 Å，密度 ~0.024 g/cm3）

# Step 2 LAMMPS 平衡（能量最小化 → 高温混合 → NPT 压缩到 ~1.2 g/cm3 → 退火）
cd ../classical_gcmc
lmp -in equilibrate.lmp          # 或 mpirun -np N lmp -in equilibrate.lmp
#   → kerogen_relaxed.data（刚性框架，检查 thermo 输出 density 应 ≈ 1.2）

# Step 3 转 RASPA 框架 .cif
python lammps_to_raspa_cif.py kerogen_relaxed.data --out Frameworks/kerogen/kerogen.cif

# Step 4 循环压力跑 GCMC 等温线
python run_isotherm.py --T 333 --pmin 0.1 --pmax 30 --npoints 8 --monomers 8
#   → classical_CH4.csv（T_K, P_MPa, loading_mol_uc, loading_mmol_g）
```

> 说明：Step 2 的平衡可替换为文献已平衡的干酪根盒子（如 Edinburgh DataShare
> DOI 10.7488/ds/3805 的 LAMMPS 现成结构），只要最终产出 `kerogen_relaxed.data` 即可。

## 力场（自包含，位于 `Frameworks/kerogen/`）

| 文件 | 作用 |
|---|---|
| `kerogen.cif` | 框架坐标（由 Step 3 生成，标签 H_ker/C_ker/O_ker/N_ker/S_ker） |
| `pseudo_atoms.def` | 6 个伪原子：CH4 + 干酪根 H/C/O/N/S（质量、无电荷） |
| `force_field_mixing_rules.def` | LJ 参数（TraPPE CH4 + Dreiding 每元素），Lorentz-Berthelot 混合 |
| `methane.def` | CH4 单点联合原子分子定义 |

- **CH4**：TraPPE 联合原子（ε/kB=148 K, σ=3.73 Å，无电荷）。
- **干酪根框架**：Dreiding 每元素 LJ（H 2.846/7.65, C 3.473/47.86, O 3.033/48.16,
  N 3.261/38.95, S 3.590/173.1），**无电荷**。
- `Forcefield Local` = 用框架目录内自定义力场（不是 RASPA 内置 TraPPE）。

## ⚠️ 重要简化（方法验证够用，生产需升级）

1. **无电荷 / 无极化**：CH4 非极性，故经典 LJ 基线对 CH4 是合理近似。这正是论文要论证的
   "经典固定电荷力场缺极化"的对照点——**CO2/H2O（极性/四极）阶段必须补电荷或直接上 MLIP**。
2. **理想气体逸度**：`FugacityCoefficient 1.0`。压力 >10 MPa 建议改用 Peng-Robinson 逸度。
3. **Dreiding 原子类型按元素粗分**：未区分 sp2/sp3/官能团。平衡用的键/角平衡值
   直接从 MOPAC 优化几何自洽求平均，力常数用 Dreiding 默认——对 CH4 吸附的密度/孔隙
   影响有限，但对 CO2/水氢键吸附需要更精细类型。
4. **框架刚性**：GCMC 阶段框架冻结，未考虑吸附诱导骨架形变（干酪根较刚性，通常可接受）。

## 结果验证（阶段 0 验收）

跑完后用 `../analysis/three_way_compare.py` 对照 MLIP 与实验：
- CH4 等量吸附热应落在 12–20 kJ/mol（含水页岩 12–15，纯干酪根 ~20）；
- 经典基线自身量级合理（高压 30 MPa 时 CH4 吸附 ~0.1–0.3 mmol/g 量级）。
