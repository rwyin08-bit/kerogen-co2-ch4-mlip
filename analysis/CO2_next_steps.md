# CO₂ 扩展后续步骤（2026-08-15 状态）

> 已完成：零样本 MACE-MP-0 的 CO₂ 位点结合能 + CO₂/CH₄ 位点对比（见 `co2_mlip_results.md`、
> 初稿 §3.3）。本文件记录「CO₂ 经典臂」与阶段 1–3 的明确下一步，供醒来后继续。

## 1. CO₂ 经典臂（带电荷）—— 论文论点补全的关键缺口

**现状**：经典臂全 0 电荷（`classical_gcmc/pseudo_atoms.def` 里 CH4/各干酪根元素 charge 全 0.0），
只对无四极矩的 CH₄ 成立。CO₂ 有四极矩，无电荷的经典 CO₂ 会**人为低估**极性位结合，
无法与 MLIP 公平对比。

**要做**（按顺序）：
1. **给干酪根上电荷**：Gasteiger（OpenBabel）或 DDEC/REPEAT（需 DFT）。
   WSL2 现无 obabel，且 `sudo` 需密码（本会话无法非交互安装）→ 醒来后手动
   `wsl sudo apt-get install -y openbabel`，再 `obabel kerogen.mol -omol2` 取 Gasteiger 电荷。
2. **TraPPE CO₂ 分子定义**（RASPA 内置即可）：3 位点刚性，C=+0.70e/O=−0.35e，C–O=1.16 Å，
   LJ C(27.0 K, 2.80 Å)/O(79.0 K, 3.05 Å)。把 `methane.def` 换为 CO₂ def。
3. **重跑经典 CO₂ 单组分 GCMC + Widom**，得经典 CO₂ Q_st（预期 20–28 kJ/mol，因固定点电荷
   只含静态四极矩、缺极化，应**低于** MLIP 的 31.9）。
4. **对比**：MLIP CO₂ Q_st(31.9) − 经典 CO₂ Q_st = 极化/电荷转移贡献（H1/H3 的直接量化）。

## 2. 阶段 1（色散修正 CHON(S) 势训练）—— 需 DFT

- 方法已在初稿 §3.2 写明（DP-GEN + ωB97X-D/def2-TZVP）。本机无 GPU/DFT，需外部算力。
- 训练产物将替换零样本 MACE，同时补上色散（解决 CH₄ 非极性位低估）与硫覆盖。

## 3. 阶段 2（CO₂/CH₄ 竞争 GCMC）—— 依赖阶段 1 或带电经典臂

- RASPA2 经典基线 vs MLIP 引擎（HULU/MLIP-MC）。亨利常数用 Widom 核对。
- 预期 H1：MLIP 选择性（2–10）系统高于经典；H2：N/S 官能团修正更显著。

## 4. 阶段 3（极化/电荷转移分解）—— 核心卖点

- 把 MLIP 吸附能拆 vdW + 静电(固定点电荷) + 极化/电荷转移(残余)，给出经典给不出的占比。

## 5. 投稿前必须补的实事

- **数字化 Li 2018 图**替换假设 P_L=4.0（`Int. J. Coal Geol.` 189, 83–93, DOI 10.1016/j.coal.2018.02.020）；
  注意 SCN009 是 **I 型过成熟（R₀=2.0–3.5%）** 干酪根，与 II-C 模型有类型差（初稿 §3.7(v) 已交代）。
- 框架密度压实到 ~1.2 g/cm³（当前 1.035，低密度高估 mmol/g）。
