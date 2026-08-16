# Ungerer/Collell 2015 干酪根分子结构（已下载）

来源：Materials Design（免费授权下载）
- 页面：`https://www.materialsdesign.com/Publications/ungerer2015`
- 论文：Ungerer P., Collell J., Yiannourakou M., *Molecular modeling of the volumetric
  and thermodynamic properties of kerogen: influence of organic type and maturity*,
  Energy & Fuels 29(1), 91–105 (2015). DOI: `10.1021/ef502154k`

## 文件与组成

| 文件 | 原子数 | 分子式 | 类型 / 成熟度 | H/C | O/C |
|---|---|---|---|---|---|
| `kerogen_I-A.xyz` | 659 | C₂₅₁H₃₈₅O₁₃N₇S₃ | I 型（湖相藻类），未熟 | 1.53 | 0.05 |
| `kerogen_II-A.xyz` | 579 | C₂₅₂H₂₉₄O₂₄N₆S₃ | II 型（海相），未熟 | 1.17 | 0.10 |
| `kerogen_II-B.xyz` | 518 | C₂₃₄H₂₆₃O₁₄N₅S₂ | II 型，生油早期 | 1.12 | 0.06 |
| **`kerogen_II-C.xyz`** | **481** | **C₂₄₂H₂₁₉O₁₃N₅S₂** | **II 型，生油中晚期（页岩气主力）** | **0.90** | **0.05** |
| `kerogen_II-D.xyz` | 292 | C₁₇₅H₁₀₂O₉N₄S₂ | II 型，过熟 | 0.58 | 0.05 |
| `kerogen_III-A.xyz` | 468 | C₂₃₃H₂₀₄O₂₇N₄ | III 型（高等植物/煤系），未熟 | 0.88 | 0.12 |

> **本课题推荐 II-C**（海相页岩、生气中晚期，与龙马溪组/牛蹄塘组页岩气储层成熟度吻合）。

## 格式说明

- `.xyz` 为**单分子坐标**（无周期性边界、无电荷、无力场类型）。
- 罗马数字 = 有机质类型；字母 A/B/C/D = 成熟度递增。
- 每个 `.xyz` 第 2 行注释含完整分子式（如 `C242H219O13N5S2`）。

## 转换与使用

```bash
# 1. 转 LAMMPS data（供 DeePMD / 经典 MD，type_map H=1 C=2 O=3 N=4 S=5）
python ../xyz_to_lammps.py kerogen_II-C.xyz --padding 5.0 --out kerogen_II-C.data

# 2. 或用 ASE 转 mol2 / lammps-data
python -c "from ase.io import read,write; a=read('kerogen_II-C.xyz'); write('kerogen_II-C.mol2',a)"
```

- MLIP（DeePMD/MACE）type_map = {H,C,O,N,S}，无需经验电荷。
- 经典力场（Dreiding/COMPASS/TraPPE）需额外指定各原子类型的电荷。
- 做吸附/孔隙模拟时，需将多个单体放入周期性盒子并做结构优化/平衡（见 `build_kerogen_slit.py`）。

## 原始 .sci 文件

`../kerogen_II-C.sci` 为 MedeA 原始格式（含连接信息），一般无需使用，.xyz 已足够。
