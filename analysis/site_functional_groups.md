# 20 个杂原子位点的官能团重标（基于 kerogen_II-C.sci 显式键连接）

生成脚本：`analysis/classify_site_functional_groups.py`（可复现）。
SCI 键级编码：0=单键、1=芳香键、2=双键。

| site | atom(1-based) | el | 官能团 | 相邻原子 |
|------|--------------|----|--------|----------|
| 1 | 18 | N | pyrrolic (N–H) | C16, C17, H19 |
| 2 | 63 | N | pyridinic (芳香 N) | C52, C53 |
| 3 | 72 | O | **ether (C–O–C)** | C30, C67 |
| 4 | 89 | O | **ether (C–O–C)** | C88, C90 |
| 5 | 112 | S | **thioether (脂肪 C–S–C)** | C110, C111 |
| 6 | 133 | N | pyrrolic (N–H) | C131, C132, H134 |
| 7 | 150 | O | carbonyl (C=O) | C149 |
| 8 | 179 | N | pyridinic (芳香 N) | C166, C182 |
| 9 | 203 | O | **ether (C–O–C)** | C185, C204 |
| 10 | 252 | O | **ether (C–O–C)** | C251, C253 |
| 11 | 268 | S | **thiophene (芳香 C–S–C)** | C265, C267 |
| 12 | 289 | N | pyrrolic (N–H) | C287, C288, H299 |
| 13 | 338 | O | **ether (C–O–C)** | C339, C478 |
| 14 | 389 | O | carbonyl (C=O) | C115 |
| 15 | 394 | O | **ether (C–O–C)** | C323, C402 |
| 16 | 404 | O | **ether (C–O–C)** | C274, C371 |
| 17 | 422 | O | **ether (C–O–C)** | C395, C423 |
| 18 | 448 | O | **ether (C–O–C)** | C73, C54 |
| 19 | 472 | O | carboxyl (O–H) | C79, H474 |
| 20 | 473 | O | carboxyl (C=O) | C79 |

## 汇总
- 醚氧 C–O–C：**9 个**（site 3, 4, 9, 10, 13, 15, 16, 17, 18）
- 羰基 C=O（酮/醛）：2 个（site 7, 14）
- 羧基 −COOH：**1 个**（site 19 羟基氧 + site 20 羰基氧，共享 C79）
- 吡咯 N–H：3 个（site 1, 6, 12）
- 吡啶芳香 N：2 个（site 2, 8）
- 硫醚脂肪 S：1 个（site 5）
- 噻吩芳香 S：1 个（site 11）

## 对稿件的直接影响（必须改的结论）
1. **site 16 = 醚氧，不是羧基氧**。手稿 §3.2「global minimum −31.5 kJ/mol at site 16, a carboxyl-type oxygen」、§4.1「enhancement largest at carboxyl-type O sites」、以及用 anisole（甲氧基苯）作为「kerogen O 位点代表」的类比，全部建立在错误前提上。
   - 实际：MLIP 最深 CO₂ 位 site 16（−31.48 kJ/mol）是**醚氧**；增强最大的 site 3（ΔΔU −25.65）、site 10/13/16 全是**醚氧**。
   - 真正的羧基（site 19/20）CO₂ 结合不深（site 19 = −7.76，site 20 = −19.25），不是最深位。
   - anisole 是「甲氧基（醚）」，恰好与醚氧位点对应——这反而说明类比对象选对了，只是手稿把 site 16 误标成了羧基。
2. **site 5 是脂肪硫醚，不是噻吩**。手稿 §3.2 把两个硫都叫「thiophene-S」；只有 site 11 是噻吩。
3. 需要补一张「位点 → 原子号 → 官能团 → 可达性」的完整表（手稿目前完全缺失这一级的数据透明度）。
