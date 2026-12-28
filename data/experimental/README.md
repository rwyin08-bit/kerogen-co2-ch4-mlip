# 实验数据（阶段 0 三方对比的第三臂）

## 数据来源与可信度

| 来源 | 样品 | 条件 | 具体数值 | 用途 |
|---|---|---|---|---|
| **Li et al. 2018**<br>*Int. J. Coal Geol.* 189, 83–93<br>DOI 10.1016/j.coal.2018.02.020 | **四川盆地分离干酪根**（SCN009/013, SCNS005） | **60 °C**, ≤60 MPa | Langmuir n₀=0.428(SCN009)/0.686(SCN013)/0.562(SCNS005) mmol/g；超额吸附峰在 8–18 MPa | **主数据**（与本模拟的龙马溪组分离干酪根 + 333 K 完全对口） |
| Rexer et al. 2014<br>*Energy & Fuels* 28, 2886–2901 | Posidonia 分离干酪根 | 65 °C, ≤14 MPa | CH4 超额 0.36–0.70 mmol/g @11.5 MPa | 硬锚点（量级核对） |
| Rexer et al. 2013<br>*Energy & Fuels* 27, 3099–3109 | Alum 页岩 | 300–473 K | Q_st = 19.2 ± 0.1 kJ/mol | 等量吸附热参照 |

## CSV 里放的是什么（务必先读）

`CH4_isotherm_reference.csv` 里的 8 个压力点（0.1–30 MPa）是**重建的绝对吸附等温线**：

```
q_abs(P) = n0 · P / (P + PL)，  n0 = 0.428 mmol/g，PL = 2.86 MPa
```

- `n0 = 0.428` 是 **Li et al. 2018 发表的 Langmuir 拟合最大绝对吸附量**（真实数字）；
- `PL = 2.86 MPa` 是 **Li et al. 2018 原文 Table 3 的 0–60 MPa Langmuir 拟合值**（已核实，
  非假设）；0–30 MPa 拟合给出 n₀=0.454、P_L=3.21，对应 K_H 区间 0.141–0.150 mmol g⁻¹ MPa⁻¹。

> 本表已采用 Li et al. 2018 原文 Table 3 报道的 Langmuir 参数（n₀=0.428、P_L=2.86 MPa），
> 亨利区比较无需再数字化原始等温线图；§4.2(i) 把「数字化原图交叉验证低压制斜率」列为可选未来确认项。

## 绝对吸附 vs 超额吸附（超临界 CH4 的关键陷阱）

- **RASPA/模拟输出的是绝对吸附量**（盒内分子数 / 框架质量）。
- **实验天平测的是超额吸附量**（Gibbs excess），需要减去孔隙内体积占据的体相气体。
- 二者关系：`q_excess = q_absolute − ρ_gas · V_pore / m`。
- CH4 在 60 °C 是超临界（T_c = 190.6 K）：<10 MPa 二者接近，>10 MPa 分叉，>20 MPa
  明显偏离（超额吸附先升后降，绝对吸附单调趋平）。

**论文里三方对比前，要么把模拟绝对转超额，要么把实验超额转绝对**——不能直接比。
本表当前给的是绝对吸附（与 RASPA 输出同口径），把这一转换留给下一步（阶段 1）。

## CO2 数据（阶段 1 多组分）

`CO2_isotherm_reference.csv` 已建，但**全部是占位假设值**（n0、PL 均无真实锚点），
见文件头注释。更正一处早前错误：**Li et al. 2018 (IJCG 189) 是纯 CH4 论文**，不含 CO2。

CO2 的正确实验源（待数字化替换占位数据）：
- **Fuel 2018**（DOI 10.1016/j.fuel.2018.08.023）"Absolute adsorption of light hydrocarbons
  and carbon dioxide in shale rock and isolated kerogen"——Vaca Muerta 干酪根，60–120 °C，
  CO2/CH4/C2H6；分离干酪根超额吸附比页岩高 10–15 倍，60 °C 高压下 CO2 超额吸附随压力下降甚至转负。
- **Gasparik et al.**——Posidonia 页岩 CO2 负超额吸附。
- CO2/CH4 选择性 2–10（页岩 60 °C，文献共识）；CO2 等量吸附热干酪根 ~25–30 kJ/mol。

## 含水页岩（阶段 1）

- CH4/CO2 等量吸附热：含水页岩 12–15 kJ/mol vs 干酪根 ~20 kJ/mol。
