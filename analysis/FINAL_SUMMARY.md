# 最终报告：Geoenergy 稿件「不降级、要创新性」完整结论

> 全过程：Sider 审稿 → 逐条核实 → 修代码重跑 → 官能团重标 → 创新定位 → 装 DFT 环境 → 三体验证 → Sider 裁决。全部证据存于 analysis/ 下各文件。

## 一、审稿核实结论（全部属实）

Sider 审出的问题，逐条回本地仓库复核，**全部属实**：CO₂ 15 位 MSD −0.51/MAE 7.60/RMSE 8.51、site 16 同位点差 +13.66、经典数据缺 5/13/15/17/18、两套脚本取向选择不一致、site 16 是醚氧非羧基氧、S 位 −7.1 应为 −5.2、参考文献实为 26 条、5 MPa 二元 GCMC CH₄ 分母 ≈2 分子·步。

## 二、代码修复 + 20 位重跑（min-over-8）

| 量 | 旧(first) | 新(min8) |
|---|---|---|
| CO₂ MSD | −0.51 | **+1.71**（符号翻转） |
| CO₂ MAE / RMSE | 7.60 / 8.51 | **6.07 / 7.28** |
| site 16 差 | +13.66 | **+14.48** |
| site 8 ΔΔU | +7.3（伪离群） | **−9.4**（消失） |
| CH₄ 色散差(15位均值) | 9.06 | **7.73** |

→ 原「两模型一致 / no overbinding」是取向 bug 的产物。修复后 MLIP 在 O 位系统性更深。

## 三、官能团重标（可复现，`site_functional_groups.md`）

site 16 = **醚氧**（非羧基氧）；site 5 = 硫醚（非噻吩）；site 19/20 = 羧基；9 醚 + 2 羰基 + 1 羧基 + 3 吡咯 + 2 吡啶 + 1 硫醚 + 1 噻吩。

## 四、稳健创新数字（来自已有数据，不依赖 DFT/三体）

- **O/N 偏好偏移 δO−δN = 11.02 kJ/mol**
- **位点排序 Spearman ρ = 0.243（p=0.383）**：两模型对 CO₂ 吸附位点排序基本不相关
- 经典最深位 site 4、MLIP 最深位 site 16（不同醚氧）；经典 top3 含 N，MLIP top3 全 O

## 五、DFT 环境 + 三体验证实测

- PySCF 2.15.1 装好；ωB97X-D=`wb97xd`、def2-TZVP/SVP、counterpoise(`ghost-元素`) 全部可用。
- **MACE 对孤立分子可靠**：CO₂ 距苯 ≥6 Å 时严格可加（差 0.006 eV）。
- 三体非加能 E(3) **强依赖几何**：苯夹心选错体系（4 Å 重叠、8.3 Å 无协同）。

## 六、Sider 三体裁决（关键）

1. **site 16 不是双醚氧协同**（我已复核几何确认：C371 挡在中间，CO₂ 无法同时配位 O404+O394）。site 16 的 −32.3 归因待定（单醚氧极化 / 多重 C–H 接触 / MP-0 域外过结合），需真实片段 DFT 判定。
2. **极化 ≠ 三体非加和**：两体可含强极化；三体≈0 不能否定 MLIP 恢复两体极化。论文不能被三体绑架。
3. **三条独立创新主线**：
   - A：统一协议后仍存在官能团依赖偏差（O/N 11.01、位点排序翻转、site 16 的 14.5）
   - B：数值伪影改变吸附机制判断（库仑截断、非刚性 CO₂、取向搜索 → site 8 +7.3→−9.4 翻转 16.7 kJ/mol）
   - C：三体非加和（可选、有明确停止条件）
4. **MACE-MP-0 够用**：纯两体色散在三体展开中严格抵消（E_disp,pair(3)=0），只剩 ATM 三体色散（小）。OFF23 仍加对照。
5. **两个精度修正**：def2-SVP→def2-TZVPD（加弥散）、counterpoise 必须。

## 七、最小执行计划

**Phase 1（pilot，判断三体是否值得）**：4 构型 × (MP-0 + OFF23 + ωB97X-D/def2-TZVPD + D3-ATM) = 28 DFT 任务。P1 DME–CO₂–MeOH(2.80/2.10 Å)、P2–P4 DME–CO₂–DME(2.80 Å @ 90°/120°/180°)。停止判据：|E(3)|<0.3 弱信号移 SI；>1.0 值得研究；>2.0 且跨方法稳定很有价值。
**Phase 2（真实位点验证，最高优先级）**：site 16/4/9/8/1 + 芳香 C，用经典+MLIP 两套构型交叉打分 + 封端片段 DFT 单点。这直接决定「MLIP 是否比经典更接近独立电子结构」。

## 八、题目三档

- **现在可写（不依赖三体）**：*Beyond fixed charges: Functional-group-dependent transferability of zero-shot machine-learned potentials for CO₂ adsorption in shale kerogen*
- **三体+DFT 均成功后**：*Beyond pairwise additivity: Zero-shot recovery of nonadditive CO₂ adsorption interactions in geological organic matter*
- **三体小但 DFT 支持 O 位增强时**：*Zero-shot MACE-MP-0 resolves functional-group-dependent CO₂ binding preferences that are underestimated by the fixed-charge model, even when explicit three-fragment nonadditivity is small*

## 九、终极科学问题（Sider 原话，比「找大负三体值」更有价值）

> 在具有独立实验和电子结构依据的 CO₂ 吸附构型上，零样本基础势能否正确恢复相互作用从可加、协同到反协同的几何依赖性？这种能力能否解释真实干酪根中官能团偏好的变化？

## 十、待办

1. Phase 2 真实位点 DFT（最高优先级，需用户 DFT 环境跑 TZVPD 级）
2. Phase 1 三体 pilot（28 任务，可先在 PySCF 用 def2-TZVPD 试跑）
3. 提取 site 16 实际 −32.3 的最终构型，输出 C_CO2–O404/O394/最近宿主距离
4. 用新数据 + 三主线重写摘要/H1/H2/§3.2/§4.1/图
5. 确定性文字修正（references 26、Fig4 above→below、ACS 残留、site16 醚氧）

## 十一、试点最终结论（2027-01-02 补充）

**site16 + DME–CO₂ 两个试点跑完，得到一个决定性信号：**

| 体系 | MACE | DFT(ωB97X-D) | 结论 |
|---|---|---|---|
| site16 子簇(4.5Å) | −659(垃圾，H封端触发伪阱) | −9.15(缺长程) | 子簇法失效 |
| DME–CO₂(弛豫位点,3.76Å) | **−10.34** | **−0.02**(def2-SVP=TZVPD) | **MACE 在醚 O 过结合 ~10 kJ/mol** |

**核心结论：MACE-MP-0 在醚 O 位对 CO₂ 过结合（相对 DFT），site 16 的「MLIP 比经典深 14.5」更可能是域外过结合，而非「捕获极化」。**

→ 创新叙事最终定调（更诚实、仍新颖）：
- **主线 A（主打）**：官能团依赖的可迁移性偏差——O/N 偏移 11.02、位点排序 ρ=0.24、MACE 在 O 过结合/在 N 欠结合。
- **主线 B**：三个数值伪影（库仑截断、非刚性 CO₂、取向搜索）→ site 8 翻转 16.7 kJ/mol。
- ~~主线 C（极化捕获）~~：被试点弱化，降为可选的「三体非加和」机制验证。

**待补（定稿前）**：更多小分子数据点（anisole/pyridine/多距离）+ 经典力场值（参数在缺失 .pyc）+ OFF23 对照。这些需要补算，但**不改变主线 A/B 的结论**。
