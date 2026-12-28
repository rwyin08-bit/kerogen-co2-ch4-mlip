# ACS Omega 投稿清单（Paragon Plus）

## 本文件夹内容

| 文件 | 用途 | 状态 |
|---|---|---|
| `manuscript_ACS_Omega.md` / `.pdf` | ACS 格式稿件（正文+图+表+参考文献，TOC graphic **不内嵌**、单独上传） | ✅ 已生成 |
| `Supporting_Information.md` / `.pdf` | 支持信息（Table S1 逐位点结合能） | ✅ 已生成 |
| `cover_letter.md` / `.txt` | 投稿信（`.txt` 纯文本版，粘贴到 Paragon Plus 文本框） | ✅ 已生成 |
| `form_fields.txt` | 表单字段（标题/作者/单位/通讯/摘要/关键词/基金/Notes）逐项复制粘贴 | ✅ 已生成 |
| `figures/TOC_graphic.png` | TOC/abstract graphic（结构图 + 关键数字版，单独上传用） | ✅ 已生成 |
| `build_manuscript.py` / `make_TOC_graphic.py` | 生成脚本（可复现） | ✅ |

## 提交前必须由作者填写的占位符

1. **Cover letter**：`[DATE]`、`[EDITOR NAME]`（若知道副主编姓名）。当前用 "Dear Editor" 兜底。
2. **ORCID iD**：两位作者均需在 Paragon Plus 绑定 ORCID，ACS Omega 强烈建议。当前稿件无 ORCID 行。
3. **Associated Content 里的 SI DOI**：已删除占位符 `10.1021/acsomega.XXXXXXX`，当前只写 "available free of charge on the ACS Publications website."（ACS 录用后由编辑部在 proof 阶段补上真实 DOI）。
4. **通讯作者邮箱**：`swzhang189@163.com` 已写入，请确认。

## ACS Omega 特有要求（相对原 Fuel/Elsevier 版已做的改动）

- ✅ 删除 Highlights、Graphical Abstract（ACS 无此格式）
- ✅ "Declaration of Competing Interest" → **Notes**："The authors declare no competing financial interest."
- ✅ "Data Availability" → **Data Availability Statement**
- ✅ "Authorship Statement" → **Author Contributions**（CRediT 式）
- ✅ 新增 **Associated Content** 节指向 SI
- ✅ 摘要压缩到 **248 词**（ACS ≤250 建议，已达标）
- ✅ 正文引用改为**上标编号**（^N^），参考文献列表改为 **(N)** ACS 编号格式
- ✅ 图注关闭 LaTeX 自动编号（`labelformat=empty`），编号只在 caption 内硬编码（Fig. 1/2/3/4/5）
- ✅ TOC/abstract graphic **单独上传**（`figures/TOC_graphic.png`），不内嵌正文（避免占用 figure 计数器）

## 需作者复核的学术/格式细节

1. **参考文献「et al.」**：ACS 规范要求列出全部作者，当前 [9]（Jacobs 等，截断于 Ceder）、[15]（Batatia et al.）用了 "et al."。若严格按 ACS 需补全作者；不补通常也不影响送审，但排版阶段会被要求补全。**所有引用均已 web 核实为真实文献**（含 [15] MACE-MP-0 = *J. Chem. Phys.* 2025, 163, 184110；[25] MACE-OFF = *J. Am. Chem. Soc.* 2025, 147, 17598–17611；[26] RESP/Bayly 1993，本轮新增）。
2. **摘要 248 词**：接近 250 上限，请按最终字数确认（不同计数方式略有差异）。
3. **图分辨率**：正文五图（fig1–fig5）在 analysis/ 下为 300 dpi PNG，已满足 ACS 要求。
4. **TOC graphic**：已改为「干酪根单体结构 + 关键数字」版（左栏 II-C 单体球棍 O/N/S 高亮，右栏 CO₂「fixed-charge ≈ MLIP」/ CH₄「色散缺口 ≈4–9 kJ/mol」），符合 ACS 偏好含结构示意图的 TOC。尺寸 1160×613 px（300 dpi，约 1.9:1），可再微调。
5. **SI 表 S1 的原始数据**：仓库 `mlip/results/hetero_ch4_co2_sites_20.csv`，与 SI 一致，请核对无漂移。

## Paragon Plus 上传映射

| 系统栏目 | 上传/填写 |
|---|---|
| Manuscript | `manuscript_ACS_Omega.pdf` |
| Supporting Information | `Supporting_Information.pdf`（勾选 "Supporting Information for review"） |
| Cover Letter | 粘贴 `cover_letter.md` 正文 |
| TOC/Abstract Graphic | `figures/TOC_graphic.png` |
| Keywords | 稿件内 Keywords（6 个，已符合 5–8 范围） |
| Funding | C/C++ Teaching Team (2024hfujxtd04)；安徽省自然科学基金 (2023AH052821) |
| Suggested Reviewers | 已备于 `审稿人信息.xlsx`（7 位候选，见下方「审稿人」小节），上传前需规范格式 |

## 审稿人（`审稿人信息.xlsx`，Sheet "Suggested Reviewers"）

7 位候选，均来自合肥（USTC + 安徽大学），方向集中在「储层模拟/数值模拟/ML」，**无一位做分子模拟吸附（GCMC/力场）**。上传 Paragon Plus 前建议处理：

1. **方向错配**：本文是「分子模拟吸附 + MLIP」，建议至少补 1–2 位吸附/分子模拟专家（可参考文中 [9] Jacobs、[15] Batatia 方向的真实作者）。
2. **#7 Zhao Lv（脑机接口研究所）明显无关**，且无推荐理由——建议删除或替换。
3. **#1 Youzhi Hao 邮箱 `hyzlvxg@mail.ustc.edu.cn` 是 USTC 学生邮箱后缀**，与 "Dr." 职称矛盾，需核对。
4. **格式**：姓名全小写需首字母大写；序号缺 #4；#7 无 Reason；Ru Li / Guoming Xu 用 163 私人邮箱、需补院系。
5. **地域集中**（可选）：7 位全在合肥、与两作者单位同城，部分期刊会质疑独立性，建议至少 1–2 位外省/海外。

## 已知遗留（与本投稿无关，但建议同步处理）

- 仓库根 `README.md` 仍写着旧标题（"corrects point-charge overbinding"）、旧的 "68.0 overbinding" 结论和 "Fuel (submitted)" 引用——这些是**第三次反转之前**的过时内容，与实际投稿（"validates fixed-charge…"）不一致，建议投稿前单独更新，以免审稿人查看 GitHub 时看到矛盾结论。
