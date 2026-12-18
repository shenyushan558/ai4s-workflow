# 文献计算复现报告：稻秆生物炭施用量、团聚体粒级与微生物群落

## 1. 复现对象与科研文献来源

本复现严格依据公开论文和作者公开数据集执行，没有把论文正文中的结果数值填入统计分析。

| 项目 | 内容 |
| --- | --- |
| 论文 | Effects of rice straw biochar application rates on soil aggregate biogeochemistry and linkages to microbial community structure and enzyme activities |
| 作者 | Jiajun Wu, Zichuan Li, Yong Li, Jiawen Liu, Cheng Liu, Yanjun Chai, Chao Ai, Qaiser Hussain, Marios Drosos, Shengdao Shan |
| 期刊/年份 | Soil and Tillage Research, 2025, 252, 106589 |
| 论文 DOI | 10.1016/j.still.2025.106589 |
| 公开数据 | Mendeley Data, V1, DOI 10.17632/45w4xn6x22.1, CC BY 4.0 |
| 公开数据文件 | 细菌 OTU 表 (5,917,045 bytes); 真菌 OTU 表 (580,717 bytes) |
| 辅助元数据来源 | Wu et al. (2024), Journal of Plant Nutrition and Fertilizers 30(3):457-468, DOI 10.11674/zwyf.2023432（仅用于确认地点、处理、施炭量、作物和团聚体分级） |

两个原始 OTU 文件的 SHA256 已与 Mendeley Data 元数据逐一核对，结果一致；数据许可是 CC BY 4.0。

公开数据集仅提供细菌和真菌 OTU 表，不含全土样品、还田深度、土壤碳组分、酶活、土壤养分、产量或温室气体原始数据。因此，本报告只对可用的微生物—团聚体部分进行统计复现，其余内容在结论矩阵中标记为 `not_tested`。

## 2. 自建 SKILL 的工作流设计

本次调用的技能为 `straw-amendment-mechanism-path`。它在完整版中覆盖“还田深度/有机改良 → 碳组分与团聚体 → 微生物 → 产量/GHG”的机制路径；在本复现中，由于公开数据缺少还田深度、碳组分、产量和 GHG，技能按数据契约自动收缩为“生物炭施用量 → 团聚体粒级 → 微生物多样性、群落与门水平组成”的可检验子工作流，并记录不可检验假设。

技能工作流分为七步：

1. **数据溯源与契约**：核对论文、数据集 DOI、许可和文件哈希；解析 5 处理 × 3 重复 × 4 团聚体粒级的 60 个样本。
2. **预处理与审计**：按 `Kingdom` 过滤、稀疏化、Alpha 多样性计算、门水平相对丰度；运行技能内置 `audit_dataset.py` 检查样本 ID、设计平衡、缺失值、数值范围和异常值。
3. **探索性数据分析**：测序深度覆盖、处理/粒级平衡、Alpha 多样性分布、异常点与离群样本检查。
4. **核心统计检验**：宏团聚体 (`>2 mm`、`0.25-2 mm`) 中合并生物炭 vs NPK 的 Welch 检验、按用量 vs NPK 的 Holm 校正、五处理 ANOVA、门水平 Spearman 趋势。
5. **群落结构与敏感性**：Bray-Curtis 与 Jaccard PERMANOVA、细菌含古菌敏感性分析、各粒级内 PERMANOVA、群落离散度置换检验、PCoA。
6. **可视化**：6 幅主图覆盖数据覆盖、Alpha 多样性、群落 PCoA、重点门、PERMANOVA/离散度和门水平热图。
7. **有证据约束的结论**：按 `supported / partially_supported / inconclusive / not_tested` 生成 `reports/conclusion_matrix.csv`，所有数值均来自 `03_results/`。

## 3. 调用 SKILL 完成复现的过程

### 3.1 项目初始化与原始数据校验

使用技能自带 `create_project_skeleton.py` 建立 `00_raw` 至 `04_figures` 与 `reports` 目录，并从 Mendeley Data 下载两个 OTU 表到 `00_raw/`。哈希校验通过：

| 文件 | 行×列 | 内容 |
| --- | --- | --- |
| bacteria_otu_table.xls | 34137 × 68 | 细菌/古菌 OTU + 7 级分类 + 60 样本 |
| fungus_otu_table.xls | 3298 × 68 | 真菌 OTU + 7 级分类 + 60 样本 |

样本名解析得到 60 个样本、15 个小区（5 处理 × 3 重复），每个处理×粒级组合均有 3 个重复；细菌表无零读数样本，叶绿体/线粒体序列检出数为 0。

处理与粒级映射严格按作者公开数据集和同课题组配套论文解码：

| 代码 | 处理释义 | 生物炭用量 | 样本量 |
| --- | --- | --- | --- |
| CK | 不施肥对照 | 0 t ha-1 | 12 (4 粒级 × 3 重复) |
| NPK | 单施化肥 | 0 t ha-1 | 12 |
| B22.5 (NPK.1B) | NPK + 1% 稻秆生物炭 | 22.5 t ha-1 | 12 |
| B45 (NPK.2B) | NPK + 2% 稻秆生物炭 | 45 t ha-1 | 12 |
| B90 (NPK.4B) | NPK + 4% 稻秆生物炭 | 90 t ha-1 | 12 |

团聚体粒级：`>2 mm` 与 `0.25-2 mm` 为宏团聚体（>0.25 mm），`0.053-0.25 mm` 为微团聚体，`<0.053 mm` 为粉粒+黏粒组分。

### 3.2 预处理、Alpha 多样性与审计

- 细菌主分析过滤为 `Kingdom == Bacteria`：32322 个 OTU；最小/中位/最大测序深度为 54,315/62,708.5/69,835 条 reads，按 54,315 条进行精确超几何稀疏化。
- 真菌主分析过滤为 `Kingdom == Fungi`：3268 个 OTU；最小/中位/最大测序深度为 47,368/65,333.0/84,395 条 reads，按 47,368 条进行精确超几何稀疏化。
- 敏感性分析同时保留 `Bacteria + Archaea`（34137 个 OTU）、未稀疏化 Alpha 多样性和 Jaccard 距离。
- 技能内置审计脚本对细菌元数据表返回 0 个错误、1 个异常值警告（10 条标记）；对真菌元数据表返回 0 个错误、1 个异常值警告（5 条标记）。依据技能规则，未删除任何样本，全部保留并在敏感性分析中报告 NPK.1.2 的影响。

### 3.3 统计分析与可视化执行

- `scripts/01_prepare_microbiome_tables.py`：读取原始 OTU 表、解析设计、稀疏化、计算 Alpha 多样性、门水平相对丰度与群落矩阵。
- `scripts/audit_dataset.py`：技能自带的数据审计脚本，对标准样本表进行预处理/EDA 审计。
- `scripts/02_run_statistics.py`：Welch 检验、ANOVA、Holm/BH 校正、Spearman 趋势、双向/单向 PERMANOVA（1,999 次置换）、离散度检验（999 次置换）、PCoA 与敏感性分析。
- `scripts/03_make_figures.py`：生成 `fig1`–`fig6` 的 PNG 和 PDF 版本及图注。
- `scripts/04_build_report.py`：从结果表自动组装本报告和 `reports/conclusion_matrix.csv`。

## 4. 主要结果

### 4.1 测序覆盖与数据质量

![数据覆盖与稀疏化阈值](../04_figures/fig1_data_coverage.png)

细菌和真菌各 60 个样本均有足够测序深度，稀疏化阈值分别为 54,315 与 47,368 条 reads（图 1）。技能审计标记的低多样性样本 NPK.1.2 在两类群中均较突出，但未删除。

### 4.2 宏团聚体中的微生物 Alpha 多样性

![宏团聚体 Alpha 多样性](../04_figures/fig2_alpha_macroaggregates.png)

| 类群 | 粒级 | 指标 | NPK 均值 | 合并生物炭均值 | 差值 (95% CI) | Welch p | Cohen's d |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Bacteria | >2 mm | Observed OTUs | 3993 | 4390.6 | 397.6 [84.0, 711.1] | 0.0188 | 1.09 |
| Bacteria | >2 mm | Shannon | 6.591 | 6.712 | 0.121 [-0.019, 0.260] | 0.081 | 0.74 |
| Bacteria | 0.25-2 mm | Observed OTUs | 4789.3 | 4780.2 | -9.1 [-819.8, 801.6] | 0.9697 | -0.04 |
| Bacteria | 0.25-2 mm | Shannon | 6.850 | 6.843 | -0.007 [-0.310, 0.296] | 0.9419 | -0.06 |
| Fungi | >2 mm | Observed OTUs | 324.3 | 409.1 | 84.8 [-18.2, 187.7] | 0.0934 | 0.92 |
| Fungi | >2 mm | Shannon | 2.986 | 3.499 | 0.512 [-1.407, 2.431] | 0.405 | 0.98 |
| Fungi | 0.25-2 mm | Observed OTUs | 488 | 496.7 | 8.7 [-148.3, 165.6] | 0.8699 | 0.13 |
| Fungi | 0.25-2 mm | Shannon | 3.919 | 4.080 | 0.160 [-0.904, 1.225] | 0.6493 | 0.41 |

细菌 >2 mm 宏团聚体的 OTU 丰富度在合并生物炭 vs NPK 对比中显著升高（+397.6 OTUs，p=0.0188），但 Shannon 指数仅边缘升高（p=0.081），0.25–2 mm 粒级无差异。单用量对比在 Holm 校正后均不显著（最小校正 p=0.0993）；排除审计标记的 NPK.1.2 后，丰富度结果仍显著（p=0.017）。真菌 >2 mm 粒级的 Shannon 差异方向为正，但区间极宽且不显著（p=0.405），排除 NPK.1.2 后差异消失（p=0.8626）。

### 4.3 群落结构：PERMANOVA、PCoA 与离散度

![细菌和真菌群落 PCoA](../04_figures/fig3_pcoa_community.png)

![PERMANOVA 与离散度诊断](../04_figures/fig5_permanova_dispersion.png)

| 类群/距离 | 处理 (treatment) | 团聚体粒级 (fraction) | 处理 × 粒级交互 | 敏感性 |
| --- | --- | --- | --- | --- |
| Bacteria / Bray-Curtis | R²=0.085; F=1.45; p=0.0095 | R²=0.203; F=4.63; p=0.0005 | R²=0.126; p=1 | Jaccard 处理 p=0.0060；Bacteria+Archaea 处理 p=0.0350 |
| Fungi / Bray-Curtis | R²=0.122; F=2.12; p=0.0005 | R²=0.168; F=3.88; p=0.0005 | R²=0.135; p=0.9975 | Jaccard 处理 p=0.0005 |

两种微生物群落的处理效应和团聚体粒级效应均显著，且粒级解释度高于处理（细菌 20.3% vs 8.5%；真菌 16.8% vs 12.2%），处理×粒级交互均不显著。敏感性分析（Jaccard 距离、细菌含古菌）保持相同方向。

但离散度检查提示必须谨慎解释 PERMANOVA：细菌在 >2 mm、0.25–2 mm 和 0.053–0.25 mm 粒级内处理间离散度不等（置换 p 分别为 0.007、0.001、0.033）；真菌总体及 0.25–2 mm、0.053–0.25 mm、<0.053 mm 粒级离散度差异显著（p=0.024 与 0.001）。因此，群落组成差异可能同时来自群落质心和群落离散度变化。

### 4.4 门水平组成变化

![重点门相对丰度](../04_figures/fig4_focus_phylum_shifts.png)

![门水平群落热图](../04_figures/fig6_phylum_heatmap.png)

| 门 | NPK 均值 (%) | B45 均值 (%) | B45−NPK (百分点) | B45 Welch p | Holm p | 五处理 ANOVA p | Spearman 趋势 p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Proteobacteria | 18.81 | 20.45 | 1.64 | 0.2841 | 0.8522 | 0.7611 | 0.7384 |
| Chloroflexi | 16.60 | 16.18 | -0.41 | 0.8361 | 0.8361 | 0.2312 | 0.0701 |
| Ascomycota | 52.23 | 61.53 | 9.30 | 0.0317 | 0.0952 | 0.0014 | 0.1388 |
| Basidiomycota | 11.25 | 5.57 | -5.68 | 0.0626 | 0.1877 | 0.0308 | 0.2405 |

方向性上，Proteobacteria 与 Ascomycota 在部分生物炭处理中升高，Chloroflexi 与 Basidiomycota 在部分生物炭处理中降低；其中 Ascomycota 的信号最强（ANOVA p=0.0014，B45 较 NPK +9.30 个百分点，名义 Welch p=0.0317，但 Holm 校正 p=0.0952）。对所有丰度 ≥0.1% 的已命名门进行探索性 BH 校正后，只有 Ascomycota 的五处理 ANOVA 通过 FDR（q=0.0081）；B45 对 NPK 的门水平单项对比在 FDR 校正后均不显著。

### 4.5 敏感性分析汇总

| 检验 | 结果 | 解释 |
| --- | --- | --- |
| 细菌含古菌 (Bacteria+Archaea) | 处理 PERMANOVA p=0.035; 粒级 p=0.0005 | 与主分析方向一致 |
| Jaccard 距离 | 细菌处理 p=0.0060；真菌处理 p=0.0005；粒级均 p=0.0005 | 基于存在/缺失的群落差异仍存在 |
| 排除审计标记样本 NPK.1.2 | 细菌 >2 mm 丰富度 p=0.017；真菌 >2 mm Shannon p=0.8626 | 细菌结果稳健；真菌差异对高影响点敏感 |
| 离散度检验 | 多个粒级 p<0.05 | PERMANOVA 需结合离散度解释，不能只归因于质心差异 |

## 5. 与原文摘要主要结论的对照

| 原文摘要主张 | 本次基于公开 OTU 数据的复现结果 | 判定 |
| --- | --- | --- |
| 生物炭较 NPK 显著提高宏团聚体细菌和真菌多样性 | 细菌 >2 mm 丰富度显著提高（p=0.0188），Shannon 边缘升高（p=0.081）；真菌方向为正但不显著（Shannon p=0.405） | partially_supported / 真菌 inconclusive |
| 提高 Proteobacteria 和 Ascomycota，降低 Chloroflexi 和 Basidiomycota | 方向大体一致，仅 Ascomycota 在 B45 下呈部分支持；其余门在合并对比、Holm/FDR 校正或 CLR 敏感性下不稳健 | partially_supported / inconclusive |
| 提高碳/磷循环酶活性，降低 NAG 活性 | 公开数据不含酶活指标 | not_tested |
| Mantel 分析显示 45 t ha-1 关系最紧密 | 公开数据不含酶活/土壤养分指标 | not_tested |
| SEM 显示宏团聚体养分积累关系最复杂，细菌/真菌多样性促进养分积累 | 公开数据不含养分及全土数据，无法拟合该 SEM | not_tested |
| 45 t ha-1 诱导最复杂且连接最紧密的微生物网络 | 仅有 3 个重复/处理×粒级，且缺少全土/养分辅助变量；未做网络复现；B45 的 Ascomycota 最高、Basidiomycota 最低，仅提供弱间接一致性 | not_tested |

## 6. 主要结论与证据边界

1. **细菌宏团聚体丰富度得到部分复现。** 在 >2 mm 大团聚体中，三个生物炭用量合并后较 NPK 显著提高细菌 OTU 丰富度（+397.6 OTUs，95% CI 84.0–711.1，Welch p=0.0188），但 Shannon 指数、0.25–2 mm 粒级和 Holm 校正后的单用量对比未达到显著，因此属于 `partially_supported`。
2. **真菌多样性提高未能在公开数据中确认。** >2 mm 粒级 Shannon 均值升高 0.512，但 95% CI 跨 0（p=0.4050），0.25–2 mm 粒级无差异，且差异受 NPK.1.2 这一高影响样本驱动，故为 `inconclusive`。
3. **群落结构受生物炭处理和团聚体粒级共同影响。** Two-way PERMANOVA 显示处理与粒级均显著，粒级解释度更高，交互不显著；Jaccard 和 Bacteria+Archaea 敏感性分析支持该结论。
4. **门水平变化只有部分方向性支持。** Ascomycota 在 B45 下出现最强升高信号（ANOVA p=0.0014；B45 vs NPK p=0.0317，Holm p=0.0952），Chloroflexi 呈负趋势（Spearman p=0.0701），Proteobacteria 与 Basidiomycota 证据不足；不能把四个门的方向性变化都称为已验证。
5. **群落差异受离散度异质性影响。** 多个粒级中处理间离散度显著不同，因此 PERMANOVA 结果不能只解释为群落质心变化，也不能直接推出特定微生物互作机制。
6. **酶活、养分、Mantel、SEM、网络、还田深度、碳组分、产量与 GHG 均不可用公开 OTU 数据复现。** 这些结论必须回到原始实验数据或作者补充材料验证，本文不对其真实性作支持或否定判断。

## 7. 局限性

- 公开数据仅有 OTU 表，缺少测序平台/引物区域、采样年份、全土样品、环境协变量、酶活、养分、产量和 GHG。
- 每个处理×粒级仅 3 个重复，真菌群落变异大，统计功效和区间精度有限。
- 稀疏化随机种子会影响具体数值的小数位；报告已固定随机种子 20261217，并同时给出未稀疏化和含古菌敏感性结果。
- 相关性/PERMANOVA/SEM 路径不能替代机制实验；本复现将可检验主张与不可检验主张明确分开。

## 8. 项目文件清单

| 路径 | 内容 |
| --- | --- |
| `01_metadata/source_metadata.json` | 论文、公开数据集、许可、文件哈希和配套元数据来源 |
| `01_metadata/analysis-plan.md` | 预注册分析假设、比较和缺失变量 |
| `scripts/audit_dataset.py` | 技能自带的数据审计/EDA 脚本 |
| `02_derived/preprocessing_summary.json` | 过滤、稀疏化与测序深度汇总 |
| `02_derived/audit_bacteria/audit_report.md` | 技能审计脚本输出的细菌数据 EDA/QC 报告 |
| `02_derived/audit_fungi/audit_report.md` | 技能审计脚本输出的真菌数据 EDA/QC 报告 |
| `03_results/` | 全部统计检验、PERMANOVA、PCoA、离散度和敏感性结果 CSV |
| `04_figures/` | fig1–fig6 的 PNG/PDF 与 figure_captions.md |
| `reports/conclusion_matrix.csv` | 技能要求的结论矩阵与判定 |
| `scripts/01_prepare_microbiome_tables.py` | 原始 OTU 表清洗、稀疏化与派生表生成 |
| `scripts/02_run_statistics.py` | 统计分析与敏感性分析 |
| `scripts/03_make_figures.py` | 出版级图件生成 |
| `scripts/04_build_report.py` | 报告和结论矩阵生成 |
| `scripts/run_all.py` | 一键串行重跑全流程 |
| `requirements.txt` | 本复现虚拟环境的精确 Python 依赖版本 |

一键重跑方式（在项目目录中）：

```powershell
.venv\Scripts\python.exe scripts\run_all.py
```

复现完成日期：2026-12-17。全部统计数值由脚本从公开 OTU 数据计算得到；未从论文正文拷贝结果数值。
