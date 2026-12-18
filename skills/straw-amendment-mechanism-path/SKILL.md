---
name: straw-amendment-mechanism-path
version: 1.0.0
description: >
  面向"秸秆/生物炭等有机改良 → 土壤团聚体 → 微生物群落 → 产量与温室气体"
  这一机制链的科研级数据分析与可视化工作流。适用于复现已发表论文的核心图表与统计结论，
  或对本人课题的真实试验/观测数据做系统分析。当输入数据缺少某些变量时，工作流按数据契约
  自动收缩为可检验子工作流，并把不可检验假设如实标记为 not_tested，绝不填充推测结果。
license: CC BY 4.0
---

# SKILL: straw-amendment-mechanism-path

有机改良—团聚体—微生物—产量/GHG 机制路径的证据约束分析工作流。

本技能把一个真实科研问题拆成可复算、可审计、可复核的七个步骤；所有结论必须能被结果表中的数字
追溯，并按四级证据强度判定。它既服务于"复现论文核心图表与统计结论"，也服务于"本人的真实实验数据
系统分析"。

---

## 1. 任务目标 (Objective)

1. 在严格的数据溯源与契约约束下，围绕机制链建立**可检验假设集**。
2. 完成从原始表格到统计结果、出版级图件、中文分析报告的**端到端可重跑流程**。
3. 对每个假设给出**证据约束的结论**：`supported` / `partially_supported` / `inconclusive` / `not_tested`。
4. 明确区分"公开数据可检验部分"与"必须回到原始实验数据才能检验部分"，不越界宣称。

**成功判据**：一键重跑能复现全部结果表与图件；每个结论都能在 `03_results/` 找到对应数值；
不可检验项一律 `not_tested`。

---

## 2. 输入数据规范 (Input Contract)

### 2.1 溯源元数据（必需）
必须随数据提供并核对：
- 论文 DOI、数据集 DOI、版本号、许可协议；
- 原始文件字节数与 SHA256（与数据源元数据逐一核对，不一致即中止）；
- 配套元数据来源（用于确认试验地点、处理、用量、作物、团聚体粒级定义）。

### 2.2 设计编码（必需）
- 处理编码须有字典：如 `CK`(不施肥)、`NPK`(单施化肥)、`B22.5/B45/B90`(NPK+22.5/45/90 t·ha⁻¹ 生物炭)。
- 团聚体粒级须有序定义：`>2 mm`、`0.25–2 mm`(宏团聚体)，`0.053–0.25 mm`(微团聚体)，`<0.053 mm`(粉黏粒)。
- 重复/小区结构须明确（本案例：5 处理 × 3 重复 × 4 粒级）。
- 自变量参考水平、单位 conventions（cm、kg·ha⁻¹、g·kg⁻¹、%（非 0–1 比例））写入数据字典。

### 2.3 表格形态（必需）
- tidy CSV：一行一个分析样本，含 `sample_id`、设计列、响应列；
- 禁止合并表头、单元格脚注、数值列内重复单位文本；
- Excel 多 sheet 须逐 sheet 导出并保留 `sample_id` 用于连接；
- 列名不符时提供 `columns` 映射 JSON，不把两列映射到同一标准列。

### 2.4 标准化字段（推荐，按变量角色选用）
设计类：`sample_id, site, year, season, crop, block, plot, return_depth_cm, amendment_type, amendment_rate`。
响应类：碳组分 `soc_g_kg, poc_g_kg, maoc_g_kg`；团聚体 `mwd_mm, macroaggregate_gt025_pct`；
微生物 `bacterial_shannon, fungal_shannon, bacterial_pcoa1...`、OTU/ASV 特征表与分类表；
酶活 `bg_activity, nag_activity, pho_activity`(记录底物、单位、培养条件)；
产量 `grain_yield_kg_ha`；温室气体 `ch4_flux_mg_c_m2_h, n2o_flux_ug_n_m2_h, gwp_kg_co2eq_ha`。
仅使用实际测得的列；每列一个单位并登记于数据字典。

### 2.5 微生物特征表特殊规范
保留原始 FASTQ、去噪统计、特征/ASV 表、代表序列、分类、系统树与元数据；
记录过滤前后 reads、阴性对照、测序深度与归一化/稀疏化策略；
差异丰度采用组成数据感知方法，预测功能（PICRUSt2/FUNGuild）标注为"预测"而非实测。

---

## 3. 分析与绘图步骤 (Procedure)

> 每一步都产出可被下一步读取的文件；步骤编号与脚本文件名一一对应。

**Step 1 — 数据溯源与契约 (`01_metadata/`)**
核对论文/数据 DOI、许可、文件哈希；解析样本设计，生成 `source_metadata.json`、
`data-contract.md`、`data-dictionary.csv`、`analysis-plan.md`（预注册假设、比较、参考水平、缺失变量）。

**Step 2 — 预处理与审计 (`02_derived/`, `scripts/audit_dataset.py`)**
- 分类过滤（本案例 `Kingdom == Bacteria` / `Kingdom == Fungi`）；
- 按最小测序深度精确超几何稀疏化（本案例细菌 54,315、真菌 47,368 reads）；
- 计算 Alpha 多样性（Observed OTUs / Shannon / Simpson / Pielou / Chao1）与门水平相对丰度、群落矩阵；
- 运行审计脚本检查样本 ID 唯一性、设计平衡、缺失值、数值解析错误、数值范围、稳健 z-score/IQR 离群点；
- **规则**：离群点只标记不删除，保留全部样本，另做排除敏感性分析。

**Step 3 — 探索性数据分析**
检查测序深度覆盖、样本覆盖度、处理×粒级平衡、Alpha 多样性分布、高影响样本；生成 `fig1` 数据覆盖图。

**Step 4 — 处理效应检验 (`03_results/`)**
- 宏团聚体内合并生物炭 vs NPK 的 Welch t 检验（含 95% CI 与 Cohen's d）；
- 单用量 vs NPK 的 Holm 校正；五处理 ANOVA；门水平 Spearman 趋势；组成数据的 CLR 敏感性分析；
- 多个底物/门时补充 BH/FDR 探索性筛查。

**Step 5 — 群落结构与诊断**
- Bray-Curtis 与 Jaccard 距离的双向/单向 PERMANOVA（本案例 1,999 次置换，固定种子 20261217）；
- 各粒级内检验；群落离散度置换检验（999 次）；PCoA 排序；
- 敏感性：细菌含古菌、排除离群样本。
- **规则**：若离散度检验显著，PERMANOVA 差异须同时按质心与离散度解释，不得只归因于群落移动。

**Step 6 — 机制路径建模（按数据可得性收缩）**
- 变量完整：用 piecewiseSEM 或等价方法拟合"有机改良/还田深度 → 碳组分与团聚体 → 微生物 → 产量/GHG"；
- 变量缺失：按 Step 1 数据契约把对应路径标为 `not_tested`，**不强行拟合不存在的路径**；
- 本案例因缺碳组分/酶活/养分/产量/GHG，自动收缩为"生物炭用量 → 团聚体粒级 → 微生物多样性、群落与门水平组成"。

**Step 7 — 可视化与证据约束结论**
- 生成一个中文报告与逐假设结论矩阵；
- 六幅主图：数据覆盖、宏团聚体 Alpha 多样性、群落 PCoA、重点门相对丰度、
  PERMANOVA/离散度诊断、门水平热图（Web 版用 ECharts 交互重绘，数据取自结果 CSV）；
- 每条结论按四级判定，并附 estimate、CI、p、校正 p、稳健性与局限。

---

## 4. 质量检查标准 (Quality Gate)

执行输出前逐项通过，否则不得生成结论：

- [ ] 原始文件 SHA256 与数据源元数据一致；
- [ ] 样本 ID 唯一，处理×粒级设计平衡；
- [ ] 数值列无解析错误，单位与数据字典一致（百分比用 %，非 0–1）；
- [ ] 离群点已标记且未被静默删除，含排除敏感性分析；
- [ ] 稀疏化深度与随机种子已记录，重复运行数值一致；
- [ ] 多重比较已校正（Holm/BH），报告同时给出名义 p 与校正 p；
- [ ] PERMANOVA 报告置换数、种子，并做离散度诊断；
- [ ] 每个结论能在 `03_results/` 追溯到具体数值；
- [ ] 缺失变量对应结论一律 `not_tested`，无推测填充；
- [ ] 一键脚本 `run_all.py` 能从零复算全部结果表与图件。

---

## 5. 输出格式 (Output)

```
00_raw/        原始 OTU 表（只读，不改动）
01_metadata/   analysis-plan.md / data-contract.md / data-dictionary.csv / source_metadata.json
02_derived/    清洗与稀疏化后的样本表、Alpha 多样性、门水平丰度、审计子目录
03_results/    全部统计检验、PERMANOVA、PCoA、离散度、敏感性结果 CSV + analysis_settings.json
04_figures/    fig1–fig6 的 PNG/PDF + figure_captions.md
reports/       reproduction_report.md（中文报告）+ conclusion_matrix.csv（结论矩阵）
```

**结论矩阵字段（固定 schema）**：
`hypothesis_id, hypothesis, endpoint, model_or_contrast, estimate, ci_low, ci_high,
effect_size, p_value, p_adjusted, model_fit, diagnostics, robustness, verdict, claim_text, limitations`

**verdict 取值语义**：
- `supported`：主分析与校正/敏感性均支持；
- `partially_supported`：方向一致但部分条件未达显著或受校正影响；
- `inconclusive`：方向存在但区间跨 0 / 受高影响点驱动 / 校正后不显著；
- `not_tested`：数据缺变量，无法检验。

---

## 6. 本次调用记录（实例：Wu et al. 2025 计算复现）

- **调用技能**：straw-amendment-mechanism-path
- **复现对象**：Wu et al. (2025), Soil and Tillage Research 252:106589；公开数据 Mendeley Data V1,
  DOI 10.17632/45w4xn6x22.1（CC BY 4.0）；辅助元数据 Wu et al. (2024), DOI 10.11674/zwyf.2023432。
- **数据规模**：5 处理 × 3 重复 × 4 粒级；细菌 60 样本（过滤后 32,322 OTU）、真菌 60 样本（3,268 OTU）。
- **工作流收缩**：因公开数据仅含 OTU 表，技能自动收缩为可检验子工作流；酶活/养分/Mantel/SEM/网络/
  还田深度/碳组分/产量/GHG 全部标记 `not_tested`。
- **执行脚本**：`audit_dataset.py` → `01_prepare_microbiome_tables.py` → `02_run_statistics.py` →
  `03_make_figures.py` → `04_build_report.py` → `run_all.py`（一键重跑）。
- **核心判定**：细菌 >2 mm 丰富度 `partially_supported`（+397.6 OTUs, p=0.0188）；真菌多样性 `inconclusive`；
  群落结构（处理+粒级）`supported`；Ascomycota `partially_supported`，其余门 `inconclusive`；
  酶活/SEM/网络等 `not_tested`。
- **随机种子**：20261217。
