# AI4S Workflow · 稻秆生物炭微生物群落计算复现

> 《人工智能应用》课程作业：确定真实科研需求 → 自建 SKILL → 调用 SKILL 完成分析 → 发布到 GitHub Pages。

本仓库复现了 Wu et al. (2025) 关于**稻秆生物炭施用量对土壤团聚体微生物群落影响**的核心图表与统计结论，
使用自建 SKILL `straw-amendment-mechanism-path` 驱动完成从数据溯源、审计、统计检验到可视化与证据约束结论的全流程。

- 仓库：<https://github.com/shenyushan558/ai4s-workflow>
- 在线站点：<https://shenyushan558.github.io/ai4s-workflow/>

---

## 1. 真实科研需求

复现对象：

| 项目 | 内容 |
| --- | --- |
| 论文 | Wu et al. (2025), *Soil and Tillage Research*, 252, 106589 |
| 论文 DOI | [10.1016/j.still.2025.106589](https://doi.org/10.1016/j.still.2025.106589) |
| 公开数据 | Mendeley Data V1，细菌/真菌 OTU 表，CC BY 4.0 |
| 数据 DOI | [10.17632/45w4xn6x22.1](https://doi.org/10.17632/45w4xn6x22.1) |
| 辅助元数据 | Wu et al. (2024), DOI [10.11674/zwyf.2023432](https://doi.org/10.11674/zwyf.2023432) |

设计：5 处理（CK、NPK、B22.5、B45、B90）× 3 重复 × 4 团聚体粒级；细菌 60 样本、真菌 60 样本。
原始 OTU 文件 SHA256 与 Mendeley 元数据一致。

**边界**：公开数据仅含 OTU 表，不含全土、还田深度、碳组分、酶活、养分、产量与 GHG 原始数据，
因此是「公开数据可检验部分」的计算复现，其余结论标记 `not_tested`。

## 2. 自建 SKILL

完整定义见 [`skills/straw-amendment-mechanism-path/SKILL.md`](skills/straw-amendment-mechanism-path/SKILL.md)。
覆盖五要素：任务目标、输入数据规范、分析与绘图步骤（七步）、质量检查标准、输出格式，
并附本次调用记录。

## 3. 调用 SKILL 完成分析

分析脚本（`scripts/`）保留在仓库中，可一键重跑：

```bash
pip install -r requirements.txt
python scripts/run_all.py
```

执行顺序：`audit_dataset.py` → `01_prepare_microbiome_tables.py` → `02_run_statistics.py` →
`03_make_figures.py` → `04_build_report.py`。随机种子固定为 `20261217`。

关键结果：
- 细菌 >2 mm 丰富度：合并生物炭 +397.6 OTUs（95% CI 84.0–711.1），p=0.0188 → `partially_supported`
- 真菌多样性：`inconclusive`
- 群落结构（处理 + 粒级）：双向 PERMANOVA 均显著 → `supported`
- Ascomycota（B45）：`partially_supported`；其余重点门 `inconclusive`
- 酶活/SEM/网络/产量/GHG：`not_tested`

完整中文报告见 [`reports/reproduction_report.md`](reports/reproduction_report.md)，
逐条判定见 [`reports/conclusion_matrix.csv`](reports/conclusion_matrix.csv)。

## 4. 可视化与在线访问

首页 `index.html` 提供交互图表（PCoA、Alpha 森林图与柱状图、重点门丰度、PERMANOVA 与离散度），
在浏览器中由真实结果数据绘制，可切换类群/粒级/指标查看。
图表数据由结果 CSV 生成，存放于 `data/data.js`，示例数据在 `data/`。

通过 GitHub Pages 发布：<https://shenyushan558.github.io/ai4s-workflow/>

## 5. 仓库结构

```
ai4s-workflow/
├── index.html                       交互报告主页
├── README.md
├── .nojekyll
├── skills/straw-amendment-mechanism-path/SKILL.md   自建 SKILL 定义
├── scripts/                         分析脚本（6 个）
├── data/                            data.js + 示例/结果数据 CSV
├── reports/                         中文报告 + 结论矩阵
└── assets/                          style.css / app.js
```

数据许可 CC BY 4.0。本仓库内容与代码用于课程作业展示。
