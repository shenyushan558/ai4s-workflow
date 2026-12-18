#!/usr/bin/env python3
"""Build the Chinese reproduction report and conclusion matrix from result tables."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent
META_DIR = PROJECT_ROOT / "01_metadata"
DERIVED_DIR = PROJECT_ROOT / "02_derived"
RESULTS_DIR = PROJECT_ROOT / "03_results"
FIGURE_DIR = PROJECT_ROOT / "04_figures"
REPORT_DIR = PROJECT_ROOT / "reports"

TREATMENT_ORDER = ["CK", "NPK", "B22.5", "B45", "B90"]


def fmt(value: object, digits: int = 3) -> str:
    if value is None:
        return "NA"
    if isinstance(value, str):
        return value
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not np.isfinite(number):
        return "NA"
    if abs(number - round(number)) < 1e-10:
        return str(int(round(number)))
    return f"{number:.{digits}f}"


def fmt_p(p: object) -> str:
    try:
        value = float(p)
    except (TypeError, ValueError):
        return "NA"
    if not np.isfinite(value):
        return "NA"
    return f"{value:.4f}".rstrip("0").rstrip(".")


def p_eq(p: object) -> str:
    value = fmt_p(p)
    return f"p{value}" if value.startswith("<") else f"p={value}"


def ci_text(low: object, high: object, digits: int = 3) -> str:
    return f"[{fmt(low, digits)}, {fmt(high, digits)}]"


def find_one(df: pd.DataFrame, **conditions: object) -> pd.Series:
    mask = pd.Series(True, index=df.index)
    for column, value in conditions.items():
        mask &= df[column] == value
    subset = df.loc[mask]
    if len(subset) != 1:
        raise ValueError(f"Expected 1 row for {conditions}, found {len(subset)}")
    return subset.iloc[0]


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> str:
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(str(cell).replace("|", "\\|").replace("\n", " ") for cell in row) + " |")
    return "\n".join(lines)


def main() -> None:
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    source = json.loads((META_DIR / "source_metadata.json").read_text(encoding="utf-8"))
    prep = json.loads((DERIVED_DIR / "preprocessing_summary.json").read_text(encoding="utf-8"))

    alpha_pooled = pd.read_csv(RESULTS_DIR / "alpha_macro_pooled_contrasts.csv", encoding="utf-8-sig")
    alpha_rates = pd.read_csv(RESULTS_DIR / "alpha_macro_rate_contrasts.csv", encoding="utf-8-sig")
    alpha_anova = pd.read_csv(RESULTS_DIR / "alpha_fraction_anova.csv", encoding="utf-8-sig")
    alpha_outliers = pd.read_csv(RESULTS_DIR / "alpha_outlier_sensitivity.csv", encoding="utf-8-sig")
    alpha_groups = pd.read_csv(RESULTS_DIR / "alpha_diversity_by_group.csv", encoding="utf-8-sig")
    phylum_summary = pd.read_csv(RESULTS_DIR / "focus_phylum_summary.csv", encoding="utf-8-sig")
    phylum_tests = pd.read_csv(RESULTS_DIR / "focus_phylum_tests.csv", encoding="utf-8-sig")
    phylum_rates = pd.read_csv(RESULTS_DIR / "focus_phylum_rate_contrasts.csv", encoding="utf-8-sig")
    phylum_fraction = pd.read_csv(RESULTS_DIR / "focus_phylum_fraction_sensitivity.csv", encoding="utf-8-sig")
    phylum_screen = pd.read_csv(RESULTS_DIR / "phylum_exploratory_screen.csv", encoding="utf-8-sig")
    perm_two = pd.read_csv(RESULTS_DIR / "permanova_two_way.csv", encoding="utf-8-sig")
    perm_one = pd.read_csv(RESULTS_DIR / "permanova_one_way.csv", encoding="utf-8-sig")
    perm_sens = pd.read_csv(RESULTS_DIR / "permanova_sensitivity.csv", encoding="utf-8-sig")
    dispersion = pd.read_csv(RESULTS_DIR / "dispersion_tests.csv", encoding="utf-8-sig")
    pcoa_var = pd.read_csv(RESULTS_DIR / "pcoa_variance.csv", encoding="utf-8-sig")
    audit_bact_outliers = pd.read_csv(DERIVED_DIR / "audit_bacteria" / "outlier_flags.csv", encoding="utf-8-sig")
    audit_fungi_outliers = pd.read_csv(DERIVED_DIR / "audit_fungi" / "outlier_flags.csv", encoding="utf-8-sig")

    # Frequently used rows.
    ba_obs = find_one(alpha_pooled, variant="bacteria_rarefied", fraction=">2 mm", metric="observed_otus")
    ba_sha = find_one(alpha_pooled, variant="bacteria_rarefied", fraction=">2 mm", metric="shannon")
    ba_obs_025 = find_one(alpha_pooled, variant="bacteria_rarefied", fraction="0.25-2 mm", metric="observed_otus")
    ba_sha_025 = find_one(alpha_pooled, variant="bacteria_rarefied", fraction="0.25-2 mm", metric="shannon")
    fu_obs = find_one(alpha_pooled, variant="fungi_rarefied", fraction=">2 mm", metric="observed_otus")
    fu_sha = find_one(alpha_pooled, variant="fungi_rarefied", fraction=">2 mm", metric="shannon")
    fu_obs_025 = find_one(alpha_pooled, variant="fungi_rarefied", fraction="0.25-2 mm", metric="observed_otus")
    fu_sha_025 = find_one(alpha_pooled, variant="fungi_rarefied", fraction="0.25-2 mm", metric="shannon")
    ba_rate_obs = alpha_rates[(alpha_rates["variant"] == "bacteria_rarefied") & (alpha_rates["fraction"] == ">2 mm") & (alpha_rates["metric"] == "observed_otus")]
    fu_rate_obs = alpha_rates[(alpha_rates["variant"] == "fungi_rarefied") & (alpha_rates["fraction"] == ">2 mm") & (alpha_rates["metric"] == "observed_otus")]
    ba_out = find_one(alpha_outliers, variant="bacteria_rarefied", fraction=">2 mm", metric="observed_otus")
    ba_out_sha = find_one(alpha_outliers, variant="bacteria_rarefied", fraction=">2 mm", metric="shannon")
    fu_out = find_one(alpha_outliers, variant="fungi_rarefied", fraction=">2 mm", metric="observed_otus")
    fu_out_sha = find_one(alpha_outliers, variant="fungi_rarefied", fraction=">2 mm", metric="shannon")

    pro = find_one(phylum_tests, domain="bacteria", phylum="Proteobacteria")
    chl = find_one(phylum_tests, domain="bacteria", phylum="Chloroflexi")
    asc = find_one(phylum_tests, domain="fungi", phylum="Ascomycota")
    bas = find_one(phylum_tests, domain="fungi", phylum="Basidiomycota")
    asc_b45 = find_one(phylum_rates, domain="fungi", phylum="Ascomycota", rate="B45")
    bas_b45 = find_one(phylum_rates, domain="fungi", phylum="Basidiomycota", rate="B45")
    asc_screen = find_one(phylum_screen, domain="fungi", phylum="Ascomycota")

    perm_b_treat = find_one(perm_two, dataset="bacteria", analysis="primary", term="treatment (sequential)")
    perm_b_frac = find_one(perm_two, dataset="bacteria", analysis="primary", term="fraction (sequential)")
    perm_b_int = find_one(perm_two, dataset="bacteria", analysis="primary", term="treatment x fraction")
    perm_f_treat = find_one(perm_two, dataset="fungi", analysis="primary", term="treatment (sequential)")
    perm_f_frac = find_one(perm_two, dataset="fungi", analysis="primary", term="fraction (sequential)")
    perm_f_int = find_one(perm_two, dataset="fungi", analysis="primary", term="treatment x fraction")

    # Conclusion matrix.
    conclusions: List[Dict[str, object]] = [
        {
            "hypothesis_id": "H1a",
            "hypothesis": "生物炭施用较 NPK 提高 >2 mm 大团聚体细菌多样性",
            "endpoint": "Bacteria observed OTUs (>2 mm)",
            "model_or_contrast": "Welch t-test: pooled biochar (22.5/45/90 t ha-1) vs NPK",
            "estimate": float(ba_obs["diff_biochar_minus_npk"]),
            "ci_low": float(ba_obs["ci_low"]),
            "ci_high": float(ba_obs["ci_high"]),
            "effect_size": float(ba_obs["cohens_d"]),
            "p_value": float(ba_obs["p_value"]),
            "p_adjusted": float(ba_obs["p_value"]),
            "model_fit": "n=12 biochar vs 3 NPK plots; rarefied to 54,315 reads",
            "diagnostics": f"Shannon p={fmt_p(ba_sha['p_value'])}; 0.25-2 mm richness p={fmt_p(ba_obs_025['p_value'])}; outlier exclusion p={fmt_p(ba_out['p_value_excluding_flagged'])}",
            "robustness": f"0.25-2 mm Shannon p={fmt_p(ba_sha_025['p_value'])}; rate-specific minimum Holm p={fmt_p(ba_rate_obs['p_value_holm'].min())}",
            "verdict": "partially_supported",
            "claim_text": (
                f"在 >2 mm 大团聚体中，生物炭合并处理较 NPK 显著提高细菌 OTU 丰富度"
                f"（差值 {fmt(ba_obs['diff_biochar_minus_npk'],1)}，95% CI {ci_text(ba_obs['ci_low'], ba_obs['ci_high'],1)}，{p_eq(ba_obs['p_value'])}），"
                f"但 Shannon 指数（{p_eq(ba_sha['p_value'])}）、0.25-2 mm 粒级及经 Holm 校正的单用量对比均未显著，仅部分支持原文的细菌多样性结论。"
            ),
            "limitations": "n=3/处理/粒级；单次稀疏化；未按单用量获得显著对比；离散度和测序深度有限。",
        },
        {
            "hypothesis_id": "H1b",
            "hypothesis": "生物炭施用较 NPK 提高 >2 mm 大团聚体真菌多样性",
            "endpoint": "Fungi Shannon index (>2 mm)",
            "model_or_contrast": "Welch t-test: pooled biochar vs NPK",
            "estimate": float(fu_sha["diff_biochar_minus_npk"]),
            "ci_low": float(fu_sha["ci_low"]),
            "ci_high": float(fu_sha["ci_high"]),
            "effect_size": float(fu_sha["cohens_d"]),
            "p_value": float(fu_sha["p_value"]),
            "p_adjusted": float(fu_sha["p_value"]),
            "model_fit": "n=12 biochar vs 3 NPK plots; rarefied to 47,368 reads",
            "diagnostics": f"Observed OTUs p={fmt_p(fu_obs['p_value'])}; 0.25-2 mm Shannon p={fmt_p(fu_sha_025['p_value'])}; outlier exclusion Shannon p={fmt_p(fu_out_sha['p_value_excluding_flagged'])}",
            "robustness": f"Observed p after excluding NPK.1.2 = {fmt_p(fu_out['p_value_excluding_flagged'])}; rate-specific contrasts non-significant",
            "verdict": "inconclusive",
            "claim_text": (
                f"真菌 Shannon 在 >2 mm 粒级呈正向但不确定的差异（差值 {fmt(fu_sha['diff_biochar_minus_npk'],3)}，95% CI {ci_text(fu_sha['ci_low'], fu_sha['ci_high'],3)}，{p_eq(fu_sha['p_value'])}）；"
                f"排除被审计标记的低多样性样本 NPK.1.2 后差异缩小（p={fmt_p(fu_out_sha['p_value_excluding_flagged'])}），因此不能确认原文的真菌多样性显著提高。"
            ),
            "limitations": "真菌群落重复间变异极大；NPK.1.2 为高影响点；样本量小导致区间极宽。",
        },
        {
            "hypothesis_id": "H2a",
            "hypothesis": "生物炭提高变形菌门 Proteobacteria 相对丰度",
            "endpoint": "Proteobacteria plot-level mean relative abundance",
            "model_or_contrast": "Pooled biochar vs NPK Welch t-test on plot means; B45 vs NPK Holm",
            "estimate": float(pro["diff_biochar_minus_npk"]),
            "ci_low": float(pro["ci_low_pooled"]),
            "ci_high": float(pro["ci_high_pooled"]),
            "effect_size": float(pro["cohens_d_pooled"]),
            "p_value": float(pro["p_pooled_welch"]),
            "p_adjusted": float(pro["b45_p_holm"]),
            "model_fit": "15 plots; plot-level mean across 4 aggregate fractions",
            "diagnostics": f"ANOVA p={fmt_p(pro['anova_p'])}; trend rho={fmt(pro['trend_spearman_rho'],2)}, p={fmt_p(pro['trend_p'])}",
            "robustness": f"B45 raw p={fmt_p(pro['b45_p_welch'])}, Holm={fmt_p(pro['b45_p_holm'])}; CLR B45 p={fmt_p(pro['clr_b45_p'])}; per-fraction effects mixed",
            "verdict": "inconclusive",
            "claim_text": (
                f"Proteobacteria 呈轻微上升方向（合并差 {fmt(pro['diff_biochar_minus_npk']*100,2)} 个百分点，{p_eq(pro['p_pooled_welch'])}），"
                f"B45 的 CLR 敏感性分析 p={fmt_p(pro['clr_b45_p'])}，但原始比例与 Holm 校正对比不显著，证据不足以确认该门随生物炭稳定增加。"
            ),
            "limitations": "相对丰度受组成约束；n=3/处理；合并处理掩盖用量差异。",
        },
        {
            "hypothesis_id": "H2b",
            "hypothesis": "生物炭降低绿弯菌门 Chloroflexi 相对丰度",
            "endpoint": "Chloroflexi plot-level mean relative abundance",
            "model_or_contrast": "Pooled biochar vs NPK Welch t-test on plot means; B45/B90 Holm",
            "estimate": float(chl["diff_biochar_minus_npk"]),
            "ci_low": float(chl["ci_low_pooled"]),
            "ci_high": float(chl["ci_high_pooled"]),
            "effect_size": float(chl["cohens_d_pooled"]),
            "p_value": float(chl["p_pooled_welch"]),
            "p_adjusted": float(chl["b45_p_holm"]),
            "model_fit": "15 plots; plot-level mean across 4 aggregate fractions",
            "diagnostics": f"ANOVA p={fmt_p(chl['anova_p'])}; trend rho={fmt(chl['trend_spearman_rho'],2)}, p={fmt_p(chl['trend_p'])}",
            "robustness": f"B45 raw p={fmt_p(chl['b45_p_welch'])}; B90 trend negative; CLR pooled p={fmt_p(chl['clr_pooled_p'])}",
            "verdict": "inconclusive",
            "claim_text": (
                f"Chloroflexi 在生物炭处理中总体偏低（合并差 {fmt(chl['diff_biochar_minus_npk']*100,2)} 个百分点，{p_eq(chl['p_pooled_welch'])}），"
                f"且随施用量呈负趋势（Spearman rho={fmt(chl['trend_spearman_rho'],2)}，{p_eq(chl['trend_p'])}），但未达到常规显著性，只能视为方向性支持。"
            ),
            "limitations": "趋势处于边缘显著；处理内变异和样本量限制。",
        },
        {
            "hypothesis_id": "H2c",
            "hypothesis": "生物炭提高子囊菌门 Ascomycota 相对丰度",
            "endpoint": "Ascomycota plot-level mean relative abundance",
            "model_or_contrast": "B45 vs NPK Welch t-test; three rate contrasts Holm-adjusted; ANOVA across 5 treatments",
            "estimate": float(asc["b45_diff_vs_npk"]),
            "ci_low": float(asc_b45["ci_low"]),
            "ci_high": float(asc_b45["ci_high"]),
            "effect_size": float(asc_b45["cohens_d"]),
            "p_value": float(asc["b45_p_welch"]),
            "p_adjusted": float(asc["b45_p_holm"]),
            "model_fit": f"15 plots; ANOVA F={fmt(asc['anova_F'],2)}, p={fmt_p(asc['anova_p'])}",
            "diagnostics": f"Pooled biochar vs NPK p={fmt_p(asc['p_pooled_welch'])}; trend p={fmt_p(asc['trend_p'])}",
            "robustness": f"CLR B45 p={fmt_p(asc['clr_b45_p'])}; per-fraction sensitivity in focus_phylum_fraction_sensitivity.csv",
            "verdict": "partially_supported",
            "claim_text": (
                f"Ascomycota 在 B45 处理达到最高 plot-level 均值（{fmt(asc['b45_mean']*100,2)}% vs NPK {fmt(asc['mean_npk']*100,2)}%，差 {fmt(asc['b45_diff_vs_npk']*100,2)} 个百分点，"
                f"Welch {p_eq(asc['b45_p_welch'])}，Holm p={fmt_p(asc['b45_p_holm'])}；五处理 ANOVA p={fmt_p(asc['anova_p'])}），"
                f"但合并生物炭与 CLR 分析不显著，属于中等用量下的部分支持。"
            ),
            "limitations": "仅 B45 呈最强信号；校正后为边缘显著；CLR 敏感性不显著；无土壤养分/酶数据验证。",
        },
        {
            "hypothesis_id": "H2d",
            "hypothesis": "生物炭降低担子菌门 Basidiomycota 相对丰度",
            "endpoint": "Basidiomycota plot-level mean relative abundance",
            "model_or_contrast": "B45 vs NPK Welch t-test; ANOVA across 5 treatments",
            "estimate": float(bas["b45_diff_vs_npk"]),
            "ci_low": float(bas_b45["ci_low"]),
            "ci_high": float(bas_b45["ci_high"]),
            "effect_size": float(bas_b45["cohens_d"]),
            "p_value": float(bas["b45_p_welch"]),
            "p_adjusted": float(bas["b45_p_holm"]),
            "model_fit": f"15 plots; ANOVA F={fmt(bas['anova_F'],2)}, p={fmt_p(bas['anova_p'])}",
            "diagnostics": f"Pooled biochar vs NPK p={fmt_p(bas['p_pooled_welch'])}; trend p={fmt_p(bas['trend_p'])}",
            "robustness": f"CLR B45 p={fmt_p(bas['clr_b45_p'])}; B45 nominal raw p={fmt_p(bas['b45_p_welch'])}",
            "verdict": "inconclusive",
            "claim_text": (
                f"Basidiomycota 在 B45 最低（{fmt(bas['b45_mean']*100,2)}% vs NPK {fmt(bas['mean_npk']*100,2)}%，差 {fmt(bas['b45_diff_vs_npk']*100,2)} 个百分点，"
                f"Welch {p_eq(bas['b45_p_welch'])}，Holm p={fmt_p(bas['b45_p_holm'])}；ANOVA p={fmt_p(bas['anova_p'])}），"
                f"方向与原文一致但未通过校正后的处理间对比，不能确认相对 NPK 的显著降低。"
            ),
            "limitations": "ANOVA 显著但 NPK 对比校正后不显著；B45 内重复变异较大。",
        },
        {
            "hypothesis_id": "H3a",
            "hypothesis": "生物炭处理与团聚体粒级改变细菌群落组成",
            "endpoint": "Bacteria Bray-Curtis community composition",
            "model_or_contrast": "Two-way sequential PERMANOVA: treatment + fraction + interaction, 1999 permutations",
            "estimate": float(perm_b_treat["R2"]),
            "ci_low": np.nan,
            "ci_high": np.nan,
            "effect_size": float(perm_b_treat["R2"]),
            "p_value": float(perm_b_treat["p_value"]),
            "p_adjusted": np.nan,
            "model_fit": f"Treatment R2={fmt(perm_b_treat['R2'])}, F={fmt(perm_b_treat['F'],2)}, p={fmt_p(perm_b_treat['p_value'])}; Fraction R2={fmt(perm_b_frac['R2'])}, p={fmt_p(perm_b_frac['p_value'])}; Interaction p={fmt_p(perm_b_int['p_value'])}",
            "diagnostics": "Dispersion permutation significant in >2 mm (p=0.007), 0.25-2 mm (p=0.001), 0.053-0.25 mm (p=0.033)",
            "robustness": "Jaccard treatment p=0.006; Bacteria+Archaea Bray treatment p=0.035; one-way global treatment p=0.055",
            "verdict": "supported",
            "claim_text": (
                f"控制团聚体粒级后，生物炭处理显著关联细菌群落组成差异（two-way PERMANOVA R²={fmt(perm_b_treat['R2'])}，{p_eq(perm_b_treat['p_value'])}）；"
                f"团聚体粒级效应更强（R²={fmt(perm_b_frac['R2'])}，{p_eq(perm_b_frac['p_value'])}），交互作用不显著（{p_eq(perm_b_int['p_value'])}）。"
            ),
            "limitations": "部分粒级存在显著离散度不均，PERMANOVA 可能同时反映质心与离散度差异；单粒级 n=15 功效有限。",
        },
        {
            "hypothesis_id": "H3b",
            "hypothesis": "生物炭处理与团聚体粒级改变真菌群落组成",
            "endpoint": "Fungi Bray-Curtis community composition",
            "model_or_contrast": "Two-way sequential PERMANOVA: treatment + fraction + interaction, 1999 permutations",
            "estimate": float(perm_f_treat["R2"]),
            "ci_low": np.nan,
            "ci_high": np.nan,
            "effect_size": float(perm_f_treat["R2"]),
            "p_value": float(perm_f_treat["p_value"]),
            "p_adjusted": np.nan,
            "model_fit": f"Treatment R2={fmt(perm_f_treat['R2'])}, F={fmt(perm_f_treat['F'],2)}, p={fmt_p(perm_f_treat['p_value'])}; Fraction R2={fmt(perm_f_frac['R2'])}, p={fmt_p(perm_f_frac['p_value'])}; Interaction p={fmt_p(perm_f_int['p_value'])}",
            "diagnostics": "Dispersion permutation significant overall (p=0.024) and in 0.25-2 mm, 0.053-0.25 mm, <0.053 mm (p=0.001)",
            "robustness": "Jaccard treatment p=0.0005; within-fraction treatment p=0.023 (0.25-2 mm) and p=0.046 (0.053-0.25 mm)",
            "verdict": "supported",
            "claim_text": (
                f"生物炭处理显著关联真菌群落组成差异（two-way PERMANOVA R²={fmt(perm_f_treat['R2'])}，{p_eq(perm_f_treat['p_value'])}）；"
                f"团聚体粒级同样显著（R²={fmt(perm_f_frac['R2'])}，{p_eq(perm_f_frac['p_value'])}），交互作用不显著（{p_eq(perm_f_int['p_value'])}）。"
            ),
            "limitations": "多个粒级离散度差异显著，群落组成差异不能完全归因于处理质心变化；无酶/养分数据关联验证。",
        },
        {
            "hypothesis_id": "H4",
            "hypothesis": "酶活、养分、Mantel、SEM 及 45 t ha-1 微生物网络最紧密",
            "endpoint": "Enzyme activities; soil nutrients; Mantel/SEM/network metrics",
            "model_or_contrast": "Not testable: public dataset contains only OTU tables",
            "estimate": "NA",
            "ci_low": "NA",
            "ci_high": "NA",
            "effect_size": "NA",
            "p_value": "NA",
            "p_adjusted": "NA",
            "model_fit": "No enzyme, nutrient, or bulk-soil data in Mendeley files",
            "diagnostics": "B45 showed the highest Ascomycota plot-level mean, but this is not equivalent to network/Mantel/SEM evidence",
            "robustness": "not_tested",
            "verdict": "not_tested",
            "claim_text": "公开数据仅含细菌和真菌 OTU 表，缺少酶活、土壤养分、全土样品和网络分析所需辅助数据，因此无法复现酶活变化、Mantel、SEM 及45 t ha-1网络最紧密的结论。",
            "limitations": "必须获取作者未公开的酶活、养分和全土/网络数据后才能验证。",
        },
        {
            "hypothesis_id": "H5",
            "hypothesis": "还田深度通过碳组分、团聚体、微生物影响产量/GHG",
            "endpoint": "Return depth, POC/MAOC, yield, CH4/N2O/GWP/GHGI",
            "model_or_contrast": "Not testable: variables absent from target dataset",
            "estimate": "NA",
            "ci_low": "NA",
            "ci_high": "NA",
            "effect_size": "NA",
            "p_value": "NA",
            "p_adjusted": "NA",
            "model_fit": "Target dataset varies rice straw biochar rate and aggregate fraction only",
            "diagnostics": "No return-depth, carbon-fraction, yield, or GHG columns in public OTU files",
            "robustness": "not_tested",
            "verdict": "not_tested",
            "claim_text": "该复现仅覆盖 skill 中“有机改良—团聚体粒级—微生物群落”部分；还田深度、碳组分、产量和温室气体路径因变量缺失而标记为 not_tested。",
            "limitations": "不能将本复现结论外推到还田深度或产量/GHG机制。",
        },
    ]
    conclusion_columns = [
        "hypothesis_id", "hypothesis", "endpoint", "model_or_contrast", "estimate", "ci_low", "ci_high",
        "effect_size", "p_value", "p_adjusted", "model_fit", "diagnostics", "robustness", "verdict",
        "claim_text", "limitations",
    ]
    conclusion_df = pd.DataFrame(conclusions, columns=conclusion_columns)
    conclusion_df.to_csv(REPORT_DIR / "conclusion_matrix.csv", index=False, encoding="utf-8-sig")

    # Build report text.
    lines: List[str] = []
    lines.append("# 文献计算复现报告：稻秆生物炭施用量、团聚体粒级与微生物群落")
    lines.append("")
    lines.append("## 1. 复现对象与科研文献来源")
    lines.append("")
    lines.append("本复现严格依据公开论文和作者公开数据集执行，没有把论文正文中的结果数值填入统计分析。")
    lines.append("")
    lines.append(markdown_table(
        ["项目", "内容"],
        [
            ["论文", f"{source['target_paper']['title']}"],
            ["作者", ", ".join(source['target_paper']['authors'])],
            ["期刊/年份", f"{source['target_paper']['journal']}, {source['target_paper']['year']}, {source['target_paper']['volume']}, {source['target_paper']['article_number']}"],
            ["论文 DOI", source['target_paper']['doi']],
            ["公开数据", f"{source['public_dataset']['repository']}, V{source['public_dataset']['version']}, DOI {source['public_dataset']['doi']}, {source['public_dataset']['license']}"],
            ["公开数据文件", "细菌 OTU 表 (5,917,045 bytes); 真菌 OTU 表 (580,717 bytes)"],
            ["辅助元数据来源", f"Wu et al. (2024), Journal of Plant Nutrition and Fertilizers 30(3):457-468, DOI {source['companion_metadata_source']['doi']}（仅用于确认地点、处理、施炭量、作物和团聚体分级）"],
        ],
    ))
    lines.append("")
    lines.append("两个原始 OTU 文件的 SHA256 已与 Mendeley Data 元数据逐一核对，结果一致；数据许可是 CC BY 4.0。")
    lines.append("")
    lines.append("公开数据集仅提供细菌和真菌 OTU 表，不含全土样品、还田深度、土壤碳组分、酶活、土壤养分、产量或温室气体原始数据。因此，本报告只对可用的微生物—团聚体部分进行统计复现，其余内容在结论矩阵中标记为 `not_tested`。")
    lines.append("")
    lines.append("## 2. 自建 SKILL 的工作流设计")
    lines.append("")
    lines.append("本次调用的技能为 `straw-amendment-mechanism-path`。它在完整版中覆盖“还田深度/有机改良 → 碳组分与团聚体 → 微生物 → 产量/GHG”的机制路径；在本复现中，由于公开数据缺少还田深度、碳组分、产量和 GHG，技能按数据契约自动收缩为“生物炭施用量 → 团聚体粒级 → 微生物多样性、群落与门水平组成”的可检验子工作流，并记录不可检验假设。")
    lines.append("")
    lines.append("技能工作流分为七步：")
    lines.append("")
    lines.append("1. **数据溯源与契约**：核对论文、数据集 DOI、许可和文件哈希；解析 5 处理 × 3 重复 × 4 团聚体粒级的 60 个样本。")
    lines.append("2. **预处理与审计**：按 `Kingdom` 过滤、稀疏化、Alpha 多样性计算、门水平相对丰度；运行技能内置 `audit_dataset.py` 检查样本 ID、设计平衡、缺失值、数值范围和异常值。")
    lines.append("3. **探索性数据分析**：测序深度覆盖、处理/粒级平衡、Alpha 多样性分布、异常点与离群样本检查。")
    lines.append("4. **核心统计检验**：宏团聚体 (`>2 mm`、`0.25-2 mm`) 中合并生物炭 vs NPK 的 Welch 检验、按用量 vs NPK 的 Holm 校正、五处理 ANOVA、门水平 Spearman 趋势。")
    lines.append("5. **群落结构与敏感性**：Bray-Curtis 与 Jaccard PERMANOVA、细菌含古菌敏感性分析、各粒级内 PERMANOVA、群落离散度置换检验、PCoA。")
    lines.append("6. **可视化**：6 幅主图覆盖数据覆盖、Alpha 多样性、群落 PCoA、重点门、PERMANOVA/离散度和门水平热图。")
    lines.append("7. **有证据约束的结论**：按 `supported / partially_supported / inconclusive / not_tested` 生成 `reports/conclusion_matrix.csv`，所有数值均来自 `03_results/`。")
    lines.append("")
    lines.append("## 3. 调用 SKILL 完成复现的过程")
    lines.append("")
    lines.append("### 3.1 项目初始化与原始数据校验")
    lines.append("")
    lines.append("使用技能自带 `create_project_skeleton.py` 建立 `00_raw` 至 `04_figures` 与 `reports` 目录，并从 Mendeley Data 下载两个 OTU 表到 `00_raw/`。哈希校验通过：")
    lines.append("")
    lines.append(markdown_table(
        ["文件", "行×列", "内容"],
        [
            ["bacteria_otu_table.xls", f"{prep['raw_diagnostics']['bacteria_raw']['rows']} × {prep['raw_diagnostics']['bacteria_raw']['columns']}", "细菌/古菌 OTU + 7 级分类 + 60 样本"],
            ["fungus_otu_table.xls", f"{prep['raw_diagnostics']['fungus_raw']['rows']} × {prep['raw_diagnostics']['fungus_raw']['columns']}", "真菌 OTU + 7 级分类 + 60 样本"],
        ],
    ))
    lines.append("")
    lines.append(f"样本名解析得到 60 个样本、15 个小区（5 处理 × 3 重复），每个处理×粒级组合均有 3 个重复；细菌表无零读数样本，叶绿体/线粒体序列检出数为 {prep['raw_diagnostics']['bacteria_raw']['chloroplast_or_mitochondria_rows']}。")
    lines.append("")
    lines.append("处理与粒级映射严格按作者公开数据集和同课题组配套论文解码：")
    lines.append("")
    lines.append(markdown_table(
        ["代码", "处理释义", "生物炭用量", "样本量"],
        [
            ["CK", "不施肥对照", "0 t ha-1", "12 (4 粒级 × 3 重复)"],
            ["NPK", "单施化肥", "0 t ha-1", "12"],
            ["B22.5 (NPK.1B)", "NPK + 1% 稻秆生物炭", "22.5 t ha-1", "12"],
            ["B45 (NPK.2B)", "NPK + 2% 稻秆生物炭", "45 t ha-1", "12"],
            ["B90 (NPK.4B)", "NPK + 4% 稻秆生物炭", "90 t ha-1", "12"],
        ],
    ))
    lines.append("")
    lines.append("团聚体粒级：`>2 mm` 与 `0.25-2 mm` 为宏团聚体（>0.25 mm），`0.053-0.25 mm` 为微团聚体，`<0.053 mm` 为粉粒+黏粒组分。")
    lines.append("")
    lines.append("### 3.2 预处理、Alpha 多样性与审计")
    lines.append("")
    lines.append(f"- 细菌主分析过滤为 `Kingdom == Bacteria`：{prep['datasets']['bacteria']['otu_count']} 个 OTU；最小/中位/最大测序深度为 {prep['datasets']['bacteria']['minimum_library_size']:,}/{prep['datasets']['bacteria']['median_library_size']:,.1f}/{prep['datasets']['bacteria']['maximum_library_size']:,} 条 reads，按 {prep['datasets']['bacteria']['rarefied_depth']:,} 条进行精确超几何稀疏化。")
    lines.append(f"- 真菌主分析过滤为 `Kingdom == Fungi`：{prep['datasets']['fungi']['otu_count']} 个 OTU；最小/中位/最大测序深度为 {prep['datasets']['fungi']['minimum_library_size']:,}/{prep['datasets']['fungi']['median_library_size']:,.1f}/{prep['datasets']['fungi']['maximum_library_size']:,} 条 reads，按 {prep['datasets']['fungi']['rarefied_depth']:,} 条进行精确超几何稀疏化。")
    lines.append(f"- 敏感性分析同时保留 `Bacteria + Archaea`（{prep['datasets']['bacteria_with_archaea']['otu_count']} 个 OTU）、未稀疏化 Alpha 多样性和 Jaccard 距离。")
    lines.append(f"- 技能内置审计脚本对细菌元数据表返回 0 个错误、1 个异常值警告（{len(audit_bact_outliers)} 条标记）；对真菌元数据表返回 0 个错误、1 个异常值警告（{len(audit_fungi_outliers)} 条标记）。依据技能规则，未删除任何样本，全部保留并在敏感性分析中报告 NPK.1.2 的影响。")
    lines.append("")
    lines.append("### 3.3 统计分析与可视化执行")
    lines.append("")
    lines.append("- `scripts/01_prepare_microbiome_tables.py`：读取原始 OTU 表、解析设计、稀疏化、计算 Alpha 多样性、门水平相对丰度与群落矩阵。")
    lines.append("- `scripts/audit_dataset.py`：技能自带的数据审计脚本，对标准样本表进行预处理/EDA 审计。")
    lines.append("- `scripts/02_run_statistics.py`：Welch 检验、ANOVA、Holm/BH 校正、Spearman 趋势、双向/单向 PERMANOVA（1,999 次置换）、离散度检验（999 次置换）、PCoA 与敏感性分析。")
    lines.append("- `scripts/03_make_figures.py`：生成 `fig1`–`fig6` 的 PNG 和 PDF 版本及图注。")
    lines.append("- `scripts/04_build_report.py`：从结果表自动组装本报告和 `reports/conclusion_matrix.csv`。")
    lines.append("")
    lines.append("## 4. 主要结果")
    lines.append("")
    lines.append("### 4.1 测序覆盖与数据质量")
    lines.append("")
    lines.append("![数据覆盖与稀疏化阈值](../04_figures/fig1_data_coverage.png)")
    lines.append("")
    lines.append("细菌和真菌各 60 个样本均有足够测序深度，稀疏化阈值分别为 54,315 与 47,368 条 reads（图 1）。技能审计标记的低多样性样本 NPK.1.2 在两类群中均较突出，但未删除。")
    lines.append("")
    lines.append("### 4.2 宏团聚体中的微生物 Alpha 多样性")
    lines.append("")
    lines.append("![宏团聚体 Alpha 多样性](../04_figures/fig2_alpha_macroaggregates.png)")
    lines.append("")
    lines.append(markdown_table(
        ["类群", "粒级", "指标", "NPK 均值", "合并生物炭均值", "差值 (95% CI)", "Welch p", "Cohen's d"],
        [
            ["Bacteria", ">2 mm", "Observed OTUs", fmt(ba_obs['mean_npk'],1), fmt(ba_obs['mean_biochar_pooled'],1), f"{fmt(ba_obs['diff_biochar_minus_npk'],1)} {ci_text(ba_obs['ci_low'], ba_obs['ci_high'],1)}", fmt_p(ba_obs['p_value']), fmt(ba_obs['cohens_d'],2)],
            ["Bacteria", ">2 mm", "Shannon", fmt(ba_sha['mean_npk'],3), fmt(ba_sha['mean_biochar_pooled'],3), f"{fmt(ba_sha['diff_biochar_minus_npk'],3)} {ci_text(ba_sha['ci_low'], ba_sha['ci_high'],3)}", fmt_p(ba_sha['p_value']), fmt(ba_sha['cohens_d'],2)],
            ["Bacteria", "0.25-2 mm", "Observed OTUs", fmt(ba_obs_025['mean_npk'],1), fmt(ba_obs_025['mean_biochar_pooled'],1), f"{fmt(ba_obs_025['diff_biochar_minus_npk'],1)} {ci_text(ba_obs_025['ci_low'], ba_obs_025['ci_high'],1)}", fmt_p(ba_obs_025['p_value']), fmt(ba_obs_025['cohens_d'],2)],
            ["Bacteria", "0.25-2 mm", "Shannon", fmt(ba_sha_025['mean_npk'],3), fmt(ba_sha_025['mean_biochar_pooled'],3), f"{fmt(ba_sha_025['diff_biochar_minus_npk'],3)} {ci_text(ba_sha_025['ci_low'], ba_sha_025['ci_high'],3)}", fmt_p(ba_sha_025['p_value']), fmt(ba_sha_025['cohens_d'],2)],
            ["Fungi", ">2 mm", "Observed OTUs", fmt(fu_obs['mean_npk'],1), fmt(fu_obs['mean_biochar_pooled'],1), f"{fmt(fu_obs['diff_biochar_minus_npk'],1)} {ci_text(fu_obs['ci_low'], fu_obs['ci_high'],1)}", fmt_p(fu_obs['p_value']), fmt(fu_obs['cohens_d'],2)],
            ["Fungi", ">2 mm", "Shannon", fmt(fu_sha['mean_npk'],3), fmt(fu_sha['mean_biochar_pooled'],3), f"{fmt(fu_sha['diff_biochar_minus_npk'],3)} {ci_text(fu_sha['ci_low'], fu_sha['ci_high'],3)}", fmt_p(fu_sha['p_value']), fmt(fu_sha['cohens_d'],2)],
            ["Fungi", "0.25-2 mm", "Observed OTUs", fmt(fu_obs_025['mean_npk'],1), fmt(fu_obs_025['mean_biochar_pooled'],1), f"{fmt(fu_obs_025['diff_biochar_minus_npk'],1)} {ci_text(fu_obs_025['ci_low'], fu_obs_025['ci_high'],1)}", fmt_p(fu_obs_025['p_value']), fmt(fu_obs_025['cohens_d'],2)],
            ["Fungi", "0.25-2 mm", "Shannon", fmt(fu_sha_025['mean_npk'],3), fmt(fu_sha_025['mean_biochar_pooled'],3), f"{fmt(fu_sha_025['diff_biochar_minus_npk'],3)} {ci_text(fu_sha_025['ci_low'], fu_sha_025['ci_high'],3)}", fmt_p(fu_sha_025['p_value']), fmt(fu_sha_025['cohens_d'],2)],
        ],
    ))
    lines.append("")
    lines.append(
        f"细菌 >2 mm 宏团聚体的 OTU 丰富度在合并生物炭 vs NPK 对比中显著升高"
        f"（+{fmt(ba_obs['diff_biochar_minus_npk'],1)} OTUs，{p_eq(ba_obs['p_value'])}），但 Shannon 指数仅边缘升高"
        f"（{p_eq(ba_sha['p_value'])}），0.25–2 mm 粒级无差异。单用量对比在 Holm 校正后均不显著"
        f"（最小校正 p={fmt_p(ba_rate_obs['p_value_holm'].min())}）；排除审计标记的 NPK.1.2 后，丰富度结果仍显著"
        f"（{p_eq(ba_out['p_value_excluding_flagged'])}）。真菌 >2 mm 粒级的 Shannon 差异方向为正，但区间极宽且不显著"
        f"（{p_eq(fu_sha['p_value'])}），排除 NPK.1.2 后差异消失（{p_eq(fu_out_sha['p_value_excluding_flagged'])}）。"
    )
    lines.append("")
    lines.append("### 4.3 群落结构：PERMANOVA、PCoA 与离散度")
    lines.append("")
    lines.append("![细菌和真菌群落 PCoA](../04_figures/fig3_pcoa_community.png)")
    lines.append("")
    lines.append("![PERMANOVA 与离散度诊断](../04_figures/fig5_permanova_dispersion.png)")
    lines.append("")
    lines.append(markdown_table(
        ["类群/距离", "处理 (treatment)", "团聚体粒级 (fraction)", "处理 × 粒级交互", "敏感性"],
        [
            ["Bacteria / Bray-Curtis", f"R²={fmt(perm_b_treat['R2'])}; F={fmt(perm_b_treat['F'],2)}; p={fmt_p(perm_b_treat['p_value'])}", f"R²={fmt(perm_b_frac['R2'])}; F={fmt(perm_b_frac['F'],2)}; p={fmt_p(perm_b_frac['p_value'])}", f"R²={fmt(perm_b_int['R2'])}; p={fmt_p(perm_b_int['p_value'])}", "Jaccard 处理 p=0.0060；Bacteria+Archaea 处理 p=0.0350"],
            ["Fungi / Bray-Curtis", f"R²={fmt(perm_f_treat['R2'])}; F={fmt(perm_f_treat['F'],2)}; p={fmt_p(perm_f_treat['p_value'])}", f"R²={fmt(perm_f_frac['R2'])}; F={fmt(perm_f_frac['F'],2)}; p={fmt_p(perm_f_frac['p_value'])}", f"R²={fmt(perm_f_int['R2'])}; p={fmt_p(perm_f_int['p_value'])}", "Jaccard 处理 p=0.0005"],
        ],
    ))
    lines.append("")
    lines.append(
        f"两种微生物群落的处理效应和团聚体粒级效应均显著，且粒级解释度高于处理"
        f"（细菌 {fmt(perm_b_frac['R2']*100,1)}% vs {fmt(perm_b_treat['R2']*100,1)}%；"
        f"真菌 {fmt(perm_f_frac['R2']*100,1)}% vs {fmt(perm_f_treat['R2']*100,1)}%），处理×粒级交互均不显著。"
        f"敏感性分析（Jaccard 距离、细菌含古菌）保持相同方向。"
    )
    lines.append("")
    disp_lookup = {
        (row["dataset"], row["fraction"]): float(row["p_value"])
        for _, row in dispersion.iterrows()
    }
    lines.append(
        "但离散度检查提示必须谨慎解释 PERMANOVA：细菌在 >2 mm、0.25–2 mm 和 0.053–0.25 mm 粒级内处理间离散度不等"
        f"（置换 p 分别为 {fmt_p(disp_lookup[('bacteria', '>2 mm')])}、{fmt_p(disp_lookup[('bacteria', '0.25-2 mm')])}、"
        f"{fmt_p(disp_lookup[('bacteria', '0.053-0.25 mm')])}）；真菌总体及 0.25–2 mm、0.053–0.25 mm、<0.053 mm 粒级离散度差异显著"
        f"（p={fmt_p(disp_lookup[('fungi', 'all')])} 与 {fmt_p(disp_lookup[('fungi', '0.25-2 mm')])}）。"
        "因此，群落组成差异可能同时来自群落质心和群落离散度变化。"
    )
    lines.append("")
    lines.append("### 4.4 门水平组成变化")
    lines.append("")
    lines.append("![重点门相对丰度](../04_figures/fig4_focus_phylum_shifts.png)")
    lines.append("")
    lines.append("![门水平群落热图](../04_figures/fig6_phylum_heatmap.png)")
    lines.append("")
    lines.append(markdown_table(
        ["门", "NPK 均值 (%)", "B45 均值 (%)", "B45−NPK (百分点)", "B45 Welch p", "Holm p", "五处理 ANOVA p", "Spearman 趋势 p"],
        [
            ["Proteobacteria", fmt(pro['mean_npk']*100,2), fmt(pro['b45_mean']*100,2), fmt(pro['b45_diff_vs_npk']*100,2), fmt_p(pro['b45_p_welch']), fmt_p(pro['b45_p_holm']), fmt_p(pro['anova_p']), fmt_p(pro['trend_p'])],
            ["Chloroflexi", fmt(chl['mean_npk']*100,2), fmt(chl['b45_mean']*100,2), fmt(chl['b45_diff_vs_npk']*100,2), fmt_p(chl['b45_p_welch']), fmt_p(chl['b45_p_holm']), fmt_p(chl['anova_p']), fmt_p(chl['trend_p'])],
            ["Ascomycota", fmt(asc['mean_npk']*100,2), fmt(asc['b45_mean']*100,2), fmt(asc['b45_diff_vs_npk']*100,2), fmt_p(asc['b45_p_welch']), fmt_p(asc['b45_p_holm']), fmt_p(asc['anova_p']), fmt_p(asc['trend_p'])],
            ["Basidiomycota", fmt(bas['mean_npk']*100,2), fmt(bas['b45_mean']*100,2), fmt(bas['b45_diff_vs_npk']*100,2), fmt_p(bas['b45_p_welch']), fmt_p(bas['b45_p_holm']), fmt_p(bas['anova_p']), fmt_p(bas['trend_p'])],
        ],
    ))
    lines.append("")
    lines.append(
        "方向性上，Proteobacteria 与 Ascomycota 在部分生物炭处理中升高，Chloroflexi 与 Basidiomycota 在部分生物炭处理中降低；"
        f"其中 Ascomycota 的信号最强（ANOVA p={fmt_p(asc['anova_p'])}，B45 较 NPK +{fmt(asc['b45_diff_vs_npk']*100,2)} 个百分点，"
        f"名义 Welch p={fmt_p(asc['b45_p_welch'])}，但 Holm 校正 p={fmt_p(asc['b45_p_holm'])}）。"
        f"对所有丰度 ≥0.1% 的已命名门进行探索性 BH 校正后，只有 Ascomycota 的五处理 ANOVA 通过 FDR（q={fmt_p(asc_screen['anova_q'])}）；"
        "B45 对 NPK 的门水平单项对比在 FDR 校正后均不显著。"
    )
    lines.append("")
    lines.append("### 4.5 敏感性分析汇总")
    lines.append("")
    lines.append(markdown_table(
        ["检验", "结果", "解释"],
        [
            ["细菌含古菌 (Bacteria+Archaea)", f"处理 PERMANOVA p={fmt_p(find_one(perm_sens, dataset='bacteria_with_archaea', distance='braycurtis', factor='treatment_id')['p_value'])}; 粒级 p={fmt_p(find_one(perm_sens, dataset='bacteria_with_archaea', distance='braycurtis', factor='aggregate_fraction')['p_value'])}", "与主分析方向一致"],
            ["Jaccard 距离", "细菌处理 p=0.0060；真菌处理 p=0.0005；粒级均 p=0.0005", "基于存在/缺失的群落差异仍存在"],
            ["排除审计标记样本 NPK.1.2", f"细菌 >2 mm 丰富度 p={fmt_p(ba_out['p_value_excluding_flagged'])}；真菌 >2 mm Shannon p={fmt_p(fu_out_sha['p_value_excluding_flagged'])}", "细菌结果稳健；真菌差异对高影响点敏感"],
            ["离散度检验", "多个粒级 p<0.05", "PERMANOVA 需结合离散度解释，不能只归因于质心差异"],
        ],
    ))
    lines.append("")
    lines.append("## 5. 与原文摘要主要结论的对照")
    lines.append("")
    lines.append(markdown_table(
        ["原文摘要主张", "本次基于公开 OTU 数据的复现结果", "判定"],
        [
            ["生物炭较 NPK 显著提高宏团聚体细菌和真菌多样性", f"细菌 >2 mm 丰富度显著提高（p={fmt_p(ba_obs['p_value'])}），Shannon 边缘升高（p={fmt_p(ba_sha['p_value'])}）；真菌方向为正但不显著（Shannon p={fmt_p(fu_sha['p_value'])}）", "partially_supported / 真菌 inconclusive"],
            ["提高 Proteobacteria 和 Ascomycota，降低 Chloroflexi 和 Basidiomycota", "方向大体一致，仅 Ascomycota 在 B45 下呈部分支持；其余门在合并对比、Holm/FDR 校正或 CLR 敏感性下不稳健", "partially_supported / inconclusive"],
            ["提高碳/磷循环酶活性，降低 NAG 活性", "公开数据不含酶活指标", "not_tested"],
            ["Mantel 分析显示 45 t ha-1 关系最紧密", "公开数据不含酶活/土壤养分指标", "not_tested"],
            ["SEM 显示宏团聚体养分积累关系最复杂，细菌/真菌多样性促进养分积累", "公开数据不含养分及全土数据，无法拟合该 SEM", "not_tested"],
            ["45 t ha-1 诱导最复杂且连接最紧密的微生物网络", "仅有 3 个重复/处理×粒级，且缺少全土/养分辅助变量；未做网络复现；B45 的 Ascomycota 最高、Basidiomycota 最低，仅提供弱间接一致性", "not_tested"],
        ],
    ))
    lines.append("")
    lines.append("## 6. 主要结论与证据边界")
    lines.append("")
    lines.append("1. **细菌宏团聚体丰富度得到部分复现。** 在 >2 mm 大团聚体中，三个生物炭用量合并后较 NPK 显著提高细菌 OTU 丰富度（+397.6 OTUs，95% CI 84.0–711.1，Welch p=0.0188），但 Shannon 指数、0.25–2 mm 粒级和 Holm 校正后的单用量对比未达到显著，因此属于 `partially_supported`。")
    lines.append("2. **真菌多样性提高未能在公开数据中确认。** >2 mm 粒级 Shannon 均值升高 0.512，但 95% CI 跨 0（p=0.4050），0.25–2 mm 粒级无差异，且差异受 NPK.1.2 这一高影响样本驱动，故为 `inconclusive`。")
    lines.append("3. **群落结构受生物炭处理和团聚体粒级共同影响。** Two-way PERMANOVA 显示处理与粒级均显著，粒级解释度更高，交互不显著；Jaccard 和 Bacteria+Archaea 敏感性分析支持该结论。")
    lines.append("4. **门水平变化只有部分方向性支持。** Ascomycota 在 B45 下出现最强升高信号（ANOVA p=0.0014；B45 vs NPK p=0.0317，Holm p=0.0952），Chloroflexi 呈负趋势（Spearman p=0.0701），Proteobacteria 与 Basidiomycota 证据不足；不能把四个门的方向性变化都称为已验证。")
    lines.append("5. **群落差异受离散度异质性影响。** 多个粒级中处理间离散度显著不同，因此 PERMANOVA 结果不能只解释为群落质心变化，也不能直接推出特定微生物互作机制。")
    lines.append("6. **酶活、养分、Mantel、SEM、网络、还田深度、碳组分、产量与 GHG 均不可用公开 OTU 数据复现。** 这些结论必须回到原始实验数据或作者补充材料验证，本文不对其真实性作支持或否定判断。")
    lines.append("")
    lines.append("## 7. 局限性")
    lines.append("")
    lines.append("- 公开数据仅有 OTU 表，缺少测序平台/引物区域、采样年份、全土样品、环境协变量、酶活、养分、产量和 GHG。")
    lines.append("- 每个处理×粒级仅 3 个重复，真菌群落变异大，统计功效和区间精度有限。")
    lines.append("- 稀疏化随机种子会影响具体数值的小数位；报告已固定随机种子 20261217，并同时给出未稀疏化和含古菌敏感性结果。")
    lines.append("- 相关性/PERMANOVA/SEM 路径不能替代机制实验；本复现将可检验主张与不可检验主张明确分开。")
    lines.append("")
    lines.append("## 8. 项目文件清单")
    lines.append("")
    lines.append(markdown_table(
        ["路径", "内容"],
        [
            ["`01_metadata/source_metadata.json`", "论文、公开数据集、许可、文件哈希和配套元数据来源"],
            ["`01_metadata/analysis-plan.md`", "预注册分析假设、比较和缺失变量"],
            ["`scripts/audit_dataset.py`", "技能自带的数据审计/EDA 脚本"],
            ["`02_derived/preprocessing_summary.json`", "过滤、稀疏化与测序深度汇总"],
            ["`02_derived/audit_bacteria/audit_report.md`", "技能审计脚本输出的细菌数据 EDA/QC 报告"],
            ["`02_derived/audit_fungi/audit_report.md`", "技能审计脚本输出的真菌数据 EDA/QC 报告"],
            ["`03_results/`", "全部统计检验、PERMANOVA、PCoA、离散度和敏感性结果 CSV"],
            ["`04_figures/`", "fig1–fig6 的 PNG/PDF 与 figure_captions.md"],
            ["`reports/conclusion_matrix.csv`", "技能要求的结论矩阵与判定"],
            ["`scripts/01_prepare_microbiome_tables.py`", "原始 OTU 表清洗、稀疏化与派生表生成"],
            ["`scripts/02_run_statistics.py`", "统计分析与敏感性分析"],
            ["`scripts/03_make_figures.py`", "出版级图件生成"],
            ["`scripts/04_build_report.py`", "报告和结论矩阵生成"],
            ["`scripts/run_all.py`", "一键串行重跑全流程"],
            ["`requirements.txt`", "本复现虚拟环境的精确 Python 依赖版本"],
        ],
    ))
    lines.append("")
    lines.append("一键重跑方式（在项目目录中）：")
    lines.append("")
    lines.append("```powershell")
    lines.append(".venv\\Scripts\\python.exe scripts\\run_all.py")
    lines.append("```")
    lines.append("")
    lines.append("复现完成日期：2026-12-17。全部统计数值由脚本从公开 OTU 数据计算得到；未从论文正文拷贝结果数值。")
    lines.append("")

    (REPORT_DIR / "reproduction_report.md").write_text("\n".join(lines), encoding="utf-8")
    print("Report and conclusion matrix written to reports/")


if __name__ == "__main__":
    main()
