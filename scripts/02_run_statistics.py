#!/usr/bin/env python3
"""Run statistical analyses for the Wu et al. (2025) computational reproduction.

Outputs are written to 03_results/. No values are copied from the paper; all
statistics are computed from the public OTU tables and the metadata decoded
from sample names.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from scipy.linalg import eigh
from scipy.spatial.distance import pdist, squareform
from statsmodels.stats.multitest import multipletests


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DERIVED_DIR = PROJECT_ROOT / "02_derived"
RESULTS_DIR = PROJECT_ROOT / "03_results"

TREATMENT_ORDER = ["CK", "NPK", "B22.5", "B45", "B90"]
BIOCHAR_RATES = ["B22.5", "B45", "B90"]
MACRO_FRACTIONS = [">2 mm", "0.25-2 mm"]
ALL_FRACTIONS = [">2 mm", "0.25-2 mm", "0.053-0.25 mm", "<0.053 mm"]
FOCUS_PHYLA = {
    "bacteria": ["Proteobacteria", "Chloroflexi"],
    "fungi": ["Ascomycota", "Basidiomycota"],
}
ALPHA_METRICS = ["observed_otus", "shannon", "simpson", "pielou", "chao1"]
MACRO_METRICS = ["observed_otus", "shannon", "simpson"]
SEED = 20261217
N_PERM = 1999
N_DISP_PERM = 999


def welch_test(x: Sequence[float], y: Sequence[float]) -> Dict[str, float]:
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    x_arr = x_arr[np.isfinite(x_arr)]
    y_arr = y_arr[np.isfinite(y_arr)]
    n1, n2 = len(x_arr), len(y_arr)
    mean1, mean2 = float(np.mean(x_arr)), float(np.mean(y_arr))
    var1 = float(np.var(x_arr, ddof=1)) if n1 > 1 else 0.0
    var2 = float(np.var(y_arr, ddof=1)) if n2 > 1 else 0.0
    se1 = var1 / n1
    se2 = var2 / n2
    se = math.sqrt(se1 + se2) if (se1 + se2) > 0 else 0.0
    diff = mean2 - mean1
    if se == 0:
        t_value, df, p_value = 0.0, np.nan, 1.0
        ci_low = ci_high = diff
    else:
        t_value = diff / se
        denom = (se1**2 / (n1 - 1) if n1 > 1 else 0.0) + (se2**2 / (n2 - 1) if n2 > 1 else 0.0)
        df = ((se1 + se2) ** 2 / denom) if denom > 0 else n1 + n2 - 2
        p_value = float(2.0 * stats.t.sf(abs(t_value), df=df))
        critical = float(stats.t.ppf(0.975, df=df))
        ci_low, ci_high = diff - critical * se, diff + critical * se
    pooled_sd = math.sqrt(
        (((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))
    ) if n1 + n2 > 2 else np.nan
    cohen_d = (diff / pooled_sd) if pooled_sd and pooled_sd > 0 else np.nan
    return {
        "n_group1": n1,
        "n_group2": n2,
        "mean_group1": mean1,
        "mean_group2": mean2,
        "diff_group2_minus_group1": diff,
        "se_diff": se,
        "t": t_value,
        "df": float(df),
        "p_value": p_value,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "cohens_d": cohen_d,
    }


def one_way_anova(groups: Sequence[Sequence[float]]) -> Tuple[float, float]:
    cleaned = [np.asarray(g, dtype=float)[np.isfinite(g)] for g in groups]
    if any(len(g) == 0 for g in cleaned):
        return np.nan, np.nan
    f_value, p_value = stats.f_oneway(*cleaned)
    return float(f_value), float(p_value)


def adjust_holm(p_values: Sequence[float]) -> List[float]:
    return [float(v) for v in multipletests(np.asarray(p_values, dtype=float), method="holm")[1]]


def adjust_bh(p_values: Sequence[float]) -> List[float]:
    return [float(v) for v in multipletests(np.asarray(p_values, dtype=float), method="fdr_bh")[1]]


def center_gower(distance_matrix: np.ndarray) -> np.ndarray:
    n = distance_matrix.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gower = -0.5 * centering @ (distance_matrix**2) @ centering
    return (gower + gower.T) / 2.0


def permanova_one_way(
    distance_matrix: np.ndarray, groups: Sequence[object], n_perm: int = N_PERM, seed: int = SEED
) -> Dict[str, float]:
    groups_arr = np.asarray(groups)
    levels = np.unique(groups_arr)
    n = len(groups_arr)
    g = len(levels)
    gower = center_gower(distance_matrix)
    indicator = np.column_stack([(groups_arr == level).astype(float) for level in levels])
    projection = indicator @ np.linalg.pinv(indicator)
    total_ss = float(np.trace(gower))
    between_ss = float(np.trace(projection @ gower))
    within_ss = total_ss - between_ss
    f_obs = (between_ss / (g - 1)) / (within_ss / (n - g))
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(n_perm):
        permuted = rng.permutation(groups_arr)
        perm_indicator = np.column_stack([(permuted == level).astype(float) for level in levels])
        perm_projection = perm_indicator @ np.linalg.pinv(perm_indicator)
        perm_between = float(np.trace(perm_projection @ gower))
        perm_within = total_ss - perm_between
        f_perm = (perm_between / (g - 1)) / (perm_within / (n - g))
        if f_perm >= f_obs - 1e-12:
            exceed += 1
    return {
        "df1": int(g - 1),
        "df2": int(n - g),
        "SS": between_ss,
        "total_SS": total_ss,
        "R2": between_ss / total_ss,
        "F": float(f_obs),
        "p_value": float((1 + exceed) / (1 + n_perm)),
        "n_perm": int(n_perm),
        "seed": int(seed),
    }


def permanova_two_way(
    distance_matrix: np.ndarray,
    factor_a: Sequence[object],
    factor_b: Sequence[object],
    n_perm: int = N_PERM,
    seed: int = SEED,
) -> List[Dict[str, object]]:
    a = np.asarray(factor_a)
    b = np.asarray(factor_b)
    n = len(a)
    gower = center_gower(distance_matrix)
    total_ss = float(np.trace(gower))

    def dummies(arr: np.ndarray) -> np.ndarray:
        levels = np.unique(arr)
        return np.column_stack([(arr == level).astype(float) for level in levels[1:]])

    a_dummy = dummies(a)
    b_dummy = dummies(b)
    interaction = np.column_stack(
        [a_dummy[:, i] * b_dummy[:, j] for i in range(a_dummy.shape[1]) for j in range(b_dummy.shape[1])]
    )
    ones = np.ones((n, 1))
    x_a = np.column_stack([ones, a_dummy])
    x_b = np.column_stack([ones, b_dummy])
    x_add = np.column_stack([ones, a_dummy, b_dummy])
    x_full = np.column_stack([x_add, interaction])

    def projection(x: np.ndarray) -> np.ndarray:
        return x @ np.linalg.pinv(x)

    h0, ha, hb, hadd, hfull = map(projection, [ones, x_a, x_b, x_add, x_full])
    identity = np.eye(n)
    rank = lambda x: int(np.linalg.matrix_rank(x))
    df_a = rank(x_a) - 1
    df_b = rank(x_b) - 1
    df_a_seq = df_a
    df_b_seq = rank(x_add) - rank(x_a)
    df_a_marg = rank(x_add) - rank(x_b)
    df_b_marg = rank(x_add) - rank(x_a)
    df_int = rank(x_full) - rank(x_add)
    df_res = n - rank(x_full)

    terms = {
        "treatment (sequential)": (ha - h0, df_a_seq),
        "fraction (sequential)": (hadd - ha, df_b_seq),
        "treatment x fraction": (hfull - hadd, df_int),
        "treatment (marginal additive)": (hadd - hb, df_a_marg),
        "fraction (marginal additive)": (hadd - ha, df_b_marg),
    }
    ss_values = {name: float(np.trace(proj @ gower)) for name, (proj, _) in terms.items()}
    residual_ss = float(np.trace((identity - hfull) @ gower))
    f_values = {
        name: (ss_values[name] / df) / (residual_ss / df_res)
        for name, (_, df) in terms.items()
    }

    rng = np.random.default_rng(seed)
    exceed = {name: 0 for name in terms}
    for _ in range(n_perm):
        perm = rng.permutation(n)
        gp = gower[np.ix_(perm, perm)]
        perm_ss = {name: float(np.trace(proj @ gp)) for name, (proj, _) in terms.items()}
        perm_res = float(np.trace((identity - hfull) @ gp))
        for name, (_, df) in terms.items():
            f_perm = (perm_ss[name] / df) / (perm_res / df_res)
            if f_perm >= f_values[name] - 1e-12:
                exceed[name] += 1

    rows = []
    for name, (_, df) in terms.items():
        rows.append(
            {
                "term": name,
                "df": int(df),
                "SS": ss_values[name],
                "R2": ss_values[name] / total_ss,
                "F": float(f_values[name]),
                "p_value": float((1 + exceed[name]) / (1 + n_perm)),
                "n_perm": int(n_perm),
                "seed": int(seed),
            }
        )
    rows.append(
        {
            "term": "residual",
            "df": int(df_res),
            "SS": residual_ss,
            "R2": residual_ss / total_ss,
            "F": np.nan,
            "p_value": np.nan,
            "n_perm": int(n_perm),
            "seed": int(seed),
        }
    )
    return rows


def dispersion_test(
    distance_matrix: np.ndarray,
    metadata: pd.DataFrame,
    fraction: str | None = None,
    n_perm: int = N_DISP_PERM,
    seed: int = SEED,
) -> Dict[str, object]:
    subset = metadata if fraction is None else metadata[metadata["aggregate_fraction"] == fraction]
    indices = subset.index.to_numpy()
    sub_dist = distance_matrix[np.ix_(indices, indices)]
    labels = subset["treatment_id"].to_numpy()
    sample_disp = []
    for i in range(len(indices)):
        same = np.where((labels == labels[i]) & (np.arange(len(indices)) != i))[0]
        sample_disp.append(float(np.mean(sub_dist[i, same])))
    sample_disp_arr = np.asarray(sample_disp)
    levels = [level for level in TREATMENT_ORDER if level in set(labels)]
    group_means = {level: float(np.mean(sample_disp_arr[labels == level])) for level in levels}
    f_obs, _ = one_way_anova([sample_disp_arr[labels == level] for level in levels])
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(n_perm):
        permuted = rng.permutation(labels)
        f_perm, _ = one_way_anova([sample_disp_arr[permuted == level] for level in levels])
        if f_perm >= f_obs - 1e-12:
            exceed += 1
    return {
        "fraction": "all" if fraction is None else fraction,
        "group_means": group_means,
        "F": float(f_obs),
        "p_value": float((1 + exceed) / (1 + n_perm)),
        "n_perm": int(n_perm),
    }


def compute_pcoa(distance_matrix: np.ndarray, n_axes: int = 4) -> Tuple[np.ndarray, np.ndarray, float]:
    gower = center_gower(distance_matrix)
    eigenvalues, eigenvectors = eigh(gower)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    positive_sum = float(np.sum(eigenvalues[eigenvalues > 1e-10]))
    coordinates = np.zeros((distance_matrix.shape[0], n_axes))
    for axis in range(n_axes):
        if eigenvalues[axis] > 0:
            coordinates[:, axis] = eigenvectors[:, axis] * math.sqrt(float(eigenvalues[axis]))
    return coordinates, eigenvalues, positive_sum


def load_counts(dataset: str, sample_ids: Sequence[str]) -> Tuple[pd.DataFrame, np.ndarray, List[str]]:
    path = DERIVED_DIR / f"community_counts_{dataset}.csv.gz"
    frame = pd.read_csv(path, compression="gzip")
    frame = frame.loc[frame.loc[:, list(sample_ids)].sum(axis=1) > 0].copy()
    counts = frame.loc[:, list(sample_ids)].to_numpy(dtype=float)
    return frame, counts, list(sample_ids)


def pairwise_distance(counts: np.ndarray, metric: str) -> np.ndarray:
    if metric == "braycurtis":
        relative = counts / counts.sum(axis=0, keepdims=True)
        return squareform(pdist(relative.T, metric="braycurtis"))
    if metric == "jaccard":
        presence = (counts > 0).T.astype(np.uint8)
        return squareform(pdist(presence, metric="jaccard"))
    raise ValueError(f"Unsupported metric: {metric}")


def run_alpha_analysis(design: pd.DataFrame, alpha_variants: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    alpha = alpha_variants.merge(design, on="sample_id", how="left", validate="many_to_one")
    alpha["domain"] = alpha["variant"].map(
        lambda v: "bacteria_with_archaea" if v.startswith("bacteria_with_archaea") else ("fungi" if v.startswith("fungi") else "bacteria")
    )

    # Group summary.
    group_rows = []
    for (variant, domain, fraction, fraction_order, treatment_id, treatment_order), sub in alpha.groupby(
        ["variant", "domain", "aggregate_fraction", "aggregate_fraction_order", "treatment_id", "treatment_order"], dropna=False
    ):
        for metric in ALPHA_METRICS:
            values = sub[metric].to_numpy(dtype=float)
            group_rows.append(
                {
                    "variant": variant,
                    "domain": domain,
                    "fraction": fraction,
                    "fraction_order": int(fraction_order),
                    "treatment_id": treatment_id,
                    "treatment_order": int(treatment_order),
                    "metric": metric,
                    "n": int(len(values)),
                    "mean": float(np.mean(values)),
                    "sd": float(np.std(values, ddof=1)) if len(values) > 1 else np.nan,
                    "se": float(np.std(values, ddof=1) / math.sqrt(len(values))) if len(values) > 1 else np.nan,
                }
            )
    group_summary = pd.DataFrame(group_rows)

    # ANOVA across five treatments for each variant/fraction/metric.
    anova_rows = []
    for (variant, domain, fraction), sub in alpha.groupby(["variant", "domain", "aggregate_fraction"], dropna=False):
        for metric in ALPHA_METRICS:
            groups = [sub.loc[sub["treatment_id"] == t, metric].to_numpy(dtype=float) for t in TREATMENT_ORDER]
            if any(len(g) == 0 for g in groups):
                continue
            f_value, p_value = one_way_anova(groups)
            anova_rows.append(
                {
                    "variant": variant,
                    "domain": domain,
                    "fraction": fraction,
                    "metric": metric,
                    "F": f_value,
                    "p_value": p_value,
                    "n_per_treatment": 3,
                }
            )
    fraction_anova = pd.DataFrame(anova_rows)

    # Primary pooled contrast and rate contrasts in macroaggregate fractions.
    pooled_rows = []
    rate_rows = []
    for variant in ["bacteria_rarefied", "bacteria_unrarefied", "bacteria_with_archaea_rarefied", "fungi_rarefied", "fungi_unrarefied"]:
        domain = "bacteria_with_archaea" if variant.startswith("bacteria_with_archaea") else ("fungi" if variant.startswith("fungi") else "bacteria")
        for fraction in MACRO_FRACTIONS:
            subset = alpha[(alpha["variant"] == variant) & (alpha["aggregate_fraction"] == fraction)]
            for metric in MACRO_METRICS:
                npk_values = subset.loc[subset["treatment_id"] == "NPK", metric].to_numpy(dtype=float)
                bio_values = subset.loc[subset["treatment_id"].isin(BIOCHAR_RATES), metric].to_numpy(dtype=float)
                pooled_stats = welch_test(npk_values, bio_values)  # group1=NPK, group2=bio, diff=bio-NPK
                pooled_rows.append(
                    {
                        "variant": variant,
                        "domain": domain,
                        "fraction": fraction,
                        "metric": metric,
                        "n_npk": int(len(npk_values)),
                        "n_biochar_pooled": int(len(bio_values)),
                        "mean_npk": pooled_stats["mean_group1"],
                        "mean_biochar_pooled": pooled_stats["mean_group2"],
                        "diff_biochar_minus_npk": pooled_stats["diff_group2_minus_group1"],
                        "ci_low": pooled_stats["ci_low"],
                        "ci_high": pooled_stats["ci_high"],
                        "t": pooled_stats["t"],
                        "df": pooled_stats["df"],
                        "p_value": pooled_stats["p_value"],
                        "cohens_d": pooled_stats["cohens_d"],
                    }
                )
                rate_pvals = []
                rate_temp = []
                for rate in BIOCHAR_RATES:
                    rate_values = subset.loc[subset["treatment_id"] == rate, metric].to_numpy(dtype=float)
                    rate_stats = welch_test(npk_values, rate_values)
                    rate_pvals.append(rate_stats["p_value"])
                    rate_temp.append(
                        {
                            "variant": variant,
                            "domain": domain,
                            "fraction": fraction,
                            "metric": metric,
                            "rate": rate,
                            "n_rate": int(len(rate_values)),
                            "n_npk": int(len(npk_values)),
                            "mean_rate": rate_stats["mean_group2"],
                            "mean_npk": rate_stats["mean_group1"],
                            "diff_rate_minus_npk": rate_stats["diff_group2_minus_group1"],
                            "ci_low": rate_stats["ci_low"],
                            "ci_high": rate_stats["ci_high"],
                            "p_value_welch": rate_stats["p_value"],
                            "cohens_d": rate_stats["cohens_d"],
                        }
                    )
                adjusted = adjust_holm(rate_pvals)
                for row, padj in zip(rate_temp, adjusted):
                    row["p_value_holm"] = padj
                    rate_rows.append(row)
    macro_pooled = pd.DataFrame(pooled_rows)
    macro_rates = pd.DataFrame(rate_rows)

    # Outlier sensitivity: exclude NPK.1.2 (flagged by the audit) for primary rarefied variants in >2 mm.
    outlier_rows = []
    for variant in ["bacteria_rarefied", "fungi_rarefied"]:
        domain = "fungi" if variant.startswith("fungi") else "bacteria"
        subset = alpha[(alpha["variant"] == variant) & (alpha["aggregate_fraction"] == ">2 mm")]
        for metric in MACRO_METRICS:
            npk_values = subset.loc[subset["treatment_id"] == "NPK", metric].to_numpy(dtype=float)
            bio_values = subset.loc[subset["treatment_id"].isin(BIOCHAR_RATES), metric].to_numpy(dtype=float)
            base_stats = welch_test(npk_values, bio_values)
            npk_trim = subset.loc[(subset["treatment_id"] == "NPK") & (subset["sample_id"] != "NPK.1.2"), metric].to_numpy(dtype=float)
            trim_stats = welch_test(npk_trim, bio_values)
            outlier_rows.append(
                {
                    "variant": variant,
                    "domain": domain,
                    "fraction": ">2 mm",
                    "metric": metric,
                    "excluded_sample": "NPK.1.2",
                    "diff_all": base_stats["diff_group2_minus_group1"],
                    "p_value_all": base_stats["p_value"],
                    "diff_excluding_flagged": trim_stats["diff_group2_minus_group1"],
                    "p_value_excluding_flagged": trim_stats["p_value"],
                    "n_npk_kept": int(len(npk_trim)),
                }
            )
    outlier_sensitivity = pd.DataFrame(outlier_rows)

    return group_summary, macro_pooled, macro_rates, fraction_anova, outlier_sensitivity


def run_phylum_analysis(design: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    summary_frames = []
    test_rows = []
    rate_rows = []
    fraction_rows = []
    screen_rows = []
    long_frames = []

    for domain in ["bacteria", "fungi"]:
        phylum = pd.read_csv(DERIVED_DIR / f"phylum_relative_abundance_{domain}.csv", encoding="utf-8-sig")
        merged = design.merge(phylum, on="sample_id", how="left", validate="one_to_one")
        phylum_cols = [c for c in phylum.columns if c != "sample_id"]

        # CLR transformation on sample-level phylum proportions with a small pseudocount.
        matrix = merged[phylum_cols].to_numpy(dtype=float)
        positive_values = matrix[matrix > 0]
        eps = 0.5 * float(np.min(positive_values)) if len(positive_values) else 1e-8
        log_matrix = np.log(matrix + eps)
        clr_matrix = log_matrix - np.mean(log_matrix, axis=1, keepdims=True)
        clr = pd.DataFrame(clr_matrix, columns=phylum_cols)
        clr.insert(0, "sample_id", merged["sample_id"].values)
        merged_clr = design.merge(clr, on="sample_id", how="left", validate="one_to_one")

        plot_mean = merged.groupby(
            ["plot", "treatment_id", "treatment_order", "amendment_rate"], as_index=False
        )[phylum_cols].mean()
        plot_mean_clr = merged_clr.groupby(
            ["plot", "treatment_id", "treatment_order", "amendment_rate"], as_index=False
        )[phylum_cols].mean()

        # Long plot-level table for visualization.
        for phylum_name in phylum_cols:
            if phylum_name == "Unassigned":
                continue
            for _, row in plot_mean.iterrows():
                long_frames.append(
                    {
                        "domain": domain,
                        "plot": row["plot"],
                        "treatment_id": row["treatment_id"],
                        "treatment_order": int(row["treatment_order"]),
                        "amendment_rate": float(row["amendment_rate"]),
                        "phylum": phylum_name,
                        "relative_abundance": float(row[phylum_name]),
                    }
                )

        # Focus phyla summary and tests.
        for phylum_name in FOCUS_PHYLA[domain]:
            if phylum_name not in phylum_cols:
                continue
            for treatment in TREATMENT_ORDER:
                vals = plot_mean.loc[plot_mean["treatment_id"] == treatment, phylum_name].to_numpy(dtype=float)
                summary_frames.append(
                    {
                        "domain": domain,
                        "phylum": phylum_name,
                        "treatment_id": treatment,
                        "treatment_order": TREATMENT_ORDER.index(treatment) + 1,
                        "n_plots": int(len(vals)),
                        "mean": float(np.mean(vals)),
                        "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
                        "se": float(np.std(vals, ddof=1) / math.sqrt(len(vals))) if len(vals) > 1 else np.nan,
                    }
                )

            groups = [plot_mean.loc[plot_mean["treatment_id"] == t, phylum_name].to_numpy(dtype=float) for t in TREATMENT_ORDER]
            anova_f, anova_p = one_way_anova(groups)
            npk = plot_mean.loc[plot_mean["treatment_id"] == "NPK", phylum_name].to_numpy(dtype=float)
            bio = plot_mean.loc[plot_mean["treatment_id"].isin(BIOCHAR_RATES), phylum_name].to_numpy(dtype=float)
            pooled = welch_test(npk, bio)

            # Trend across NPK + biochar rates (exclude CK).
            treated = plot_mean[plot_mean["treatment_id"] != "CK"]
            trend_rho, trend_p = stats.spearmanr(treated["amendment_rate"], treated[phylum_name])

            # Per-rate contrasts vs NPK with Holm.
            rate_pvals = []
            temp_rate_rows = []
            for rate in BIOCHAR_RATES:
                vals = plot_mean.loc[plot_mean["treatment_id"] == rate, phylum_name].to_numpy(dtype=float)
                rate_stats = welch_test(npk, vals)
                rate_pvals.append(rate_stats["p_value"])
                temp_rate_rows.append(
                    {
                        "domain": domain,
                        "phylum": phylum_name,
                        "rate": rate,
                        "n_rate": int(len(vals)),
                        "n_npk": int(len(npk)),
                        "mean_rate": rate_stats["mean_group2"],
                        "mean_npk": rate_stats["mean_group1"],
                        "diff_rate_minus_npk": rate_stats["diff_group2_minus_group1"],
                        "ci_low": rate_stats["ci_low"],
                        "ci_high": rate_stats["ci_high"],
                        "p_value_welch": rate_stats["p_value"],
                        "cohens_d": rate_stats["cohens_d"],
                    }
                )
            holm = adjust_holm(rate_pvals)
            for row, padj in zip(temp_rate_rows, holm):
                row["p_value_holm"] = padj
                rate_rows.append(row)

            b45_stats = welch_test(
                npk, plot_mean.loc[plot_mean["treatment_id"] == "B45", phylum_name].to_numpy(dtype=float)
            )
            clr_npk = plot_mean_clr.loc[plot_mean_clr["treatment_id"] == "NPK", phylum_name].to_numpy(dtype=float)
            clr_bio = plot_mean_clr.loc[plot_mean_clr["treatment_id"].isin(BIOCHAR_RATES), phylum_name].to_numpy(dtype=float)
            clr_b45 = plot_mean_clr.loc[plot_mean_clr["treatment_id"] == "B45", phylum_name].to_numpy(dtype=float)
            clr_pooled_stats = welch_test(clr_npk, clr_bio)
            clr_b45_stats = welch_test(clr_npk, clr_b45)
            b45_p_holm = float(holm[1])
            b45_log2fc = float(np.log2((b45_stats["mean_group2"] + eps) / (b45_stats["mean_group1"] + eps)))

            test_rows.append(
                {
                    "domain": domain,
                    "phylum": phylum_name,
                    "n_plots_per_treatment": 3,
                    "anova_F": anova_f,
                    "anova_p": anova_p,
                    "mean_npk": pooled["mean_group1"],
                    "mean_biochar_pooled": pooled["mean_group2"],
                    "diff_biochar_minus_npk": pooled["diff_group2_minus_group1"],
                    "ci_low_pooled": pooled["ci_low"],
                    "ci_high_pooled": pooled["ci_high"],
                    "p_pooled_welch": pooled["p_value"],
                    "cohens_d_pooled": pooled["cohens_d"],
                    "trend_spearman_rho": float(trend_rho),
                    "trend_p": float(trend_p),
                    "b45_mean": b45_stats["mean_group2"],
                    "b45_diff_vs_npk": b45_stats["diff_group2_minus_group1"],
                    "b45_p_welch": b45_stats["p_value"],
                    "b45_p_holm": b45_p_holm,
                    "b45_log2fc": b45_log2fc,
                    "clr_pooled_diff": clr_pooled_stats["diff_group2_minus_group1"],
                    "clr_pooled_p": clr_pooled_stats["p_value"],
                    "clr_b45_diff": clr_b45_stats["diff_group2_minus_group1"],
                    "clr_b45_p": clr_b45_stats["p_value"],
                }
            )

            # Per-fraction sensitivity for the focus phylum.
            for fraction in ALL_FRACTIONS:
                sub = merged[merged["aggregate_fraction"] == fraction]
                vals_npk = sub.loc[sub["treatment_id"] == "NPK", phylum_name].to_numpy(dtype=float)
                vals_bio = sub.loc[sub["treatment_id"].isin(BIOCHAR_RATES), phylum_name].to_numpy(dtype=float)
                f_stats = welch_test(vals_npk, vals_bio)
                fraction_rows.append(
                    {
                        "domain": domain,
                        "phylum": phylum_name,
                        "fraction": fraction,
                        "mean_npk": f_stats["mean_group1"],
                        "mean_biochar_pooled": f_stats["mean_group2"],
                        "diff_biochar_minus_npk": f_stats["diff_group2_minus_group1"],
                        "p_value_welch": f_stats["p_value"],
                    }
                )

        # Exploratory phylum screen: named phyla with mean plot-level abundance >= 0.1%.
        named = [c for c in phylum_cols if c != "Unassigned"]
        screen_temp = []
        for phylum_name in named:
            overall_mean = float(plot_mean[phylum_name].mean())
            if overall_mean < 0.001:
                continue
            groups = [plot_mean.loc[plot_mean["treatment_id"] == t, phylum_name].to_numpy(dtype=float) for t in TREATMENT_ORDER]
            anova_f, anova_p = one_way_anova(groups)
            npk = plot_mean.loc[plot_mean["treatment_id"] == "NPK", phylum_name].to_numpy(dtype=float)
            b45 = plot_mean.loc[plot_mean["treatment_id"] == "B45", phylum_name].to_numpy(dtype=float)
            bio = plot_mean.loc[plot_mean["treatment_id"].isin(BIOCHAR_RATES), phylum_name].to_numpy(dtype=float)
            b45_stats = welch_test(npk, b45)
            pooled_stats = welch_test(npk, bio)
            log2fc = float(np.log2((np.mean(b45) + eps) / (np.mean(npk) + eps)))
            screen_temp.append(
                {
                    "domain": domain,
                    "phylum": phylum_name,
                    "overall_mean_plotlevel": overall_mean,
                    "anova_F": anova_f,
                    "anova_p": anova_p,
                    "mean_npk": float(np.mean(npk)),
                    "mean_b45": float(np.mean(b45)),
                    "b45_minus_npk": float(np.mean(b45) - np.mean(npk)),
                    "b45_log2fc": log2fc,
                    "b45_welch_p": b45_stats["p_value"],
                    "pooled_bio_minus_npk": pooled_stats["diff_group2_minus_group1"],
                    "pooled_bio_welch_p": pooled_stats["p_value"],
                }
            )
        if screen_temp:
            anova_q = adjust_bh([row["anova_p"] for row in screen_temp])
            b45_q = adjust_bh([row["b45_welch_p"] for row in screen_temp])
            pooled_q = adjust_bh([row["pooled_bio_welch_p"] for row in screen_temp])
            for row, aq, bq, pq in zip(screen_temp, anova_q, b45_q, pooled_q):
                row["anova_q"] = aq
                row["b45_welch_q"] = bq
                row["pooled_bio_welch_q"] = pq
                screen_rows.append(row)

    return (
        pd.DataFrame(summary_frames),
        pd.DataFrame(test_rows),
        pd.DataFrame(rate_rows),
        pd.DataFrame(fraction_rows),
        pd.DataFrame(screen_rows),
        pd.DataFrame(long_frames),
    )


def run_community_analysis(design: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sample_ids = list(design["sample_id"])
    meta = design.reset_index(drop=True)
    two_way_rows = []
    one_way_rows = []
    dispersion_rows = []
    pcoa_rows = []
    variance_rows = []
    sensitivity_rows = []

    primary_specs = [
        ("bacteria", "braycurtis"),
        ("fungi", "braycurtis"),
    ]
    sensitivity_specs = [
        ("bacteria", "jaccard"),
        ("fungi", "jaccard"),
        ("bacteria_with_archaea", "braycurtis"),
    ]

    for dataset, metric in primary_specs + sensitivity_specs:
        _, counts, count_samples = load_counts(dataset, sample_ids)
        if count_samples != sample_ids:
            raise ValueError(f"Sample order mismatch for {dataset}")
        distance_matrix = pairwise_distance(counts, metric)

        # Primary analyses: full two-way, one-way, dispersion, PCoA.
        if (dataset, metric) in primary_specs:
            rows = permanova_two_way(distance_matrix, meta["treatment_id"], meta["aggregate_fraction"], N_PERM, SEED)
            for row in rows:
                row.update({"dataset": dataset, "distance": metric, "analysis": "primary"})
                two_way_rows.append(row)
            for factor in ["treatment_id", "aggregate_fraction"]:
                result = permanova_one_way(distance_matrix, meta[factor], N_PERM, SEED)
                one_way_rows.append({"dataset": dataset, "distance": metric, "scope": "global", "factor": factor, **result})
            for fraction in ALL_FRACTIONS:
                idx = meta.index[meta["aggregate_fraction"] == fraction].to_numpy()
                sub_dist = distance_matrix[np.ix_(idx, idx)]
                result = permanova_one_way(sub_dist, meta.loc[idx, "treatment_id"].to_numpy(), N_PERM, SEED)
                one_way_rows.append(
                    {"dataset": dataset, "distance": metric, "scope": fraction, "factor": "treatment_id", **result}
                )
            for fraction in [None] + ALL_FRACTIONS:
                result = dispersion_test(distance_matrix, meta, fraction, N_DISP_PERM, SEED)
                dispersion_rows.append(
                    {
                        "dataset": dataset,
                        "distance": metric,
                        "fraction": result["fraction"],
                        "F": result["F"],
                        "p_value": result["p_value"],
                        "n_perm": result["n_perm"],
                        **{f"dispersion_{key}": value for key, value in result["group_means"].items()},
                    }
                )
            coordinates, eigenvalues, positive_sum = compute_pcoa(distance_matrix, n_axes=4)
            for i, sample_id in enumerate(sample_ids):
                record = {
                    "dataset": dataset,
                    "distance": metric,
                    "sample_id": sample_id,
                    "treatment_id": meta.loc[i, "treatment_id"],
                    "treatment_order": int(meta.loc[i, "treatment_order"]),
                    "aggregate_fraction": meta.loc[i, "aggregate_fraction"],
                    "aggregate_fraction_order": int(meta.loc[i, "aggregate_fraction_order"]),
                }
                for axis in range(4):
                    record[f"PC{axis + 1}"] = float(coordinates[i, axis])
                pcoa_rows.append(record)
            for axis in range(4):
                variance_rows.append(
                    {
                        "dataset": dataset,
                        "distance": metric,
                        "axis": f"PC{axis + 1}",
                        "eigenvalue": float(eigenvalues[axis]),
                        "percent_explained_positive": float(100 * eigenvalues[axis] / positive_sum),
                        "positive_eigenvalue_sum": positive_sum,
                        "minimum_eigenvalue": float(np.min(eigenvalues)),
                    }
                )
        else:
            rows = permanova_two_way(distance_matrix, meta["treatment_id"], meta["aggregate_fraction"], N_PERM, SEED)
            for row in rows:
                row.update({"dataset": dataset, "distance": metric, "analysis": "sensitivity"})
                two_way_rows.append(row)
            for factor in ["treatment_id", "aggregate_fraction"]:
                result = permanova_one_way(distance_matrix, meta[factor], N_PERM, SEED)
                sensitivity_rows.append({"dataset": dataset, "distance": metric, "factor": factor, **result})

    return (
        pd.DataFrame(two_way_rows),
        pd.DataFrame(one_way_rows),
        pd.DataFrame(dispersion_rows),
        pd.DataFrame(pcoa_rows),
        pd.DataFrame(variance_rows),
        pd.DataFrame(sensitivity_rows),
    )


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    design = pd.read_csv(DERIVED_DIR / "sample_design.csv", encoding="utf-8-sig")
    design["treatment_order"] = design["treatment_order"].astype(int)
    design["aggregate_fraction_order"] = design["aggregate_fraction_order"].astype(int)
    # Treat the four aggregate fractions as repeated measures within plot; sample_id is the row identifier.
    design = design.sort_values(["treatment_order", "aggregate_fraction_order", "block"]).reset_index(drop=True)

    alpha_variants = pd.read_csv(DERIVED_DIR / "alpha_diversity_variants.csv", encoding="utf-8-sig")
    alpha_group, alpha_pooled, alpha_rates, alpha_anova, alpha_outliers = run_alpha_analysis(design, alpha_variants)
    alpha_group.to_csv(RESULTS_DIR / "alpha_diversity_by_group.csv", index=False, encoding="utf-8-sig")
    alpha_pooled.to_csv(RESULTS_DIR / "alpha_macro_pooled_contrasts.csv", index=False, encoding="utf-8-sig")
    alpha_rates.to_csv(RESULTS_DIR / "alpha_macro_rate_contrasts.csv", index=False, encoding="utf-8-sig")
    alpha_anova.to_csv(RESULTS_DIR / "alpha_fraction_anova.csv", index=False, encoding="utf-8-sig")
    alpha_outliers.to_csv(RESULTS_DIR / "alpha_outlier_sensitivity.csv", index=False, encoding="utf-8-sig")

    phylum_summary, phylum_tests, phylum_rates, phylum_fraction, phylum_screen, phylum_long = run_phylum_analysis(design)
    phylum_summary.to_csv(RESULTS_DIR / "focus_phylum_summary.csv", index=False, encoding="utf-8-sig")
    phylum_tests.to_csv(RESULTS_DIR / "focus_phylum_tests.csv", index=False, encoding="utf-8-sig")
    phylum_rates.to_csv(RESULTS_DIR / "focus_phylum_rate_contrasts.csv", index=False, encoding="utf-8-sig")
    phylum_fraction.to_csv(RESULTS_DIR / "focus_phylum_fraction_sensitivity.csv", index=False, encoding="utf-8-sig")
    phylum_screen.to_csv(RESULTS_DIR / "phylum_exploratory_screen.csv", index=False, encoding="utf-8-sig")
    phylum_long.to_csv(RESULTS_DIR / "phylum_plotmean_long.csv", index=False, encoding="utf-8-sig")

    perm_two, perm_one, dispersion, pcoa_coords, pcoa_var, perm_sensitivity = run_community_analysis(design)
    perm_two.to_csv(RESULTS_DIR / "permanova_two_way.csv", index=False, encoding="utf-8-sig")
    perm_one.to_csv(RESULTS_DIR / "permanova_one_way.csv", index=False, encoding="utf-8-sig")
    dispersion.to_csv(RESULTS_DIR / "dispersion_tests.csv", index=False, encoding="utf-8-sig")
    pcoa_coords.to_csv(RESULTS_DIR / "pcoa_coordinates.csv", index=False, encoding="utf-8-sig")
    pcoa_var.to_csv(RESULTS_DIR / "pcoa_variance.csv", index=False, encoding="utf-8-sig")
    perm_sensitivity.to_csv(RESULTS_DIR / "permanova_sensitivity.csv", index=False, encoding="utf-8-sig")

    summary = {
        "seed": SEED,
        "n_permutation": N_PERM,
        "n_dispersion_permutation": N_DISP_PERM,
        "n_samples": int(len(design)),
        "n_plots": int(design["plot"].nunique()),
        "treatments": TREATMENT_ORDER,
        "fractions": ALL_FRACTIONS,
    }
    (RESULTS_DIR / "analysis_settings.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("Statistics complete. Results written to 03_results/")


if __name__ == "__main__":
    main()
