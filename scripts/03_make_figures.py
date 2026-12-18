#!/usr/bin/env python3
"""Create publication-quality figures for the Wu et al. (2025) reproduction."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DERIVED_DIR = PROJECT_ROOT / "02_derived"
RESULTS_DIR = PROJECT_ROOT / "03_results"
FIGURE_DIR = PROJECT_ROOT / "04_figures"

TREATMENT_ORDER = ["CK", "NPK", "B22.5", "B45", "B90"]
TREATMENT_COLORS = {
    "CK": "#999999",
    "NPK": "#0072B2",
    "B22.5": "#009E73",
    "B45": "#E69F00",
    "B90": "#D55E00",
}
FRACTION_ORDER = [">2 mm", "0.25-2 mm", "0.053-0.25 mm", "<0.053 mm"]
MACRO_FRACTIONS = [">2 mm", "0.25-2 mm"]
FRACTION_COLORS = {
    ">2 mm": "#CC79A7",
    "0.25-2 mm": "#56B4E9",
    "0.053-0.25 mm": "#009E73",
    "<0.053 mm": "#F0E442",
}
FRACTION_MARKERS = {">2 mm": "o", "0.25-2 mm": "s", "0.053-0.25 mm": "^", "<0.053 mm": "D"}

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def format_p(p: float) -> str:
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def format_p_comparison(p: float) -> str:
    if not np.isfinite(p):
        return "p=NA"
    if p < 0.001:
        return "p<0.001"
    return f"p={p:.3f}"


def save_figure(fig: plt.Figure, stem: str) -> None:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_DIR / f"{stem}.png", bbox_inches="tight")
    fig.savefig(FIGURE_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def jitter_points(count: int, width: float, rng: np.random.Generator) -> np.ndarray:
    if count <= 1:
        return np.zeros(count)
    return rng.uniform(-width, width, size=count)


def draw_box_and_points(
    ax: plt.Axes,
    values: Sequence[float],
    x_pos: float,
    color: str,
    rng: np.random.Generator,
    width: float = 0.26,
    point_size: float = 14,
) -> None:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return
    bp = ax.boxplot(
        [arr],
        positions=[x_pos],
        widths=width,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "black", "linewidth": 1.0},
        whiskerprops={"color": "#333333", "linewidth": 0.8},
        capprops={"color": "#333333", "linewidth": 0.8},
        boxprops={"linewidth": 0.7, "edgecolor": "#333333"},
        zorder=1,
    )
    bp["boxes"][0].set_facecolor(color)
    bp["boxes"][0].set_alpha(0.55)
    jitter = jitter_points(len(arr), width * 0.28, rng)
    ax.scatter(
        np.full(len(arr), x_pos) + jitter,
        arr,
        s=point_size,
        color=color,
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )


def fig1_data_coverage() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1), sharey=False)
    rng = np.random.default_rng(20261217)
    panels = [
        ("bacteria", "Bacteria (Kingdom = Bacteria)"),
        ("fungi", "Fungi (Kingdom = Fungi)"),
    ]
    for ax, (domain, title) in zip(axes, panels):
        meta = pd.read_csv(DERIVED_DIR / f"sample_metadata_{domain}.csv", encoding="utf-8-sig")
        rarefied_depth = int(meta["rarefied_depth"].iloc[0])
        for frac in FRACTION_ORDER:
            offset = FRACTION_ORDER.index(frac) - 1.5
            for t_idx, treatment in enumerate(TREATMENT_ORDER):
                vals = meta.loc[
                    (meta["treatment_id"] == treatment) & (meta["aggregate_fraction"] == frac),
                    "original_total_reads",
                ].to_numpy(dtype=float)
                x = t_idx + offset * 0.13
                jitter = jitter_points(len(vals), 0.035, rng)
                ax.scatter(
                    np.full(len(vals), x) + jitter,
                    vals / 1000,
                    s=22,
                    color=FRACTION_COLORS[frac],
                    edgecolor="white",
                    linewidth=0.35,
                    alpha=0.9,
                    zorder=3,
                )
        ax.axhline(rarefied_depth / 1000, color="#222222", linestyle="--", linewidth=1.0, zorder=1)
        ax.text(
            0.02,
            rarefied_depth / 1000,
            f" rarefaction = {rarefied_depth:,}",
            transform=ax.get_yaxis_transform(),
            va="bottom",
            ha="left",
            fontsize=8,
            color="#222222",
        )
        ax.set_xticks(range(len(TREATMENT_ORDER)))
        ax.set_xticklabels(TREATMENT_ORDER)
        ax.set_xlabel("Treatment")
        ax.set_ylabel("Domain-filtered reads (thousand)")
        ax.set_title(title, loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=0.2, linestyle=":")

    handles = [Patch(facecolor=FRACTION_COLORS[f], alpha=0.85, label=f) for f in FRACTION_ORDER]
    fig.legend(handles=handles, title="Aggregate fraction", loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("Data coverage and rarefaction threshold", fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "fig1_data_coverage")


def fig2_alpha_macroaggregates(design: pd.DataFrame) -> None:
    alpha = pd.read_csv(DERIVED_DIR / "alpha_diversity_variants.csv", encoding="utf-8-sig")
    alpha = alpha.merge(design, on="sample_id", how="left", validate="many_to_one")
    pooled = pd.read_csv(RESULTS_DIR / "alpha_macro_pooled_contrasts.csv", encoding="utf-8-sig")
    variants = [("bacteria_rarefied", "Bacteria"), ("fungi_rarefied", "Fungi")]
    metrics = [("observed_otus", "Observed OTUs (rarefied)"), ("shannon", "Shannon index")]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6), sharex=True)
    rng = np.random.default_rng(20261218)

    for row_idx, (variant, domain_label) in enumerate(variants):
        for col_idx, (metric, metric_label) in enumerate(metrics):
            ax = axes[row_idx, col_idx]
            sub = alpha[(alpha["variant"] == variant) & (alpha["aggregate_fraction"].isin(MACRO_FRACTIONS))]
            for t_idx, treatment in enumerate(TREATMENT_ORDER):
                for frac_idx, frac in enumerate(MACRO_FRACTIONS):
                    vals = sub.loc[
                        (sub["treatment_id"] == treatment) & (sub["aggregate_fraction"] == frac), metric
                    ].to_numpy(dtype=float)
                    x_pos = t_idx + (-0.18 if frac_idx == 0 else 0.18)
                    draw_box_and_points(ax, vals, x_pos, FRACTION_COLORS[frac], rng, width=0.28, point_size=18)
            # Pooled contrast annotation.
            p_lines = []
            for frac in MACRO_FRACTIONS:
                p_row = pooled[
                    (pooled["variant"] == variant)
                    & (pooled["fraction"] == frac)
                    & (pooled["metric"] == metric)
                ]
                if len(p_row):
                    p_lines.append(f"{frac}: p={format_p(float(p_row.iloc[0]['p_value']))}")
            ax.text(
                0.02,
                0.98,
                "Pooled biochar vs NPK\n" + "\n".join(p_lines),
                transform=ax.transAxes,
                va="top",
                ha="left",
                fontsize=8,
                bbox={"boxstyle": "round,pad=0.28", "facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.9},
            )
            ax.set_title(f"{domain_label} — {metric_label}", loc="left", fontweight="bold")
            ax.set_xticks(range(len(TREATMENT_ORDER)))
            ax.set_xticklabels(TREATMENT_ORDER)
            ax.set_ylabel(metric_label)
            ax.grid(axis="y", alpha=0.2, linestyle=":")
            if row_idx == 1:
                ax.set_xlabel("Treatment")

    handles = [Patch(facecolor=FRACTION_COLORS[f], alpha=0.75, label=f) for f in MACRO_FRACTIONS]
    fig.legend(handles=handles, title="Macroaggregate fraction", loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Microbial alpha diversity in macroaggregates", fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_figure(fig, "fig2_alpha_macroaggregates")


def fig3_pcoa_community() -> None:
    coords = pd.read_csv(RESULTS_DIR / "pcoa_coordinates.csv", encoding="utf-8-sig")
    variance = pd.read_csv(RESULTS_DIR / "pcoa_variance.csv", encoding="utf-8-sig")
    perm = pd.read_csv(RESULTS_DIR / "permanova_two_way.csv", encoding="utf-8-sig")
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.8))
    for ax, dataset, title in zip(axes, ["bacteria", "fungi"], ["Bacteria", "Fungi"]):
        sub = coords[coords["dataset"] == dataset]
        var = variance[variance["dataset"] == dataset].set_index("axis")
        for treatment in TREATMENT_ORDER:
            for fraction in FRACTION_ORDER:
                cell = sub[(sub["treatment_id"] == treatment) & (sub["aggregate_fraction"] == fraction)]
                if len(cell) == 0:
                    continue
                ax.scatter(
                    cell["PC1"],
                    cell["PC2"],
                    s=46,
                    color=TREATMENT_COLORS[treatment],
                    marker=FRACTION_MARKERS[fraction],
                    edgecolor="white",
                    linewidth=0.45,
                    alpha=0.92,
                    zorder=3,
                )
        ax.axhline(0, color="#cccccc", linewidth=0.6, zorder=0)
        ax.axvline(0, color="#cccccc", linewidth=0.6, zorder=0)
        ax.set_xlabel(f"PC1 ({var.loc['PC1', 'percent_explained_positive']:.1f}% of positive eigenvalues)")
        ax.set_ylabel(f"PC2 ({var.loc['PC2', 'percent_explained_positive']:.1f}% of positive eigenvalues)")
        ax.set_title(f"{title} community (Bray-Curtis)", loc="left", fontweight="bold")
        # PERMANOVA annotation.
        psub = perm[(perm["dataset"] == dataset) & (perm["analysis"] == "primary")]
        terms = {row["term"]: row for _, row in psub.iterrows()}
        text = (
            f"PERMANOVA (2-way):\n"
            f"Treatment: R²={terms['treatment (sequential)']['R2']:.3f}, {format_p_comparison(terms['treatment (sequential)']['p_value'])}\n"
            f"Fraction: R²={terms['fraction (sequential)']['R2']:.3f}, {format_p_comparison(terms['fraction (sequential)']['p_value'])}\n"
            f"Interaction: {format_p_comparison(terms['treatment x fraction']['p_value'])}"
        )
        ax.text(
            0.02,
            0.02,
            text,
            transform=ax.transAxes,
            va="bottom",
            ha="left",
            fontsize=7.5,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.9},
        )
        ax.grid(alpha=0.12, linestyle=":")

    treatment_handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=TREATMENT_COLORS[t], markersize=7, label=t) for t in TREATMENT_ORDER]
    fraction_handles = [Line2D([0], [0], marker=FRACTION_MARKERS[f], color="w", markerfacecolor="#555555", markersize=7, label=f) for f in FRACTION_ORDER]
    legend1 = fig.legend(handles=treatment_handles, title="Treatment", loc="center left", bbox_to_anchor=(0.995, 0.55), frameon=False)
    fig.add_artist(legend1)
    fig.legend(handles=fraction_handles, title="Aggregate fraction", loc="center left", bbox_to_anchor=(0.995, 0.27), frameon=False)
    fig.tight_layout(rect=[0, 0, 0.84, 1])
    save_figure(fig, "fig3_pcoa_community")


def fig4_focus_phylum_shifts() -> None:
    long = pd.read_csv(RESULTS_DIR / "phylum_plotmean_long.csv", encoding="utf-8-sig")
    tests = pd.read_csv(RESULTS_DIR / "focus_phylum_tests.csv", encoding="utf-8-sig")
    focus = [
        ("bacteria", "Proteobacteria"),
        ("bacteria", "Chloroflexi"),
        ("fungi", "Ascomycota"),
        ("fungi", "Basidiomycota"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.2))
    rng = np.random.default_rng(20261219)
    for ax, (domain, phylum) in zip(axes.flat, focus):
        sub = long[(long["domain"] == domain) & (long["phylum"] == phylum)]
        for t_idx, treatment in enumerate(TREATMENT_ORDER):
            vals = sub.loc[sub["treatment_id"] == treatment, "relative_abundance"].to_numpy(dtype=float) * 100.0
            draw_box_and_points(ax, vals, t_idx, TREATMENT_COLORS[treatment], rng, width=0.55, point_size=30)
        stats_row = tests[(tests["domain"] == domain) & (tests["phylum"] == phylum)]
        if len(stats_row):
            row = stats_row.iloc[0]
            ax.text(
                0.02,
                0.98,
                f"ANOVA p={format_p(float(row['anova_p']))}\nB45 vs NPK: p={format_p(float(row['b45_p_welch']))}, Holm={format_p(float(row['b45_p_holm']))}",
                transform=ax.transAxes,
                va="top",
                ha="left",
                fontsize=8,
                bbox={"boxstyle": "round,pad=0.28", "facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.9},
            )
        npk_mean = sub.loc[sub["treatment_id"] == "NPK", "relative_abundance"].mean() * 100.0
        ax.axhline(npk_mean, color=TREATMENT_COLORS["NPK"], linestyle="--", linewidth=1.0, alpha=0.8)
        ax.set_xticks(range(len(TREATMENT_ORDER)))
        ax.set_xticklabels(TREATMENT_ORDER)
        ax.set_xlabel("Treatment")
        ax.set_ylabel(f"{phylum} relative abundance (%)")
        ax.set_title(f"{domain.capitalize()} — {phylum}", loc="left", fontweight="bold")
        ax.set_ylim(bottom=0, top=max(1, float(sub["relative_abundance"].max() * 115)))
        ax.grid(axis="y", alpha=0.18, linestyle=":")
    fig.suptitle("Phylum-level shifts across treatments (plot-level mean across aggregate fractions)", fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_figure(fig, "fig4_focus_phylum_shifts")


def fig5_permanova_dispersion() -> None:
    perm = pd.read_csv(RESULTS_DIR / "permanova_two_way.csv", encoding="utf-8-sig")
    disp = pd.read_csv(RESULTS_DIR / "dispersion_tests.csv", encoding="utf-8-sig")
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3), gridspec_kw={"width_ratios": [1.05, 1.0]})
    ax = axes[0]
    terms = [("treatment (sequential)", "Treatment"), ("fraction (sequential)", "Fraction"), ("treatment x fraction", "Interaction")]
    x = np.arange(len(terms))
    width = 0.35
    for idx, (dataset, color, label) in enumerate([("bacteria", TREATMENT_COLORS["NPK"], "Bacteria"), ("fungi", TREATMENT_COLORS["B45"], "Fungi")]):
        sub = perm[(perm["dataset"] == dataset) & (perm["analysis"] == "primary")]
        values, pvals = [], []
        for term, _ in terms:
            row = sub[sub["term"] == term].iloc[0]
            values.append(float(row["R2"]) * 100.0)
            pvals.append(float(row["p_value"]))
        bars = ax.bar(x + (-width / 2 if idx == 0 else width / 2), values, width=width, color=color, label=label, edgecolor="black", linewidth=0.5)
        for bar, pval in zip(bars, pvals):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.35,
                format_p_comparison(pval),
                ha="center",
                va="bottom",
                fontsize=7.5,
                rotation=0,
            )
    ax.set_xticks(x)
    ax.set_xticklabels([label for _, label in terms])
    ax.set_ylabel("PERMANOVA R² (%)")
    ax.set_title("Two-way Bray-Curtis PERMANOVA", loc="left", fontweight="bold")
    ax.legend(frameon=False, loc="upper right")
    ax.set_ylim(0, max(20, ax.get_ylim()[1] * 1.18))
    ax.grid(axis="y", alpha=0.18, linestyle=":")

    # Dispersion p-value heatmap.
    ax2 = axes[1]
    fraction_order = ["all"] + FRACTION_ORDER
    matrix = np.zeros((2, len(fraction_order)))
    annotations = np.empty((2, len(fraction_order)), dtype=object)
    for r_idx, dataset in enumerate(["bacteria", "fungi"]):
        for c_idx, fraction in enumerate(fraction_order):
            row = disp[(disp["dataset"] == dataset) & (disp["fraction"] == fraction)]
            p = float(row["p_value"].iloc[0]) if len(row) else np.nan
            matrix[r_idx, c_idx] = -math.log10(max(p, 1e-4))
            star = "*" if p < 0.05 else ""
            annotations[r_idx, c_idx] = f"{format_p(p)}{star}"
    im = ax2.imshow(matrix, aspect="auto", cmap="YlOrRd", vmin=0, vmax=max(3.5, float(matrix.max())))
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["Bacteria", "Fungi"])
    ax2.set_xticks(range(len(fraction_order)))
    ax2.set_xticklabels(["All" if f == "all" else f for f in fraction_order], rotation=25, ha="right")
    for r_idx in range(2):
        for c_idx in range(len(fraction_order)):
            ax2.text(
                c_idx,
                r_idx,
                annotations[r_idx, c_idx],
                ha="center",
                va="center",
                fontsize=8,
                color="white" if matrix[r_idx, c_idx] > 2.3 else "black",
                fontweight="bold" if str(annotations[r_idx, c_idx]).endswith("*") else "normal",
            )
    ax2.set_title("Dispersion heterogeneity (permutation p)", loc="left", fontweight="bold")
    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("-log10(p)")
    fig.suptitle("Community composition effects and dispersion diagnostics", fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "fig5_permanova_dispersion")


def fig6_phylum_heatmap() -> None:
    long = pd.read_csv(RESULTS_DIR / "phylum_plotmean_long.csv", encoding="utf-8-sig")
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.3), gridspec_kw={"width_ratios": [1.15, 1.0]})
    for ax, domain, title, max_taxa in zip(axes, ["bacteria", "fungi"], ["Bacteria", "Fungi"], [12, 10]):
        sub = long[long["domain"] == domain]
        means = sub.groupby("phylum")["relative_abundance"].mean().sort_values(ascending=False)
        selected = [p for p in means.index if means[p] >= 0.005][:max_taxa]
        mat = np.zeros((len(selected), len(TREATMENT_ORDER)))
        annot = np.empty((len(selected), len(TREATMENT_ORDER)), dtype=object)
        for i, phylum in enumerate(selected):
            treatment_means = []
            for j, treatment in enumerate(TREATMENT_ORDER):
                vals = sub[(sub["phylum"] == phylum) & (sub["treatment_id"] == treatment)]["relative_abundance"].to_numpy(dtype=float)
                mean_pct = float(np.mean(vals) * 100.0)
                treatment_means.append(mean_pct)
                annot[i, j] = f"{mean_pct:.2f}"
            treatment_means = np.asarray(treatment_means)
            sd = float(np.std(treatment_means, ddof=1)) if len(treatment_means) > 1 else 1.0
            mat[i, :] = (treatment_means - np.mean(treatment_means)) / sd if sd > 0 else 0.0
        sns.heatmap(
            mat,
            ax=ax,
            cmap="RdBu_r",
            center=0,
            vmin=-2.2,
            vmax=2.2,
            annot=annot,
            fmt="",
            annot_kws={"fontsize": 7.5},
            linewidths=0.4,
            linecolor="white",
            cbar_kws={"label": "Within-phylum z-score (across treatments)"},
            xticklabels=TREATMENT_ORDER,
            yticklabels=selected,
        )
        ax.set_title(f"{title}: mean relative abundance (%) by treatment", loc="left", fontweight="bold")
        ax.set_xlabel("Treatment")
        ax.set_ylabel("Phylum")
        ax.tick_params(axis="x", rotation=0)
        ax.tick_params(axis="y", rotation=0)
    fig.suptitle("Phylum-level community profiles (plot-level means across aggregate fractions)", fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "fig6_phylum_heatmap")


def write_captions() -> None:
    captions = """# Figure captions

## Figure 1. Data coverage and rarefaction threshold
Domain-filtered sequencing depth for bacterial (Kingdom = Bacteria) and fungal (Kingdom = Fungi) OTU tables. Each point is one sample; colors indicate the four aggregate size fractions. Dashed horizontal lines show the minimum library size used for hypergeometric rarefaction (bacteria: 54,315 reads; fungi: 47,368 reads).

## Figure 2. Microbial alpha diversity in macroaggregates
Observed OTU richness and Shannon diversity after rarefaction in the two macroaggregate fractions (>2 mm and 0.25-2 mm). Boxplots show median and interquartile range; points show individual replicate plots (n = 3). Inset p-values are Welch t-tests comparing all three biochar rates pooled vs NPK, matching the paper's general biochar-vs-NPK claim.

## Figure 3. Bray-Curtis PCoA of bacterial and fungal communities
Principal coordinates analysis of Bray-Curtis dissimilarity on sample-level relative abundances. Points are colored by treatment and shaped by aggregate fraction. Percentages are the proportions of the positive eigenvalue sum explained by each axis. Inset statistics are two-way sequential PERMANOVA results (1,999 unrestricted permutations, seed 20261217).

## Figure 4. Relative abundance of paper-reported focus phyla
Plot-level mean relative abundance (across the four aggregate fractions) for Proteobacteria, Chloroflexi, Ascomycota, and Basidiomycota. Boxplots show n = 3 plots per treatment; dashed horizontal lines mark the NPK mean. Inset values report five-treatment ANOVA p and B45 vs NPK Welch p/Holm-adjusted p.

## Figure 5. Community composition effects and dispersion diagnostics
Left: two-way Bray-Curtis PERMANOVA R-squared for treatment, aggregate fraction, and their interaction in bacteria and fungi, with permutation p-values. Right: permutation p-values for differences in within-treatment Bray-Curtis dispersion across fractions; values below 0.05 (marked with *) indicate unequal dispersion and require caution when interpreting PERMANOVA.

## Figure 6. Phylum-level community profiles
Heatmap of plot-level mean relative abundance (%) by treatment for the most abundant named phyla. Cell colors are within-phylum z-scores across the five treatments; numbers are mean relative abundance (%). Unassigned phyla are excluded from the heatmap but retained in alpha and beta diversity calculations.
"""
    (FIGURE_DIR / "figure_captions.md").write_text(captions, encoding="utf-8")


def main() -> None:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    design = pd.read_csv(DERIVED_DIR / "sample_design.csv", encoding="utf-8-sig")
    fig1_data_coverage()
    fig2_alpha_macroaggregates(design)
    fig3_pcoa_community()
    fig4_focus_phylum_shifts()
    fig5_permanova_dispersion()
    fig6_phylum_heatmap()
    write_captions()
    print("Figures written to 04_figures/")


if __name__ == "__main__":
    main()
