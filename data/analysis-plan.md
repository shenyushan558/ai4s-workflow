# Analysis plan: computational reproduction of Wu et al. (2025)

## 1. Reproduction target and data provenance

- Target paper: Wu et al. (2025), *Soil and Tillage Research* 252, 106589, DOI 10.1016/j.still.2025.106589.
- Public dataset: Mendeley Data, DOI 10.17632/45w4xn6x22.1, CC BY 4.0, two OTU tables (bacteria and fungus).
- Companion metadata source: Wu et al. (2024), *Journal of Plant Nutrition and Fertilizers* 30(3), 457-468, DOI 10.11674/zwyf.2023432, used only to decode the shared experiment's site, treatment rates, crop, and aggregate fractions.
- No values from the paper or companion paper are entered into the statistical dataset. All microbial results come from the downloaded OTU tables. The site, crop, treatment rate decoding, and aggregate size boundaries are metadata taken from the authors' companion paper and marked accordingly.

## 2. Design and sample decoding

- 5 treatments: CK (no fertilizer, 0 t ha-1 biochar), NPK (chemical fertilizer only), NPK + 22.5 t ha-1 rice straw biochar (1%B, `NPK.1B`), NPK + 45 t ha-1 (2%B, `NPK.2B`), NPK + 90 t ha-1 (4%B, `NPK.4B`).
- 4 aggregate size fractions: >2 mm and 0.25-2 mm (macroaggregates, >0.25 mm), 0.053-0.25 mm (microaggregate), <0.053 mm (silt+clay).
- 3 replicate plots per treatment; each plot has one sample per aggregate fraction, giving 5 x 3 x 4 = 60 samples per kingdom.
- `plot_id` = treatment + replicate, shared across the four aggregate fractions to respect repeated sampling of fractions from the same plot.
- Sampling year, sequencing region/platform, and sampling season are not stated in the public dataset and are marked `not_reported`; `year=2024` is a release-year placeholder excluded from models.
- Return depth is not a treatment in this dataset and is stored as `return_depth_cm=0` with `return_depth_status=not_applicable`; no return-depth hypothesis is tested.

## 3. Pre-specified hypotheses and tests

### H1. Biochar increases microbial alpha diversity in macroaggregates

- Primary domain filtering: Kingdom == Bacteria for bacteria; Kingdom == Fungi for fungi.
- Alpha metrics: observed OTUs, Shannon index, Simpson index, Pielou evenness, Chao1 after exact hypergeometric rarefaction to the domain-specific minimum library size.
- Primary contrast (matching the paper's general claim): pooled biochar treatments (22.5, 45, 90 t ha-1) vs NPK within each macroaggregate fraction (>2 mm and 0.25-2 mm), using Welch two-sample t-tests on plot-level samples.
- Secondary contrast: each biochar rate vs NPK with Holm adjustment across the three rate contrasts.
- Also report one-way ANOVA across all 5 treatments per fraction and a combined-macroaggregate plot mean sensitivity analysis.

### H2. Biochar shifts key phylum relative abundances

- Focus phyla from the target paper: Proteobacteria and Chloroflexi (bacteria); Ascomycota and Basidiomycota (fungi).
- Primary unit: plot-level mean relative abundance across the four aggregate fractions (n=15 plots), avoiding pseudoreplication of fractions.
- Tests: one-way ANOVA across 5 treatments; pooled biochar vs NPK Welch t-test; each biochar rate vs NPK with Holm correction; Spearman rank trend across NPK+biochar rates (0, 22.5, 45, 90 t ha-1); per-fraction descriptive sensitivity analysis.
- For all named phyla with mean relative abundance >=0.1%, run exploratory Kruskal-Wallis tests across treatments with Benjamini-Hochberg FDR and report top shifted phyla.

### H3. Biochar and aggregate fraction structure microbial communities

- Primary distance: Bray-Curtis on sample relative abundances.
- Primary test: two-way sequential PERMANOVA with terms treatment, aggregate fraction, treatment x fraction; 1999 unrestricted permutations, seed 20261217, reporting R2, pseudo-F, and permutation p.
- Supporting tests: one-way PERMANOVA for treatment and fraction globally and within each aggregate fraction.
- Dispersion check: sample-level mean Bray-Curtis distance to other samples in the same treatment, per fraction, with 999 label permutations. PERMANOVA results are interpreted with dispersion heterogeneity in mind.
- Sensitivity: Jaccard presence/absence PERMANOVA and bacteria dataset including Archaea; unrarefied alpha diversity and genus-level alpha diversity for bacteria/fungi.

### H4. Enzyme, nutrient, Mantel, SEM, and network claims

- Enzyme activities, soil nutrients, and whole-soil samples are not present in the public data files.
- Therefore the paper's claims about carbon/phosphorus/NAG enzymes, Mantel correlations, SEM nutrient accumulation paths, and microbial co-occurrence networks cannot be reproduced and are recorded as `not_tested`.

### H5. Return depth, carbon fractions, yield, and GHG mechanism path

- Return depth, POC/MAOC, aggregate-mass carbon data, crop yield, and GHG fluxes are not present in the public data files.
- Those parts of the custom skill's full rice-oilseed-rape mechanism path are recorded as `not_tested`; this reproduction covers the organic-amendment -> aggregate fraction -> microbial community portion of the workflow.

## 4. Diagnostics, multiplicity, and reporting

- Alpha-level 0.05; report exact p-values, effect sizes/differences, and confidence intervals where applicable.
- Holm correction for three rate-vs-NPK contrasts; Benjamini-Hochberg FDR for exploratory phylum screening.
- Report low replication (n=3 plots per treatment x fraction) and limited power; do not convert non-significant results into claims of no effect.
- Figures use consistent treatment order CK -> NPK -> B22.5 -> B45 -> B90 and show raw plot points.
- Conclusions are entered into `reports/conclusion_matrix.csv` using the custom skill's verdict categories.
