# Data contract for straw-amendment mechanism analysis

This contract defines the standardized table used by `scripts/audit_dataset.py` and by the analysis workflow. It is a project schema for this skill, not a claim about a single mandatory field standard. The underlying measurement protocols and units should be checked against the cited FAO, USDA, IPCC, and software documentation in [official-sources-and-examples.md](official-sources-and-examples.md).

## 1. Table shape

Store data as a tidy table in CSV or UTF-8 text:

- one row = one analysis sample/measurement record;
- identifiers for the experimental unit and sampling event;
- treatment and design columns;
- response variables in named columns;
- no merged header rows, color coding, footnotes inside cells, or repeated unit text in numeric cells.

If an Excel file contains multiple sheets (soil chemistry, aggregates, microbial, yield, gas flux), export each sheet to a separate CSV retaining `sample_id`, then join on `sample_id` and design keys. Do not overwrite source files.

## 2. Required design columns

Use these standardized names. If raw columns differ, provide a JSON mapping file with a `columns` object (see section 8).

| Column | Type | Meaning / rule |
|---|---|---|
| `sample_id` | string | Unique record ID; must not be reused across dates, layers, or gas measurements |
| `site` | string | Experimental site/station |
| `year` | integer | Harvest or sampling year; record the convention in metadata |
| `season` | string | Standardized crop season, e.g. `rice` or `oilseed_rape` |
| `crop` | string | Crop species/rotation phase |
| `block` | string | Randomized block/replicate identifier |
| `plot` | string | Experimental plot identifier; usually the treatment unit |
| `return_depth_cm` | number | Straw-return/tillage depth in cm; keep numeric for ordered contrasts |
| `amendment_type` | string | Organic amendment class (e.g. none, straw, compost, manure, biochar, organic fertilizer) |

Useful optional design columns: `treatment_id`, `amendment_rate`, `amendment_rate_unit`, `fertilizer_treatment`, `sampling_date`, `days_after_treatment`, `soil_layer_top_cm`, `soil_layer_bottom_cm`, `soil_layer`, `subsample_id`, `latitude`, `longitude`.

## 3. Recommended response and covariate columns

Use only the columns measured in the project. Keep one unit per column and record the unit in the data dictionary.

### Soil carbon, chemistry, and physical properties

- `soc_g_kg`, `tn_g_kg`, `c_n_ratio`
- `soc_stock_mg_ha` (if calculated; record whether fixed-depth or equivalent soil mass)
- `poc_g_kg`, `maoc_g_kg`, `poc_share_pct`, `maoc_share_pct`, `doc_mg_kg`
- `bulk_density_g_cm3`, `coarse_fragment_pct`, `soil_moisture_pct`
- `soil_ph`, `ec_ds_m`, `clay_pct`, `silt_pct`, `sand_pct`

### Aggregate fractions and stability

- `mwd_mm`, `gmd_mm`, `aggregate_stability_pct`
- `macroaggregate_gt025_pct`, `microaggregate_025_0053_pct`, `silt_clay_lt0053_pct`
- aggregate-associated `soc_*` or `poc_*`/`maoc_*` columns if fraction-specific carbon was measured

### Microbial biomass, community, and function

- `mbc_mg_kg`, `mbn_mg_kg`
- `bacterial_16s_copies_per_g`, `fungal_its_copies_per_g` (absolute quantification if available)
- `bacterial_shannon`, `fungal_shannon`, `bacterial_chao1`, `fungal_chao1`
- ordination coordinates saved separately or as `bacterial_pcoa1`, `bacterial_pcoa2`, `fungal_pcoa1`, `fungal_pcoa2` with method/distance recorded
- enzyme activities such as `bg_activity`, `cbh_activity`, `nag_activity`, `pho_activity` (record substrate, assay unit, incubation time, and dry-soil basis)
- microbial feature tables, taxonomy tables, and QIIME 2 `.qza` artifacts should remain in dedicated microbiome folders; metadata `sample_id` must match exactly

### Agronomy and yield

- `grain_yield_kg_ha`, `biomass_kg_ha`, `harvest_index`
- `n_uptake_kg_ha`, `p_uptake_kg_ha`, `k_uptake_kg_ha`, `nue_pct`
- optional root traits such as `root_length_density_cm_cm3`, `root_diameter_mm`, `root_volume_cm3`

### Greenhouse gases

Choose and document one unit convention. Recommended names:

- `co2_flux_mg_c_m2_h`
- `ch4_flux_mg_c_m2_h`
- `n2o_flux_ug_n_m2_h`
- `cumulative_co2_kg_c_ha`, `cumulative_ch4_kg_c_ha`, `cumulative_n2o_kg_n_ha`
- `gwp_kg_co2eq_ha`, `ghgi_kg_co2eq_per_kg_yield`

Record the sign convention (positive = emission to atmosphere), chamber type, deployment time, gas chromatograph/analyzer, flux model, and the exact IPCC/GWP source and time horizon used. Do not hardcode a GWP factor without recording its source.

### Baseline and management covariates

- `initial_soc_g_kg`, `initial_tn_g_kg`, `initial_ph`
- `n_fertilizer_kg_ha`, `p_fertilizer_kg_ha`, `k_fertilizer_kg_ha`
- `straw_input_kg_ha`, `organic_c_input_kg_ha`, `experimental_years`
- `map_mm`, `mat_c`, irrigation/flooding regime, rice/rape cultivar

## 4. Coding and reference levels

Before modeling, explicitly define:

1. **Return-depth coding**: numeric `return_depth_cm` in centimetres, plus a factor `return_depth_class` if depth treatments are discrete. Preserve numeric order and do not relabel 20–30 cm as “deep” without recording the operational definition.
2. **Amendment coding**: harmonize synonyms (e.g. “CK”, “control”, “0” → `none`) only through a documented mapping table. Retain amendment rate and unit; do not pool compost, manure, and biochar into one “organic amendment” factor unless an explicit pooled-analysis hypothesis is pre-specified.
3. **Reference levels**: record the chosen intercept/reference combination (for example shallow rotary return × no amendment) in `01_metadata/analysis-plan.md` before fitting models.
4. **Season/year**: treat as factors with explicit order; for repeated measures, preserve the plot × year × season linkage. Never use the same `plot` identifier for different plots at different sites without including `site`.
5. **Soil layer**: keep `soil_layer_top_cm` and `soil_layer_bottom_cm`. Do not average layers before checking whether depth profiles and treatment × layer interactions are hypothesized.
6. **Experimental unit**: identify whether the treatment is assigned to `plot`, `block`, or a split-plot combination. Subsamples within a plot are repeated measurements or nested samples, not independent replicates.

## 5. Preprocessing rules

### Carbon stocks and fractions

- Keep POC and MAOC separate from bulk SOC; if `poc_share_pct` or `maoc_share_pct` is calculated, check that fractions are on the same dry-mass basis and sum consistently with the documentation.
- For SOC stocks, use the soil mass actually represented by the sampling layer: bulk density, coarse fragments, layer thickness, and the project’s fixed-depth or equivalent-soil-mass approach. Because deep tillage and straw placement can change bulk density and soil mass, a fixed-depth comparison of concentrations alone may misstate stock changes. Follow FAO GSOC-MRV and record the calculation in `01_metadata/calculations.md`.
- Do not recalculate POC/MAOC from bulk SOC unless a documented conversion/measurement exists.

### Gas flux processing

- Static chambers: follow USDA GRACEnet/Collier protocol and process concentration-time series with `HMR` documented options; retain model type (`HMR`, `LR`, or no flux), fit quality, flags, and the a priori rule for ambiguous series.
- Closed-loop/automatic chambers: follow the `fluxible` workflow documented in Methods in Ecology and Evolution; retain fit diagnostics and quality flags.
- Calculate cumulative emissions from the processed interval fluxes using the project’s documented trapezoidal or interpolation rule. Do not compute cumulative sums from unprocessed concentrations.
- Record chamber area, volume/effective height, temperature/pressure correction, sampling dates, and any flux detection limit.

### Microbial data processing

- Preserve raw FASTQ, denoising statistics, feature/ASV table, representative sequences, taxonomy, phylogenetic tree, and metadata from QIIME 2/DADA2.
- Report read counts before/after filtering, negative controls if present, sampling depth, and normalization/rarefaction choice. Do not let arbitrary rarefaction create treatment-biased losses.
- For differential abundance, use compositional-aware methods documented in the references (for example ANCOM-BC or microeco-supported workflows) and report the model/covariates. For absolute abundance, document qPCR/ddPCR copy-number and gene-copy assumptions.
- Functional predictions (`PICRUSt2`, `FUNGuild`) are not direct measurements; label them as predicted and require validation for mechanistic claims.

### Missing values, duplicates, and outliers

- Missing tokens are converted to blank only by the audit script; derive a missingness table and decide handling by variable role:
  - do not impute primary outcomes silently;
  - covariates may be imputed only with an explicit method and sensitivity analysis;
  - if a record is excluded, list `sample_id`, reason, and rule.
- Duplicate `sample_id` is an error and must be fixed before analysis. Legitimate repeated measurements need distinct `sample_id` values.
- Outliers are flagged by robust rules (modified z-score/IQR) plus visual/raw-record inspection. Never automatically delete or winsorize values. Run sensitivity analysis if influential.

## 6. Unit audit checklist

- [ ] Depth in cm, yield/biomass in kg ha⁻¹, SOC/POC/MAOC in g kg⁻¹ or stated stock unit.
- [ ] Bulk density in g cm⁻³; coarse fragments and aggregate fractions in % (not proportions 0–1).
- [ ] Flux units explicitly identified by gas and mass basis (C or N), area, and time.
- [ ] GWP/GHGI units and the GWP source/time horizon recorded.
- [ ] Enzyme units recorded with substrate, temperature, pH, incubation duration, and dry-soil basis.
- [ ] All factor levels and abbreviations have a dictionary entry.

## 7. Minimum metadata file

Create `01_metadata/data-dictionary.csv` with columns:

`column_name, definition, role (id/design/response/covariate), unit, allowed_values_or_range, missing_codes, instrument_or_protocol, source_file`

Create `01_metadata/package-versions.txt` with R/Python version, package versions, operating system, and random seeds.

## 8. Column mapping JSON

Provide a mapping when raw columns are not already named according to this contract:

```json
{
  "columns": {
    "sample_id": "SampleID",
    "site": "Station",
    "year": "Year",
    "season": "Season",
    "crop": "Crop",
    "block": "Block",
    "plot": "Plot",
    "return_depth_cm": "TillageDepth",
    "amendment_type": "Amendment",
    "poc_g_kg": "POC",
    "maoc_g_kg": "MAOC",
    "mwd_mm": "MWD",
    "grain_yield_kg_ha": "Yield"
  }
}
```

Only columns present in the mapping are renamed. Do not map two raw columns to one standard column. If a raw file already uses standard names, `--mapping` can be omitted.
