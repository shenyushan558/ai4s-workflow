#!/usr/bin/env python3
"""Audit a straw-amendment mechanism-path dataset without altering source data.

This script uses only the Python standard library. It maps columns to the
standard contract, normalizes whitespace/missing tokens, validates design and
numeric fields, summarizes missingness and design coverage, computes numeric
summary statistics and pairwise correlations, flags robust outliers, and writes
an auditable cleaned CSV plus Markdown/CSV reports. It never deletes outliers
or imputes missing values.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple


REQUIRED_COLUMNS = [
    "sample_id",
    "site",
    "year",
    "season",
    "crop",
    "block",
    "plot",
    "return_depth_cm",
    "amendment_type",
]

KNOWN_NUMERIC_COLUMNS = {
    "year",
    "return_depth_cm",
    "amendment_rate",
    "days_after_treatment",
    "soil_layer_top_cm",
    "soil_layer_bottom_cm",
    "latitude",
    "longitude",
    "soc_g_kg",
    "tn_g_kg",
    "c_n_ratio",
    "soc_stock_mg_ha",
    "poc_g_kg",
    "maoc_g_kg",
    "poc_share_pct",
    "maoc_share_pct",
    "doc_mg_kg",
    "bulk_density_g_cm3",
    "coarse_fragment_pct",
    "soil_moisture_pct",
    "soil_ph",
    "ec_ds_m",
    "clay_pct",
    "silt_pct",
    "sand_pct",
    "mwd_mm",
    "gmd_mm",
    "aggregate_stability_pct",
    "macroaggregate_gt025_pct",
    "microaggregate_025_0053_pct",
    "silt_clay_lt0053_pct",
    "mbc_mg_kg",
    "mbn_mg_kg",
    "bacterial_16s_copies_per_g",
    "fungal_its_copies_per_g",
    "bacterial_shannon",
    "fungal_shannon",
    "bacterial_chao1",
    "fungal_chao1",
    "bg_activity",
    "cbh_activity",
    "nag_activity",
    "pho_activity",
    "grain_yield_kg_ha",
    "biomass_kg_ha",
    "harvest_index",
    "n_uptake_kg_ha",
    "p_uptake_kg_ha",
    "k_uptake_kg_ha",
    "nue_pct",
    "root_length_density_cm_cm3",
    "root_diameter_mm",
    "root_volume_cm3",
    "co2_flux_mg_c_m2_h",
    "ch4_flux_mg_c_m2_h",
    "n2o_flux_ug_n_m2_h",
    "cumulative_co2_kg_c_ha",
    "cumulative_ch4_kg_c_ha",
    "cumulative_n2o_kg_n_ha",
    "gwp_kg_co2eq_ha",
    "ghgi_kg_co2eq_per_kg_yield",
    "initial_soc_g_kg",
    "initial_tn_g_kg",
    "initial_ph",
    "n_fertilizer_kg_ha",
    "p_fertilizer_kg_ha",
    "k_fertilizer_kg_ha",
    "straw_input_kg_ha",
    "organic_c_input_kg_ha",
    "experimental_years",
    "map_mm",
    "mat_c",
}

CATEGORICAL_COLUMNS = {
    "sample_id",
    "site",
    "season",
    "crop",
    "block",
    "plot",
    "amendment_type",
    "treatment_id",
    "soil_layer",
    "subsample_id",
    "sampling_date",
    "amendment_rate_unit",
    "fertilizer_treatment",
    "rice_cultivar",
    "rape_cultivar",
    "irrigation_regime",
}

DESIGN_NUMERIC_COLUMNS = {
    "year",
    "return_depth_cm",
    "amendment_rate",
    "days_after_treatment",
    "soil_layer_top_cm",
    "soil_layer_bottom_cm",
    "latitude",
    "longitude",
}

MISSING_TOKENS = {"", "na", "n/a", "nan", "null", ".", "缺失", "缺失值", "—", "–"}

NONNEGATIVE_COLUMNS = {
    "return_depth_cm",
    "amendment_rate",
    "days_after_treatment",
    "soil_layer_top_cm",
    "soil_layer_bottom_cm",
    "soc_g_kg",
    "tn_g_kg",
    "c_n_ratio",
    "soc_stock_mg_ha",
    "poc_g_kg",
    "maoc_g_kg",
    "doc_mg_kg",
    "bulk_density_g_cm3",
    "ec_ds_m",
    "clay_pct",
    "silt_pct",
    "sand_pct",
    "mwd_mm",
    "gmd_mm",
    "aggregate_stability_pct",
    "macroaggregate_gt025_pct",
    "microaggregate_025_0053_pct",
    "silt_clay_lt0053_pct",
    "mbc_mg_kg",
    "mbn_mg_kg",
    "bacterial_16s_copies_per_g",
    "fungal_its_copies_per_g",
    "bacterial_shannon",
    "fungal_shannon",
    "bacterial_chao1",
    "fungal_chao1",
    "bg_activity",
    "cbh_activity",
    "nag_activity",
    "pho_activity",
    "grain_yield_kg_ha",
    "biomass_kg_ha",
    "harvest_index",
    "n_uptake_kg_ha",
    "p_uptake_kg_ha",
    "k_uptake_kg_ha",
    "nue_pct",
    "root_length_density_cm_cm3",
    "root_diameter_mm",
    "root_volume_cm3",
    "initial_soc_g_kg",
    "initial_tn_g_kg",
    "n_fertilizer_kg_ha",
    "p_fertilizer_kg_ha",
    "k_fertilizer_kg_ha",
    "straw_input_kg_ha",
    "organic_c_input_kg_ha",
    "experimental_years",
    "map_mm",
}

PERCENT_COLUMNS = {
    "poc_share_pct",
    "maoc_share_pct",
    "coarse_fragment_pct",
    "clay_pct",
    "silt_pct",
    "sand_pct",
    "aggregate_stability_pct",
    "macroaggregate_gt025_pct",
    "microaggregate_025_0053_pct",
    "silt_clay_lt0053_pct",
}


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Audit a straw-amendment mechanism-path dataset without deleting or imputing records."
    )
    parser.add_argument("--input", required=True, help="Input CSV file")
    parser.add_argument("--mapping", default=None, help="Optional JSON mapping with a 'columns' object")
    parser.add_argument("--outdir", default="audit_output", help="Output directory")
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Return exit code 1 when warnings are present (errors always return 1)",
    )
    return parser.parse_args(argv)


def normalize_text(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


def is_missing(value: Any) -> bool:
    return normalize_text(value).casefold() in MISSING_TOKENS


def parse_number(value: Any) -> Tuple[bool, Optional[float]]:
    text = normalize_text(value)
    if text.casefold() in MISSING_TOKENS:
        return True, None
    try:
        number = float(text)
    except ValueError:
        return False, None
    if not math.isfinite(number):
        return False, None
    return True, number


def format_number(value: float) -> str:
    if abs(value - round(value)) < 1e-12 and abs(value) < 1e15:
        return str(int(round(value)))
    return format(value, ".12g")


def read_csv_with_fallback(path: Path) -> Tuple[List[str], List[Dict[str, str]], str]:
    encodings = ["utf-8-sig", "gb18030"]
    last_error: Optional[Exception] = None
    for encoding in encodings:
        try:
            with path.open("r", encoding=encoding, newline="") as handle:
                reader = csv.DictReader(handle)
                if reader.fieldnames is None:
                    raise ValueError("CSV has no header row")
                headers = [normalize_text(name) for name in reader.fieldnames]
                rows: List[Dict[str, str]] = []
                for raw_row in reader:
                    row = {}
                    for original_name, normalized_name in zip(reader.fieldnames, headers):
                        row[normalized_name] = normalize_text(raw_row.get(original_name, ""))
                    rows.append(row)
            return headers, rows, encoding
        except (UnicodeDecodeError, csv.Error) as exc:
            last_error = exc
    raise RuntimeError(f"Unable to read CSV with supported encodings: {last_error}")


def load_mapping(path: Optional[str]) -> Dict[str, str]:
    if not path:
        return {}
    mapping_path = Path(path)
    with mapping_path.open("r", encoding="utf-8-sig") as handle:
        raw = json.load(handle)
    if not isinstance(raw, dict) or not isinstance(raw.get("columns"), dict):
        raise ValueError("Mapping JSON must contain a 'columns' object")
    columns: Dict[str, str] = {}
    for standard_name, source_name in raw["columns"].items():
        standard = normalize_text(standard_name)
        source = normalize_text(source_name)
        if not standard or not source:
            raise ValueError("Mapping keys and values must be non-empty strings")
        columns[standard] = source
    if len(set(columns.values())) != len(columns.values()):
        raise ValueError("Two standard columns cannot map to the same raw column")
    return columns


def apply_mapping(
    headers: List[str], rows: List[Dict[str, str]], mapping: Dict[str, str]
) -> Tuple[List[str], List[Dict[str, str]], List[str]]:
    errors: List[str] = []
    reverse = {source: standard for standard, source in mapping.items()}
    for source in reverse:
        if source not in headers:
            errors.append(f"Mapped source column not found in input: {source!r}")
    mapped_headers: List[str] = []
    seen: Counter[str] = Counter()
    for header in headers:
        target = reverse.get(header, header)
        mapped_headers.append(target)
        seen[target] += 1
    for column, count in seen.items():
        if count > 1:
            errors.append(f"Duplicate standard column after mapping: {column!r} ({count} times)")
    mapped_rows: List[Dict[str, str]] = []
    for row in rows:
        mapped_rows.append({reverse.get(key, key): value for key, value in row.items()})
    return mapped_headers, mapped_rows, errors


def quantile(values: Sequence[float], probability: float) -> float:
    if not values:
        return float("nan")
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = (len(ordered) - 1) * probability
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1.0 - fraction) + ordered[upper] * fraction


def sample_sd(values: Sequence[float]) -> float:
    if len(values) < 2:
        return float("nan")
    mean_value = statistics.fmean(values)
    return math.sqrt(sum((v - mean_value) ** 2 for v in values) / (len(values) - 1))


def pearson_corr(xs: Sequence[float], ys: Sequence[float]) -> Optional[float]:
    if len(xs) < 3 or len(xs) != len(ys):
        return None
    mean_x = statistics.fmean(xs)
    mean_y = statistics.fmean(ys)
    dx = [x - mean_x for x in xs]
    dy = [y - mean_y for y in ys]
    denom_x = sum(v * v for v in dx)
    denom_y = sum(v * v for v in dy)
    if denom_x <= 0 or denom_y <= 0:
        return None
    return sum(a * b for a, b in zip(dx, dy)) / math.sqrt(denom_x * denom_y)


def average_ranks(values: Sequence[float]) -> List[float]:
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    ranks = [0.0] * len(values)
    index = 0
    while index < len(indexed):
        end = index + 1
        while end < len(indexed) and indexed[end][1] == indexed[index][1]:
            end += 1
        average_rank = (index + 1 + end) / 2.0
        for position in range(index, end):
            ranks[indexed[position][0]] = average_rank
        index = end
    return ranks


def spearman_corr(xs: Sequence[float], ys: Sequence[float]) -> Optional[float]:
    if len(xs) < 3:
        return None
    return pearson_corr(average_ranks(xs), average_ranks(ys))


def infer_numeric_columns(headers: List[str], rows: List[Dict[str, str]]) -> List[str]:
    numeric: List[str] = []
    for header in headers:
        if header in KNOWN_NUMERIC_COLUMNS:
            numeric.append(header)
            continue
        if header in CATEGORICAL_COLUMNS or header in REQUIRED_COLUMNS:
            continue
        values = [row.get(header, "") for row in rows if not is_missing(row.get(header, ""))]
        if not values:
            continue
        parseable = sum(1 for value in values if parse_number(value)[0] and parse_number(value)[1] is not None)
        if parseable / len(values) >= 0.8:
            numeric.append(header)
    return numeric


def validate_ranges(column: str, value: float) -> Optional[str]:
    if column == "year" and not (1900 <= value <= 2200):
        return f"year outside 1900-2200: {value}"
    if column in PERCENT_COLUMNS and not (0 <= value <= 100):
        return f"percentage outside 0-100: {value}"
    if column in {"soil_ph", "initial_ph"} and not (0 <= value <= 14):
        return f"pH outside 0-14: {value}"
    if column in NONNEGATIVE_COLUMNS and value < 0:
        return f"negative value in nonnegative metric: {value}"
    if column == "latitude" and not (-90 <= value <= 90):
        return f"latitude outside -90 to 90: {value}"
    if column == "longitude" and not (-180 <= value <= 180):
        return f"longitude outside -180 to 180: {value}"
    return None


def group_values(
    rows: Sequence[Dict[str, str]],
    numeric_rows: Sequence[Dict[str, Optional[float]]],
    column: str,
    group_columns: Sequence[str],
) -> Dict[Tuple[str, ...], List[Tuple[int, float]]]:
    groups: Dict[Tuple[str, ...], List[Tuple[int, float]]] = defaultdict(list)
    for index, (row, parsed) in enumerate(zip(rows, numeric_rows)):
        value = parsed.get(column)
        if value is None:
            continue
        key = tuple(row.get(group_col, "") for group_col in group_columns)
        groups[key].append((index, value))
    return groups


def detect_outliers(
    rows: Sequence[Dict[str, str]],
    numeric_rows: Sequence[Dict[str, Optional[float]]],
    numeric_columns: Sequence[str],
) -> List[Dict[str, str]]:
    flags: List[Dict[str, str]] = []
    candidate_columns = [
        column
        for column in numeric_columns
        if column not in DESIGN_NUMERIC_COLUMNS
    ]
    preview_fields = list(rows[0].keys()) if rows else []
    fine_groups = [
        col
        for col in ["site", "year", "season", "soil_layer", "return_depth_cm", "amendment_type"]
        if col in preview_fields
    ]
    medium_groups = [col for col in ["site", "year", "season"] if col in preview_fields]
    all_indices = list(range(len(rows)))

    for column in candidate_columns:
        seen_flagged: Set[Tuple[int, str]] = set()
        fine = group_values(rows, numeric_rows, column, fine_groups or ["__all__"])
        medium = group_values(rows, numeric_rows, column, medium_groups or ["__all__"])
        for fine_key, fine_items in fine.items():
            if len(fine_items) >= 5:
                items = fine_items
                scope = "within treatment×site/year/season/layer"
                group_label = "|".join(fine_key)
            else:
                # Fall back to site/year/season groups, then to the whole dataset.
                fallback_key = None
                if medium_groups:
                    first_index = fine_items[0][0]
                    fallback_key = tuple(rows[first_index].get(col, "") for col in medium_groups)
                medium_items = medium.get(fallback_key, []) if fallback_key is not None else []
                if len(medium_items) >= 5:
                    items = medium_items
                    scope = "within site/year/season"
                    group_label = "|".join(fallback_key) if fallback_key is not None else "all"
                else:
                    items = [
                        (idx, numeric_rows[idx][column])
                        for idx in all_indices
                        if numeric_rows[idx].get(column) is not None
                    ]
                    scope = "whole dataset"
                    group_label = "all"
                    if len(items) < 5:
                        continue

            values = [value for _, value in items]
            if len(values) < 5:
                continue
            median_value = statistics.median(values)
            mad_value = statistics.median(abs(value - median_value) for value in values)
            q1 = quantile(values, 0.25)
            q3 = quantile(values, 0.75)
            iqr = q3 - q1
            flagged_here: Dict[int, Dict[str, str]] = {}
            if mad_value > 0:
                for index, value in items:
                    modified_z = 0.6745 * (value - median_value) / mad_value
                    if abs(modified_z) > 3.5:
                        flagged_here[index] = {
                            "method": "modified_z_MAD",
                            "score_or_bound": f"{modified_z:.4f}",
                        }
            elif iqr > 0:
                lower = q1 - 1.5 * iqr
                upper = q3 + 1.5 * iqr
                for index, value in items:
                    if value < lower or value > upper:
                        flagged_here[index] = {
                            "method": "Tukey_1.5_IQR",
                            "score_or_bound": f"fence=({lower:.6g},{upper:.6g})",
                        }
            for index, detail in flagged_here.items():
                flag_key = (index, column)
                if flag_key in seen_flagged:
                    continue
                seen_flagged.add(flag_key)
                flags.append(
                    {
                        "sample_id": rows[index].get("sample_id", ""),
                        "column": column,
                        "value": format_number(numeric_rows[index][column] or 0.0),
                        "scope": scope,
                        "group": group_label,
                        "group_n": str(len(items)),
                        "group_median": format_number(median_value),
                        "group_mad": format_number(mad_value),
                        "group_iqr": format_number(iqr),
                        **detail,
                    }
                )
    return flags


def write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[Dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def markdown_table(headers: Sequence[str], rows: Sequence[Sequence[Any]], max_rows: Optional[int] = None) -> str:
    selected = list(rows[:max_rows]) if max_rows is not None else list(rows)
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in selected:
        lines.append("| " + " | ".join(str(cell).replace("|", "\\|") for cell in row) + " |")
    return "\n".join(lines)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    input_path = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    errors: List[str] = []
    warnings: List[str] = []

    if not input_path.exists():
        print(f"ERROR: input file not found: {input_path}", file=sys.stderr)
        return 2

    try:
        mapping = load_mapping(args.mapping)
    except Exception as exc:
        print(f"ERROR: could not read mapping: {exc}", file=sys.stderr)
        return 2

    try:
        raw_headers, raw_rows, source_encoding = read_csv_with_fallback(input_path)
    except Exception as exc:
        print(f"ERROR: could not read CSV: {exc}", file=sys.stderr)
        return 2

    headers, rows, mapping_errors = apply_mapping(raw_headers, raw_rows, mapping)
    errors.extend(mapping_errors)
    if not rows:
        errors.append("Input CSV contains no data rows")

    missing_required = [column for column in REQUIRED_COLUMNS if column not in headers]
    for column in missing_required:
        errors.append(f"Missing required column: {column}")

    numeric_columns = infer_numeric_columns(headers, rows)
    numeric_rows: List[Dict[str, Optional[float]]] = []
    numeric_parse_errors: List[Dict[str, str]] = []
    for row_index, row in enumerate(rows, start=2):
        parsed_row: Dict[str, Optional[float]] = {}
        for column in numeric_columns:
            ok, value = parse_number(row.get(column, ""))
            parsed_row[column] = value if ok else None
            if not ok:
                numeric_parse_errors.append(
                    {
                        "csv_row": str(row_index),
                        "sample_id": row.get("sample_id", ""),
                        "column": column,
                        "value": row.get(column, ""),
                    }
                )
        numeric_rows.append(parsed_row)
    if numeric_parse_errors:
        errors.append(f"Found {len(numeric_parse_errors)} non-numeric values in numeric columns")

    # Required design fields must be populated.
    for column in REQUIRED_COLUMNS:
        if column not in headers:
            continue
        missing_count = sum(1 for row in rows if is_missing(row.get(column, "")))
        if missing_count:
            message = f"Required column {column!r} has {missing_count} missing value(s)"
            if column in {"sample_id", "block", "plot", "return_depth_cm", "amendment_type"}:
                errors.append(message)
            else:
                warnings.append(message)

    sample_ids = [row.get("sample_id", "") for row in rows if not is_missing(row.get("sample_id", ""))]
    duplicate_ids = sorted(sample_id for sample_id, count in Counter(sample_ids).items() if count > 1)
    if duplicate_ids:
        errors.append(
            "Duplicate sample_id value(s): " + ", ".join(duplicate_ids[:20])
            + (" ..." if len(duplicate_ids) > 20 else "")
        )

    # Exact duplicate data rows excluding sample_id.
    non_id_headers = [column for column in headers if column != "sample_id"]
    signature_counts = Counter(tuple(row.get(column, "") for column in non_id_headers) for row in rows)
    duplicate_signatures = sum(count - 1 for count in signature_counts.values() if count > 1)
    if duplicate_signatures:
        warnings.append(
            f"{duplicate_signatures} row(s) duplicate all non-sample_id fields; check for accidental duplicate records"
        )

    # Range checks and nonnegative constraints.
    range_messages: List[Dict[str, str]] = []
    for row_index, (row, parsed) in enumerate(zip(rows, numeric_rows), start=2):
        for column, value in parsed.items():
            if value is None:
                continue
            issue = validate_ranges(column, value)
            if issue:
                range_messages.append(
                    {
                        "csv_row": str(row_index),
                        "sample_id": row.get("sample_id", ""),
                        "column": column,
                        "value": format_number(value),
                        "issue": issue,
                    }
                )
    if range_messages:
        warnings.append(f"Found {len(range_messages)} range/nonnegative check warning(s)")

    # Missingness table.
    missing_rows: List[Dict[str, str]] = []
    for column in headers:
        missing_count = sum(1 for row in rows if is_missing(row.get(column, "")))
        pct = (100.0 * missing_count / len(rows)) if rows else 0.0
        missing_rows.append(
            {
                "column": column,
                "n_rows": str(len(rows)),
                "n_missing": str(missing_count),
                "pct_missing": f"{pct:.2f}",
            }
        )
    write_csv(outdir / "missingness.csv", ["column", "n_rows", "n_missing", "pct_missing"], missing_rows)

    # Numeric summary table.
    summary_rows: List[Dict[str, str]] = []
    for column in numeric_columns:
        values = [parsed[column] for parsed in numeric_rows if parsed.get(column) is not None]
        if values:
            summary_rows.append(
                {
                    "column": column,
                    "n_valid": str(len(values)),
                    "n_missing": str(len(rows) - len(values)),
                    "mean": format_number(statistics.fmean(values)),
                    "sd": "" if len(values) < 2 else format_number(sample_sd(values)),
                    "min": format_number(min(values)),
                    "p25": format_number(quantile(values, 0.25)),
                    "median": format_number(statistics.median(values)),
                    "p75": format_number(quantile(values, 0.75)),
                    "max": format_number(max(values)),
                }
            )
        else:
            summary_rows.append(
                {
                    "column": column,
                    "n_valid": "0",
                    "n_missing": str(len(rows)),
                    "mean": "", "sd": "", "min": "", "p25": "", "median": "", "p75": "", "max": "",
                }
            )
    write_csv(
        outdir / "numeric_summary.csv",
        ["column", "n_valid", "n_missing", "mean", "sd", "min", "p25", "median", "p75", "max"],
        summary_rows,
    )

    # Design coverage table.
    design_group_columns = [
        column
        for column in ["site", "year", "season", "crop", "return_depth_cm", "amendment_type"]
        if column in headers
    ]
    design_groups: Dict[Tuple[str, ...], List[Dict[str, str]]] = defaultdict(list)
    for row in rows:
        key = tuple(row.get(column, "") for column in design_group_columns)
        design_groups[key].append(row)
    design_rows: List[Dict[str, str]] = []
    for key, group_rows in sorted(design_groups.items()):
        record: Dict[str, str] = {column: value for column, value in zip(design_group_columns, key)}
        record["n_records"] = str(len(group_rows))
        record["n_blocks"] = str(len({row.get("block", "") for row in group_rows if not is_missing(row.get("block", ""))}))
        record["n_plots"] = str(len({row.get("plot", "") for row in group_rows if not is_missing(row.get("plot", ""))}))
        record["fewer_than_2_plots"] = "yes" if int(record["n_plots"]) < 2 else "no"
        design_rows.append(record)
    design_fields = design_group_columns + ["n_records", "n_blocks", "n_plots", "fewer_than_2_plots"]
    write_csv(outdir / "design_counts.csv", design_fields, design_rows)
    low_plot_cells = sum(1 for row in design_rows if row["fewer_than_2_plots"] == "yes")
    if low_plot_cells:
        warnings.append(
            f"{low_plot_cells} design cell(s) have fewer than 2 unique plots; verify replication and experimental unit"
        )

    # Flagged outliers; never remove.
    outliers = detect_outliers(rows, numeric_rows, numeric_columns)
    if outliers:
        outlier_counts_preview = Counter(item["column"] for item in outliers)
        warnings.append(
            f"Found {len(outliers)} robust outlier flag(s) across {len(outlier_counts_preview)} column(s); "
            "review raw records and document decisions (values were not removed)"
        )
    outlier_fields = [
        "sample_id", "column", "value", "scope", "group", "group_n",
        "group_median", "group_mad", "group_iqr", "method", "score_or_bound",
    ]
    write_csv(outdir / "outlier_flags.csv", outlier_fields, outliers)
    outlier_counts = Counter(item["column"] for item in outliers)

    # Correlation table (pairwise complete observations).
    corr_columns = [column for column in numeric_columns if column not in DESIGN_NUMERIC_COLUMNS]
    correlation_rows: List[Dict[str, str]] = []
    for i, column_a in enumerate(corr_columns):
        for column_b in corr_columns[i + 1 :]:
            pairs = [
                (parsed[column_a], parsed[column_b])
                for parsed in numeric_rows
                if parsed.get(column_a) is not None and parsed.get(column_b) is not None
            ]
            if len(pairs) < 3:
                continue
            xs = [pair[0] for pair in pairs]
            ys = [pair[1] for pair in pairs]
            pearson_value = pearson_corr(xs, ys)
            spearman_value = spearman_corr(xs, ys)
            correlation_rows.append(
                {
                    "variable_1": column_a,
                    "variable_2": column_b,
                    "n_pairwise": str(len(pairs)),
                    "pearson_r": "" if pearson_value is None else f"{pearson_value:.6f}",
                    "spearman_rho": "" if spearman_value is None else f"{spearman_value:.6f}",
                }
            )
    write_csv(
        outdir / "correlations_pairwise.csv",
        ["variable_1", "variable_2", "n_pairwise", "pearson_r", "spearman_rho"],
        correlation_rows,
    )

    # Normalized analysis table: whitespace/missing tokens cleaned; no deletion/imputation.
    cleaned_rows: List[Dict[str, str]] = []
    for row, parsed in zip(rows, numeric_rows):
        cleaned: Dict[str, str] = {}
        for column in headers:
            raw_value = row.get(column, "")
            if is_missing(raw_value):
                cleaned[column] = ""
            elif column in numeric_columns and parsed.get(column) is not None:
                cleaned[column] = format_number(parsed[column])
            else:
                cleaned[column] = normalize_text(raw_value)
        cleaned_rows.append(cleaned)
    write_csv(outdir / "cleaned_data.csv", headers, cleaned_rows)

    write_csv(
        outdir / "numeric_parse_errors.csv",
        ["csv_row", "sample_id", "column", "value"],
        numeric_parse_errors,
    )
    write_csv(
        outdir / "range_warnings.csv",
        ["csv_row", "sample_id", "column", "value", "issue"],
        range_messages,
    )

    # Markdown report.
    report_lines: List[str] = []
    report_lines.append("# Dataset audit report")
    report_lines.append("")
    report_lines.append(f"- Input file: `{input_path.resolve()}`")
    report_lines.append(f"- Detected encoding: `{source_encoding}`")
    report_lines.append(f"- Rows: {len(rows)}")
    report_lines.append(f"- Columns: {len(headers)}")
    report_lines.append(f"- Numeric columns detected: {len(numeric_columns)}")
    report_lines.append(f"- Mapping applied: {bool(mapping)}")
    report_lines.append("")

    report_lines.append("## Errors")
    report_lines.append("")
    report_lines.extend([f"- {message}" for message in errors] or ["- None"])
    report_lines.append("")
    report_lines.append("## Warnings")
    report_lines.append("")
    report_lines.extend([f"- {message}" for message in warnings] or ["- None"])
    report_lines.append("")

    report_lines.append("## Required-column check")
    report_lines.append("")
    required_rows = []
    for column in REQUIRED_COLUMNS:
        present = "yes" if column in headers else "no"
        missing_count = sum(1 for row in rows if is_missing(row.get(column, ""))) if column in headers else len(rows)
        required_rows.append([column, present, missing_count])
    report_lines.append(markdown_table(["column", "present", "missing_values"], required_rows))
    report_lines.append("")

    report_lines.append("## Duplicate and identifier checks")
    report_lines.append("")
    report_lines.append(f"- Unique nonmissing sample IDs: {len(set(sample_ids))}")
    report_lines.append(f"- Duplicate sample IDs: {len(duplicate_ids)}")
    report_lines.append(f"- Rows duplicating all non-ID fields: {duplicate_signatures}")
    report_lines.append("")

    report_lines.append("## Missingness (top 15)")
    report_lines.append("")
    top_missing = sorted(missing_rows, key=lambda item: (-float(item["pct_missing"]), item["column"]))[:15]
    report_lines.append(markdown_table(["column", "n_missing", "pct_missing"], [[r["column"], r["n_missing"], r["pct_missing"]] for r in top_missing]))
    report_lines.append("")
    report_lines.append("Full table: `missingness.csv`.")
    report_lines.append("")

    report_lines.append("## Design coverage")
    report_lines.append("")
    report_lines.append(f"- Design cells (site/year/season/crop/depth/amendment combinations): {len(design_rows)}")
    report_lines.append(f"- Cells with fewer than 2 unique plots: {low_plot_cells}")
    report_lines.append("")
    preview_design_fields = [col for col in ["site", "year", "season", "return_depth_cm", "amendment_type"] if col in design_fields]
    preview_fields = preview_design_fields + ["n_records", "n_blocks", "n_plots", "fewer_than_2_plots"]
    report_lines.append(markdown_table(preview_fields, [[row.get(col, "") for col in preview_fields] for row in design_rows[:15]]))
    if len(design_rows) > 15:
        report_lines.append("")
        report_lines.append("Showing the first 15 cells; full table: `design_counts.csv`.")
    report_lines.append("")

    report_lines.append("## Numeric summaries")
    report_lines.append("")
    summary_preview = summary_rows[:30]
    report_lines.append(markdown_table(
        ["column", "n_valid", "mean", "sd", "min", "median", "max"],
        [[r["column"], r["n_valid"], r["mean"], r["sd"], r["min"], r["median"], r["max"]] for r in summary_preview],
    ))
    if len(summary_rows) > 30:
        report_lines.append("")
        report_lines.append("Showing the first 30 numeric columns; full table: `numeric_summary.csv`.")
    report_lines.append("")

    report_lines.append("## Range and parse warnings")
    report_lines.append("")
    report_lines.append(f"- Numeric parse errors: {len(numeric_parse_errors)} (see `numeric_parse_errors.csv`)")
    report_lines.append(f"- Range/nonnegative warnings: {len(range_messages)} (see `range_warnings.csv`)")
    report_lines.append("")
    if range_messages:
        report_lines.append(markdown_table(
            ["sample_id", "column", "value", "issue"],
            [[r["sample_id"], r["column"], r["value"], r["issue"]] for r in range_messages[:20]],
        ))
        report_lines.append("")

    report_lines.append("## Outlier flags (not removed)")
    report_lines.append("")
    report_lines.append(f"- Total flagged records: {len(outliers)}")
    if outlier_counts:
        report_lines.append("")
        report_lines.append(markdown_table(
            ["column", "n_flagged"],
            [[column, count] for column, count in outlier_counts.most_common(20)],
        ))
    report_lines.append("")
    report_lines.append("No rows were deleted, imputed, winsorized, or averaged. Review flagged values against raw records before any exclusion decision.")
    report_lines.append("")

    report_lines.append("## Correlations")
    report_lines.append("")
    report_lines.append("Pairwise Pearson and Spearman correlations are in `correlations_pairwise.csv`; inspect them together with sample sizes, nonlinearity, and compositional structure before modeling.")
    report_lines.append("")

    report_lines.append("## Outputs")
    report_lines.append("")
    report_lines.append("- `cleaned_data.csv`: mapped, whitespace-normalized data with missing tokens converted to blank; no row deletion or imputation")
    report_lines.append("- `missingness.csv`, `numeric_summary.csv`, `design_counts.csv`, `outlier_flags.csv`")
    report_lines.append("- `correlations_pairwise.csv`, `numeric_parse_errors.csv`, `range_warnings.csv`")
    report_lines.append("")

    (outdir / "audit_report.md").write_text("\n".join(report_lines), encoding="utf-8")

    status = "FAILED" if errors else ("PASSED_WITH_WARNINGS" if warnings else "PASSED")
    print(f"Audit {status}: {len(rows)} rows, {len(errors)} error(s), {len(warnings)} warning(s)")
    print(f"Report: {outdir / 'audit_report.md'}")

    if errors or (args.strict and warnings):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
