#!/usr/bin/env python3
"""Prepare standardized reproduction tables from the authors' raw OTU files.

The raw bacterial and fungal OTU tables are read-only inputs. This script parses
sample names into the 5 treatment x 3 replicate x 4 aggregate-fraction design,
computes rarefied alpha diversity, phylum relative abundance, and saves gzipped
community count matrices for downstream PERMANOVA and visualization.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "00_raw"
DERIVED_DIR = PROJECT_ROOT / "02_derived"
META_DIR = PROJECT_ROOT / "01_metadata"

TAX_COLUMNS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]

# Match longest prefixes first so NPK.1B is not parsed as NPK + fraction.
TREATMENT_PREFIXES: Sequence[Tuple[str, str, float, str, str, int]] = [
    ("NPK.4B", "B90", 90.0, "rice_straw_biochar", "NPK", 5),
    ("NPK.2B", "B45", 45.0, "rice_straw_biochar", "NPK", 4),
    ("NPK.1B", "B22.5", 22.5, "rice_straw_biochar", "NPK", 3),
    ("NPK", "NPK", 0.0, "none", "NPK", 2),
    ("CK", "CK", 0.0, "none", "CK", 1),
]

FRACTION_MAP: Dict[str, Tuple[str, int, str]] = {
    "2": (">2 mm", 1, "macroaggregate"),
    "0.25.2": ("0.25-2 mm", 2, "macroaggregate"),
    "0.053.0.25": ("0.053-0.25 mm", 3, "microaggregate"),
    "0.053": ("<0.053 mm", 4, "silt_clay"),
}

EXPECTED_RAW_FILES = {
    "bacteria_otu_table.xls": "e003033acc310d6961b2f908503e82f331a5113aa56f5d89a136f9b677408172",
    "fungus_otu_table.xls": "b808a577eed5e126a05b0e0998ecc1f75078c278d78835a579a480d7019eedcc",
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_sample(sample_id: str) -> Dict[str, object]:
    for prefix, treatment_id, rate, amendment_type, fertilizer, treatment_order in TREATMENT_PREFIXES:
        if sample_id.startswith(prefix + "."):
            remainder = sample_id[len(prefix) + 1 :]
            replicate_text, fraction_code = remainder.split(".", 1)
            if fraction_code not in FRACTION_MAP:
                raise ValueError(f"Unknown aggregate fraction suffix in {sample_id!r}: {fraction_code!r}")
            fraction_name, fraction_order, fraction_class = FRACTION_MAP[fraction_code]
            replicate = int(replicate_text)
            return {
                "sample_id": sample_id,
                "site": "Quzhou_Zhejiang_China",
                "year": 2024,
                "season": "not_reported",
                "crop": "rice",
                "block": f"R{replicate}",
                "plot": f"{treatment_id}_R{replicate}",
                "return_depth_cm": 0,
                "return_depth_status": "not_applicable",
                "amendment_type": amendment_type,
                "amendment_rate": rate,
                "amendment_rate_unit": "t_ha",
                "fertilizer_treatment": fertilizer,
                "treatment_id": treatment_id,
                "treatment_order": treatment_order,
                "aggregate_fraction_code": fraction_code,
                "aggregate_fraction": fraction_name,
                "aggregate_fraction_order": fraction_order,
                "aggregate_class": fraction_class,
            }
    raise ValueError(f"Sample name could not be parsed into a treatment/fraction: {sample_id!r}")


def exact_rarefy(counts: np.ndarray, depth: int, rng: np.random.Generator) -> np.ndarray:
    """Multivariate hypergeometric rarefaction without replacement per sample."""
    total = int(counts.sum())
    if depth > total:
        raise ValueError(f"Rarefaction depth {depth} exceeds sample total {total}")
    result = np.empty_like(counts, dtype=np.int64)
    for index, count in enumerate(counts):
        value = int(count)
        if value == 0:
            result[index] = 0
        elif depth == total:
            result[index] = value
        else:
            result[index] = rng.hypergeometric(value, total - value, depth)
    return result


def alpha_metrics(counts: np.ndarray) -> Dict[str, float]:
    total = int(counts.sum())
    if total <= 0:
        raise ValueError("Cannot compute alpha diversity for an empty sample")
    positive = counts[counts > 0].astype(float)
    proportions = positive / total
    observed = int(len(positive))
    shannon = float(-np.sum(proportions * np.log(proportions)))
    simpson = float(1.0 - np.sum(proportions**2))
    pielou = float(shannon / np.log(observed)) if observed > 1 else float("nan")
    singletons = int(np.sum(counts == 1))
    doubletons = int(np.sum(counts == 2))
    chao1 = float(observed + (singletons * (singletons - 1)) / (2.0 * (doubletons + 1)))
    return {
        "observed_otus": observed,
        "shannon": shannon,
        "simpson": simpson,
        "pielou": pielou,
        "chao1": chao1,
    }


def compute_alpha_table(
    counts_frame: pd.DataFrame,
    sample_ids: Sequence[str],
    rarefy: bool,
    seed: int,
    variant_name: str,
) -> Tuple[pd.DataFrame, int]:
    counts = counts_frame.loc[:, list(sample_ids)].to_numpy(dtype=np.int64)
    totals = counts.sum(axis=0)
    if np.any(totals <= 0):
        raise ValueError(f"Zero-read sample(s) in {variant_name}")
    depth = int(totals.min()) if rarefy else 0
    rng = np.random.default_rng(seed)
    rows = []
    for column_index, sample_id in enumerate(sample_ids):
        sample_counts = counts[:, column_index]
        analyzed = exact_rarefy(sample_counts, depth, rng) if rarefy else sample_counts
        metrics = alpha_metrics(analyzed)
        rows.append(
            {
                "variant": variant_name,
                "sample_id": sample_id,
                "original_total_reads": int(totals[column_index]),
                "rarefied_depth": depth if rarefy else int(totals[column_index]),
                **metrics,
            }
        )
    return pd.DataFrame(rows), depth


def main() -> None:
    DERIVED_DIR.mkdir(parents=True, exist_ok=True)
    META_DIR.mkdir(parents=True, exist_ok=True)

    checksums = {}
    for filename, expected in EXPECTED_RAW_FILES.items():
        path = RAW_DIR / filename
        if not path.exists():
            raise FileNotFoundError(f"Missing raw file: {path}")
        observed = sha256_file(path)
        if observed != expected:
            raise ValueError(f"SHA256 mismatch for {filename}: expected {expected}, got {observed}")
        checksums[filename] = observed

    bacteria_raw = pd.read_csv(RAW_DIR / "bacteria_otu_table.xls", sep="\t", encoding="utf-8")
    fungus_raw = pd.read_csv(RAW_DIR / "fungus_otu_table.xls", sep="\t", encoding="utf-8")

    for name, frame in [("bacteria", bacteria_raw), ("fungus", fungus_raw)]:
        missing_tax = [col for col in TAX_COLUMNS if col not in frame.columns]
        if missing_tax:
            raise ValueError(f"Missing taxonomy columns in {name}: {missing_tax}")
        if "OTUID" not in frame.columns:
            raise ValueError(f"Missing OTUID column in {name}")

    bacteria_samples = [c for c in bacteria_raw.columns if c not in ["OTUID"] + TAX_COLUMNS]
    fungus_samples = [c for c in fungus_raw.columns if c not in ["OTUID"] + TAX_COLUMNS]
    if set(bacteria_samples) != set(fungus_samples):
        raise ValueError("Bacterial and fungal sample sets differ")
    sample_order = sorted(bacteria_samples)
    metadata_rows = [parse_sample(sample_id) for sample_id in sample_order]
    metadata = pd.DataFrame(metadata_rows)
    metadata["year"] = metadata["year"].astype(int)
    metadata["return_depth_cm"] = metadata["return_depth_cm"].astype(float)
    metadata["amendment_rate"] = metadata["amendment_rate"].astype(float)
    metadata["block"] = metadata["block"].astype(str)
    metadata["treatment_order"] = metadata["treatment_order"].astype(int)
    metadata["aggregate_fraction_order"] = metadata["aggregate_fraction_order"].astype(int)

    if len(metadata) != 60:
        raise ValueError(f"Expected 60 samples, found {len(metadata)}")
    cell_counts = metadata.groupby(["treatment_id", "aggregate_fraction"]).size()
    if not (cell_counts == 3).all():
        raise ValueError(f"Expected 3 replicates per treatment x fraction, found: {cell_counts.to_dict()}")

    metadata.to_csv(DERIVED_DIR / "sample_design.csv", index=False, encoding="utf-8-sig")

    summary: Dict[str, object] = {
        "raw_checksums": checksums,
        "sample_count": int(len(metadata)),
        "treatment_counts": metadata["treatment_id"].value_counts().sort_index().to_dict(),
        "fraction_counts": metadata["aggregate_fraction"].value_counts().sort_index().to_dict(),
        "rarefaction_seed": 20261217,
        "datasets": {},
    }

    alpha_variants = []

    dataset_specs = [
        {
            "name": "bacteria",
            "raw": bacteria_raw,
            "kingdoms": ["Bacteria"],
            "primary": True,
            "extra_matrix_name": None,
        },
        {
            "name": "bacteria_with_archaea",
            "raw": bacteria_raw,
            "kingdoms": ["Bacteria", "Archaea"],
            "primary": False,
            "extra_matrix_name": "community_counts_bacteria_with_archaea.csv.gz",
        },
        {
            "name": "fungi",
            "raw": fungus_raw,
            "kingdoms": ["Fungi"],
            "primary": True,
            "extra_matrix_name": None,
        },
    ]

    for spec in dataset_specs:
        name = str(spec["name"])
        raw = spec["raw"]
        filter_kingdoms = list(spec["kingdoms"])
        filtered = raw[raw["Kingdom"].isin(filter_kingdoms)].copy()
        filtered["Phylum"] = filtered["Phylum"].fillna("Unassigned").replace("", "Unassigned")
        if filtered.shape[0] == 0:
            raise ValueError(f"No OTUs remain after filtering {name}")
        count_values = filtered.loc[:, sample_order].to_numpy()
        if np.any(count_values < 0):
            raise ValueError(f"Negative counts found in {name}")
        if not np.all(np.equal(np.mod(count_values, 1), 0)):
            raise ValueError(f"Non-integer counts found in {name}")

        rarefied_alpha, rarefied_depth = compute_alpha_table(
            filtered, sample_order, rarefy=True, seed=20261217, variant_name=f"{name}_rarefied"
        )
        unrarefied_alpha, _ = compute_alpha_table(
            filtered, sample_order, rarefy=False, seed=20261217, variant_name=f"{name}_unrarefied"
        )
        alpha_variants.extend([rarefied_alpha, unrarefied_alpha])

        # Save domain-level relative abundance and count matrix.
        sample_totals = filtered.loc[:, sample_order].sum(axis=0)
        phylum_counts = filtered.groupby("Phylum")[sample_order].sum()
        phylum_order = phylum_counts.sum(axis=1).sort_values(ascending=False).index.tolist()
        phylum_rel = phylum_counts.loc[phylum_order].div(sample_totals, axis=1).T
        phylum_rel.insert(0, "sample_id", list(sample_order))
        phylum_rel.to_csv(DERIVED_DIR / f"phylum_relative_abundance_{name}.csv", index=False, encoding="utf-8-sig")

        if spec["primary"]:
            matrix_path = DERIVED_DIR / f"community_counts_{name}.csv.gz"
        else:
            matrix_path = DERIVED_DIR / str(spec["extra_matrix_name"])
        matrix_columns = ["OTUID"] + TAX_COLUMNS + list(sample_order)
        filtered.loc[:, matrix_columns].to_csv(matrix_path, index=False, encoding="utf-8", compression="gzip")

        domain_summary = {
            "kingdom_filter": filter_kingdoms,
            "otu_count": int(filtered.shape[0]),
            "sample_count": int(len(sample_order)),
            "minimum_library_size": int(sample_totals.min()),
            "median_library_size": float(sample_totals.median()),
            "maximum_library_size": int(sample_totals.max()),
            "rarefied_depth": int(rarefied_depth),
            "zero_read_samples": int((sample_totals == 0).sum()),
            "unassigned_phylum_otus": int((filtered["Phylum"] == "Unassigned").sum()),
        }
        summary["datasets"][name] = domain_summary

        if spec["primary"]:
            merged = metadata.merge(
                rarefied_alpha.drop(columns=["variant"]), on="sample_id", how="left", validate="one_to_one"
            )
            merged["total_reads_domain"] = merged["original_total_reads"]
            merged.to_csv(DERIVED_DIR / f"sample_metadata_{name}.csv", index=False, encoding="utf-8-sig")
            rarefied_alpha.drop(columns=["variant"]).to_csv(
                DERIVED_DIR / f"alpha_diversity_{name}.csv", index=False, encoding="utf-8-sig"
            )

    alpha_all = pd.concat(alpha_variants, ignore_index=True)
    alpha_all.to_csv(DERIVED_DIR / "alpha_diversity_variants.csv", index=False, encoding="utf-8-sig")

    # Taxonomy completeness diagnostics from raw tables.
    raw_diagnostics = {}
    for name, frame in [("bacteria_raw", bacteria_raw), ("fungus_raw", fungus_raw)]:
        raw_diagnostics[name] = {
            "rows": int(frame.shape[0]),
            "columns": int(frame.shape[1]),
            "missing_taxonomy_counts": {
                col: int(frame[col].isna().sum() + (frame[col].astype(str).str.strip() == "").sum())
                for col in TAX_COLUMNS
            },
            "chloroplast_or_mitochondria_rows": int(
                frame[TAX_COLUMNS]
                .fillna("")
                .astype(str)
                .apply(lambda col: col.str.contains("chloroplast|mitochond", case=False, regex=True))
                .any(axis=1)
                .sum()
            ),
        }
    summary["raw_diagnostics"] = raw_diagnostics
    (DERIVED_DIR / "preprocessing_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
