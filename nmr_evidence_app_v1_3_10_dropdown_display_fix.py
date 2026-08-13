"""
NMR Evidence Pipeline V1.3.8

V1 adds a CSV-based reaction evidence layer on top of the lightweight NMR reader:
- segmented reaction_id builder
- project/series standard-condition templates
- editable integral roles and compound IDs
- internal-standard yield calculator
- reaction_master.csv upsert
- peak_integration_records.csv save/load
- annotated spectrum export as HTML, with optional PNG if kaleido is installed

Expected NMR txt format:
    intensity    ppm
Lines starting with # are ignored.
"""

from __future__ import annotations

import base64
import csv
import json
import os
import re
import shutil
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Optional

import numpy as np
from dash import Dash, Input, Output, State, dcc, html, dash_table, no_update, ctx
import plotly.graph_objects as go


# ============================================================
# Paths / defaults
# ============================================================

APP_ROOT = Path(__file__).resolve().parent
DATA_DIR = APP_ROOT / "data"
NMR_TXT_DIR = DATA_DIR / "nmr_txt"
RESULTS_DIR = APP_ROOT / "results"
ANNOTATED_DIR = RESULTS_DIR / "annotated_spectra"
SUMMARY_DIR = RESULTS_DIR / "summary_tables"
REPORT_DIR = RESULTS_DIR / "reports"
BACKUP_DIR = DATA_DIR / "backups"

REACTION_MASTER_CSV = DATA_DIR / "reaction_master.csv"
PROJECT_TEMPLATES_CSV = DATA_DIR / "project_templates.csv"
COMPOUND_LIBRARY_CSV = DATA_DIR / "compound_library.csv"
IS_LIBRARY_CSV = DATA_DIR / "internal_standard_library.csv"
PEAK_REGION_LIBRARY_CSV = DATA_DIR / "peak_region_library.csv"
PEAK_RECORDS_CSV = DATA_DIR / "peak_integration_records.csv"

DEFAULT_FILENAME = "example_spectrum.txt"
DEFAULT_PPM_OFFSET = 0.02
DEFAULT_IS_NAME = "1,3,5-trimethoxybenzene"
DEFAULT_IS_ID = "IS_TMB"
DEFAULT_IS_MW = 168.19
DEFAULT_IS_H_COUNT = 9.0

INTEGRAL_ROLES = [
    "product",
    "starting",
    "internal_standard",
    "byproduct",
    "reference",
    "other",
]

OUTCOME_LABEL_OPTIONS = [
    {"label": "Target product detected", "value": "target_product_detected"},
    {"label": "No target product detected", "value": "no_target_product_detected"},
    {"label": "Ambiguous / needs review", "value": "ambiguous_needs_review"},
]

FAILURE_TYPE_OPTIONS = [
    {"label": "Not applicable / successful", "value": "not_applicable"},
    {"label": "No reaction", "value": "no_reaction"},
    {"label": "Low conversion", "value": "low_conversion"},
    {"label": "Target product not detected", "value": "target_product_not_detected"},
    {"label": "Byproduct dominated / selectivity issue", "value": "byproduct_dominated"},
    {"label": "Decomposition", "value": "decomposition"},
    {"label": "Analysis uncertain", "value": "analysis_uncertain"},
    {"label": "Other", "value": "other"},
]

BYPRODUCT_LEVEL_OPTIONS = [
    {"label": "Not assessed", "value": "not_assessed"},
    {"label": "No byproduct detected", "value": "none_detected"},
    {"label": "Trace / minor byproduct", "value": "trace_minor"},
    {"label": "Moderate byproduct", "value": "moderate"},
    {"label": "Major / byproduct dominated", "value": "major"},
]

FAILURE_CONFIDENCE_OPTIONS = [
    {"label": "Not applicable", "value": "not_applicable"},
    {"label": "Low", "value": "low"},
    {"label": "Medium", "value": "medium"},
    {"label": "High", "value": "high"},
]

EVIDENCE_QUALITY_OPTIONS = [
    {"label": "Usable", "value": "usable"},
    {"label": "Strong", "value": "strong"},
    {"label": "Weak", "value": "weak"},
    {"label": "Needs review", "value": "needs_review"},
]

VISUALIZATION_MODE_OPTIONS = [
    {"label": "Auto: conversion when available", "value": "auto"},
    {"label": "Yield vs conversion", "value": "conversion"},
    {"label": "Yield by byproduct class", "value": "byproduct"},
]

VISUALIZATION_CHART_OPTIONS = [
    {"label": "Yield / conversion relationship", "value": "yield_relationship"},
    {"label": "Condition matrix heatmap", "value": "condition_heatmap"},
    {"label": "Failure mode Pareto", "value": "failure_pareto"},
    {"label": "Feature importance (Random Forest preview)", "value": "feature_importance"},
]

CONDITION_FIELD_OPTIONS = [
    {"label": "Mediator", "value": "mediator_id"},
    {"label": "Catalyst", "value": "catalyst_id"},
    {"label": "Solvent", "value": "solvent"},
    {"label": "Temperature (C)", "value": "temperature_C"},
    {"label": "Time (h)", "value": "time_h"},
    {"label": "H2 pressure", "value": "h2_pressure"},
    {"label": "Substrate", "value": "substrate_id"},
    {"label": "Radical generator", "value": "radical_generator_id"},
]

VISUALIZATION_FIELD_LABELS = {item["value"]: item["label"] for item in CONDITION_FIELD_OPTIONS}

FEATURE_IMPORTANCE_FIELDS = [
    ("Substrate", "substrate_id", "category"),
    ("Radical generator", "radical_generator_id", "category"),
    ("Mediator", "mediator_id", "category"),
    ("Catalyst", "catalyst_id", "category"),
    ("Solvent", "solvent", "category"),
    ("Temperature", "temperature_C", "number"),
    ("Time", "time_h", "number"),
    ("H2 pressure", "h2_pressure", "category"),
    ("Substrate amount", "substrate_amount_mmol", "number"),
    ("Catalyst loading", "catalyst_loading_mol_percent", "number"),
    ("Mediator loading", "mediator_loading_equiv", "number"),
]
FEATURE_IMPORTANCE_MIN_RECORDS = 20

BYPRODUCT_LEVEL_LABELS = {
    "not_assessed": "Not assessed",
    "none_detected": "No byproduct detected",
    "trace_minor": "Trace / minor",
    "moderate": "Moderate",
    "major": "Major / dominated",
    "": "Not assessed",
}

FAILURE_TYPE_LABELS = {
    "no_reaction": "No reaction",
    "low_conversion": "Low conversion",
    "target_product_not_detected": "Target product not detected",
    "byproduct_dominated": "Byproduct dominated",
    "decomposition": "Decomposition",
    "analysis_uncertain": "Analysis uncertain",
    "other": "Other",
}

COMMON_NMR_SOLVENT_REGIONS = {
    "SOLV_CDCL3": {
        "label": "CDCl3 residual CHCl3 (7.26 ppm)",
        "region_from": 7.23,
        "region_to": 7.29,
        "h_count": "1",
    },
    "SOLV_DMSO_D6": {
        "label": "DMSO-d6 residual DMSO (2.50 ppm)",
        "region_from": 2.47,
        "region_to": 2.53,
        "h_count": "6",
    },
    "SOLV_CD3OD": {
        "label": "CD3OD residual CHD2OD (3.31 ppm)",
        "region_from": 3.28,
        "region_to": 3.34,
        "h_count": "1",
    },
    "SOLV_ACETONE_D6": {
        "label": "Acetone-d6 residual acetone (2.05 ppm)",
        "region_from": 2.02,
        "region_to": 2.08,
        "h_count": "6",
    },
    "SOLV_CD3CN": {
        "label": "CD3CN residual acetonitrile (1.94 ppm)",
        "region_from": 1.91,
        "region_to": 1.97,
        "h_count": "3",
    },
    "SOLV_C6D6": {
        "label": "C6D6 residual benzene (7.16 ppm)",
        "region_from": 7.13,
        "region_to": 7.19,
        "h_count": "6",
    },
}

REACTION_MASTER_FIELDS = [
    "reaction_id",
    "sample_id",
    "nmr_file",
    "date",
    "project",
    "series",
    "run_index",
    "delta_suffix",
    "is_standard",
    "standard_reaction_id",
    "template_source",
    "data_status",
    "substrate_id",
    "substrate_name",
    "product_id",
    "product_name",
    "radical_generator_id",
    "radical_generator_name",
    "mediator_id",
    "mediator_name",
    "catalyst_id",
    "catalyst_name",
    "solvent",
    "additive",
    "base",
    "temperature_C",
    "time_h",
    "h2_pressure",
    "light_condition",
    "scale_mmol",
    "substrate_amount_mmol",
    "radical_generator_amount_mmol",
    "mediator_loading_equiv",
    "catalyst_loading_mol_percent",
    "is_id",
    "is_name",
    "is_amount_input_method",
    "is_amount_mmol",
    "is_amount_mmol_calculated",
    "is_mass_mg",
    "is_mw",
    "is_purity",
    "is_h_count",
    "limiting_reagent_id",
    "limiting_reagent_mmol",
    "sample_basis",
    "crude_total_mass_mg",
    "crude_mass_components_json",
    "crude_nmr_aliquot_mass_mg",
    "sample_fraction",
    "sample_scale_factor",
    "dilution_factor",
    "reference_peak_type",
    "reference_expected_ppm",
    "reference_detected_ppm",
    "ppm_shift_applied",
    "ppm_calibration_status",
    "product_peak_from",
    "product_peak_to",
    "product_h_count",
    "starting_peak_from",
    "starting_peak_to",
    "starting_h_count",
    "is_peak_from",
    "is_peak_to",
    "byproduct_peak_from",
    "byproduct_peak_to",
    "region_source",
    "manual_region_override",
    "product_integral_raw",
    "starting_integral_raw",
    "is_integral_raw",
    "byproduct_integral_raw",
    "product_integral_norm",
    "starting_integral_norm",
    "is_integral_norm",
    "byproduct_integral_norm",
    "manual_integral_override",
    "n_product_aliquot_mmol",
    "n_product_mmol",
    "n_starting_remaining_aliquot_mmol",
    "n_starting_remaining_mmol",
    "nmr_yield_percent",
    "conversion_percent",
    "product_sm_ratio",
    "product_byproduct_ratio",
    "selectivity_est",
    "calculation_status",
    "manual_result_override",
    "qc_flag",
    "qc_notes",
    "outcome_label",
    "failure_type",
    "failure_confidence",
    "byproduct_level",
    "evidence_quality",
    "annotated_spectrum_path",
    "integration_table_path",
    "report_path",
    "last_processed_at",
    "last_modified_by",
    "notes",
]

PEAK_RECORD_FIELDS = [
    "reaction_id",
    "nmr_file",
    "peak_id",
    "peak_role",
    "compound_id",
    "region_from",
    "region_to",
    "h_count",
    "integral_raw",
    "integral_norm",
    "ratio_to_first",
    "region_source",
    "manual_override",
    "qc_flag",
    "notes",
    "last_modified_at",
]

PROJECT_TEMPLATE_FIELDS = [
    "project",
    "series",
    "standard_reaction_id",
    "substrate_id",
    "substrate_name",
    "product_id",
    "product_name",
    "radical_generator_id",
    "radical_generator_name",
    "mediator_id",
    "mediator_name",
    "catalyst_id",
    "catalyst_name",
    "solvent",
    "additive",
    "base",
    "temperature_C",
    "time_h",
    "h2_pressure",
    "light_condition",
    "scale_mmol",
    "substrate_amount_mmol",
    "radical_generator_amount_mmol",
    "mediator_loading_equiv",
    "catalyst_loading_mol_percent",
    "is_id",
    "is_name",
    "is_amount_mmol",
    "is_mass_mg",
    "is_mw",
    "is_purity",
    "is_h_count",
    "limiting_reagent_id",
    "limiting_reagent_mmol",
    "sample_basis",
    "crude_total_mass_mg",
    "crude_mass_components_json",
    "crude_nmr_aliquot_mass_mg",
    "last_updated_at",
]

COMPOUND_LIBRARY_FIELDS = ["compound_id", "compound_name", "type", "mw", "notes"]
IS_LIBRARY_FIELDS = ["is_id", "is_name", "mw", "default_peak_from", "default_peak_to", "h_count", "notes"]
PEAK_REGION_LIBRARY_FIELDS = [
    "compound_id",
    "compound_name",
    "peak_role",
    "peak_name",
    "region_from",
    "region_to",
    "h_count",
    "preferred",
    "notes",
]


# ============================================================
# CSV helpers
# ============================================================

def ensure_dirs_and_csvs() -> None:
    for path in [DATA_DIR, NMR_TXT_DIR, RESULTS_DIR, ANNOTATED_DIR, SUMMARY_DIR, REPORT_DIR, BACKUP_DIR]:
        path.mkdir(parents=True, exist_ok=True)

    ensure_csv(REACTION_MASTER_CSV, REACTION_MASTER_FIELDS)
    ensure_csv(PEAK_RECORDS_CSV, PEAK_RECORD_FIELDS)
    ensure_csv(COMPOUND_LIBRARY_CSV, COMPOUND_LIBRARY_FIELDS)
    ensure_csv(PEAK_REGION_LIBRARY_CSV, PEAK_REGION_LIBRARY_FIELDS)

    if not IS_LIBRARY_CSV.exists():
        write_csv_rows(
            IS_LIBRARY_CSV,
            [
                {
                    "is_id": DEFAULT_IS_ID,
                    "is_name": DEFAULT_IS_NAME,
                    "mw": str(DEFAULT_IS_MW),
                    "default_peak_from": "",
                    "default_peak_to": "",
                    "h_count": str(DEFAULT_IS_H_COUNT),
                    "notes": "default internal standard",
                }
            ],
            IS_LIBRARY_FIELDS,
        )
    else:
        ensure_csv(IS_LIBRARY_CSV, IS_LIBRARY_FIELDS)

    if not PROJECT_TEMPLATES_CSV.exists():
        now = now_str()
        write_csv_rows(
            PROJECT_TEMPLATES_CSV,
            [
                {"project": "test_1", "series": "STD", "last_updated_at": now},
                {"project": "test_2", "series": "STD", "last_updated_at": now},
            ],
            PROJECT_TEMPLATE_FIELDS,
        )
    else:
        ensure_csv(PROJECT_TEMPLATES_CSV, PROJECT_TEMPLATE_FIELDS)


def ensure_csv(path: Path, fieldnames: list[str]) -> None:
    if not path.exists():
        write_csv_rows(path, [], fieldnames)
        return

    # If an existing CSV is missing columns, preserve rows and add new columns.
    rows = read_csv_rows(path)
    existing_fields = rows[0].keys() if rows else []
    if set(fieldnames).issubset(set(existing_fields)):
        return
    normalized = []
    for row in rows:
        normalized.append({field: row.get(field, "") for field in fieldnames})
    write_csv_rows(path, normalized, fieldnames)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        return [dict(row) for row in reader]


def write_csv_rows(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def backup_csv(path: Path) -> Optional[Path]:
    if not path.exists():
        return None
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup_path = BACKUP_DIR / f"{path.stem}_backup_{timestamp}.csv"
    shutil.copy2(path, backup_path)
    return backup_path


def upsert_csv_row(path: Path, fieldnames: list[str], key: str, row: dict[str, Any], backup: bool = True) -> None:
    rows = read_csv_rows(path)
    key_value = str(row.get(key, ""))
    updated = False
    normalized_row = {field: row.get(field, "") for field in fieldnames}

    for idx, existing in enumerate(rows):
        if str(existing.get(key, "")) == key_value:
            rows[idx] = {field: normalized_row.get(field, "") for field in fieldnames}
            updated = True
            break

    if not updated:
        rows.append(normalized_row)

    if backup and path.exists():
        backup_csv(path)
    write_csv_rows(path, rows, fieldnames)


def replace_peak_records(reaction_id: str, nmr_file: str, new_records: list[dict[str, Any]]) -> None:
    rows = read_csv_rows(PEAK_RECORDS_CSV)
    kept = [
        row
        for row in rows
        if not (row.get("reaction_id") == reaction_id and row.get("nmr_file") == nmr_file)
    ]
    kept.extend({field: rec.get(field, "") for field in PEAK_RECORD_FIELDS} for rec in new_records)
    backup_csv(PEAK_RECORDS_CSV)
    write_csv_rows(PEAK_RECORDS_CSV, kept, PEAK_RECORD_FIELDS)


def now_str() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def today_yyMMdd() -> str:
    return datetime.now().strftime("%y%m%d")


def clean_id_component(value: Any, fallback: str = "NA") -> str:
    text = str(value or "").strip()
    if not text:
        return fallback
    text = re.sub(r"\s+", "", text)
    text = re.sub(r"[^A-Za-z0-9._-]", "", text)
    return text or fallback


def generate_reaction_id(date: str, project: str, series: str, run_index: str, delta_suffix: str = "") -> str:
    parts = [
        clean_id_component(date, today_yyMMdd()),
        clean_id_component(project, "PROJECT"),
        clean_id_component(series, "SERIES"),
        clean_id_component(run_index, "R001"),
    ]
    suffix = clean_id_component(delta_suffix, "") if delta_suffix else ""
    if suffix:
        parts.append(suffix)
    return "_".join(parts)


def get_project_options() -> list[dict[str, str]]:
    rows = read_csv_rows(PROJECT_TEMPLATES_CSV)
    projects = sorted({row.get("project", "") for row in rows if row.get("project", "")}) or ["test_1", "test_2"]
    return [{"label": p, "value": p} for p in projects]


def get_series_options(project: Optional[str] = None) -> list[dict[str, str]]:
    rows = read_csv_rows(PROJECT_TEMPLATES_CSV)
    series = sorted(
        {
            row.get("series", "")
            for row in rows
            if row.get("series", "") and (project is None or row.get("project") == project)
        }
    )
    if not series:
        series = ["STD"]
    return [{"label": s, "value": s} for s in series]


def get_compound_options(role_prefix: Optional[str] = None, include_defaults: bool = True) -> list[dict[str, str]]:
    """Collect reusable compound IDs from libraries and saved peak records.

    role_prefix examples: "P_", "S_", "RG_", "MED_", "CAT_", "IS_".
    This gives the UI a stable dropdown list while still allowing manual text input.
    """
    ids: set[str] = set()

    if include_defaults:
        ids.update({
            "P_test_1", "P_test_2",
            "S_test_1", "S_test_2",
            "RG_test_1", "RG_test_2",
            "MED_test_1", "CAT_test_1",
            DEFAULT_IS_ID, "IS_TMB135",
        })

    for path, field in [
        (COMPOUND_LIBRARY_CSV, "compound_id"),
        (PEAK_REGION_LIBRARY_CSV, "compound_id"),
        (PEAK_RECORDS_CSV, "compound_id"),
    ]:
        for row in read_csv_rows(path):
            cid = str(row.get(field, "")).strip()
            if cid:
                ids.add(cid)

    if role_prefix:
        ids = {cid for cid in ids if cid.startswith(role_prefix)}

    return [{"label": cid, "value": cid} for cid in sorted(ids)]


def get_peak_library_options(role: str) -> list[dict[str, str]]:
    counts: dict[str, int] = {}
    for row in read_csv_rows(PEAK_REGION_LIBRARY_CSV):
        if row.get("peak_role") != role or str(row.get("preferred", "")).upper() != "TRUE":
            continue
        cid = str(row.get("compound_id", "")).strip()
        if cid:
            counts[cid] = counts.get(cid, 0) + 1
    return [
        {"label": f"{cid} ({count} peak{'s' if count != 1 else ''})", "value": cid}
        for cid, count in sorted(counts.items())
    ]


def get_nmr_solvent_reference_options() -> list[dict[str, str]]:
    return [
        {"label": entry["label"], "value": solvent_id}
        for solvent_id, entry in COMMON_NMR_SOLVENT_REGIONS.items()
    ]


def upsert_compound_id(compound_id: str, compound_type: str = "", compound_name: str = "") -> None:
    compound_id = str(compound_id or "").strip()
    if not compound_id:
        return
    rows = read_csv_rows(COMPOUND_LIBRARY_CSV)
    if any(row.get("compound_id") == compound_id for row in rows):
        return
    rows.append({
        "compound_id": compound_id,
        "compound_name": compound_name or compound_id,
        "type": compound_type,
        "mw": "",
        "notes": "auto-created from UI/save",
    })
    write_csv_rows(COMPOUND_LIBRARY_CSV, rows, COMPOUND_LIBRARY_FIELDS)


def upsert_peak_region_library_from_records(records: list[dict[str, Any]]) -> None:
    """Save preferred reusable peak regions by compound_id + peak_role.

    This is the compound-peak database: annotate once, recall later.
    Multiple regions for the same compound and role are retained together.
    """
    if not records:
        return
    rows = read_csv_rows(PEAK_REGION_LIBRARY_CSV)
    changed = False

    grouped_records: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for rec in records:
        cid = str(rec.get("compound_id", "")).strip()
        role = str(rec.get("peak_role", "")).strip()
        if not cid or role in {"", "other"}:
            continue
        grouped_records.setdefault((cid, role), []).append(rec)

    for (cid, role), preferred_records in grouped_records.items():
        # Replace the saved preferred set for this compound/role with all
        # regions currently annotated for it.
        rows = [
            row for row in rows
            if not (row.get("compound_id") == cid and row.get("peak_role") == role and str(row.get("preferred", "")).upper() == "TRUE")
        ]
        for rec in preferred_records:
            rows.append({
                "compound_id": cid,
                "compound_name": cid,
                "peak_role": role,
                "peak_name": rec.get("peak_id", f"{cid}_{role}"),
                "region_from": rec.get("region_from", ""),
                "region_to": rec.get("region_to", ""),
                "h_count": rec.get("h_count", ""),
                "preferred": "TRUE",
                "notes": f"saved from {rec.get('reaction_id', '')} / {rec.get('nmr_file', '')}",
            })
        prefix = cid.split("_")[0] + "_" if "_" in cid else ""
        upsert_compound_id(cid, prefix.rstrip("_"), cid)
        changed = True

    if changed:
        backup_csv(PEAK_REGION_LIBRARY_CSV)
        write_csv_rows(PEAK_REGION_LIBRARY_CSV, rows, PEAK_REGION_LIBRARY_FIELDS)


def load_integrals_from_peak_library(product_id: str = "", substrate_id: str = "", is_id: str = "") -> list[dict[str, Any]]:
    """Load preferred regions for selected product/starting/IS compounds."""
    wanted = []
    if product_id:
        wanted.append((product_id, "product"))
    if substrate_id:
        wanted.append((substrate_id, "starting"))
    if is_id:
        wanted.append((is_id, "internal_standard"))

    rows = read_csv_rows(PEAK_REGION_LIBRARY_CSV)
    integrals: list[dict[str, Any]] = []
    for cid, role in wanted:
        candidates = [
            row for row in rows
            if row.get("compound_id") == cid
            and row.get("peak_role") == role
            and str(row.get("preferred", "")).upper() == "TRUE"
        ]
        for row in candidates:
            x1 = safe_float(row.get("region_from"))
            x2 = safe_float(row.get("region_to"))
            if x1 is None or x2 is None:
                continue
            integrals.append({
                "x1": x1,
                "x2": x2,
                "area": 0.0,
                "role": role,
                "compound_id": cid,
                "h_count": row.get("h_count", ""),
                "qc_flag": "",
                "notes": "loaded from peak_region_library",
                "region_source": "library",
            })
    return integrals


def build_nmr_solvent_reference_integral(solvent_id: str) -> list[dict[str, Any]]:
    region = COMMON_NMR_SOLVENT_REGIONS.get(str(solvent_id or ""))
    if not region:
        return []
    return [{
        "x1": region["region_from"],
        "x2": region["region_to"],
        "area": 0.0,
        "role": "reference",
        "compound_id": solvent_id,
        "h_count": region["h_count"],
        "qc_flag": "reference_only",
        "notes": region["label"],
        "region_source": "common_solvent",
    }]


def append_unique_integrals(existing: list[dict[str, Any]], added: list[dict[str, Any]]) -> list[dict[str, Any]]:
    merged = list(existing or [])
    seen = {
        (
            item.get("role", ""),
            item.get("compound_id", ""),
            round(float(item.get("x1", 0.0)), 5),
            round(float(item.get("x2", 0.0)), 5),
        )
        for item in merged
    }
    for item in added or []:
        key = (
            item.get("role", ""),
            item.get("compound_id", ""),
            round(float(item.get("x1", 0.0)), 5),
            round(float(item.get("x2", 0.0)), 5),
        )
        if key not in seen:
            merged.append(item)
            seen.add(key)
    return merged


def auto_align_to_reference(
    spectrum_store: Optional[dict[str, Any]],
    peaks: list[dict[str, Any]],
    integrals: list[dict[str, Any]],
    pending_integral_start: Optional[float],
    expected_ppm: Any = 0.0,
    search_window_ppm: Any = 0.25,
):
    data = store_to_data(spectrum_store)
    if data is None or not spectrum_store:
        return spectrum_store, peaks, integrals, pending_integral_start, "No spectrum loaded."
    expected = safe_float(expected_ppm, 0.0) or 0.0
    window = safe_float(search_window_ppm, 0.25) or 0.25
    lo, hi = expected - abs(window), expected + abs(window)
    mask = (data.x >= lo) & (data.x <= hi)
    if np.count_nonzero(mask) == 0:
        return spectrum_store, peaks, integrals, pending_integral_start, f"No data point found near {expected:.4f} ± {window:.4f} ppm."
    idxs = np.where(mask)[0]
    # Reference peaks can be positive or negative depending on processing; use absolute intensity.
    best_idx = int(idxs[np.argmax(np.abs(data.y[idxs]))])
    detected = float(data.x[best_idx])
    delta = expected - detected
    new_spectrum_store, new_peaks, new_integrals, new_pending = shift_all_x(
        spectrum_store=spectrum_store,
        peaks=peaks,
        integrals=integrals,
        pending_integral_start=pending_integral_start,
        delta=delta,
    )
    return new_spectrum_store, new_peaks, new_integrals, new_pending, (
        f"Auto-aligned reference: detected {detected:.5f} ppm → {expected:.5f} ppm; applied shift {delta:+.5f} ppm."
    )


def get_template(project: str, series: str) -> Optional[dict[str, str]]:
    rows = read_csv_rows(PROJECT_TEMPLATES_CSV)
    # If several rows exist, use the last one in file order.
    candidates = [row for row in rows if row.get("project") == project and row.get("series") == series]
    return candidates[-1] if candidates else None


def save_standard_template_from_row(reaction_row: dict[str, Any]) -> None:
    project = str(reaction_row.get("project", "")).strip()
    series = str(reaction_row.get("series", "")).strip()
    if not project or not series:
        return

    template = {field: "" for field in PROJECT_TEMPLATE_FIELDS}
    for field in PROJECT_TEMPLATE_FIELDS:
        if field == "standard_reaction_id":
            template[field] = reaction_row.get("reaction_id", "")
        elif field == "last_updated_at":
            template[field] = now_str()
        else:
            template[field] = reaction_row.get(field, "")
    template["project"] = project
    template["series"] = series

    # Upsert by composite key project+series manually.
    rows = read_csv_rows(PROJECT_TEMPLATES_CSV)
    updated = False
    for idx, row in enumerate(rows):
        if row.get("project") == project and row.get("series") == series:
            rows[idx] = {field: template.get(field, "") for field in PROJECT_TEMPLATE_FIELDS}
            updated = True
            break
    if not updated:
        rows.append(template)
    backup_csv(PROJECT_TEMPLATES_CSV)
    write_csv_rows(PROJECT_TEMPLATES_CSV, rows, PROJECT_TEMPLATE_FIELDS)


# ============================================================
# NMR parsing / processing
# ============================================================

@dataclass
class SpectrumData:
    x: np.ndarray
    y: np.ndarray
    load_note: str = ""


def parse_txt_contents(text: str, ppm_offset: float = 0.0) -> SpectrumData:
    """Parse text file.

    Supported formats:
    - two numeric columns: intensity ppm
    - TopSpin original export: header with LEFT/RIGHT/SIZE plus one intensity column
    """
    xs: list[float] = []
    ys: list[float] = []
    single_column_y: list[float] = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) == 1:
            try:
                single_column_y.append(float(parts[0]))
            except ValueError:
                continue
            continue
        try:
            y_val = float(parts[0])
            x_val = float(parts[1]) - float(ppm_offset)
        except ValueError:
            continue
        xs.append(x_val)
        ys.append(y_val)

    if xs:
        order = np.argsort(xs)
        return SpectrumData(x=np.array(xs)[order], y=np.array(ys)[order])

    if single_column_y:
        left_match = re.search(r"LEFT\s*=\s*([-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?)\s*ppm", text, flags=re.IGNORECASE)
        right_match = re.search(r"RIGHT\s*=\s*([-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?)\s*ppm", text, flags=re.IGNORECASE)
        size_match = re.search(r"SIZE\s*=\s*(\d+)", text, flags=re.IGNORECASE)
        if not left_match or not right_match:
            raise ValueError("Single-column NMR data found, but TopSpin LEFT/RIGHT ppm metadata is missing.")

        left_ppm = float(left_match.group(1))
        right_ppm = float(right_match.group(1))
        expected_size = int(size_match.group(1)) if size_match else None
        actual_size = len(single_column_y)
        x_values = np.linspace(left_ppm, right_ppm, actual_size, dtype=float) - float(ppm_offset)
        y_values = np.array(single_column_y, dtype=float)

        note = f"Detected TopSpin original export; generated ppm axis from LEFT={left_ppm:g}, RIGHT={right_ppm:g}."
        if expected_size is not None and expected_size != actual_size:
            note += f" Warning: header SIZE={expected_size}, but found {actual_size} intensity lines."

        order = np.argsort(x_values)
        return SpectrumData(x=x_values[order], y=y_values[order], load_note=note)

    raise ValueError("No valid numeric data found. Expected intensity/ppm columns or TopSpin original export with LEFT/RIGHT metadata.")


def parse_uploaded_file(contents: str, ppm_offset: float) -> SpectrumData:
    _, content_string = contents.split(",", 1)
    decoded = base64.b64decode(content_string)
    text = decoded.decode("utf-8", errors="ignore")
    return parse_txt_contents(text, ppm_offset=ppm_offset)


def load_default_file(ppm_offset: float) -> Optional[SpectrumData]:
    candidate_paths = [Path(DEFAULT_FILENAME), NMR_TXT_DIR / DEFAULT_FILENAME, APP_ROOT / DEFAULT_FILENAME]
    for path in candidate_paths:
        if path.exists():
            with path.open("r", encoding="utf-8", errors="ignore") as f:
                return parse_txt_contents(f.read(), ppm_offset=ppm_offset)
    return None


def data_to_store(data: SpectrumData) -> dict[str, list[float]]:
    return {"x": data.x.tolist(), "y": data.y.tolist()}


def store_to_data(store: Optional[dict[str, Any]]) -> Optional[SpectrumData]:
    if not store:
        return None
    return SpectrumData(x=np.array(store["x"], dtype=float), y=np.array(store["y"], dtype=float))


def nearest_point(data: SpectrumData, x_click: float) -> tuple[float, float, int]:
    idx = int(np.argmin(np.abs(data.x - x_click)))
    return float(data.x[idx]), float(data.y[idx]), idx


def y_on_spectrum(data: SpectrumData, x0: float) -> float:
    return float(np.interp(float(x0), data.x, data.y))


def local_maximum_in_region(
    data: SpectrumData,
    x_range: list[float],
    y_range: Optional[list[float]] = None,
) -> Optional[tuple[float, float, int]]:
    x_lo, x_hi = sorted([float(x_range[0]), float(x_range[1])])
    mask = (data.x >= x_lo) & (data.x <= x_hi)

    if y_range is not None and len(y_range) >= 2:
        y_lo, y_hi = sorted([float(y_range[0]), float(y_range[1])])
        mask = mask & (data.y >= y_lo) & (data.y <= y_hi)

    candidate_idx = np.where(mask)[0]
    if candidate_idx.size == 0:
        return None

    local_idx = []
    n = len(data.x)
    for idx in candidate_idx:
        if 0 < idx < n - 1 and data.y[idx] >= data.y[idx - 1] and data.y[idx] >= data.y[idx + 1]:
            local_idx.append(idx)

    if local_idx:
        best_idx = int(max(local_idx, key=lambda i: data.y[i]))
    else:
        best_idx = int(candidate_idx[np.argmax(data.y[candidate_idx])])

    return float(data.x[best_idx]), float(data.y[best_idx]), best_idx


def selected_ranges_from_plotly(selected_data: Optional[dict[str, Any]]) -> tuple[Optional[list[float]], Optional[list[float]]]:
    if not selected_data:
        return None, None

    x_range = None
    y_range = None

    if "range" in selected_data:
        if "x" in selected_data["range"]:
            x_range = [float(v) for v in selected_data["range"]["x"]]
        if "y" in selected_data["range"]:
            y_range = [float(v) for v in selected_data["range"]["y"]]

    if x_range is None and "points" in selected_data and selected_data["points"]:
        xs = [float(p["x"]) for p in selected_data["points"] if "x" in p]
        ys = [float(p["y"]) for p in selected_data["points"] if "y" in p]
        if xs:
            x_range = [min(xs), max(xs)]
        if ys:
            y_range = [min(ys), max(ys)]

    return x_range, y_range


def estimate_baseline(data: SpectrumData, method: str = "median") -> float:
    if method == "zero":
        return 0.0
    return float(np.median(data.y))


def integrate_abs_area(data: SpectrumData, x1: float, x2: float, baseline_value: float = 0.0) -> float:
    lo, hi = sorted([float(x1), float(x2)])
    mask = (data.x >= lo) & (data.x <= hi)
    if np.count_nonzero(mask) < 2:
        return float("nan")
    corrected_y = data.y[mask] - float(baseline_value)
    return float(np.trapezoid(np.abs(corrected_y), x=data.x[mask]))


def shift_all_x(
    spectrum_store: Optional[dict[str, Any]],
    peaks: list[dict[str, Any]],
    integrals: list[dict[str, Any]],
    pending_integral_start: Optional[float],
    delta: float,
):
    if spectrum_store and "x" in spectrum_store:
        spectrum_store = dict(spectrum_store)
        spectrum_store["x"] = [float(x) + delta for x in spectrum_store["x"]]

    shifted_peaks = []
    for p in peaks:
        new_p = dict(p)
        new_p["x"] = float(new_p["x"]) + delta
        shifted_peaks.append(new_p)

    shifted_integrals = []
    for item in integrals:
        new_item = dict(item)
        new_item["x1"] = float(new_item["x1"]) + delta
        new_item["x2"] = float(new_item["x2"]) + delta
        shifted_integrals.append(new_item)

    if pending_integral_start is not None:
        pending_integral_start = float(pending_integral_start) + delta

    return spectrum_store, shifted_peaks, shifted_integrals, pending_integral_start


# ============================================================
# Rows / calculation
# ============================================================

def safe_float(value: Any, default: Optional[float] = None) -> Optional[float]:
    if value is None or value == "":
        return default
    try:
        val = float(value)
        if np.isnan(val):
            return default
        return val
    except (TypeError, ValueError):
        return default


def make_peak_rows(peaks: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        {
            "id": i + 1,
            "ppm": round(float(p["x"]), 5),
            "height": float(p["y"]),
        }
        for i, p in enumerate(peaks)
    ]


def default_role_for_integral(index_zero_based: int) -> str:
    return "product" if index_zero_based == 0 else "other"


def make_integral_rows(
    integrals: list[dict[str, Any]],
    data: Optional[SpectrumData] = None,
    baseline_value: float = 0.0,
) -> list[dict[str, Any]]:
    if not integrals:
        return []

    areas = []
    for item in integrals:
        if data is not None:
            area = integrate_abs_area(data, item["x1"], item["x2"], baseline_value=baseline_value)
        else:
            area = float(item.get("area", np.nan))
        areas.append(area)

    ref_area = float(areas[0]) if areas else np.nan
    rows = []
    for i, item in enumerate(integrals):
        area = float(areas[i])
        ratio = area / ref_area if ref_area and not np.isnan(ref_area) else np.nan
        role = item.get("role") or default_role_for_integral(i)
        h_count = item.get("h_count", "")
        compound_id = item.get("compound_id", "")
        rows.append(
            {
                "id": i + 1,
                "role": role,
                "compound_id": compound_id,
                "h_count": h_count,
                "from_ppm": round(float(item["x1"]), 5),
                "to_ppm": round(float(item["x2"]), 5),
                "area": area,
                "ratio_to_first": round(ratio, 4) if not np.isnan(ratio) else None,
                "qc_flag": item.get("qc_flag", ""),
                "notes": item.get("notes", ""),
            }
        )
    return rows


def merge_integral_table_edits(integrals: list[dict[str, Any]], table_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    merged = []
    for idx, item in enumerate(integrals or []):
        new_item = dict(item)
        if idx < len(table_rows):
            row = table_rows[idx]
            for key in ["role", "compound_id", "h_count", "qc_flag", "notes"]:
                if key in row:
                    new_item[key] = row.get(key, "")
            # If someone edited ppm boundaries directly, accept the edits.
            if row.get("from_ppm") not in (None, ""):
                new_item["x1"] = safe_float(row.get("from_ppm"), new_item.get("x1"))
            if row.get("to_ppm") not in (None, ""):
                new_item["x2"] = safe_float(row.get("to_ppm"), new_item.get("x2"))
        merged.append(new_item)
    return merged


def get_row_by_role(rows: list[dict[str, Any]], role: str) -> Optional[dict[str, Any]]:
    for row in rows:
        if str(row.get("role", "")).strip() == role:
            return row
    return None


def normalized_area(row: Optional[dict[str, Any]]) -> Optional[float]:
    if not row:
        return None
    area = safe_float(row.get("area"))
    h_count = safe_float(row.get("h_count"))
    if area is None or h_count is None or h_count == 0:
        return None
    return area / h_count


def compute_is_amount_mmol(method: str, is_amount_mmol: Any, is_mass_mg: Any, is_mw: Any, is_purity: Any) -> tuple[Optional[float], str]:
    method = method or "mmol"
    if method == "mmol":
        amount = safe_float(is_amount_mmol)
        if amount is None:
            return None, "missing_is_amount_mmol"
        return amount, "success"

    mass = safe_float(is_mass_mg)
    mw = safe_float(is_mw)
    purity = safe_float(is_purity, 1.0)
    if mass is None or mw is None or mw == 0:
        return None, "missing_is_mass_or_mw"
    # mg / (g/mol) = mmol
    return mass / mw * (purity if purity is not None else 1.0), "success"


def compute_sample_scale_factor(
    sample_basis: Any,
    crude_total_mass_mg: Any,
    crude_nmr_aliquot_mass_mg: Any,
) -> tuple[Optional[float], Optional[float], str]:
    if (sample_basis or "entire_crude") != "weighed_aliquot":
        return 1.0, 1.0, "success"
    total_mass = safe_float(crude_total_mass_mg)
    aliquot_mass = safe_float(crude_nmr_aliquot_mass_mg)
    if total_mass is None or aliquot_mass is None:
        return None, None, "missing_crude_total_or_aliquot_mass"
    if total_mass <= 0 or aliquot_mass <= 0 or aliquot_mass > total_mass:
        return None, None, "invalid_crude_total_or_aliquot_mass"
    sample_fraction = aliquot_mass / total_mass
    return total_mass / aliquot_mass, sample_fraction, "success"


def default_crude_mass_components() -> list[dict[str, Any]]:
    return [{"portion_label": f"Starting / portion {idx}", "net_mass_mg": ""} for idx in range(1, 6)]


def normalize_crude_mass_components(rows: Any) -> list[dict[str, Any]]:
    normalized = default_crude_mass_components()
    if not isinstance(rows, list):
        return normalized
    for idx, row in enumerate(rows[:5]):
        if isinstance(row, dict):
            normalized[idx] = {
                "portion_label": str(row.get("portion_label", "") or f"Starting / portion {idx + 1}"),
                "net_mass_mg": row.get("net_mass_mg", ""),
            }
    return normalized


def crude_mass_components_from_json(value: Any, fallback_total_mass: Any = None) -> list[dict[str, Any]]:
    try:
        parsed = json.loads(value) if value else None
    except (TypeError, ValueError):
        parsed = None
    rows = normalize_crude_mass_components(parsed)
    if not value and safe_float(fallback_total_mass) is not None:
        rows[0] = {"portion_label": "Saved total crude", "net_mass_mg": fallback_total_mass}
    return rows


def sum_crude_mass_components(rows: Any) -> Optional[float]:
    masses = [safe_float(row.get("net_mass_mg")) for row in normalize_crude_mass_components(rows)]
    present = [mass for mass in masses if mass is not None]
    return sum(present) if present else None


def crude_mass_components_from_values(*values: Any) -> list[dict[str, Any]]:
    rows = default_crude_mass_components()
    for idx, value in enumerate(values[:5]):
        rows[idx]["net_mass_mg"] = value if value is not None else ""
    return rows


def calculate_nmr_results(
    integral_rows: list[dict[str, Any]],
    is_amount_method: str,
    is_amount_mmol: Any,
    is_mass_mg: Any,
    is_mw: Any,
    is_purity: Any,
    limiting_reagent_mmol: Any,
    substrate_amount_mmol: Any = None,
    sample_basis: Any = "entire_crude",
    crude_total_mass_mg: Any = None,
    crude_nmr_aliquot_mass_mg: Any = None,
) -> dict[str, Any]:
    product = get_row_by_role(integral_rows, "product")
    starting = get_row_by_role(integral_rows, "starting")
    internal_standard = get_row_by_role(integral_rows, "internal_standard")
    byproduct = get_row_by_role(integral_rows, "byproduct")

    is_amount, amount_status = compute_is_amount_mmol(is_amount_method, is_amount_mmol, is_mass_mg, is_mw, is_purity)
    limiting = safe_float(limiting_reagent_mmol)
    substrate_amount = safe_float(substrate_amount_mmol)
    sample_scale_factor, sample_fraction, sampling_status = compute_sample_scale_factor(
        sample_basis,
        crude_total_mass_mg,
        crude_nmr_aliquot_mass_mg,
    )

    product_norm = normalized_area(product)
    starting_norm = normalized_area(starting)
    is_norm = normalized_area(internal_standard)
    byproduct_norm = normalized_area(byproduct)

    n_product_aliquot = None
    n_product = None
    n_starting_remaining_aliquot = None
    n_starting_remaining = None
    nmr_yield = None
    conversion = None
    product_sm_ratio = None
    product_byproduct_ratio = None
    status_parts = []

    if amount_status != "success":
        status_parts.append(amount_status)
    if product_norm is None:
        status_parts.append("missing_product_integral_or_h")
    if is_norm is None:
        status_parts.append("missing_is_integral_or_h")
    if limiting is None or limiting == 0:
        status_parts.append("missing_limiting_reagent_mmol")
    if sampling_status != "success":
        status_parts.append(sampling_status)

    if product_norm is not None and is_norm is not None and is_norm != 0 and is_amount is not None:
        n_product_aliquot = product_norm / is_norm * is_amount
        if sample_scale_factor is not None:
            n_product = n_product_aliquot * sample_scale_factor
        if n_product is not None and limiting is not None and limiting != 0:
            nmr_yield = n_product / limiting * 100.0

    if starting_norm is not None and is_norm is not None and is_norm != 0 and is_amount is not None:
        n_starting_remaining_aliquot = starting_norm / is_norm * is_amount
        if sample_scale_factor is not None:
            n_starting_remaining = n_starting_remaining_aliquot * sample_scale_factor
        if n_starting_remaining is not None and substrate_amount is not None and substrate_amount != 0:
            conversion = (substrate_amount - n_starting_remaining) / substrate_amount * 100.0

    if product_norm is not None and starting_norm is not None and starting_norm != 0:
        product_sm_ratio = product_norm / starting_norm

    if product_norm is not None and byproduct_norm is not None and byproduct_norm != 0:
        product_byproduct_ratio = product_norm / byproduct_norm

    if not status_parts:
        status = "success"
    else:
        status = ";".join(status_parts)

    return {
        "is_amount_mmol_calculated": is_amount,
        "product_integral_raw": safe_float(product.get("area")) if product else None,
        "starting_integral_raw": safe_float(starting.get("area")) if starting else None,
        "is_integral_raw": safe_float(internal_standard.get("area")) if internal_standard else None,
        "byproduct_integral_raw": safe_float(byproduct.get("area")) if byproduct else None,
        "product_integral_norm": product_norm,
        "starting_integral_norm": starting_norm,
        "is_integral_norm": is_norm,
        "byproduct_integral_norm": byproduct_norm,
        "sample_fraction": sample_fraction,
        "sample_scale_factor": sample_scale_factor,
        "n_product_aliquot_mmol": n_product_aliquot,
        "n_product_mmol": n_product,
        "n_starting_remaining_aliquot_mmol": n_starting_remaining_aliquot,
        "n_starting_remaining_mmol": n_starting_remaining,
        "nmr_yield_percent": nmr_yield,
        "conversion_percent": conversion,
        "product_sm_ratio": product_sm_ratio,
        "product_byproduct_ratio": product_byproduct_ratio,
        "calculation_status": status,
    }


def fmt_number(value: Any, digits: int = 4) -> str:
    val = safe_float(value)
    if val is None:
        return ""
    return f"{val:.{digits}g}"


# ============================================================
# Plotting
# ============================================================

def make_figure(
    data: Optional[SpectrumData],
    peaks: Optional[list[dict[str, Any]]] = None,
    integrals: Optional[list[dict[str, Any]]] = None,
    pending_integral_start: Optional[float] = None,
    show_peak_labels: bool = True,
    show_integral_labels: bool = True,
    mode: str = "peak",
    cursor_x: Optional[float] = None,
    x_axis_range_override: Optional[list[float]] = None,
    y_axis_range_override: Optional[list[float]] = None,
    y_zoom_percent: float = 100.0,
    integration_label_offset_percent: float = 4.5,
    integration_baseline_value: Optional[float] = None,
) -> go.Figure:
    fig = go.Figure()

    if data is None:
        fig.update_layout(
            template="plotly_white",
            height=420,
            uirevision="keep-current-zoom-empty",
            annotations=[
                dict(
                    text="Upload an NMR txt file, or place the default txt file in data/nmr_txt/.",
                    showarrow=False,
                    x=0.5,
                    y=0.5,
                    xref="paper",
                    yref="paper",
                    font=dict(size=14),
                )
            ],
        )
        return fig

    peaks = peaks or []
    integrals = integrals or []

    fig.add_trace(
        go.Scattergl(
            x=data.x,
            y=data.y,
            mode="lines",
            line=dict(width=1.4, color="black"),
            name="Spectrum",
            hoverinfo="none",
        )
    )

    y_min = float(np.min(data.y))
    y_max = float(np.max(data.y))
    y_range = y_max - y_min if y_max > y_min else 1.0

    baseline_y = float(np.median(data.y))
    if integration_baseline_value is None:
        integration_baseline_value = baseline_y
    else:
        integration_baseline_value = float(integration_baseline_value)

    try:
        y_zoom_percent = float(y_zoom_percent or 100.0)
    except (TypeError, ValueError):
        y_zoom_percent = 100.0
    y_zoom_percent = max(1.0, min(100.0, y_zoom_percent))

    above_full = max(y_max - baseline_y, 1e-12)
    below_full = max(baseline_y - y_min, 0.0)
    visible_above = max(above_full * (y_zoom_percent / 100.0), y_range * 0.002)
    visible_below = max(0.22 * visible_above, min(below_full, 0.08 * y_range))

    integration_tick_bottom = baseline_y - 0.155 * visible_above

    try:
        integration_label_offset_percent = float(integration_label_offset_percent or 4.5)
    except (TypeError, ValueError):
        integration_label_offset_percent = 4.5
    integration_label_offset_percent = max(0.0, min(30.0, integration_label_offset_percent))
    integration_label_y = baseline_y - (integration_label_offset_percent / 100.0) * visible_above

    y_bottom = min(baseline_y - visible_below, integration_tick_bottom - 0.025 * visible_above)
    y_top = baseline_y + visible_above
    if y_axis_range_override and len(y_axis_range_override) >= 2:
        y0, y1 = float(y_axis_range_override[0]), float(y_axis_range_override[1])
        y_bottom, y_top = sorted([y0, y1])

    x_axis_range = [float(np.max(data.x)), float(np.min(data.x))]
    if x_axis_range_override and len(x_axis_range_override) >= 2:
        x_axis_range = [float(x_axis_range_override[0]), float(x_axis_range_override[1])]
    uirevision_value = f"keep-current-zoom-v1-{x_axis_range[0]:.6f}-{x_axis_range[1]:.6f}-{y_zoom_percent:.2f}"

    if peaks:
        px = [float(p["x"]) for p in peaks]
        py = [float(p["y"]) for p in peaks]
        fig.add_trace(
            go.Scattergl(
                x=px,
                y=py,
                mode="markers+text" if show_peak_labels else "markers",
                text=[f"{x:.2f}" for x in px] if show_peak_labels else None,
                textposition="top right",
                marker=dict(size=7, color="#8B0000"),
                textfont=dict(color="#8B0000", size=11),
                name="Picked peaks",
                hoverinfo="none",
            )
        )

    if integrals:
        ref_area = integrate_abs_area(
            data,
            integrals[0]["x1"],
            integrals[0]["x2"],
            baseline_value=integration_baseline_value,
        )
        for i, item in enumerate(integrals, start=1):
            x1 = float(item["x1"])
            x2 = float(item["x2"])
            area = integrate_abs_area(data, x1, x2, baseline_value=integration_baseline_value)
            ratio = area / ref_area if ref_area and not np.isnan(ref_area) else np.nan
            lo, hi = sorted([x1, x2])
            role = item.get("role") or default_role_for_integral(i - 1)

            for x_tick in (lo, hi):
                y_tick_top = y_on_spectrum(data, x_tick)
                fig.add_shape(
                    type="line",
                    x0=x_tick,
                    x1=x_tick,
                    y0=integration_tick_bottom,
                    y1=y_tick_top,
                    line=dict(color="royalblue", width=1.5),
                    layer="above",
                )

            if show_integral_labels:
                label_ratio = "1" if i == 1 else f"{ratio:.2f}" if not np.isnan(ratio) else "nan"
                label = f"{label_ratio} ({role})"
                fig.add_annotation(
                    x=(lo + hi) / 2,
                    y=integration_label_y,
                    text=label,
                    showarrow=False,
                    font=dict(color="royalblue", size=12),
                    bgcolor="rgba(255,255,255,0.45)",
                    borderpad=1,
                )

    if cursor_x is not None and mode == "peak":
        cursor_x = float(cursor_x)
        x_near, y_near, _ = nearest_point(data, cursor_x)
        fig.add_vline(
            x=x_near,
            line_width=2.2,
            line_dash="solid",
            line_color="#8B0000",
            opacity=0.9,
        )
        fig.add_trace(
            go.Scatter(
                x=[x_near],
                y=[y_near],
                mode="markers+text",
                marker=dict(
                    size=16,
                    color="rgba(255,255,255,0.95)",
                    line=dict(color="#8B0000", width=2.5),
                    symbol="circle-open",
                ),
                text=[f"pick center {x_near:.4f}"],
                textposition="top center",
                textfont=dict(color="#8B0000", size=12),
                name="Pick preview",
                hoverinfo="skip",
                showlegend=False,
            )
        )

    if pending_integral_start is not None:
        fig.add_vline(x=float(pending_integral_start), line_width=1.5, line_dash="dash", line_color="orange")
        fig.add_annotation(
            x=float(pending_integral_start),
            y=y_max,
            text="integration start",
            showarrow=True,
            arrowhead=2,
            font=dict(size=12, color="orange"),
        )

    fig.update_layout(
        template="plotly_white",
        height=420,
        uirevision=uirevision_value,
        margin=dict(l=30, r=30, t=18, b=48),
        clickmode="event+select",
        hovermode="x" if mode == "integrate" else "closest",
        hoverdistance=-1 if mode == "integrate" else 20,
        spikedistance=-1 if mode == "integrate" else 20,
        dragmode="select" if mode == "view" else "select",
        xaxis=dict(
            title="ppm",
            autorange=False,
            range=x_axis_range,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=False,
            rangeslider=dict(visible=(mode == "integrate"), thickness=0.055),
            showspikes=(mode == "integrate"),
            spikemode="across",
            spikesnap="cursor",
            spikedash="solid",
            spikethickness=2,
            spikecolor="royalblue",
        ),
        yaxis=dict(visible=False, range=[y_bottom, y_top]),
        legend=dict(orientation="h", yanchor="bottom", y=1.01, xanchor="left", x=0),
    )
    return fig


# ============================================================
# Layout helpers
# ============================================================

def input_box(label: str, component_id: str, value: Any = "", type_: str = "text", width: str = "100%", **kwargs):
    return html.Div(
        children=[
            html.Label(label, style={"display": "block", "fontWeight": "bold", "fontSize": "12px", "marginBottom": "2px"}),
            dcc.Input(id=component_id, type=type_, value=value, style={"width": width}, **kwargs),
        ]
    )


def dropdown_box(label: str, component_id: str, options: list[dict[str, str]], value: Any = None, **kwargs):
    clearable = bool(kwargs.pop("clearable", False))
    return html.Div(
        children=[
            html.Label(label, style={"display": "block", "fontWeight": "bold", "fontSize": "12px", "marginBottom": "2px"}),
            dcc.Dropdown(id=component_id, options=options, value=value, clearable=clearable, **kwargs),
        ]
    )


def empty_analysis_figure(title: str, message: str) -> go.Figure:
    fig = go.Figure()
    fig.update_layout(
        title=title,
        template="plotly_white",
        height=380,
        margin=dict(l=55, r=25, t=55, b=50),
        annotations=[
            dict(
                text=message,
                x=0.5,
                y=0.5,
                xref="paper",
                yref="paper",
                showarrow=False,
                font=dict(color="#666", size=13),
            )
        ],
    )
    return fig


def visualization_rows() -> list[dict[str, str]]:
    return [
        row
        for row in read_csv_rows(REACTION_MASTER_CSV)
        if row.get("reaction_id") and row.get("data_status", "") != "excluded"
    ]


def make_yield_relationship_figure(rows: list[dict[str, str]], display_mode: str) -> tuple[go.Figure, str]:
    yield_rows = [row for row in rows if safe_float(row.get("nmr_yield_percent")) is not None]
    conversion_rows = [row for row in yield_rows if safe_float(row.get("conversion_percent")) is not None]
    use_conversion = display_mode == "conversion" or (display_mode == "auto" and bool(conversion_rows))

    if use_conversion and conversion_rows:
        fig = go.Figure(
            go.Scatter(
                x=[safe_float(row.get("conversion_percent")) for row in conversion_rows],
                y=[safe_float(row.get("nmr_yield_percent")) for row in conversion_rows],
                mode="markers+text" if len(conversion_rows) <= 8 else "markers",
                text=[row.get("reaction_id", "") for row in conversion_rows],
                textposition="top center",
                marker=dict(size=11, color="#2463a6", line=dict(color="white", width=1)),
                customdata=[
                    [
                        row.get("reaction_id", ""),
                        row.get("substrate_id", ""),
                        row.get("catalyst_id", ""),
                        row.get("byproduct_level", ""),
                    ]
                    for row in conversion_rows
                ],
                hovertemplate=(
                    "%{customdata[0]}<br>Yield: %{y:.2f}%<br>Conversion: %{x:.2f}%"
                    "<br>Substrate: %{customdata[1]}<br>Catalyst: %{customdata[2]}"
                    "<br>Byproduct class: %{customdata[3]}<extra></extra>"
                ),
            )
        )
        fig.update_layout(
            title="Yield vs Substrate Conversion",
            xaxis_title="Substrate conversion (%)",
            yaxis_title="NMR yield (%)",
            template="plotly_white",
            height=420,
            margin=dict(l=60, r=25, t=55, b=55),
        )
        fig.update_xaxes(range=[0, 105])
        fig.update_yaxes(range=[0, max(105, max(safe_float(row.get("nmr_yield_percent")) or 0 for row in conversion_rows) * 1.15)])
        return fig, f"Using conversion values for {len(conversion_rows)} reaction(s)."

    if not yield_rows:
        return empty_analysis_figure("Yield by Byproduct Class", "No saved yield values yet."), "No calculated yield records are available yet."

    byproduct_order = ["none_detected", "trace_minor", "moderate", "major", "not_assessed"]
    categories = [
        BYPRODUCT_LEVEL_LABELS.get(row.get("byproduct_level", "") or "not_assessed", row.get("byproduct_level", "Not assessed"))
        for row in yield_rows
    ]
    fig = go.Figure(
        go.Scatter(
            x=categories,
            y=[safe_float(row.get("nmr_yield_percent")) for row in yield_rows],
            mode="markers+text" if len(yield_rows) <= 8 else "markers",
            text=[row.get("reaction_id", "") for row in yield_rows],
            textposition="top center",
            marker=dict(size=11, color="#8b5a2b", line=dict(color="white", width=1)),
            customdata=[[row.get("reaction_id", ""), row.get("outcome_label", "")] for row in yield_rows],
            hovertemplate="%{customdata[0]}<br>Yield: %{y:.2f}%<br>Outcome: %{customdata[1]}<extra></extra>",
        )
    )
    ordered_labels = [BYPRODUCT_LEVEL_LABELS[item] for item in byproduct_order]
    fig.update_layout(
        title="Yield by Byproduct Classification",
        xaxis_title="Byproduct classification",
        yaxis_title="NMR yield (%)",
        template="plotly_white",
        height=420,
        margin=dict(l=60, r=25, t=55, b=75),
    )
    fig.update_xaxes(categoryorder="array", categoryarray=ordered_labels)
    fig.update_yaxes(range=[0, max(105, max(safe_float(row.get("nmr_yield_percent")) or 0 for row in yield_rows) * 1.15)])
    fallback_note = "Conversion was unavailable; " if display_mode == "auto" else ""
    return fig, f"{fallback_note}showing yield by byproduct classification for {len(yield_rows)} reaction(s)."


def make_condition_heatmap_figure(rows: list[dict[str, str]], x_field: str, y_field: str) -> go.Figure:
    measure_rows = [row for row in rows if safe_float(row.get("nmr_yield_percent")) is not None]
    x_values = sorted({str(row.get(x_field, "")).strip() or "(blank)" for row in measure_rows})
    y_values = sorted({str(row.get(y_field, "")).strip() or "(blank)" for row in measure_rows})
    if not measure_rows:
        return empty_analysis_figure("Condition Matrix Heatmap", "No saved yield values yet.")

    z_values = []
    hover_values = []
    for y_value in y_values:
        z_row = []
        hover_row = []
        for x_value in x_values:
            cell_rows = [
                row
                for row in measure_rows
                if (str(row.get(x_field, "")).strip() or "(blank)") == x_value
                and (str(row.get(y_field, "")).strip() or "(blank)") == y_value
            ]
            yields = [safe_float(row.get("nmr_yield_percent")) for row in cell_rows]
            yields = [value for value in yields if value is not None]
            average_yield = float(np.mean(yields)) if yields else None
            z_row.append(average_yield)
            hover_row.append(f"n={len(yields)}" if yields else "No reaction")
        z_values.append(z_row)
        hover_values.append(hover_row)

    fig = go.Figure(
        go.Heatmap(
            x=x_values,
            y=y_values,
            z=z_values,
            customdata=hover_values,
            colorscale="YlGnBu",
            zmin=0,
            zmax=100,
            colorbar=dict(title="Mean yield (%)"),
            hovertemplate=(
                f"{VISUALIZATION_FIELD_LABELS.get(x_field, x_field)}: %{{x}}<br>"
                f"{VISUALIZATION_FIELD_LABELS.get(y_field, y_field)}: %{{y}}<br>"
                "Mean yield: %{z:.2f}%<br>%{customdata}<extra></extra>"
            ),
        )
    )
    fig.update_layout(
        title="Condition Matrix Heatmap (Mean NMR Yield)",
        xaxis_title=VISUALIZATION_FIELD_LABELS.get(x_field, x_field),
        yaxis_title=VISUALIZATION_FIELD_LABELS.get(y_field, y_field),
        template="plotly_white",
        height=420,
        margin=dict(l=75, r=35, t=55, b=65),
    )
    return fig


def make_failure_pareto_figure(rows: list[dict[str, str]]) -> go.Figure:
    counts: dict[str, int] = {}
    for row in rows:
        failure_type = row.get("failure_type", "")
        if failure_type and failure_type != "not_applicable":
            label = FAILURE_TYPE_LABELS.get(failure_type, failure_type)
            counts[label] = counts.get(label, 0) + 1
    if not counts:
        return empty_analysis_figure("Failure Mode Pareto", "No failure modes have been classified yet.")

    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    labels = [item[0] for item in ordered]
    values = [item[1] for item in ordered]
    total = sum(values)
    cumulative = list(np.cumsum(values) / total * 100.0)
    fig = go.Figure()
    fig.add_trace(go.Bar(x=labels, y=values, name="Count", marker_color="#3a7ca5"))
    fig.add_trace(
        go.Scatter(
            x=labels,
            y=cumulative,
            name="Cumulative %",
            mode="lines+markers",
            yaxis="y2",
            marker=dict(color="#d1495b"),
            line=dict(color="#d1495b"),
        )
    )
    fig.update_layout(
        title="Failure Mode Pareto",
        xaxis_title="Failure classification",
        yaxis=dict(title="Number of reactions", rangemode="tozero"),
        yaxis2=dict(title="Cumulative (%)", range=[0, 105], overlaying="y", side="right"),
        template="plotly_white",
        height=420,
        margin=dict(l=60, r=65, t=55, b=85),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
    )
    return fig


def make_feature_importance_figure(rows: list[dict[str, str]]) -> tuple[go.Figure, str]:
    yield_rows = [row for row in rows if safe_float(row.get("nmr_yield_percent")) is not None]
    total = len(yield_rows)
    labels = [label for label, _field, _kind in FEATURE_IMPORTANCE_FIELDS]
    completeness = [
        (
            sum(
                1
                for row in yield_rows
                if str(row.get(field, "") or "").strip()
            )
            / total
            * 100.0
            if total
            else 0.0
        )
        for _label, field, _kind in FEATURE_IMPORTANCE_FIELDS
    ]

    if total < FEATURE_IMPORTANCE_MIN_RECORDS:
        fig = go.Figure(
            go.Bar(
                x=completeness[::-1],
                y=labels[::-1],
                orientation="h",
                marker_color="#8aa9c1",
                text=[f"{value:.0f}%" for value in completeness[::-1]],
                textposition="outside",
                hovertemplate="%{y}: %{x:.1f}% populated<extra></extra>",
            )
        )
        fig.update_layout(
            title="Random Forest Preview: Input Data Readiness",
            xaxis_title="Records with this feature populated (%)",
            yaxis_title="Candidate input features",
            template="plotly_white",
            height=470,
            margin=dict(l=130, r=55, t=75, b=55),
            annotations=[
                dict(
                    text=(
                        f"Need at least {FEATURE_IMPORTANCE_MIN_RECORDS} quantified reactions to estimate feature importance; "
                        f"currently available: {total}."
                    ),
                    x=0,
                    y=1.12,
                    xref="paper",
                    yref="paper",
                    showarrow=False,
                    xanchor="left",
                    font=dict(color="#9a4e00", size=12),
                )
            ],
        )
        fig.update_xaxes(range=[0, 110])
        return fig, (
            "Random Forest preview only: showing candidate feature completeness, not importance. "
            f"Collect at least {FEATURE_IMPORTANCE_MIN_RECORDS} quantified reactions before modeling."
        )

    y_values = np.array([safe_float(row.get("nmr_yield_percent")) for row in yield_rows], dtype=float)
    if len(np.unique(y_values)) < 2:
        return (
            empty_analysis_figure("Random Forest Feature Importance", "Yield values do not vary enough to train a model."),
            "Feature importance requires varying NMR yield values.",
        )

    columns: list[np.ndarray] = []
    column_groups: list[str] = []
    for label, field, kind in FEATURE_IMPORTANCE_FIELDS:
        if kind == "number":
            values = [safe_float(row.get(field)) for row in yield_rows]
            present = [value for value in values if value is not None]
            if len(set(present)) < 2:
                continue
            fill_value = float(np.median(present))
            columns.append(np.array([value if value is not None else fill_value for value in values], dtype=float))
            column_groups.append(label)
        else:
            values = [str(row.get(field, "") or "(blank)").strip() or "(blank)" for row in yield_rows]
            levels = sorted(set(values))
            if len(levels) < 2:
                continue
            for level in levels:
                columns.append(np.array([1.0 if value == level else 0.0 for value in values], dtype=float))
                column_groups.append(label)

    if not columns:
        return (
            empty_analysis_figure("Random Forest Feature Importance", "Condition features do not vary enough to train a model."),
            "Collect reactions with varied conditions before estimating feature importance.",
        )

    try:
        from sklearn.ensemble import RandomForestRegressor
    except ImportError:
        return (
            empty_analysis_figure(
                "Random Forest Feature Importance",
                "Data threshold reached, but scikit-learn is not installed in this Python environment.",
            ),
            "Install scikit-learn in the environment used to run this app to activate Random Forest training.",
        )

    x_values = np.column_stack(columns)
    model = RandomForestRegressor(n_estimators=300, random_state=42, min_samples_leaf=2)
    model.fit(x_values, y_values)
    grouped_importance = {label: 0.0 for label, _field, _kind in FEATURE_IMPORTANCE_FIELDS}
    for group, importance in zip(column_groups, model.feature_importances_):
        grouped_importance[group] += float(importance)
    ranked = [(label, value * 100.0) for label, value in grouped_importance.items() if value > 0]
    ranked.sort(key=lambda item: item[1])
    fig = go.Figure(
        go.Bar(
            x=[value for _label, value in ranked],
            y=[label for label, _value in ranked],
            orientation="h",
            marker_color="#2b7a78",
            text=[f"{value:.1f}%" for _label, value in ranked],
            textposition="outside",
            hovertemplate="%{y}: %{x:.2f}% importance<extra></extra>",
        )
    )
    fig.update_layout(
        title="Exploratory Random Forest Feature Importance for NMR Yield",
        xaxis_title="Built-in model importance (%)",
        yaxis_title="Reaction condition",
        template="plotly_white",
        height=max(420, 42 * len(ranked) + 120),
        margin=dict(l=130, r=55, t=60, b=55),
    )
    return fig, (
        "Exploratory Random Forest importance is active. Treat this as correlation within sampled reactions; "
        "cross-validation and permutation importance should be added before experimental decisions."
    )


ensure_dirs_and_csvs()

app = Dash(__name__, assets_ignore=r".*\.js")
app.title = "NMR Evidence Pipeline V1.4"

# ============================================================
# Inline browser-side wheel pan for Mac trackpad / mouse wheel
# ============================================================
# Dash/Python callbacks do not receive raw browser wheel events from dcc.Graph.
# To keep the project as a single Python file, the JS is injected here instead of
# using assets/wheel_pan.js. In View mode, horizontal wheel/trackpad movement pans
# the ppm window, while vertical wheel movement changes only the spectrum height.
app.index_string = """
<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>{%title%}</title>
        {%favicon%}
        {%css%}
    </head>
    <body>
        {%app_entry%}
        <footer>
            {%config%}
            {%scripts%}
            {%renderer%}
            <script>
(function () {
    "use strict";

    const GRAPH_ID = "spectrum-graph";
    const MODE_ID = "mode";

    // Direction controls.
    // Target behavior:
    // - finger swipe right -> spectrum moves left
    // - finger swipe down  -> spectrum moves up
    // If your Mac/browser reverses one axis, flip only that constant.
    const X_DIRECTION = -1;
    const Y_DIRECTION = 1;
    console.info("NMR inline wheel pan/height V1.4.1 loaded", {X_DIRECTION, Y_DIRECTION});

    // Smaller = slower pan. Values are tuned for Mac trackpad NMR reading.
    const X_PAN_FRACTION = 0.00014;
    const Y_PAN_FRACTION = 0.00010;
    const Y_HEIGHT_SCALE_PER_DELTA = 0.012;

    // Smoothness controls.
    // V1.3.7 removes the old inertia tail. Trackpad events are batched to one
    // Plotly.relayout per animation frame, and Dash/Python callbacks are muted
    // during active panning. This feels less sticky and avoids redraw jitter.
    const MAX_EVENT_DELTA = 32;
    const SMOOTH_BLEND = 0.55;
    const EDGE_FRICTION = 0.25;
    const SYNC_DEBOUNCE_MS = 160;

    let pendingDX = 0;
    let pendingDY = 0;
    let smoothDX = 0;
    let smoothDY = 0;
    let rafPending = false;
    let panActive = false;
    let syncTimer = null;
    let latestXRange = null;
    let latestYRange = null;
    let lastDebugAt = 0;

    function getMode() {
        const checked = document.querySelector("#" + MODE_ID + " input:checked");
        return checked ? checked.value : null;
    }

    function getGraphOuter() {
        return document.getElementById(GRAPH_ID);
    }

    function getGraphDiv() {
        const outer = getGraphOuter();
        if (!outer) return null;
        return outer.querySelector(".js-plotly-plot");
    }

    function eventInsideGraph(event) {
        const outer = getGraphOuter();
        if (!outer || !event || !event.target) return false;
        return outer.contains(event.target);
    }

    function numericArray(values) {
        if (!values || values.length < 2) return null;
        const a = Number(values[0]);
        const b = Number(values[1]);
        if (!Number.isFinite(a) || !Number.isFinite(b)) return null;
        return [a, b];
    }

    function clamp(value, lo, hi) {
        return Math.max(lo, Math.min(hi, value));
    }

    function normalizeWheelDelta(event, axis) {
        let value = Number(axis === "x" ? (event.deltaX || 0) : (event.deltaY || 0));
        if (!Number.isFinite(value)) return 0;
        // 0=pixel, 1=line, 2=page. Trackpads are usually pixel-mode, mouse wheels may be line-mode.
        if (event.deltaMode === 1) value *= 16;
        if (event.deltaMode === 2) value *= 120;
        return clamp(value, -MAX_EVENT_DELTA, MAX_EVENT_DELTA);
    }

    function getTraceBounds(gd, axisName) {
        const trace = gd && gd.data && gd.data.length ? gd.data[0] : null;
        const arr = trace ? trace[axisName] : null;
        if (!arr || !arr.length) return null;
        let lo = Infinity;
        let hi = -Infinity;
        for (let i = 0; i < arr.length; i++) {
            const v = Number(arr[i]);
            if (!Number.isFinite(v)) continue;
            if (v < lo) lo = v;
            if (v > hi) hi = v;
        }
        if (!Number.isFinite(lo) || !Number.isFinite(hi) || lo === hi) return null;
        return [lo, hi];
    }

    function clampRangePreserveOrder(range, bounds) {
        if (!range || !bounds) return {range: range, hit: false};
        const a = Number(range[0]);
        const b = Number(range[1]);
        const lo = Number(bounds[0]);
        const hi = Number(bounds[1]);
        if (![a, b, lo, hi].every(Number.isFinite)) return {range: range, hit: false};

        const reversed = a > b;
        let width = Math.abs(a - b);
        const fullWidth = hi - lo;
        if (width >= fullWidth) {
            return {range: reversed ? [hi, lo] : [lo, hi], hit: true};
        }

        const oldCenter = (a + b) / 2;
        let center = oldCenter;
        const minCenter = lo + width / 2;
        const maxCenter = hi - width / 2;
        center = Math.max(minCenter, Math.min(maxCenter, center));
        const hit = Math.abs(center - oldCenter) > 1e-12;

        return {
            range: reversed
                ? [center + width / 2, center - width / 2]
                : [center - width / 2, center + width / 2],
            hit: hit
        };
    }

    function medianOfFinite(values) {
        if (!values || !values.length) return null;
        const arr = [];
        for (let i = 0; i < values.length; i++) {
            const v = Number(values[i]);
            if (Number.isFinite(v)) arr.push(v);
        }
        if (!arr.length) return null;
        arr.sort(function (a, b) { return a - b; });
        const mid = Math.floor(arr.length / 2);
        return arr.length % 2 ? arr[mid] : (arr[mid - 1] + arr[mid]) / 2;
    }

    function getBaselineY(gd) {
        const input = document.getElementById("integration-baseline-value");
        if (input && input.value !== "" && input.value !== null) {
            const userBaseline = Number(input.value);
            if (Number.isFinite(userBaseline)) return userBaseline;
        }
        const trace = gd && gd.data && gd.data.length ? gd.data[0] : null;
        const baseline = trace ? medianOfFinite(trace.y) : null;
        return Number.isFinite(baseline) ? baseline : 0;
    }

    function clampYRangeNearBaseline(range, gd) {
        // V1.3.7 vertical pan rule:
        // - lower numerical y-limit is locked near baseline, using full y span for
        //   a stable safety margin instead of the current zoom span;
        // - upper numerical y-limit is the full-spectrum maximum peak plus headroom;
        // - pan preserves current zoom span unless the selected window is larger
        //   than the allowed band.
        if (!range) return {range: range, hit: false};
        const a = Number(range[0]);
        const b = Number(range[1]);
        if (!Number.isFinite(a) || !Number.isFinite(b)) return {range: range, hit: false};

        const reversed = a > b;
        let lower = Math.min(a, b);
        let upper = Math.max(a, b);
        let span = upper - lower;
        if (!Number.isFinite(span) || span <= 0) return {range: range, hit: false};

        const baseline = getBaselineY(gd);
        const yBounds = getTraceBounds(gd, "y");
        if (!Number.isFinite(baseline) || !yBounds) return {range: range, hit: false};

        const yMin = Number(yBounds[0]);
        const yMax = Number(yBounds[1]);
        if (!Number.isFinite(yMin) || !Number.isFinite(yMax) || yMax <= yMin) {
            return {range: range, hit: false};
        }

        const fullSpan = yMax - yMin;
        const BASELINE_BOTTOM_BUFFER = 0.025;  // full spectrum span below baseline
        const TOP_HEADROOM = 0.060;            // full spectrum span above tallest peak
        const lowerLimit = baseline - BASELINE_BOTTOM_BUFFER * fullSpan;
        const upperLimit = yMax + TOP_HEADROOM * fullSpan;
        const allowedSpan = Math.max(upperLimit - lowerLimit, fullSpan * 0.01);

        const oldLower = lower;
        const oldUpper = upper;

        if (span >= allowedSpan) {
            // If the current y-window is too tall for the allowed band, show the full useful band.
            lower = lowerLimit;
            upper = upperLimit;
        } else {
            if (lower < lowerLimit) {
                lower = lowerLimit;
                upper = lower + span;
            }
            if (upper > upperLimit) {
                upper = upperLimit;
                lower = upper - span;
            }
        }

        const hit = Math.abs(lower - oldLower) > 1e-12 || Math.abs(upper - oldUpper) > 1e-12;
        return {range: reversed ? [upper, lower] : [lower, upper], hit: hit};
    }

    function scaleYRangeAroundBaseline(range, gd, deltaY) {
        if (!range) return {range: range, hit: false};
        const a = Number(range[0]);
        const b = Number(range[1]);
        if (!Number.isFinite(a) || !Number.isFinite(b)) return {range: range, hit: false};

        const baseline = getBaselineY(gd);
        const yBounds = getTraceBounds(gd, "y");
        if (!Number.isFinite(baseline) || !yBounds) return {range: range, hit: false};

        const yMin = Number(yBounds[0]);
        const yMax = Number(yBounds[1]);
        const fullSpan = yMax - yMin;
        if (!Number.isFinite(fullSpan) || fullSpan <= 0) return {range: range, hit: false};

        const lower = Math.min(a, b);
        const upper = Math.max(a, b);
        const above = Math.max(upper - baseline, fullSpan * 0.002);
        const belowRatio = Math.max(0.12, Math.min(0.60, Math.abs(baseline - lower) / above));

        // Positive wheel delta increases visible vertical height; negative delta zooms in vertically.
        const factor = Math.exp(deltaY * Y_HEIGHT_SCALE_PER_DELTA);
        const newAbove = clamp(above * factor, fullSpan * 0.002, fullSpan * 1.20);
        const newBelow = Math.max(newAbove * belowRatio, fullSpan * 0.004);
        const newRange = [baseline - newBelow, baseline + newAbove];
        return clampYRangeNearBaseline(newRange, gd);
    }

    function pushStoreData(id, data) {
        try {
            if (window.dash_clientside && window.dash_clientside.set_props) {
                window.dash_clientside.set_props(id, {data: data});
            }
        } catch (e) {
            // Safe no-op fallback. Plotly.relayout will still update relayoutData.
        }
    }

    function setPanActive(value) {
        panActive = Boolean(value);
        pushStoreData("js-pan-active-store", panActive);
    }

    function scheduleFinalSync() {
        if (syncTimer) clearTimeout(syncTimer);
        syncTimer = setTimeout(function () {
            if (latestXRange) pushStoreData("x-axis-range-store", latestXRange);
            if (latestYRange) pushStoreData("y-axis-range-store", latestYRange);
            setPanActive(false);
        }, SYNC_DEBOUNCE_MS);
    }

    function fullViewRanges(gd) {
        const xBounds = getTraceBounds(gd, "x");
        const yBounds = getTraceBounds(gd, "y");
        if (!xBounds || !yBounds) return null;
        return {
            x: [xBounds[1], xBounds[0]],   // NMR-style reversed ppm axis
            y: [yBounds[0], yBounds[1]]
        };
    }

    function resetToFullView() {
        const gd = getGraphDiv();
        if (!gd || !gd._fullLayout) return;
        const ranges = fullViewRanges(gd);
        if (!ranges) return;
        pendingDX = 0;
        pendingDY = 0;
        smoothDX = 0;
        smoothDY = 0;
        rafPending = false;
        latestXRange = ranges.x;
        latestYRange = null;
        setPanActive(true);
        Plotly.relayout(gd, {
            "xaxis.range[0]": ranges.x[0],
            "xaxis.range[1]": ranges.x[1],
            "yaxis.range[0]": ranges.y[0],
            "yaxis.range[1]": ranges.y[1]
        }).then(function () {
            pushStoreData("x-axis-range-store", ranges.x);
            pushStoreData("y-axis-range-store", null);
            setPanActive(false);
        });
    }

    function debugWheel(event, dx, dy, xShift, yShift, yHit) {
        const now = Date.now();
        if (now - lastDebugAt < 700) return;
        lastDebugAt = now;
        console.info("NMR pan debug", {
            rawDeltaX: event.deltaX,
            rawDeltaY: event.deltaY,
            normalizedDX: dx,
            normalizedDY: dy,
            X_DIRECTION: X_DIRECTION,
            Y_DIRECTION: Y_DIRECTION,
            xShift: xShift,
            yShift: yShift,
            yClampHit: yHit
        });
    }

    function applyPanFrame(lastEvent) {
        rafPending = false;
        const gd = getGraphDiv();
        if (!gd || !gd._fullLayout || getMode() !== "view") {
            pendingDX = 0;
            pendingDY = 0;
            smoothDX = 0;
            smoothDY = 0;
            scheduleFinalSync();
            return;
        }

        const dx = pendingDX;
        const dy = pendingDY;
        pendingDX = 0;
        pendingDY = 0;
        if (Math.abs(dx) < 1e-6 && Math.abs(dy) < 1e-6) {
            scheduleFinalSync();
            return;
        }

        // Low-pass only the current event burst; no inertia tail after input stops.
        smoothDX = smoothDX * (1 - SMOOTH_BLEND) + dx * SMOOTH_BLEND;
        smoothDY = smoothDY * (1 - SMOOTH_BLEND) + dy * SMOOTH_BLEND;

        const xRange = numericArray(gd._fullLayout.xaxis && gd._fullLayout.xaxis.range);
        const yRange = numericArray(gd._fullLayout.yaxis && gd._fullLayout.yaxis.range);
        if (!xRange || !yRange) {
            scheduleFinalSync();
            return;
        }

        const xSpan = Math.abs(xRange[0] - xRange[1]) || 1;
        let xShift = X_DIRECTION * smoothDX * xSpan * X_PAN_FRACTION;

        let newX = [xRange[0] + xShift, xRange[1] + xShift];
        let newY = yRange;

        const xClamped = clampRangePreserveOrder(newX, getTraceBounds(gd, "x"));
        const yClamped = Math.abs(smoothDY) > 1e-6
            ? scaleYRangeAroundBaseline(newY, gd, smoothDY * Y_DIRECTION)
            : clampYRangeNearBaseline(newY, gd);
        newX = xClamped.range;
        newY = yClamped.range;

        if (xClamped.hit) smoothDX *= EDGE_FRICTION;

        latestXRange = newX;
        latestYRange = newY;

        if (lastEvent) debugWheel(lastEvent, dx, dy, xShift, 0, yClamped.hit);

        Plotly.relayout(gd, {
            "xaxis.range[0]": newX[0],
            "xaxis.range[1]": newX[1],
            "yaxis.range[0]": newY[0],
            "yaxis.range[1]": newY[1]
        });

        scheduleFinalSync();
    }

    function onWheel(event) {
        if (getMode() !== "view") return;
        if (!eventInsideGraph(event)) return;
        const gd = getGraphDiv();
        if (!gd || !gd._fullLayout) return;

        // Strongly block Plotly/browser default scroll/zoom before Plotly handles it.
        event.preventDefault();
        event.stopPropagation();
        if (event.stopImmediatePropagation) event.stopImmediatePropagation();

        if (!panActive) setPanActive(true);
        pendingDX += normalizeWheelDelta(event, "x");
        pendingDY += normalizeWheelDelta(event, "y");

        if (!rafPending) {
            rafPending = true;
            const lastEvent = event;
            window.requestAnimationFrame(function () { applyPanFrame(lastEvent); });
        }
    }

    function onDoubleClick(event) {
        if (getMode() !== "view") return;
        if (!eventInsideGraph(event)) return;
        event.preventDefault();
        event.stopPropagation();
        if (event.stopImmediatePropagation) event.stopImmediatePropagation();
        resetToFullView();
    }

    // Document-level capture survives Dash/Plotly redraws. Attaching only to the
    // original graph div can fail after the figure is rebuilt.
    document.addEventListener("wheel", onWheel, {passive: false, capture: true});
    document.addEventListener("dblclick", onDoubleClick, {passive: false, capture: true});
})();
            </script>
        </footer>
    </body>
</html>
"""

annotation_layout = html.Div(
    style={
        "fontFamily": "Arial, sans-serif",
        "maxWidth": "1280px",
        "margin": "0 auto",
        "padding": "10px",
        "fontSize": "13px",
        "backgroundColor": "#ffffff",
        "color": "#222222",
        "minHeight": "100vh",
    },
    children=[
        html.H2("NMR Evidence Pipeline V1.4", style={"fontSize": "20px", "margin": "4px 0 6px 0"}),
        html.Div(
            "NMR spectrum annotation, quantitative calculation, and evidence classification.",
            style={"marginBottom": "8px", "color": "#444"},
        ),

        html.Details(
            open=True,
            children=[
                html.Summary("Reaction ID / Project Template", style={"fontWeight": "bold", "cursor": "pointer"}),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "0.9fr 1fr 1fr 0.8fr 1.2fr", "gap": "8px", "marginTop": "8px"},
                    children=[
                        input_box("Date YYMMDD", "date-input", today_yyMMdd()),
                        dropdown_box("Project", "project-dropdown", get_project_options(), "test_1"),
                        input_box("New project", "new-project-input", ""),
                        input_box("Series", "series-input", "STD"),
                        input_box("Run", "run-index-input", "R001"),
                    ],
                ),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "1.1fr 2.1fr 1.8fr 2fr", "gap": "8px", "marginTop": "8px", "alignItems": "end"},
                    children=[
                        input_box("Delta suffix", "delta-suffix-input", ""),
                        input_box("Reaction ID", "reaction-id-input", ""),
                        input_box("Sample ID", "sample-id-input", ""),
                        dcc.Checklist(
                            id="set-standard-checklist",
                            options=[{"label": "Save conditions as standard template", "value": "set_standard"}],
                            value=[],
                            style={"paddingTop": "20px"},
                        ),
                    ],
                ),
                html.Div(
                    style={"display": "flex", "gap": "8px", "marginTop": "8px", "flexWrap": "wrap"},
                    children=[
                        html.Button("Generate reaction_id", id="generate-id-btn", n_clicks=0),
                        html.Button("Load standard condition", id="load-standard-btn", n_clicks=0),
                    ],
                ),
            ],
        ),

        html.Details(
            open=True,
            children=[
                html.Summary("Reaction Metadata", style={"fontWeight": "bold", "cursor": "pointer", "marginTop": "10px"}),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "repeat(5, 1fr)", "gap": "8px", "marginTop": "8px"},
                    children=[
                        input_box("Substrate ID", "substrate-id-input"),
                        input_box("Product ID", "product-id-input"),
                        input_box("Radical generator ID", "radical-generator-id-input"),
                        input_box("Mediator ID", "mediator-id-input"),
                        input_box("Catalyst ID", "catalyst-id-input"),
                        input_box("Solvent", "solvent-input"),
                        input_box("Temperature °C", "temperature-input", type_="number"),
                        input_box("Time h", "time-input", type_="number"),
                        input_box("H2 pressure", "h2-pressure-input"),
                        input_box("Limiting reagent mmol", "limiting-reagent-mmol-input", type_="number", step=0.001),
                        input_box("Substrate charged mmol", "substrate-amount-mmol-input", type_="number", step=0.001),
                    ],
                ),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "repeat(5, 1fr)", "gap": "8px", "marginTop": "8px"},
                    children=[
                        dropdown_box("Known substrate", "known-substrate-dropdown", get_compound_options("S_"), None, placeholder="select saved S_...", clearable=True),
                        dropdown_box("Known product", "known-product-dropdown", get_compound_options("P_"), None, placeholder="select saved P_...", clearable=True),
                        dropdown_box("Known radical generator", "known-rg-dropdown", get_compound_options("RG_"), None, placeholder="select saved RG_...", clearable=True),
                        dropdown_box("Known mediator", "known-med-dropdown", get_compound_options("MED_"), None, placeholder="select saved MED_...", clearable=True),
                        dropdown_box("Known catalyst", "known-cat-dropdown", get_compound_options("CAT_"), None, placeholder="select saved CAT_...", clearable=True),
                    ],
                ),
            ],
        ),

        html.Details(
            open=True,
            children=[
                html.Summary("Quantification Inputs / Internal Standard", style={"fontWeight": "bold", "cursor": "pointer", "marginTop": "10px"}),
                html.Div(
                    style={
                        "display": "grid",
                        "gridTemplateColumns": "1.35fr 0.65fr 0.85fr 0.85fr 0.75fr 0.65fr 0.55fr",
                        "gap": "10px",
                        "marginTop": "8px",
                        "alignItems": "end",
                    },
                    children=[
                        input_box("IS name", "is-name-input", DEFAULT_IS_NAME),
                        dcc.RadioItems(
                            id="is-amount-method",
                            options=[{"label": "mmol", "value": "mmol"}, {"label": "mass", "value": "mass"}],
                            value="mmol",
                            inline=True,
                            style={"paddingTop": "18px"},
                        ),
                        input_box("IS mmol", "is-amount-mmol-input", "", type_="number", step=0.001, width="82px"),
                        input_box("IS mass mg", "is-mass-mg-input", "", type_="number", step=0.01, width="82px"),
                        input_box("IS MW", "is-mw-input", DEFAULT_IS_MW, type_="number", step=0.01, width="76px"),
                        input_box("IS purity", "is-purity-input", 1.0, type_="number", step=0.01, width="68px"),
                        input_box("IS H", "is-h-count-input", DEFAULT_IS_H_COUNT, type_="number", step=1, width="60px"),
                    ],
                ),
                html.Details(
                    open=True,
                    style={"marginTop": "8px"},
                    children=[
                        html.Summary("Crude sampling / full-reaction correction", style={"fontWeight": "bold", "cursor": "pointer"}),
                        html.Div(
                            style={"marginTop": "8px"},
                            children=[
                                dcc.RadioItems(
                                    id="sample-basis",
                                    options=[
                                        {"label": "Entire crude / IS added to total crude", "value": "entire_crude"},
                                        {"label": "Weighed crude aliquot / IS added to aliquot", "value": "weighed_aliquot"},
                                    ],
                                    value="entire_crude",
                                    inline=True,
                                ),
                            ],
                        ),
                        html.Div(
                            style={"marginTop": "8px"},
                            children=[
                                html.Label("Crude mass portions to sum (mg)", style={"fontWeight": "bold", "fontSize": "12px"}),
                                html.Div(
                                    style={"display": "flex", "gap": "6px", "alignItems": "end", "flexWrap": "wrap", "marginTop": "4px"},
                                    children=[
                                        html.Div(
                                            style={"display": "flex", "gap": "6px", "alignItems": "center", "flexWrap": "wrap"},
                                            children=[
                                                dcc.Input(id="crude-portion-1-input", type="number", step=0.01, placeholder="portion 1", style={"width": "74px"}),
                                                html.Span("+"),
                                                dcc.Input(id="crude-portion-2-input", type="number", step=0.01, placeholder="portion 2", style={"width": "74px"}),
                                                html.Span("+"),
                                                dcc.Input(id="crude-portion-3-input", type="number", step=0.01, placeholder="portion 3", style={"width": "74px"}),
                                                html.Span("+"),
                                                dcc.Input(id="crude-portion-4-input", type="number", step=0.01, placeholder="portion 4", style={"width": "74px"}),
                                                html.Span("+"),
                                                dcc.Input(id="crude-portion-5-input", type="number", step=0.01, placeholder="portion 5", style={"width": "74px"}),
                                                html.Span("="),
                                                dcc.Input(id="crude-total-mass-mg-input", type="number", step=0.01, disabled=True, placeholder="auto sum", style={"width": "86px"}),
                                            ],
                                        ),
                                        html.Div(
                                            style={
                                                "display": "flex",
                                                "gap": "6px",
                                                "alignItems": "center",
                                                "marginLeft": "18px",
                                                "paddingLeft": "12px",
                                                "borderLeft": "1px solid #d9d9d9",
                                            },
                                            children=[
                                                html.Span("Crude taken for NMR"),
                                                dcc.Input(id="crude-nmr-aliquot-mass-mg-input", type="number", step=0.01, style={"width": "74px"}),
                                                html.Span("mg"),
                                            ],
                                        ),
                                    ],
                                ),
                            ],
                        ),
                        html.Div(
                            "Use weighed aliquot only when the entered IS amount was added to the NMR aliquot. "
                            "Enter each crude portion's net mass above; the app sums them and scales quantified product back to the entire crude mixture.",
                            style={"marginTop": "6px", "fontSize": "12px", "color": "#555"},
                        ),
                    ],
                ),
            ],
        ),

        html.Hr(),

        html.H3("Spectrum Annotation", style={"fontSize": "16px", "margin": "10px 0 6px 0"}),

        html.Div(
            style={"display": "grid", "gridTemplateColumns": "2fr 1fr 1fr", "gap": "10px", "alignItems": "end"},
            children=[
                dcc.Upload(
                    id="upload-data",
                    children=html.Div(["Drag/drop or click to upload txt file"]),
                    style={
                        "width": "100%",
                        "height": "34px",
                        "lineHeight": "34px",
                        "borderWidth": "1px",
                        "borderStyle": "dashed",
                        "borderRadius": "8px",
                        "textAlign": "center",
                        "cursor": "pointer",
                    },
                    multiple=False,
                ),
                input_box("ppm offset: x = x - offset", "ppm-offset", DEFAULT_PPM_OFFSET, type_="number", step=0.001),
                html.Button("Load default file", id="load-default", n_clicks=0, style={"height": "34px"}),
            ],
        ),

        html.Div(
            style={"display": "flex", "gap": "6px", "marginTop": "8px", "flexWrap": "wrap", "alignItems": "center"},
            children=[
                dcc.Checklist(
                    id="display-options",
                    options=[
                        {"label": "Show peak labels", "value": "peak_labels"},
                        {"label": "Show integral ratios", "value": "integral_labels"},
                    ],
                    value=["peak_labels", "integral_labels"],
                    inline=True,
                    style={"paddingTop": "3px"},
                ),
            ],
        ),

        html.Div(
            style={
                "display": "flex",
                "gap": "10px",
                "marginTop": "6px",
                "alignItems": "center",
                "flexWrap": "wrap",
                "padding": "6px 0",
            },
            children=[
                html.Label("Mode", style={"fontWeight": "bold", "fontSize": "12px"}),
                dcc.RadioItems(
                    id="mode",
                    options=[
                        {"label": "View", "value": "view"},
                        {"label": "Pick peak", "value": "peak"},
                        {"label": "Integrate", "value": "integrate"},
                    ],
                    value="view",
                    inline=True,
                ),
                html.Span("Vertical height", style={"fontWeight": "bold", "fontSize": "12px"}),
                dcc.Input(id="y-zoom-percent", type="number", value=100, min=1, max=100, step=1, style={"width": "72px"}),
                html.Span("%"),
                html.Button("Reset", id="reset-view", n_clicks=0, title="Reset spectrum view"),
            ],
        ),

        html.Div(
            style={"position": "relative"},
            children=[
                html.Div(
                    id="integral-tools-bar",
                    style={
                        "display": "flex",
                        "gap": "6px",
                        "padding": "7px",
                        "alignItems": "center",
                        "flexWrap": "wrap",
                        "backgroundColor": "rgba(244, 248, 255, 0.94)",
                        "border": "1px solid #d8e4f5",
                        "borderRadius": "6px",
                        "boxShadow": "0 2px 8px rgba(0,0,0,0.08)",
                        "position": "absolute",
                        "top": "8px",
                        "left": "8px",
                        "zIndex": 5,
                    },
                    children=[
                        html.Strong("Integrate", style={"marginRight": "2px"}),
                        html.Button("↶", id="undo-integral", n_clicks=0, title="Undo last integral"),
                        html.Button("−", id="remove-selected-integral", n_clicks=0, title="Remove selected integral"),
                        html.Button("×", id="clear-integrals", n_clicks=0, title="Clear integrals"),
                        html.Button("Esc", id="cancel-integral", n_clicks=0, title="Cancel pending integral"),
                    ],
                ),
                dcc.Graph(id="spectrum-graph", config={"scrollZoom": False, "displaylogo": False}),
            ],
        ),
        html.Div(id="status", style={"marginTop": "4px", "minHeight": "18px", "color": "#555"}),

        html.Details(
            open=False,
            style={"marginTop": "8px"},
            children=[
                html.Summary("Spectrum tools / peak library", style={"fontWeight": "bold", "cursor": "pointer"}),
                html.Div(
                    style={"display": "flex", "gap": "6px", "marginTop": "8px", "alignItems": "center", "flexWrap": "wrap"},
                    children=[
                        html.Span("Auto reference expected ppm"),
                        dcc.Input(id="auto-reference-ppm", type="number", value=0.0, step=0.001, style={"width": "90px"}),
                        html.Span("search ±"),
                        dcc.Input(id="auto-reference-window", type="number", value=0.25, step=0.01, style={"width": "75px"}),
                        html.Span("ppm"),
                        html.Button("Auto align reference", id="auto-align-reference-btn", n_clicks=0),
                    ],
                ),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "repeat(4, minmax(160px, 1fr))", "gap": "8px", "marginTop": "8px"},
                    children=[
                        dropdown_box("Product peak set", "library-product-dropdown", get_peak_library_options("product"), None, placeholder="search saved product...", clearable=True),
                        dropdown_box("Starting peak set", "library-starting-dropdown", get_peak_library_options("starting"), None, placeholder="search saved starting...", clearable=True),
                        dropdown_box("IS peak set", "library-is-dropdown", get_peak_library_options("internal_standard"), DEFAULT_IS_ID, placeholder="select IS...", clearable=True),
                        dropdown_box("NMR solvent residual peak", "nmr-solvent-reference-dropdown", get_nmr_solvent_reference_options(), None, placeholder="choose manually...", clearable=True),
                    ],
                ),
                html.Div(
                    style={"display": "flex", "gap": "8px", "marginTop": "8px", "alignItems": "center", "flexWrap": "wrap"},
                    children=[
                        html.Button("Recommend from current IDs", id="recommend-library-peaks-btn", n_clicks=0),
                        html.Button("Add selected product / starting / IS peaks", id="add-selected-library-peaks-btn", n_clicks=0),
                        html.Button("Add selected solvent reference", id="add-solvent-reference-btn", n_clicks=0),
                        html.Span("Reaction solvent and NMR solvent are separate; solvent reference peaks are annotation only.", style={"color": "#666"}),
                    ],
                ),
                html.Div(
                    style={"display": "flex", "gap": "6px", "marginTop": "8px", "alignItems": "center", "flexWrap": "wrap"},
                    children=[
                        html.Span("View width"),
                        dcc.Input(id="zoom-percent", type="number", value=100, min=1, max=100, step=1, style={"width": "75px"}),
                        html.Span("%"),
                        html.Button("Apply zoom", id="apply-zoom", n_clicks=0),
                        html.Span("Integral label offset"),
                        dcc.Input(id="integration-label-offset-percent", type="number", value=4.5, min=0, max=30, step=0.5, style={"width": "75px"}),
                        html.Span("% below baseline"),
                        html.Span("Integration baseline y"),
                        dcc.Input(id="integration-baseline-value", type="number", value=None, step=1e6, placeholder="auto median", style={"width": "115px"}),
                        html.Button("Use auto baseline", id="use-auto-baseline", n_clicks=0),
                    ],
                ),
            ],
        ),

        html.Div(
            style={"display": "grid", "gridTemplateColumns": "0.8fr 1.8fr", "gap": "18px"},
            children=[
                html.Div(
                    children=[
                        html.H4("Picked peaks"),
                        dash_table.DataTable(
                            id="peaks-table",
                            columns=[
                                {"name": "#", "id": "id"},
                                {"name": "ppm", "id": "ppm"},
                                {"name": "height", "id": "height", "type": "numeric", "format": {"specifier": ".3e"}},
                            ],
                            data=[],
                            page_size=8,
                            row_selectable="single",
                            selected_rows=[],
                            style_table={"overflowX": "auto"},
                            style_cell={"fontFamily": "monospace", "fontSize": "11px", "padding": "3px"},
                            style_data_conditional=[
                                {"if": {"state": "selected"}, "backgroundColor": "rgba(139,0,0,0.12)", "border": "1px solid #8B0000"}
                            ],
                        ),
                        html.Div(
                            style={"display": "flex", "gap": "6px", "marginTop": "8px", "alignItems": "center", "flexWrap": "wrap"},
                            children=[
                                html.Button("Undo last peak", id="undo-peak", n_clicks=0),
                                html.Button("Clear peaks", id="clear-peaks", n_clicks=0),
                                html.Span("Calibrate selected to"),
                                dcc.Input(id="calibrate-target", type="number", value=0.0, step=0.001, style={"width": "82px"}),
                                html.Span("ppm"),
                                html.Button("Calibrate selected peak", id="calibrate-peak", n_clicks=0),
                            ],
                        ),
                    ]
                ),
                html.Div(
                    children=[
                        html.H4("Integrals / Peak roles"),
                        dash_table.DataTable(
                            id="integrals-table",
                            columns=[
                                {"name": "#", "id": "id"},
                                {"name": "role", "id": "role", "presentation": "dropdown"},
                                {"name": "compound_id", "id": "compound_id"},
                                {"name": "H", "id": "h_count", "type": "numeric"},
                                {"name": "from ppm", "id": "from_ppm", "type": "numeric"},
                                {"name": "to ppm", "id": "to_ppm", "type": "numeric"},
                                {"name": "area", "id": "area", "type": "numeric", "format": {"specifier": ".3e"}},
                                {"name": "ratio to first", "id": "ratio_to_first"},
                                {"name": "qc_flag", "id": "qc_flag"},
                                {"name": "notes", "id": "notes"},
                            ],
                            data=[],
                            page_size=10,
                            editable=True,
                            row_selectable="single",
                            selected_rows=[],
                            dropdown={
                                "role": {"options": [{"label": role, "value": role} for role in INTEGRAL_ROLES]},
                            },
                            # Keep horizontal scrolling, but allow Dash DataTable dropdown menus to render above the grid.
                            # Without these CSS rules, the React-Select menu can be clipped/hidden inside the table viewport.
                            style_table={
                                "overflowX": "auto",
                                "overflowY": "visible",
                                "position": "relative",
                                "zIndex": 20,
                            },
                            style_cell={
                                "fontFamily": "monospace",
                                "fontSize": "11px",
                                "padding": "3px",
                                "minWidth": "75px",
                                "overflow": "visible",
                            },
                            style_cell_conditional=[
                                {"if": {"column_id": "role"}, "minWidth": "120px", "width": "120px", "maxWidth": "120px"},
                                {"if": {"column_id": "compound_id"}, "minWidth": "150px", "width": "150px"},
                                {"if": {"column_id": "notes"}, "minWidth": "180px", "width": "180px"},
                            ],
                            style_data_conditional=[
                                {"if": {"state": "selected"}, "backgroundColor": "rgba(65,105,225,0.14)", "border": "1px solid #4169E1"}
                            ],
                            css=[
                                {
                                    "selector": ".Select-menu-outer",
                                    "rule": "display: block !important; visibility: visible !important; z-index: 99999 !important; background: white !important; border: 1px solid #ccc !important; box-shadow: 0 4px 12px rgba(0,0,0,0.18) !important;",
                                },
                                {
                                    "selector": ".Select-menu",
                                    "rule": "max-height: 260px !important; overflow-y: auto !important; background: white !important;",
                                },
                                {
                                    "selector": ".Select-option",
                                    "rule": "background: white !important; color: #111 !important; padding: 7px 10px !important; font-family: monospace !important; font-size: 12px !important;",
                                },
                                {
                                    "selector": ".Select-option.is-focused",
                                    "rule": "background: #e8f1ff !important; color: #111 !important;",
                                },
                                {
                                    "selector": ".Select-option.is-selected",
                                    "rule": "background: #d7e7ff !important; color: #111 !important;",
                                },
                                {
                                    "selector": ".dash-cell div.Select",
                                    "rule": "overflow: visible !important;",
                                },
                                {
                                    "selector": ".dash-table-container .dash-spreadsheet-container",
                                    "rule": "overflow: visible !important;",
                                },
                            ],
                        ),
                    ]
                ),
            ],
        ),

        html.Details(
            open=True,
            style={"marginTop": "12px"},
            children=[
                html.Summary("Results / Review / Save", style={"fontWeight": "bold", "cursor": "pointer"}),
                html.Div(
                    style={"display": "flex", "gap": "8px", "marginTop": "8px", "flexWrap": "wrap"},
                    children=[
                        html.Button("Calculate yield", id="calculate-yield-btn", n_clicks=0),
                        html.Button("Save reaction + peaks to CSV", id="save-reaction-btn", n_clicks=0),
                        html.Button("Load saved peak records", id="load-peak-records-btn", n_clicks=0),
                        html.Button("Export annotated spectrum", id="export-spectrum-btn", n_clicks=0),
                    ],
                ),
                html.Div(
                    id="calculation-output",
                    style={
                        "marginTop": "8px",
                        "padding": "8px 10px",
                        "border": "1px solid #d9e6ef",
                        "borderRadius": "6px",
                        "backgroundColor": "#f5fbff",
                        "color": "#222",
                        "fontWeight": "bold",
                        "minHeight": "18px",
                    },
                ),
                html.Div(
                    "Yield uses the first product row and first internal_standard row as quantitative peaks. Additional product/starting rows are saved as identification evidence and can be recalled from the peak library.",
                    style={"marginTop": "6px", "fontSize": "12px", "color": "#555"},
                ),
                html.P(
                    "These classifications are manual review fields. Peak integration supports the decision, "
                    "but the app does not automatically declare that target product is absent.",
                    style={"margin": "10px 0 6px 0", "color": "#444", "fontSize": "13px"},
                ),
                html.Div(
                    style={"display": "grid", "gridTemplateColumns": "repeat(3, 1fr)", "gap": "8px", "marginTop": "8px"},
                    children=[
                        dropdown_box("Target product assessment", "outcome-label-dropdown", OUTCOME_LABEL_OPTIONS, "ambiguous_needs_review", clearable=False),
                        dropdown_box("Failure type", "failure-type-dropdown", FAILURE_TYPE_OPTIONS, "not_applicable", clearable=False),
                        dropdown_box("Byproduct level", "byproduct-level-dropdown", BYPRODUCT_LEVEL_OPTIONS, "not_assessed", clearable=False),
                        dropdown_box("Failure confidence", "failure-confidence-dropdown", FAILURE_CONFIDENCE_OPTIONS, "not_applicable", clearable=False),
                        dropdown_box("Evidence quality", "evidence-quality-dropdown", EVIDENCE_QUALITY_OPTIONS, "usable", clearable=False),
                        input_box("QC notes", "qc-notes-input", ""),
                    ],
                ),
            ],
        ),

        dcc.Store(id="spectrum-store"),
        dcc.Store(id="current-nmr-file-store", data=""),
        dcc.Store(id="peaks-store", data=[]),
        dcc.Store(id="integrals-store", data=[]),
        dcc.Store(id="pending-integral-store", data=None),
        dcc.Store(id="cursor-x-store", data=None),
        dcc.Store(id="x-axis-range-store", data=None),
        dcc.Store(id="y-axis-range-store", data=None),
        dcc.Store(id="js-pan-active-store", data=False),
    ],
)

visualization_layout = html.Div(
    style={"padding": "10px", "color": "#222222", "backgroundColor": "#ffffff"},
    children=[
        html.H2("Automatic Visualization", style={"fontSize": "20px", "margin": "4px 0 6px 0"}),
        html.Div(
            "Charts are generated from saved reaction records. Save or update a reaction on the annotation tab, then refresh this view.",
            style={"marginBottom": "10px", "color": "#444"},
        ),
        html.Div(
            style={"display": "grid", "gridTemplateColumns": "1.6fr auto", "gap": "10px", "alignItems": "end"},
            children=[
                dropdown_box("Select chart", "viz-chart-type", VISUALIZATION_CHART_OPTIONS, "yield_relationship", clearable=False),
                html.Button("Refresh saved data", id="refresh-visualization-btn", n_clicks=0, style={"height": "34px"}),
            ],
        ),
        html.Div(
            id="viz-yield-controls",
            style={"marginTop": "10px"},
            children=[
                dropdown_box("Yield relationship view", "viz-yield-mode", VISUALIZATION_MODE_OPTIONS, "auto", clearable=False),
            ],
        ),
        html.Div(
            id="viz-heatmap-controls",
            style={"display": "none", "gridTemplateColumns": "1fr 1fr", "gap": "10px", "marginTop": "10px"},
            children=[
                dropdown_box("Heatmap columns", "viz-heatmap-x", CONDITION_FIELD_OPTIONS, "catalyst_id", clearable=False),
                dropdown_box("Heatmap rows", "viz-heatmap-y", CONDITION_FIELD_OPTIONS, "mediator_id", clearable=False),
            ],
        ),
        html.Div(id="visualization-summary", style={"margin": "10px 0", "fontWeight": "bold", "color": "#444"}),
        dcc.Graph(id="visualization-graph", config={"displaylogo": False}),
        html.Div(
            "Random Forest is available as a data-readiness preview now; reaction-space PCA/clustering remains planned for a later phase.",
            style={"fontSize": "12px", "color": "#666", "marginTop": "4px"},
        ),
    ],
)

app.layout = html.Div(
    style={
        "fontFamily": "Arial, sans-serif",
        "maxWidth": "1280px",
        "margin": "0 auto",
        "padding": "10px",
        "fontSize": "13px",
        "backgroundColor": "#ffffff",
        "color": "#222222",
        "minHeight": "100vh",
    },
    children=[
        dcc.Tabs(
            id="main-tabs",
            value="annotation-tab",
            children=[
                dcc.Tab(label="NMR Annotation", value="annotation-tab", children=[annotation_layout]),
                dcc.Tab(label="Visualization", value="visualization-tab", children=[visualization_layout]),
            ],
        ),
    ],
)


# ============================================================
# Callbacks: ID / templates
# ============================================================

@app.callback(
    Output("visualization-graph", "figure"),
    Output("visualization-summary", "children"),
    Input("refresh-visualization-btn", "n_clicks"),
    Input("viz-chart-type", "value"),
    Input("viz-yield-mode", "value"),
    Input("viz-heatmap-x", "value"),
    Input("viz-heatmap-y", "value"),
    Input("save-reaction-btn", "n_clicks"),
)
def refresh_visualization(_refresh_clicks, chart_type, yield_mode, heatmap_x, heatmap_y, _save_clicks):
    rows = visualization_rows()
    relationship_figure, relationship_note = make_yield_relationship_figure(rows, yield_mode or "auto")
    completed_yields = sum(safe_float(row.get("nmr_yield_percent")) is not None for row in rows)
    failures = sum(row.get("failure_type") not in ("", "not_applicable") for row in rows)
    summary_prefix = (
        f"Saved reactions: {len(rows)} | Quantified yield records: {completed_yields} | "
        f"Classified failures: {failures}. "
    )
    if chart_type == "condition_heatmap":
        figure = make_condition_heatmap_figure(rows, heatmap_x or "catalyst_id", heatmap_y or "mediator_id")
        note = "Cells show mean NMR yield for the chosen two condition fields."
    elif chart_type == "failure_pareto":
        figure = make_failure_pareto_figure(rows)
        note = "Counts use manually selected failure types."
    elif chart_type == "feature_importance":
        figure, note = make_feature_importance_figure(rows)
    else:
        figure = relationship_figure
        note = relationship_note
    return figure, summary_prefix + note


@app.callback(
    Output("viz-yield-controls", "style"),
    Output("viz-heatmap-controls", "style"),
    Input("viz-chart-type", "value"),
)
def show_visualization_controls(chart_type):
    yield_style = {"marginTop": "10px"} if chart_type == "yield_relationship" else {"display": "none"}
    heatmap_style = (
        {"display": "grid", "gridTemplateColumns": "1fr 1fr", "gap": "10px", "marginTop": "10px"}
        if chart_type == "condition_heatmap"
        else {"display": "none"}
    )
    return yield_style, heatmap_style


@app.callback(
    Output("integral-tools-bar", "style"),
    Input("mode", "value"),
)
def show_integral_tools(mode):
    base_style = {
        "display": "flex",
        "gap": "6px",
        "padding": "7px",
        "alignItems": "center",
        "flexWrap": "wrap",
        "backgroundColor": "rgba(244, 248, 255, 0.94)",
        "border": "1px solid #d8e4f5",
        "borderRadius": "6px",
        "boxShadow": "0 2px 8px rgba(0,0,0,0.08)",
        "position": "absolute",
        "top": "8px",
        "left": "8px",
        "zIndex": 5,
    }
    if mode != "integrate":
        return {**base_style, "display": "none"}
    return base_style

@app.callback(
    Output("reaction-id-input", "value"),
    Input("generate-id-btn", "n_clicks"),
    Input("date-input", "value"),
    Input("project-dropdown", "value"),
    Input("new-project-input", "value"),
    Input("series-input", "value"),
    Input("run-index-input", "value"),
    Input("delta-suffix-input", "value"),
)
def update_reaction_id(_clicks, date_value, project_dropdown, new_project, series, run_index, delta_suffix):
    project = (new_project or "").strip() or project_dropdown or "test_1"
    return generate_reaction_id(date_value or today_yyMMdd(), project, series or "STD", run_index or "R001", delta_suffix or "")


@app.callback(
    Output("substrate-id-input", "value"),
    Output("product-id-input", "value"),
    Output("radical-generator-id-input", "value"),
    Output("mediator-id-input", "value"),
    Output("catalyst-id-input", "value"),
    Output("solvent-input", "value"),
    Output("temperature-input", "value"),
    Output("time-input", "value"),
    Output("h2-pressure-input", "value"),
    Output("limiting-reagent-mmol-input", "value"),
    Output("substrate-amount-mmol-input", "value"),
    Output("is-name-input", "value"),
    Output("is-amount-mmol-input", "value"),
    Output("is-mass-mg-input", "value"),
    Output("is-mw-input", "value"),
    Output("is-purity-input", "value"),
    Output("is-h-count-input", "value"),
    Output("sample-basis", "value"),
    Output("crude-nmr-aliquot-mass-mg-input", "value"),
    Output("crude-portion-1-input", "value"),
    Output("crude-portion-2-input", "value"),
    Output("crude-portion-3-input", "value"),
    Output("crude-portion-4-input", "value"),
    Output("crude-portion-5-input", "value"),
    Output("status", "children", allow_duplicate=True),
    Input("load-standard-btn", "n_clicks"),
    State("project-dropdown", "value"),
    State("new-project-input", "value"),
    State("series-input", "value"),
    prevent_initial_call=True,
)
def load_standard_condition(_clicks, project_dropdown, new_project, series):
    project = (new_project or "").strip() or project_dropdown or "test_1"
    series = series or "STD"
    template = get_template(project, series)
    if not template:
        return [no_update] * 24 + [f"No standard template found for {project}/{series}."]
    crude_components = crude_mass_components_from_json(
        template.get("crude_mass_components_json", ""),
        template.get("crude_total_mass_mg", ""),
    )
    crude_values = [row.get("net_mass_mg", "") for row in normalize_crude_mass_components(crude_components)]
    return (
        template.get("substrate_id", ""),
        template.get("product_id", ""),
        template.get("radical_generator_id", ""),
        template.get("mediator_id", ""),
        template.get("catalyst_id", ""),
        template.get("solvent", ""),
        template.get("temperature_C", ""),
        template.get("time_h", ""),
        template.get("h2_pressure", ""),
        template.get("limiting_reagent_mmol", ""),
        template.get("substrate_amount_mmol", ""),
        template.get("is_name", DEFAULT_IS_NAME) or DEFAULT_IS_NAME,
        template.get("is_amount_mmol", ""),
        template.get("is_mass_mg", ""),
        template.get("is_mw", DEFAULT_IS_MW) or DEFAULT_IS_MW,
        template.get("is_purity", 1.0) or 1.0,
        template.get("is_h_count", DEFAULT_IS_H_COUNT) or DEFAULT_IS_H_COUNT,
        template.get("sample_basis", "entire_crude") or "entire_crude",
        template.get("crude_nmr_aliquot_mass_mg", ""),
        *crude_values,
        f"Loaded standard condition for {project}/{series}: {template.get('standard_reaction_id', '')}",
    )


@app.callback(
    Output("crude-total-mass-mg-input", "value"),
    Input("crude-portion-1-input", "value"),
    Input("crude-portion-2-input", "value"),
    Input("crude-portion-3-input", "value"),
    Input("crude-portion-4-input", "value"),
    Input("crude-portion-5-input", "value"),
)
def update_total_crude_mass_from_components(portion_1, portion_2, portion_3, portion_4, portion_5):
    rows = crude_mass_components_from_values(portion_1, portion_2, portion_3, portion_4, portion_5)
    return fmt_number(sum_crude_mass_components(rows), 8)




@app.callback(
    Output("substrate-id-input", "value", allow_duplicate=True),
    Output("product-id-input", "value", allow_duplicate=True),
    Output("radical-generator-id-input", "value", allow_duplicate=True),
    Output("mediator-id-input", "value", allow_duplicate=True),
    Output("catalyst-id-input", "value", allow_duplicate=True),
    Input("known-substrate-dropdown", "value"),
    Input("known-product-dropdown", "value"),
    Input("known-rg-dropdown", "value"),
    Input("known-med-dropdown", "value"),
    Input("known-cat-dropdown", "value"),
    State("substrate-id-input", "value"),
    State("product-id-input", "value"),
    State("radical-generator-id-input", "value"),
    State("mediator-id-input", "value"),
    State("catalyst-id-input", "value"),
    prevent_initial_call=True,
)
def fill_compound_id_from_dropdown(s_val, p_val, rg_val, med_val, cat_val, s_old, p_old, rg_old, med_old, cat_old):
    trig = ctx.triggered_id
    if trig == "known-substrate-dropdown" and s_val:
        return s_val, p_old, rg_old, med_old, cat_old
    if trig == "known-product-dropdown" and p_val:
        return s_old, p_val, rg_old, med_old, cat_old
    if trig == "known-rg-dropdown" and rg_val:
        return s_old, p_old, rg_val, med_old, cat_old
    if trig == "known-med-dropdown" and med_val:
        return s_old, p_old, rg_old, med_val, cat_old
    if trig == "known-cat-dropdown" and cat_val:
        return s_old, p_old, rg_old, med_old, cat_val
    return no_update, no_update, no_update, no_update, no_update


# ============================================================
# Callbacks: spectrum load / annotations
# ============================================================

@app.callback(
    Output("spectrum-store", "data", allow_duplicate=True),
    Output("current-nmr-file-store", "data", allow_duplicate=True),
    Output("status", "children", allow_duplicate=True),
    Output("x-axis-range-store", "data", allow_duplicate=True),
    Output("y-axis-range-store", "data", allow_duplicate=True),
    Output("zoom-percent", "value", allow_duplicate=True),
    Output("y-zoom-percent", "value", allow_duplicate=True),
    Input("upload-data", "contents"),
    Input("load-default", "n_clicks"),
    Input("ppm-offset", "value"),
    State("upload-data", "filename"),
    prevent_initial_call=True,
)
def load_spectrum(upload_contents, load_clicks, ppm_offset, uploaded_filename):
    triggered = ctx.triggered_id
    ppm_offset = float(ppm_offset or 0.0)

    try:
        if triggered == "upload-data" and upload_contents:
            data = parse_uploaded_file(upload_contents, ppm_offset=ppm_offset)
            filename = uploaded_filename or "uploaded_nmr.txt"
            note = f" {data.load_note}" if data.load_note else ""
            return data_to_store(data), filename, f"Loaded: {filename}; applied ppm offset x = x - {ppm_offset}.{note}", None, None, 100, 100

        if triggered == "ppm-offset" and upload_contents:
            data = parse_uploaded_file(upload_contents, ppm_offset=ppm_offset)
            filename = uploaded_filename or "uploaded_nmr.txt"
            note = f" {data.load_note}" if data.load_note else ""
            return data_to_store(data), filename, f"Re-applied ppm offset x = x - {ppm_offset}.{note}", None, None, 100, 100

        data = load_default_file(ppm_offset=ppm_offset)
        if data is None:
            return None, "", f"Default file not found: {DEFAULT_FILENAME}. Put it in data/nmr_txt/ or upload a txt file.", None, None, 100, 100
        note = f" {data.load_note}" if data.load_note else ""
        return data_to_store(data), DEFAULT_FILENAME, f"Loaded default file: {DEFAULT_FILENAME}; applied ppm offset x = x - {ppm_offset}.{note}", None, None, 100, 100

    except Exception as exc:
        return None, "", f"Load error: {exc}", None, None, 100, 100


@app.callback(
    Output("spectrum-store", "data", allow_duplicate=True),
    Output("peaks-store", "data"),
    Output("integrals-store", "data"),
    Output("pending-integral-store", "data"),
    Output("status", "children", allow_duplicate=True),
    Input("spectrum-graph", "clickData"),
    Input("spectrum-graph", "selectedData"),
    Input("undo-peak", "n_clicks"),
    Input("clear-peaks", "n_clicks"),
    Input("undo-integral", "n_clicks"),
    Input("clear-integrals", "n_clicks"),
    Input("cancel-integral", "n_clicks"),
    Input("remove-selected-integral", "n_clicks"),
    Input("calibrate-peak", "n_clicks"),
    Input("auto-align-reference-btn", "n_clicks"),
    State("mode", "value"),
    State("spectrum-store", "data"),
    State("peaks-store", "data"),
    State("integrals-store", "data"),
    State("pending-integral-store", "data"),
    State("peaks-table", "selected_rows"),
    State("calibrate-target", "value"),
    State("integrals-table", "selected_rows"),
    State("auto-reference-ppm", "value"),
    State("auto-reference-window", "value"),
    State("integrals-table", "data"),
    State("integration-baseline-value", "value"),
    prevent_initial_call=True,
)
def update_annotations(
    click_data,
    selected_data,
    undo_peak_clicks,
    clear_peak_clicks,
    undo_integral_clicks,
    clear_integral_clicks,
    cancel_integral_clicks,
    remove_selected_integral_clicks,
    calibrate_peak_clicks,
    auto_align_reference_clicks,
    mode,
    spectrum_store,
    peaks,
    integrals,
    pending_integral_start,
    selected_peak_rows,
    calibrate_target,
    selected_integral_rows,
    auto_reference_ppm,
    auto_reference_window,
    integral_table_rows,
    integration_baseline_value,
):
    triggered = ctx.triggered_id
    peaks = list(peaks or [])
    integrals = list(integrals or [])
    data = store_to_data(spectrum_store)

    if triggered == "clear-peaks":
        return spectrum_store, [], integrals, pending_integral_start, "Cleared all peaks."

    if triggered == "undo-peak":
        if peaks:
            peaks.pop()
        return spectrum_store, peaks, integrals, pending_integral_start, "Removed last peak."

    if triggered == "clear-integrals":
        return spectrum_store, peaks, [], None, "Cleared all integrals."

    if triggered == "undo-integral":
        integrals = merge_integral_table_edits(integrals, integral_table_rows or [])
        if integrals:
            integrals.pop()
        return spectrum_store, peaks, integrals, pending_integral_start, "Removed last integral."

    if triggered == "remove-selected-integral":
        integrals = merge_integral_table_edits(integrals, integral_table_rows or [])
        if not selected_integral_rows:
            return spectrum_store, peaks, integrals, pending_integral_start, "Select one row in the integrals table first."
        try:
            row_idx = int(selected_integral_rows[0])
        except (TypeError, ValueError, IndexError):
            return spectrum_store, peaks, integrals, pending_integral_start, "Invalid selected integral."
        if row_idx < 0 or row_idx >= len(integrals):
            return spectrum_store, peaks, integrals, pending_integral_start, "Selected integral index is out of range."
        integrals.pop(row_idx)
        return spectrum_store, peaks, integrals, pending_integral_start, f"Removed selected integral #{row_idx + 1}."

    if triggered == "cancel-integral":
        return spectrum_store, peaks, integrals, None, "Cancelled pending integration start."

    if triggered == "auto-align-reference-btn":
        integrals = merge_integral_table_edits(integrals, integral_table_rows or [])
        return auto_align_to_reference(
            spectrum_store=spectrum_store,
            peaks=peaks,
            integrals=integrals,
            pending_integral_start=pending_integral_start,
            expected_ppm=auto_reference_ppm,
            search_window_ppm=auto_reference_window,
        )

    if triggered == "calibrate-peak":
        integrals = merge_integral_table_edits(integrals, integral_table_rows or [])
        if data is None or not spectrum_store:
            return spectrum_store, peaks, integrals, pending_integral_start, "No spectrum loaded."
        if not peaks:
            return spectrum_store, peaks, integrals, pending_integral_start, "No picked peaks to calibrate."
        if not selected_peak_rows:
            return spectrum_store, peaks, integrals, pending_integral_start, "Select one row in the peaks table first."
        try:
            row_idx = int(selected_peak_rows[0])
            target_ppm = float(calibrate_target)
        except (TypeError, ValueError, IndexError):
            return spectrum_store, peaks, integrals, pending_integral_start, "Invalid selected peak or target ppm."
        if row_idx < 0 or row_idx >= len(peaks):
            return spectrum_store, peaks, integrals, pending_integral_start, "Selected peak index is out of range."

        current_ppm = float(peaks[row_idx]["x"])
        delta = target_ppm - current_ppm
        new_spectrum_store, new_peaks, new_integrals, new_pending = shift_all_x(
            spectrum_store=spectrum_store,
            peaks=peaks,
            integrals=integrals,
            pending_integral_start=pending_integral_start,
            delta=delta,
        )
        return (
            new_spectrum_store,
            new_peaks,
            new_integrals,
            new_pending,
            f"Calibrated peak #{row_idx + 1}: {current_ppm:.5f} ppm → {target_ppm:.5f} ppm. Shifted all x values by {delta:+.5f} ppm.",
        )

    if triggered == "spectrum-graph":
        if data is None:
            return spectrum_store, peaks, integrals, pending_integral_start, "No spectrum loaded."

        if mode == "view":
            return spectrum_store, peaks, integrals, pending_integral_start, "View mode: drag a box to zoom into that region. Double-click the plot to reset."

        if mode == "peak":
            x_range, y_range = selected_ranges_from_plotly(selected_data)
            if not x_range:
                return spectrum_store, peaks, integrals, pending_integral_start, "Drag a box around a peak region to pick the highest local maximum inside it."
            result = local_maximum_in_region(data, x_range=x_range, y_range=y_range)
            if result is None:
                return spectrum_store, peaks, integrals, pending_integral_start, "No data point found inside the selected peak region."
            x_peak, y_peak, idx = result
            peaks.append({"x": x_peak, "y": y_peak, "index": idx})
            return spectrum_store, peaks, integrals, pending_integral_start, f"Added peak #{len(peaks)} at local maximum {x_peak:.5f} ppm."

        if mode == "integrate":
            if not selected_data:
                return spectrum_store, peaks, integrals, pending_integral_start, "Drag-select a ppm range to integrate. Use the lower axis range slider to move/zoom."

            x_range, _ = selected_ranges_from_plotly(selected_data)
            if not x_range or len(x_range) < 2:
                return spectrum_store, peaks, integrals, pending_integral_start, "No valid x-range selected. Drag a box across the target ppm region."

            baseline = float(integration_baseline_value) if integration_baseline_value is not None else estimate_baseline(data)
            x1, x2 = float(x_range[0]), float(x_range[1])
            area = integrate_abs_area(data, x1, x2, baseline_value=baseline)
            integrals = merge_integral_table_edits(integrals, integral_table_rows or [])
            role = default_role_for_integral(len(integrals))
            integrals.append({"x1": x1, "x2": x2, "area": area, "role": role, "compound_id": "", "h_count": "", "region_source": "manual"})
            return spectrum_store, peaks, integrals, None, f"Added integral #{len(integrals)} ({role}): {x1:.5f} to {x2:.5f} ppm."

    return no_update, no_update, no_update, no_update, no_update


@app.callback(
    Output("integration-baseline-value", "value"),
    Input("use-auto-baseline", "n_clicks"),
    State("spectrum-store", "data"),
    prevent_initial_call=True,
)
def set_auto_integration_baseline(_n_clicks, spectrum_store):
    data = store_to_data(spectrum_store)
    if data is None:
        return no_update
    return estimate_baseline(data, method="median")




@app.callback(
    Output("library-product-dropdown", "value"),
    Output("library-starting-dropdown", "value"),
    Output("library-is-dropdown", "value"),
    Output("status", "children", allow_duplicate=True),
    Input("recommend-library-peaks-btn", "n_clicks"),
    State("product-id-input", "value"),
    State("substrate-id-input", "value"),
    State("is-name-input", "value"),
    prevent_initial_call=True,
)
def recommend_library_peaks(_clicks, product_id, substrate_id, is_name):
    is_id = DEFAULT_IS_ID if (is_name or DEFAULT_IS_NAME) == DEFAULT_IS_NAME else clean_id_component(is_name, "IS")
    available = read_csv_rows(PEAK_REGION_LIBRARY_CSV)

    def recommend(compound_id: str, role: str) -> Any:
        if any(
            row.get("compound_id") == compound_id
            and row.get("peak_role") == role
            and str(row.get("preferred", "")).upper() == "TRUE"
            for row in available
        ):
            return compound_id
        return None

    product_choice = recommend(product_id or "", "product")
    starting_choice = recommend(substrate_id or "", "starting")
    is_choice = recommend(is_id or "", "internal_standard")
    labels = [item for item in [product_choice, starting_choice, is_choice] if item]
    if not labels:
        return None, None, None, "No recommended peak sets found for current product/substrate/IS IDs."
    return product_choice, starting_choice, is_choice, f"Recommended saved peak sets: {', '.join(labels)}. Click Add selected peaks to annotate the spectrum."


@app.callback(
    Output("integrals-store", "data", allow_duplicate=True),
    Output("status", "children", allow_duplicate=True),
    Input("add-selected-library-peaks-btn", "n_clicks"),
    Input("add-solvent-reference-btn", "n_clicks"),
    State("integrals-store", "data"),
    State("library-product-dropdown", "value"),
    State("library-starting-dropdown", "value"),
    State("library-is-dropdown", "value"),
    State("nmr-solvent-reference-dropdown", "value"),
    prevent_initial_call=True,
)
def add_library_peaks(_add_peaks_clicks, _add_solvent_clicks, integrals, product_id, starting_id, is_id, solvent_reference_id):
    integrals = list(integrals or [])
    if ctx.triggered_id == "add-solvent-reference-btn":
        added = build_nmr_solvent_reference_integral(solvent_reference_id or "")
        if not added:
            return no_update, "Select an NMR solvent residual peak first."
        merged = append_unique_integrals(integrals, added)
        return merged, f"Added NMR solvent reference: {COMMON_NMR_SOLVENT_REGIONS[solvent_reference_id]['label']}."

    added = load_integrals_from_peak_library(product_id or "", starting_id or "", is_id or "")
    if not added:
        return no_update, "Select at least one saved product, starting, or IS peak set first."
    merged = append_unique_integrals(integrals, added)
    new_count = len(merged) - len(integrals)
    return merged, f"Added {new_count} new peak region(s) from peak library; {len(merged)} total annotated regions."


# ============================================================
# Callbacks: zoom / cursor / redraw
# ============================================================

@app.callback(
    Output("x-axis-range-store", "data", allow_duplicate=True),
    Input("apply-zoom", "n_clicks"),
    Input("reset-view", "n_clicks"),
    State("zoom-percent", "value"),
    State("spectrum-store", "data"),
    State("spectrum-graph", "relayoutData"),
    State("x-axis-range-store", "data"),
    prevent_initial_call=True,
)
def update_x_axis_range(_apply_clicks, _reset_clicks, zoom_percent, spectrum_store, relayout_data, current_axis_range):
    data = store_to_data(spectrum_store)
    if data is None:
        return None

    full_min = float(np.min(data.x))
    full_max = float(np.max(data.x))
    full_width = full_max - full_min if full_max > full_min else 1.0

    if ctx.triggered_id == "reset-view":
        return [full_max, full_min]

    try:
        zoom_pct = float(zoom_percent or 100)
    except (TypeError, ValueError):
        zoom_pct = 100.0
    zoom_pct = max(1.0, min(100.0, zoom_pct))

    current_range = None
    if relayout_data:
        if "xaxis.range[0]" in relayout_data and "xaxis.range[1]" in relayout_data:
            current_range = [float(relayout_data["xaxis.range[0]"]), float(relayout_data["xaxis.range[1]"])]
        elif "xaxis.range" in relayout_data and len(relayout_data["xaxis.range"]) >= 2:
            current_range = [float(relayout_data["xaxis.range"][0]), float(relayout_data["xaxis.range"][1])]
        elif relayout_data.get("xaxis.autorange"):
            current_range = [full_max, full_min]

    if current_range is None and current_axis_range and len(current_axis_range) >= 2:
        current_range = [float(current_axis_range[0]), float(current_axis_range[1])]
    if current_range is None:
        current_range = [full_max, full_min]

    center = (float(current_range[0]) + float(current_range[1])) / 2.0
    width = full_width * zoom_pct / 100.0
    width = max(width, full_width * 0.01)

    center = max(full_min + width / 2.0, min(full_max - width / 2.0, center))
    return [center + width / 2.0, center - width / 2.0]


@app.callback(
    Output("x-axis-range-store", "data", allow_duplicate=True),
    Output("y-axis-range-store", "data", allow_duplicate=True),
    Output("y-zoom-percent", "value", allow_duplicate=True),
    Input("spectrum-graph", "selectedData"),
    State("mode", "value"),
    State("spectrum-store", "data"),
    prevent_initial_call=True,
)
def zoom_to_selected_view_region(selected_data, mode, spectrum_store):
    data = store_to_data(spectrum_store)
    if data is None or mode != "view" or not selected_data:
        return no_update, no_update, no_update
    x_range, y_range = selected_ranges_from_plotly(selected_data)
    if not x_range:
        return no_update, no_update, no_update
    # Keep NMR-style reversed x-axis; y-axis follows exactly the selected visual window if available.
    x_store = [max(x_range), min(x_range)]
    y_store = None
    # Do not write y-zoom-percent here. Updating that Input triggers
    # apply_vertical_height_around_baseline(), which recenters the view around
    # baseline and conflicts with manual y-window selection / trackpad pan.
    y_zoom_value = no_update
    if y_range and len(y_range) >= 2:
        y_store = [min(y_range), max(y_range)]
    return x_store, y_store, y_zoom_value


@app.callback(
    Output("x-axis-range-store", "data", allow_duplicate=True),
    Input("spectrum-graph", "relayoutData"),
    State("spectrum-store", "data"),
    State("js-pan-active-store", "data"),
    prevent_initial_call=True,
)
def remember_current_x_axis_range(relayout_data, spectrum_store, js_pan_active):
    if js_pan_active:
        return no_update
    data = store_to_data(spectrum_store)
    if data is None or not relayout_data:
        return no_update

    full_min = float(np.min(data.x))
    full_max = float(np.max(data.x))

    if "xaxis.range[0]" in relayout_data and "xaxis.range[1]" in relayout_data:
        return [float(relayout_data["xaxis.range[0]"]), float(relayout_data["xaxis.range[1]"])]

    if "xaxis.range" in relayout_data and len(relayout_data["xaxis.range"]) >= 2:
        return [float(relayout_data["xaxis.range"][0]), float(relayout_data["xaxis.range"][1])]

    if relayout_data.get("xaxis.autorange"):
        return [full_max, full_min]

    return no_update


@app.callback(
    Output("y-axis-range-store", "data", allow_duplicate=True),
    Output("y-zoom-percent", "value", allow_duplicate=True),
    Input("spectrum-graph", "relayoutData"),
    State("spectrum-store", "data"),
    State("js-pan-active-store", "data"),
    prevent_initial_call=True,
)
def remember_current_y_axis_range(relayout_data, spectrum_store, js_pan_active):
    if js_pan_active:
        return no_update, no_update
    data = store_to_data(spectrum_store)
    if data is None or not relayout_data:
        return no_update, no_update

    if "yaxis.range[0]" in relayout_data and "yaxis.range[1]" in relayout_data:
        y_store = [float(relayout_data["yaxis.range[0]"]), float(relayout_data["yaxis.range[1]"])]
        # Keep the actual y-window. Do not update y-zoom-percent, because that
        # input is also used as a manual baseline-centered vertical scaling control.
        return y_store, no_update

    if "yaxis.range" in relayout_data and len(relayout_data["yaxis.range"]) >= 2:
        y_store = [float(relayout_data["yaxis.range"][0]), float(relayout_data["yaxis.range"][1])]
        return y_store, no_update

    if relayout_data.get("yaxis.autorange"):
        return None, no_update

    return no_update, no_update


@app.callback(
    Output("y-axis-range-store", "data", allow_duplicate=True),
    Input("y-zoom-percent", "value"),
    State("spectrum-store", "data"),
    State("integration-baseline-value", "value"),
    prevent_initial_call=True,
)
def apply_vertical_height_around_baseline(y_zoom_percent, spectrum_store, integration_baseline_value):
    """Apply vertical scaling around the baseline/reference line.

    The baseline y position is kept fixed; only the visible vertical span changes.
    This overrides any previous manually selected y-window.
    """
    data = store_to_data(spectrum_store)
    if data is None:
        return no_update

    try:
        pct = float(y_zoom_percent or 100.0)
    except (TypeError, ValueError):
        pct = 100.0
    pct = max(0.1, min(1000.0, pct))

    baseline_y = float(integration_baseline_value) if integration_baseline_value is not None else estimate_baseline(data)
    y_min = float(np.min(data.y))
    y_max = float(np.max(data.y))

    above_full = max(y_max - baseline_y, 1e-12)
    below_full = max(baseline_y - y_min, 0.0)
    visible_above = max(above_full * (pct / 100.0), (y_max - y_min or 1.0) * 0.002)
    # Keep the old TopSpin-like lower margin ratio, centered on the baseline logic rather than median/autorange.
    visible_below = max(0.22 * visible_above, min(below_full, 0.08 * (y_max - y_min or 1.0)))

    return [baseline_y - visible_below, baseline_y + visible_above]


@app.callback(
    Output("y-zoom-percent", "value", allow_duplicate=True),
    Output("y-axis-range-store", "data", allow_duplicate=True),
    Input("reset-view", "n_clicks"),
    prevent_initial_call=True,
)
def reset_vertical_height(_n_clicks):
    return 100, None


@app.callback(
    Output("cursor-x-store", "data"),
    Input("spectrum-graph", "hoverData"),
    State("spectrum-store", "data"),
    prevent_initial_call=True,
)
def update_cursor_preview(hover_data, spectrum_store):
    if not spectrum_store or not hover_data or "points" not in hover_data or not hover_data["points"]:
        return None
    try:
        return float(hover_data["points"][0]["x"])
    except (TypeError, ValueError, KeyError, IndexError):
        return None


@app.callback(
    Output("spectrum-graph", "figure"),
    Output("peaks-table", "data"),
    Output("integrals-table", "data"),
    Input("spectrum-store", "data"),
    Input("peaks-store", "data"),
    Input("integrals-store", "data"),
    Input("pending-integral-store", "data"),
    Input("display-options", "value"),
    Input("mode", "value"),
    Input("cursor-x-store", "data"),
    Input("x-axis-range-store", "data"),
    Input("y-axis-range-store", "data"),
    Input("y-zoom-percent", "value"),
    Input("integration-label-offset-percent", "value"),
    Input("integration-baseline-value", "value"),
)
def redraw(
    spectrum_store,
    peaks,
    integrals,
    pending_integral_start,
    display_options,
    mode,
    cursor_x,
    x_axis_range,
    y_axis_range,
    y_zoom_percent,
    integration_label_offset_percent,
    integration_baseline_value,
):
    data = store_to_data(spectrum_store)
    display_options = display_options or []
    fig = make_figure(
        data,
        peaks=peaks or [],
        integrals=integrals or [],
        pending_integral_start=pending_integral_start,
        show_peak_labels="peak_labels" in display_options,
        show_integral_labels="integral_labels" in display_options,
        mode=mode or "peak",
        cursor_x=cursor_x,
        x_axis_range_override=x_axis_range,
        y_axis_range_override=y_axis_range,
        y_zoom_percent=y_zoom_percent or 100,
        integration_label_offset_percent=integration_label_offset_percent or 4.5,
        integration_baseline_value=integration_baseline_value,
    )
    baseline_for_rows = float(integration_baseline_value) if integration_baseline_value is not None else (estimate_baseline(data) if data is not None else 0.0)
    return fig, make_peak_rows(peaks or []), make_integral_rows(integrals or [], data=data, baseline_value=baseline_for_rows)


# ============================================================
# Callbacks: calculate / save / load records / export
# ============================================================

def build_reaction_row_from_state(
    reaction_id: str,
    sample_id: str,
    nmr_file: str,
    date_value: Any,
    project_dropdown: Any,
    new_project: Any,
    series: Any,
    run_index: Any,
    delta_suffix: Any,
    set_standard_values: list[str],
    metadata: dict[str, Any],
    is_inputs: dict[str, Any],
    integral_rows: list[dict[str, Any]],
    calc: dict[str, Any],
    classification: dict[str, Any] | None = None,
    output_paths: dict[str, Any] | None = None,
) -> dict[str, Any]:
    project = (new_project or "").strip() or project_dropdown or "test_1"
    classification = classification or {}
    output_paths = output_paths or {}
    row = {field: "" for field in REACTION_MASTER_FIELDS}
    row.update(
        {
            "reaction_id": reaction_id,
            "sample_id": sample_id,
            "nmr_file": nmr_file,
            "date": date_value,
            "project": project,
            "series": series,
            "run_index": run_index,
            "delta_suffix": delta_suffix,
            "is_standard": "TRUE" if set_standard_values and "set_standard" in set_standard_values else "FALSE",
            "template_source": "project_standard",
            "data_status": "processed",
            "last_processed_at": now_str(),
            "last_modified_by": "user",
        }
    )
    row.update(metadata)
    row.update(is_inputs)
    row.update({k: v if k == "calculation_status" else fmt_number(v, 6) for k, v in calc.items()})

    product = get_row_by_role(integral_rows, "product")
    starting = get_row_by_role(integral_rows, "starting")
    internal_standard = get_row_by_role(integral_rows, "internal_standard")
    byproduct = get_row_by_role(integral_rows, "byproduct")

    def put_peak(prefix: str, peak_row: Optional[dict[str, Any]]):
        if not peak_row:
            return
        row[f"{prefix}_peak_from"] = peak_row.get("from_ppm", "")
        row[f"{prefix}_peak_to"] = peak_row.get("to_ppm", "")
        if prefix in ["product", "starting"]:
            row[f"{prefix}_h_count"] = peak_row.get("h_count", "")

    put_peak("product", product)
    put_peak("starting", starting)
    put_peak("is", internal_standard)
    put_peak("byproduct", byproduct)

    row["region_source"] = "manual"
    row["manual_region_override"] = "TRUE"
    row["manual_integral_override"] = "TRUE"
    row["manual_result_override"] = "FALSE"
    integral_qc_flags = [
        f"{peak_row.get('role', 'other')}: {peak_row.get('qc_flag')}"
        for peak_row in integral_rows
        if peak_row.get("qc_flag") not in ("", None, "pass", "ok", "OK")
    ]
    classification_requires_check = classification.get("outcome_label") in ("no_target_product_detected", "ambiguous_needs_review")
    classification_requires_check = classification_requires_check or classification.get("failure_type") not in ("", None, "not_applicable")
    row["qc_flag"] = "manual_check" if calc.get("calculation_status") != "success" or integral_qc_flags or classification_requires_check else "pass"
    manual_qc_notes = str(classification.get("qc_notes", "") or "").strip()
    row["qc_notes"] = "; ".join(note for note in ["; ".join(integral_qc_flags), manual_qc_notes] if note)
    row["outcome_label"] = classification.get("outcome_label", "")
    row["failure_type"] = classification.get("failure_type", "")
    row["failure_confidence"] = classification.get("failure_confidence", "")
    row["byproduct_level"] = classification.get("byproduct_level", "")
    row["evidence_quality"] = classification.get("evidence_quality") or ("usable" if integral_rows else "weak")
    row["annotated_spectrum_path"] = output_paths.get("annotated_spectrum_path", "")
    row["integration_table_path"] = output_paths.get("integration_table_path", "")
    row["report_path"] = output_paths.get("report_path", "")
    return row


def metadata_from_inputs(
    substrate_id,
    product_id,
    radical_generator_id,
    mediator_id,
    catalyst_id,
    solvent,
    temperature_C,
    time_h,
    h2_pressure,
    limiting_reagent_mmol,
    substrate_amount_mmol,
    sample_basis,
    crude_total_mass_mg,
    crude_nmr_aliquot_mass_mg,
    crude_mass_components,
) -> dict[str, Any]:
    sample_scale_factor, sample_fraction, _sampling_status = compute_sample_scale_factor(
        sample_basis,
        crude_total_mass_mg,
        crude_nmr_aliquot_mass_mg,
    )
    return {
        "substrate_id": substrate_id or "",
        "product_id": product_id or "",
        "radical_generator_id": radical_generator_id or "",
        "mediator_id": mediator_id or "",
        "catalyst_id": catalyst_id or "",
        "solvent": solvent or "",
        "temperature_C": temperature_C or "",
        "time_h": time_h or "",
        "h2_pressure": h2_pressure or "",
        "limiting_reagent_id": substrate_id or "",
        "limiting_reagent_mmol": limiting_reagent_mmol or "",
        "substrate_amount_mmol": substrate_amount_mmol or "",
        "sample_basis": sample_basis or "entire_crude",
        "crude_total_mass_mg": crude_total_mass_mg or "",
        "crude_mass_components_json": json.dumps(normalize_crude_mass_components(crude_mass_components), ensure_ascii=True),
        "crude_nmr_aliquot_mass_mg": crude_nmr_aliquot_mass_mg or "",
        "sample_fraction": fmt_number(sample_fraction, 6),
        "sample_scale_factor": fmt_number(sample_scale_factor, 6),
    }


def is_inputs_from_state(is_name, method, is_amount_mmol, is_mass_mg, is_mw, is_purity, is_h_count) -> dict[str, Any]:
    calculated, _ = compute_is_amount_mmol(method, is_amount_mmol, is_mass_mg, is_mw, is_purity)
    return {
        "is_id": DEFAULT_IS_ID if is_name == DEFAULT_IS_NAME else clean_id_component(is_name, "IS"),
        "is_name": is_name or DEFAULT_IS_NAME,
        "is_amount_input_method": method or "mmol",
        "is_amount_mmol": is_amount_mmol or "",
        "is_amount_mmol_calculated": fmt_number(calculated, 6),
        "is_mass_mg": is_mass_mg or "",
        "is_mw": is_mw or "",
        "is_purity": is_purity or "",
        "is_h_count": is_h_count or "",
    }


def peak_records_from_integral_rows(reaction_id: str, nmr_file: str, integral_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    records = []
    for idx, row in enumerate(integral_rows, start=1):
        h = safe_float(row.get("h_count"))
        area = safe_float(row.get("area"))
        integral_norm = area / h if area is not None and h not in (None, 0) else ""
        role = row.get("role") or default_role_for_integral(idx - 1)
        compound_id = row.get("compound_id", "")
        peak_id = f"{compound_id or 'compound'}_{role}_{idx}"
        records.append(
            {
                "reaction_id": reaction_id,
                "nmr_file": nmr_file,
                "peak_id": peak_id,
                "peak_role": role,
                "compound_id": compound_id,
                "region_from": row.get("from_ppm", ""),
                "region_to": row.get("to_ppm", ""),
                "h_count": row.get("h_count", ""),
                "integral_raw": fmt_number(area, 8),
                "integral_norm": fmt_number(integral_norm, 8),
                "ratio_to_first": row.get("ratio_to_first", ""),
                "region_source": "manual",
                "manual_override": "TRUE",
                "qc_flag": row.get("qc_flag", ""),
                "notes": row.get("notes", ""),
                "last_modified_at": now_str(),
            }
        )
    return records


@app.callback(
    Output("calculation-output", "children"),
    Output("status", "children", allow_duplicate=True),
    Input("calculate-yield-btn", "n_clicks"),
    Input("save-reaction-btn", "n_clicks"),
    State("reaction-id-input", "value"),
    State("sample-id-input", "value"),
    State("current-nmr-file-store", "data"),
    State("date-input", "value"),
    State("project-dropdown", "value"),
    State("new-project-input", "value"),
    State("series-input", "value"),
    State("run-index-input", "value"),
    State("delta-suffix-input", "value"),
    State("set-standard-checklist", "value"),
    State("substrate-id-input", "value"),
    State("product-id-input", "value"),
    State("radical-generator-id-input", "value"),
    State("mediator-id-input", "value"),
    State("catalyst-id-input", "value"),
    State("solvent-input", "value"),
    State("temperature-input", "value"),
    State("time-input", "value"),
    State("h2-pressure-input", "value"),
    State("limiting-reagent-mmol-input", "value"),
    State("substrate-amount-mmol-input", "value"),
    State("sample-basis", "value"),
    State("crude-total-mass-mg-input", "value"),
    State("crude-nmr-aliquot-mass-mg-input", "value"),
    State("crude-portion-1-input", "value"),
    State("crude-portion-2-input", "value"),
    State("crude-portion-3-input", "value"),
    State("crude-portion-4-input", "value"),
    State("crude-portion-5-input", "value"),
    State("is-name-input", "value"),
    State("is-amount-method", "value"),
    State("is-amount-mmol-input", "value"),
    State("is-mass-mg-input", "value"),
    State("is-mw-input", "value"),
    State("is-purity-input", "value"),
    State("is-h-count-input", "value"),
    State("outcome-label-dropdown", "value"),
    State("failure-type-dropdown", "value"),
    State("byproduct-level-dropdown", "value"),
    State("failure-confidence-dropdown", "value"),
    State("evidence-quality-dropdown", "value"),
    State("qc-notes-input", "value"),
    State("integrals-table", "data"),
    prevent_initial_call=True,
)
def calculate_or_save(
    calc_clicks,
    save_clicks,
    reaction_id,
    sample_id,
    nmr_file,
    date_value,
    project_dropdown,
    new_project,
    series,
    run_index,
    delta_suffix,
    set_standard_values,
    substrate_id,
    product_id,
    radical_generator_id,
    mediator_id,
    catalyst_id,
    solvent,
    temperature_C,
    time_h,
    h2_pressure,
    limiting_reagent_mmol,
    substrate_amount_mmol,
    sample_basis,
    crude_total_mass_mg,
    crude_nmr_aliquot_mass_mg,
    crude_portion_1,
    crude_portion_2,
    crude_portion_3,
    crude_portion_4,
    crude_portion_5,
    is_name,
    is_method,
    is_amount_mmol,
    is_mass_mg,
    is_mw,
    is_purity,
    is_h_count,
    outcome_label,
    failure_type,
    byproduct_level,
    failure_confidence,
    evidence_quality,
    qc_notes,
    integral_rows,
):
    integral_rows = integral_rows or []
    crude_mass_components = crude_mass_components_from_values(
        crude_portion_1,
        crude_portion_2,
        crude_portion_3,
        crude_portion_4,
        crude_portion_5,
    )
    if not reaction_id:
        return "", "Missing reaction_id."
    if not integral_rows:
        return "", "No integrals available. Draw integrals first."

    calc = calculate_nmr_results(
        integral_rows,
        is_method,
        is_amount_mmol,
        is_mass_mg,
        is_mw,
        is_purity,
        limiting_reagent_mmol,
        substrate_amount_mmol,
        sample_basis,
        crude_total_mass_mg,
        crude_nmr_aliquot_mass_mg,
    )
    sampling_text = ""
    if sample_basis == "weighed_aliquot":
        sampling_text = (
            f"aliquot n_product = {fmt_number(calc.get('n_product_aliquot_mmol'), 4)} mmol; "
            f"scale factor = {fmt_number(calc.get('sample_scale_factor'), 4)}; "
        )
    output = (
        f"NMR yield = {fmt_number(calc.get('nmr_yield_percent'), 4)}%; "
        f"{sampling_text}"
        f"n_product = {fmt_number(calc.get('n_product_mmol'), 4)} mmol; "
        f"substrate conversion≈ {fmt_number(calc.get('conversion_percent'), 4)}%; "
        f"status: {calc.get('calculation_status')}"
    )

    if ctx.triggered_id != "save-reaction-btn":
        return output, "Calculated yield only. Click Save to write CSV."

    metadata = metadata_from_inputs(
        substrate_id,
        product_id,
        radical_generator_id,
        mediator_id,
        catalyst_id,
        solvent,
        temperature_C,
        time_h,
        h2_pressure,
        limiting_reagent_mmol,
        substrate_amount_mmol,
        sample_basis,
        crude_total_mass_mg,
        crude_nmr_aliquot_mass_mg,
        crude_mass_components,
    )
    is_inputs = is_inputs_from_state(is_name, is_method, is_amount_mmol, is_mass_mg, is_mw, is_purity, is_h_count)

    # Save peak-level records.
    nmr_file = nmr_file or "unknown_nmr.txt"
    peak_records = peak_records_from_integral_rows(reaction_id, nmr_file, integral_rows)
    replace_peak_records(reaction_id, nmr_file, peak_records)
    upsert_peak_region_library_from_records(peak_records)

    integration_table_path = SUMMARY_DIR / f"{reaction_id}_integrals.csv"
    write_csv_rows(integration_table_path, peak_records, PEAK_RECORD_FIELDS)

    reaction_row = build_reaction_row_from_state(
        reaction_id=reaction_id,
        sample_id=sample_id or "",
        nmr_file=nmr_file,
        date_value=date_value,
        project_dropdown=project_dropdown,
        new_project=new_project,
        series=series,
        run_index=run_index,
        delta_suffix=delta_suffix,
        set_standard_values=set_standard_values or [],
        metadata=metadata,
        is_inputs=is_inputs,
        integral_rows=integral_rows,
        calc=calc,
        classification={
            "outcome_label": outcome_label,
            "failure_type": failure_type,
            "byproduct_level": byproduct_level,
            "failure_confidence": failure_confidence,
            "evidence_quality": evidence_quality,
            "qc_notes": qc_notes,
        },
        output_paths={"integration_table_path": str(integration_table_path)},
    )
    upsert_csv_row(REACTION_MASTER_CSV, REACTION_MASTER_FIELDS, "reaction_id", reaction_row, backup=True)

    if set_standard_values and "set_standard" in set_standard_values:
        save_standard_template_from_row(reaction_row)

    return output, f"Saved reaction and peak records: {reaction_id}"


@app.callback(
    Output("integrals-store", "data", allow_duplicate=True),
    Output("status", "children", allow_duplicate=True),
    Input("load-peak-records-btn", "n_clicks"),
    State("reaction-id-input", "value"),
    State("current-nmr-file-store", "data"),
    prevent_initial_call=True,
)
def load_saved_peak_records(_clicks, reaction_id, nmr_file):
    if not reaction_id:
        return no_update, "Missing reaction_id."
    rows = read_csv_rows(PEAK_RECORDS_CSV)
    candidates = [row for row in rows if row.get("reaction_id") == reaction_id]
    if nmr_file:
        exact = [row for row in candidates if row.get("nmr_file") == nmr_file]
        if exact:
            candidates = exact
    if not candidates:
        return no_update, f"No saved peak records found for {reaction_id}."

    integrals = []
    for row in candidates:
        x1 = safe_float(row.get("region_from"))
        x2 = safe_float(row.get("region_to"))
        area = safe_float(row.get("integral_raw"))
        if x1 is None or x2 is None:
            continue
        integrals.append(
            {
                "x1": x1,
                "x2": x2,
                "area": area if area is not None else 0.0,
                "role": row.get("peak_role", "other"),
                "compound_id": row.get("compound_id", ""),
                "h_count": row.get("h_count", ""),
                "qc_flag": row.get("qc_flag", ""),
                "notes": row.get("notes", ""),
                "region_source": "loaded_csv",
            }
        )
    return integrals, f"Loaded {len(integrals)} saved peak/integral records for {reaction_id}."


@app.callback(
    Output("status", "children", allow_duplicate=True),
    Input("export-spectrum-btn", "n_clicks"),
    State("spectrum-graph", "figure"),
    State("reaction-id-input", "value"),
    prevent_initial_call=True,
)
def export_annotated_spectrum(_clicks, figure, reaction_id):
    if not figure:
        return "No figure available."
    rid = clean_id_component(reaction_id, "reaction")
    html_path = ANNOTATED_DIR / f"{rid}_annotated.html"
    # Browser-returned figures can contain private rangeslider fields not
    # accepted when Plotly rebuilds a Figure for export.
    fig = go.Figure(figure, skip_invalid=True)
    fig.write_html(str(html_path), include_plotlyjs="cdn")

    png_msg = ""
    try:
        png_path = ANNOTATED_DIR / f"{rid}_annotated.png"
        fig.write_image(str(png_path), scale=2)
        png_msg = f"; PNG: {png_path}"
    except Exception:
        png_msg = "; PNG not exported. Install kaleido if PNG export is needed."

    # Update reaction_master annotated path if reaction exists.
    rows = read_csv_rows(REACTION_MASTER_CSV)
    for row in rows:
        if row.get("reaction_id") == reaction_id:
            row["annotated_spectrum_path"] = str(html_path)
            row["last_processed_at"] = now_str()
    write_csv_rows(REACTION_MASTER_CSV, rows, REACTION_MASTER_FIELDS)
    return f"Exported annotated spectrum HTML: {html_path}{png_msg}"


if __name__ == "__main__":
    ensure_dirs_and_csvs()
    app.run(debug=True, port=8050)
