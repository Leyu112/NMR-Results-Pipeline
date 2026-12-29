"""NMR spectrum parsing, integration, quantification and plotting."""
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

import plotly.graph_objects as go

INTEGRAL_ROLES = [
    "product",
    "starting",
    "internal_standard",
    "byproduct",
    "reference",
    "other",
]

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

def nearest_point(data: SpectrumData, x_click: float) -> tuple[float, float, int]:
    idx = int(np.argmin(np.abs(data.x - x_click)))
    return float(data.x[idx]), float(data.y[idx]), idx

def y_on_spectrum(data: SpectrumData, x0: float) -> float:
    return float(np.interp(float(x0), data.x, data.y))

def estimate_baseline(data: SpectrumData, method: str = "median") -> float:
    if method == "zero":
        return 0.0
    return float(np.median(data.y))

def estimate_topspin_like_baseline(data: SpectrumData, degree: int = 5, iterations: int = 12) -> np.ndarray:
    x_values = np.asarray(data.x, dtype=float)
    y_values = np.asarray(data.y, dtype=float)
    finite_mask = np.isfinite(x_values) & np.isfinite(y_values)
    if np.count_nonzero(finite_mask) < degree + 2:
        return np.full_like(y_values, estimate_baseline(data), dtype=float)

    x_fit = x_values[finite_mask]
    y_fit = y_values[finite_mask]
    x_min = float(np.min(x_fit))
    x_max = float(np.max(x_fit))
    x_span = x_max - x_min if x_max > x_min else 1.0
    x_norm = (2.0 * (x_fit - x_min) / x_span) - 1.0
    all_x_norm = (2.0 * (x_values - x_min) / x_span) - 1.0

    weights = np.ones_like(y_fit, dtype=float)
    coeff = None
    for _ in range(iterations):
        coeff = np.polyfit(x_norm, y_fit, deg=degree, w=np.sqrt(weights))
        fitted = np.polyval(coeff, x_norm)
        residual = y_fit - fitted
        noise = float(np.median(np.abs(residual - np.median(residual)))) * 1.4826
        if not np.isfinite(noise) or noise <= 0:
            noise = float(np.std(residual)) or 1.0
        # Positive residuals are usually peaks; down-weight them so the polynomial
        # follows the lower baseline envelope rather than the signal tops.
        peak_weight = np.where(residual > 2.5 * noise, 0.015, 0.08)
        weights = np.where(residual > 0, peak_weight, 1.0)

    if coeff is None:
        return np.full_like(y_values, estimate_baseline(data), dtype=float)
    baseline = np.polyval(coeff, all_x_norm)
    baseline = np.where(np.isfinite(baseline), baseline, estimate_baseline(data))
    return baseline.astype(float)

GLOBAL_BASELINE_RANKS = {'global_lowest_1': 1, 'global_lowest_3': 3, 'global_lowest_5': 5}

def global_baseline(data: SpectrumData, mode: str) -> float:
    """One horizontal baseline from the full spectrum, independent of ROI/zoom."""
    values = np.asarray(data.y, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        raise ValueError('No finite spectrum points for baseline estimation.')
    index = min(GLOBAL_BASELINE_RANKS[mode], len(values)) - 1
    return float(np.partition(values, index)[index])

def integrate_abs_area(
    data: SpectrumData,
    x1: float,
    x2: float,
    baseline_value: float = 0.0,
    baseline_mode: str = "boundary_line",
) -> float:
    lo, hi = sorted([float(x1), float(x2)])
    x_values = np.asarray(data.x, dtype=float)
    y_values = np.asarray(data.y, dtype=float)
    order = np.argsort(x_values)
    x_sorted = x_values[order]
    y_sorted = y_values[order]

    mask = (x_sorted >= lo) & (x_sorted <= hi)
    if np.count_nonzero(mask) < 1:
        return float("nan")

    region_x = x_sorted[mask]
    region_y = y_sorted[mask]
    edge_x = np.array([lo, hi], dtype=float)
    edge_y = np.interp(edge_x, x_sorted, y_sorted)

    region_x = np.concatenate(([lo], region_x, [hi]))
    region_y = np.concatenate(([edge_y[0]], region_y, [edge_y[1]]))
    unique_x, unique_indices = np.unique(region_x, return_index=True)
    unique_y = region_y[unique_indices]

    if len(unique_x) < 2:
        return float("nan")

    if baseline_mode == 'as_imported':
        baseline_y = np.zeros_like(unique_y)
    elif baseline_mode in GLOBAL_BASELINE_RANKS:
        baseline_y = np.full_like(unique_y, global_baseline(data, baseline_mode))
    elif baseline_mode == "topspin_poly":
        full_baseline = estimate_topspin_like_baseline(data)
        baseline_sorted = np.asarray(full_baseline, dtype=float)[order]
        region_baseline = baseline_sorted[mask]
        edge_baseline = np.interp(edge_x, x_sorted, baseline_sorted)
        baseline_y = np.concatenate(([edge_baseline[0]], region_baseline, [edge_baseline[1]]))
        baseline_y = baseline_y[unique_indices]
    elif baseline_mode == "fixed":
        baseline_y = np.full_like(unique_y, float(baseline_value), dtype=float)
    elif baseline_mode == "boundary_line":
        baseline_y = np.interp(unique_x, [unique_x[0], unique_x[-1]], [edge_y[0], edge_y[1]])
    elif baseline_mode == "edge_median":
        edge_count = max(2, min(12, int(np.ceil(len(unique_x) * 0.08))))
        left_level = float(np.median(unique_y[:edge_count]))
        right_level = float(np.median(unique_y[-edge_count:]))
        if not np.isfinite(left_level) or not np.isfinite(right_level):
            left_level = right_level = float(baseline_value)
        baseline_y = np.interp(unique_x, [unique_x[0], unique_x[-1]], [left_level, right_level])
    elif baseline_mode == "adjacent_bands":
        point_step = float(np.median(np.diff(x_sorted))) if len(x_sorted) > 2 else 0.001
        region_width = max(hi - lo, point_step * 10)
        gap = max(point_step * 2, 0.001)
        side_width = min(max(region_width * 0.12, point_step * 8), 0.018)
        left_mask = (x_sorted >= lo - gap - side_width) & (x_sorted <= lo - gap)
        right_mask = (x_sorted >= hi + gap) & (x_sorted <= hi + gap + side_width)
        left_points = y_sorted[left_mask]
        right_points = y_sorted[right_mask]
        left_level = float(np.median(left_points)) if len(left_points) >= 3 else float(edge_y[0])
        right_level = float(np.median(right_points)) if len(right_points) >= 3 else float(edge_y[1])
        if not np.isfinite(left_level) or not np.isfinite(right_level):
            left_level = right_level = float(baseline_value)
        baseline_y = np.interp(unique_x, [unique_x[0], unique_x[-1]], [left_level, right_level])
    else:
        region_width = max(hi - lo, np.median(np.diff(x_sorted)) * 10)
        gap = region_width * 0.10
        side_width = region_width * 0.45
        left_mask = (x_sorted >= lo - gap - side_width) & (x_sorted <= lo - gap)
        right_mask = (x_sorted >= hi + gap) & (x_sorted <= hi + gap + side_width)
        left_points = y_sorted[left_mask]
        right_points = y_sorted[right_mask]
        left_level = float(np.median(left_points)) if len(left_points) >= 3 else float(edge_y[0])
        right_level = float(np.median(right_points)) if len(right_points) >= 3 else float(edge_y[1])
        if not np.isfinite(left_level) or not np.isfinite(right_level):
            left_level = right_level = float(baseline_value)
        baseline_y = np.interp(unique_x, [unique_x[0], unique_x[-1]], [left_level, right_level])

    corrected_y = unique_y - baseline_y
    area = float(np.trapezoid(corrected_y, x=unique_x))
    # Keep signed areas for the shared baseline; do not turn negative noise into signal.
    return area if baseline_mode in GLOBAL_BASELINE_RANKS or baseline_mode == 'as_imported' else abs(area)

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

def default_role_for_integral(index_zero_based: int) -> str:
    return "product" if index_zero_based == 0 else "other"

def make_integral_rows(
    integrals: list[dict[str, Any]],
    data: Optional[SpectrumData] = None,
    baseline_value: float = 0.0,
    baseline_mode: str = "boundary_line",
    reference_index: int = 0,
) -> list[dict[str, Any]]:
    if not integrals:
        return []

    areas = []
    for item in integrals:
        if data is not None:
            area = integrate_abs_area(data, item["x1"], item["x2"], baseline_value=baseline_value, baseline_mode=baseline_mode)
        else:
            area = float(item.get("area", np.nan))
        areas.append(area)

    try:
        reference_index = int(reference_index or 0)
    except (TypeError, ValueError):
        reference_index = 0
    reference_index = max(0, min(reference_index, len(areas) - 1))
    ref_area = float(areas[reference_index]) if areas else np.nan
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

def get_row_by_role(rows: list[dict[str, Any]], role: str) -> Optional[dict[str, Any]]:
    for row in rows:
        if str(row.get("role", "")).strip() == role:
            return row
    return None

def get_quantitative_product_row(rows: list[dict[str, Any]], reference_index: Any = None) -> Optional[dict[str, Any]]:
    try:
        idx = int(reference_index)
    except (TypeError, ValueError):
        idx = -1
    if 0 <= idx < len(rows or []):
        candidate = rows[idx]
        if str(candidate.get("role", "")).strip() == "product":
            return candidate
    return get_row_by_role(rows, "product")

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
    quantitative_product_index: Any = None,
) -> dict[str, Any]:
    product = get_quantitative_product_row(integral_rows, quantitative_product_index)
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
        "quantitative_product_row": product.get("id") if product else None,
    }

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
    graph_dragmode: Optional[str] = None,
    integration_baseline_mode: str = "boundary_line",
    integral_reference_index: int = 0,
) -> go.Figure:
    fig = go.Figure()

    if data is None:
        fig.update_layout(
            template="plotly_white",
            height=420,
            uirevision="keep-current-zoom-empty",
            annotations=[
                dict(
                    text="Upload an NMR text spectrum to begin.",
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

    if integration_baseline_mode == 'as_imported':
        integration_baseline_value = 0.0
    elif integration_baseline_mode in GLOBAL_BASELINE_RANKS:
        integration_baseline_value = global_baseline(data, integration_baseline_mode)
    if integration_baseline_mode in GLOBAL_BASELINE_RANKS or integration_baseline_mode in ('fixed', 'as_imported'):
        fig.add_shape(type='line', xref='paper', x0=0, x1=1,
                      y0=integration_baseline_value, y1=integration_baseline_value,
                      line=dict(color='#c17c22', width=1.5, dash='dash'),
                      name='Shared integration baseline')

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
        try:
            integral_reference_index = int(integral_reference_index or 0)
        except (TypeError, ValueError):
            integral_reference_index = 0
        integral_reference_index = max(0, min(integral_reference_index, len(integrals) - 1))
        ref_area = integrate_abs_area(
            data,
            integrals[integral_reference_index]["x1"],
            integrals[integral_reference_index]["x2"],
            baseline_value=integration_baseline_value,
            baseline_mode=integration_baseline_mode,
        )
        for i, item in enumerate(integrals, start=1):
            x1 = float(item["x1"])
            x2 = float(item["x2"])
            area = integrate_abs_area(data, x1, x2, baseline_value=integration_baseline_value, baseline_mode=integration_baseline_mode)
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

    if graph_dragmode not in {"pan", "select", "zoom"}:
        graph_dragmode = "select"

    fig.update_layout(
        template="plotly_white",
        height=420,
        uirevision=uirevision_value,
        margin=dict(l=30, r=30, t=18, b=48),
        clickmode="event+select",
        hovermode="x" if mode == "integrate" else "closest",
        hoverdistance=-1 if mode == "integrate" else 20,
        spikedistance=-1 if mode == "integrate" else 20,
        dragmode=graph_dragmode,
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
