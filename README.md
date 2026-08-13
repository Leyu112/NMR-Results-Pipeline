# NMR Evidence Pipeline

A lightweight Dash app for NMR spectrum annotation, peak integration, NMR-yield calculation, QC classification, and quick visualization of saved reaction evidence.

## What It Does

- Loads processed NMR txt files with `intensity ppm` columns.
- Loads TopSpin original txt exports with one intensity column by generating the ppm axis from `LEFT`, `RIGHT`, and `SIZE` metadata.
- Supports ppm offset, visual zoom, picked peaks, manual integration regions, peak roles, and internal-standard yield calculation.
- Supports crude aliquot scaling back to the full crude mass.
- Saves reaction-level evidence and peak-integration records to CSV.
- Provides a visualization tab for yield relationships, condition heatmaps, failure summaries, and a Random Forest feature-importance preview.

## Run Locally

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python nmr_evidence_app_v1_3_10_dropdown_display_fix.py
```

Open:

```text
http://127.0.0.1:8050/
```

## Project Files

- `nmr_evidence_app_v1_3_10_dropdown_display_fix.py` - main Dash application.
- `requirements.txt` - Python dependencies.
- `data/nmr_txt/` - local NMR txt input directory (contents are ignored by git).
- `data/internal_standard_library.csv` - internal standard defaults.
- `data/compound_library.csv` - optional known-compound metadata.
- `data/peak_region_library.csv` - reusable peak regions.
- `data/project_templates.csv` - reusable project/series templates.

The app creates local run outputs as needed:

- `data/reaction_master.csv`
- `data/peak_integration_records.csv`
- `data/backups/`
- `results/`

Those local run outputs are ignored by git.

NMR txt inputs are also kept local and ignored by git. Do not commit private or
unpublished spectra; use synthetic or explicitly licensed data for public demos.

## NMR Txt Formats

Processed two-column files:

```text
intensity ppm
```

TopSpin original exports:

```text
# LEFT = 10.0 ppm. RIGHT = -1.0 ppm.
# SIZE = 4
120
240
...
```

For TopSpin original exports, the app generates:

```text
ppm[i] = LEFT + i * (RIGHT - LEFT) / (number_of_points - 1)
```

Then it applies the app-level ppm offset.

## Notes

- Use `View` mode for navigation and box-select zoom.
- Use `Pick peak` mode to mark local maxima.
- Use `Integrate` mode to select integration regions.
- `Vertical height` only changes the y-axis view; it does not change integration values.
- The Results / Review / Save section is intended for final yield calculation, manual outcome classification, and CSV export.
