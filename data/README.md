# Data Directory

This directory contains lightweight seed files used by the app. Local NMR txt
inputs can be placed in `nmr_txt/`, but its `.txt` contents are ignored by git.

Tracked files:

- `compound_library.csv`
- `internal_standard_library.csv`
- `peak_region_library.csv`
- `project_templates.csv`
- `nmr_txt/.gitkeep`

Local run outputs are generated automatically and ignored by git:

- `reaction_master.csv`
- `peak_integration_records.csv`
- `backups/`

Keep private or unpublished experimental records outside published Git history.
Use synthetic or explicitly licensed spectra for public examples.
