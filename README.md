# NMR Workbench

A local browser workspace for NMR spectra, substrate-scope matrices and control experiments, with a grey-green interface. This replaces the earlier public NMR Results Pipeline interface; earlier commits remain in Git history.

## Install and start

Requires Python 3.10 or newer. Download this repository into a **new folder**. Do not copy it over an existing installation or experimental data directory.

macOS / Linux:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B launch.py
```

On macOS, subsequent launches can use `Start NMR.command` (double-click; if needed, run `chmod +x "Start NMR.command"` once).

Windows:

```powershell
py -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python -B launch.py
```

The launcher opens the browser and chooses a free localhost port between 8051 and 8060. Its address is also in `runtime/server-url.txt`. The service stays running after the browser closes. To run in the foreground and stop with Ctrl+C, use the environment's Python to run `app.py`; optionally set `NMR_PORT` to an unused port. Keep the service on localhost; it is a personal tool without multi-user authentication.

Dependencies need an internet connection to install. Afterwards the app and Plotly assets run locally, without a CDN.

## Data and workflow

First launch creates an empty SQLite workspace with two generic groups and no experiments. No spectra, measurements or legacy data are bundled or automatically imported. All new records live in `data/workbench.sqlite`, with per-record snapshots and uploaded originals under `data/`. Set `NMR_WORKBENCH_DATA` to an **empty dedicated folder** if desired. Back up that entire folder while the server is stopped. Do not publish it.

- Use the scope matrix for two substrate variables, or control cards for controls.
- Pending → Add experiment creates an independent experiment for spectrum previews.
- Upload a text spectrum (intensity and ppm columns, or supported TopSpin text export).
- Pick peaks: follow the vertical cursor and drag an interval to mark its highest point. Press the active tool again to return to view controls.
- Integrate: drag a range or choose two boundaries, then assign its role and proton count.
- Numerical yield uses one product region and one internal-standard region. Other regions can remain marked Other. Peak labels are optional.
- Results may be left Not recorded, or recorded as No target product / No conversion.
- Defaults belong to each group. Actual internal-standard mass and aliquot mass are sample-specific.
- Save draft or save the result explicitly; unsaved edits are not persisted by preview.

For a weighed aliquot, yield uses `(product area / product H) / (standard area / standard H) × standard mmol × total crude mass / aliquot mass / limiting mmol × 100`. For the entire crude sample, the mass ratio is omitted. Validate peak assignment, proton counts, baseline and sampling assumptions against your own reference measurements. This is not a certified TopSpin implementation. As imported integrates against zero; experimental low-point baselines may overestimate areas.

## Tests

Tests generate synthetic spectra and use temporary databases:

```sh
.venv/bin/python -B -m unittest discover -s tests -v
node tests/test_ui_state.cjs
```

Node.js is needed only for the UI regression tests. No original experiment files are needed.

## Distribution

See LICENSE and THIRD_PARTY_NOTICES.md. This public source distribution contains no experimental database, raw spectra, personal paths, runtime files or historical data exports. Local macOS application bundles are not included; use the portable launcher above.
