# NMR Evidence Pipeline: Future ML and Reaction-Space Notes

## Current Project Status

The current app already stores reaction-level data in `data/reaction_master.csv` and exposes a `Visualization` tab for:

- Yield versus substrate conversion, with a byproduct-class fallback.
- Condition matrix heatmap.
- Failure-mode Pareto chart.

As of 2026-05-25, the working dataset contains only one test reaction. The app is ready for additional data collection, but machine-learning interpretation should wait until there are enough experiments to compare.

The `Visualization` chart selector now includes `Feature importance (Random Forest preview)`. Before the minimum data threshold is met, it displays candidate-input data completeness only, rather than reporting misleading importance scores.

## Phase 1: Feature Importance for Reaction Outcomes

### Goal

Use saved reaction conditions to rank which factors are most associated with NMR yield:

- Starting material / `substrate_id`
- Radical generator / `radical_generator_id`
- Mediator / `mediator_id`
- Catalyst / `catalyst_id`
- Solvent / `solvent`
- Temperature / `temperature_C`
- Time / `time_h`
- H2 pressure / `h2_pressure`
- Substrate amount, reagent loading, catalyst loading, and related numeric fields once populated consistently

Primary prediction target:

- `nmr_yield_percent`

Possible later secondary targets:

- `conversion_percent`
- `byproduct_level` as an ordinal classification target
- `failure_type` as a multiclass classification target

### Important Interpretation Rule

Feature importance indicates association within the performed experiments. It does not prove a chemical variable is causal, especially if conditions were not varied independently. For example, if solvent and catalyst always change together, a model may attribute importance unreliably.

### Random Forest or XGBoost?

Start with **Random Forest** as the baseline model:

- Simpler to set up and explain.
- Works with small-to-medium tabular datasets after categorical encoding.
- Provides an easy first importance ranking.
- Less sensitive than boosted models to early-stage tuning choices.

Consider **XGBoost** or another gradient-boosted tree model after there is a larger, cleaner dataset:

- Often performs better on structured/tabular prediction tasks.
- Can capture nuanced interactions among solvent, catalyst, loading, and temperature.
- More prone to producing convincing-looking but unstable results when the dataset is still small.

Recommendation:

1. Use Random Forest first for an interpretable baseline.
2. Evaluate it with cross-validation rather than fitting once on all data.
3. Add XGBoost later as a comparison model.
4. Trust a feature ranking only when it is reasonably stable across model types and resampled validation splits.

### Better Feature Importance Method

Do not rely only on the model's built-in `feature_importances_`, because categorical variables with many levels can receive misleading importance. Prefer showing:

- Permutation importance on held-out/cross-validated data as the main importance plot.
- Built-in tree importance as a secondary quick view.
- Later, SHAP values when there is enough data and a trained boosted-tree model.

### Suggested UI Later

Current preview already added to the existing `Visualization` tab:

- Chart: `Feature importance`
- Minimum-data warning panel
- Bar chart showing field completeness until sufficient data exists
- Random Forest built-in importance once at least 20 quantified reactions exist and `scikit-learn` is installed in the app environment

Later additions:

- Target selector: `NMR yield`, later `Byproduct level` or `Failure type`
- Model selector: `Random Forest baseline`, later `XGBoost`
- Validation panel reporting cross-validation error and permutation importance

### Minimum Data Guidance

- Fewer than about 20 reactions: do not run a meaningful model; continue data collection.
- About 20-50 reactions: exploratory only, with strong warnings and very simple features.
- More than about 50-100 reasonably varied reactions: begin comparing importance stability.
- Hundreds of reactions: more appropriate for interaction analysis, structure descriptors, and clustering.

Exact sufficiency depends on how many different catalysts, solvents, substrates, and condition levels are included.

## Phase 2: Reaction-Space Clustering and PCA

### Goal

Map experiments into a low-dimensional view to discover groups of substrates and reaction conditions that behave similarly, coloring each point by:

- NMR yield
- Conversion
- Byproduct level
- Failure type

### Features Needed

Current categorical IDs are sufficient for simple condition-only exploratory plots, but meaningful substrate-space clustering needs structure-derived descriptors.

Future compound library additions should include, for each substrate and possibly product:

- SMILES string or another reproducible structure representation
- Molecular weight
- cLogP / LogP
- H-bond donor and acceptor counts
- Topological polar surface area
- Ring and heterocycle counts
- Electronic or steric descriptors where chemically relevant
- Molecular fingerprints generated from SMILES

Recommended future dependency:

- RDKit for molecular descriptors and fingerprints.

### Candidate Methods

- PCA: first-line, transparent dimensional reduction for numeric descriptors.
- UMAP: useful later for richer nonlinear patterns if installed and justified.
- t-SNE: visualization-only exploratory tool; not ideal for claiming global distances or general clusters.
- Clustering: K-means for a simple initial view, or hierarchical clustering/DBSCAN when data density and chemical interpretation support it.

### Suggested UI Later

Add another selectable chart:

- Chart: `Reaction space map`
- Feature source selector: `Reaction conditions only` or `Substrate descriptors + conditions`
- Projection selector: `PCA`, later `UMAP` or `t-SNE`
- Color-by selector: `NMR yield`, `Conversion`, `Byproduct level`, `Failure type`
- Hover details with substrate ID and reaction conditions

## Data Collection Checklist Before ML

To make later modeling useful, record fields consistently while building the dataset:

- Use stable IDs for substrates, catalysts, mediators, solvents, and radical generators.
- Enter amounts/loadings rather than only text labels wherever possible.
- Save `outcome_label`, `failure_type`, and `byproduct_level` for both good and bad experiments.
- Avoid leaving condition fields blank when the value is known.
- Keep notes for ambiguous NMR assignments and avoid treating uncertain yields as equally reliable without a QC flag.
- Add compound structures/SMILES before beginning substrate-scope clustering.

## Implementation Hook in the Current App

When this work resumes, extend the existing `Visualization` chart selector in:

- `nmr_evidence_app_v1_3_8_dropdown_display_fix.py`

The current plotting layer already reads from:

- `data/reaction_master.csv`

Feature-importance work can begin without altering the current NMR peak-record CSV schema. Reaction-space work should first extend the compound library with structure fields and descriptors.

## Resume Prompt

When returning to this project, a useful starting request is:

> Continue the NMR evidence pipeline ML phase from `ML_visualization_future_work_notes.md`. Add an exploratory Random Forest feature-importance view with data sufficiency warnings and cross-validated/permutation importance, using `reaction_master.csv` as the source.
