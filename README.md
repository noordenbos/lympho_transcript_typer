# Lympho Transcript Typer

Reproducible CLI for patient-level **LymphoMAP** and **EcoTyper** classification from NanoString / bulk gene expression.

## Methods

| Method | Input |
|--------|-------|
| LymphoMAP | Gene × sample expression matrix (`[inputs].normalized`) plus LymphoMapR `data_type` |
| EcoTyper ecotype + B-cell states | Non-log endogenous expression/counts from `[inputs].raw` (`Code.Class == Endogenous`) |
| Locked elastic-net archetype classifier | Raw NanoString counts from `[inputs].raw`; the tool applies GeoMean + NanoNorm log2 internally |
| Placeholders | Lymph2Cx, Ann Onc hot/cold, CD20-0839 LME (`not_available` rows in summary) |

External tools: [LymphoMapR](https://github.com/Green-Lab-MDACC/LymphoMapR), [EcoTyper](https://github.com/digitalcytometry/ecotyper).

## LymphoMapR input contract

LymphoMapR itself expects a gene-by-sample matrix. The important thing is that
`[lymphomap].data_type` describes the scale of `[inputs].normalized`:

| `[inputs].normalized` scale | LymphoMapR `data_type` |
|-------------------------------|-------------------------|
| log2 expression, e.g. log2(TPM + 1) or NanoNorm log2 | `RNAseq_TPM_log2p1` |
| count-scale NanoString expression | `NanoString_norm_counts` |
| RNA-seq counts | `RNAseq_counts` |
| already log-normalized microarray | `microarray_lognorm` |

`validate-inputs` performs simple scale checks to catch obvious mistakes, such as
passing a log2 matrix with `NanoString_norm_counts` or a count-scale matrix with
`RNAseq_TPM_log2p1`.

The optional `profile` field is just a convenience/defaulting guardrail for
exported NanoString bundles; it is not a separate classifier-specific
normalization scheme.

## Quick start (raw NanoString counts → log2 inputs)

For cohorts with raw NanoString counts (not pre-exported from adata):

```bash
# 1. Export log2 GEP sidecars for the locked elastic-net archetype model
uv run transcriptome-classifier prepare-log2-inputs \
  --raw data/my_cohort/raw_with_controls.csv \
  --output-dir data/my_cohort \
  --prefix my_cohort \
  --metadata data/my_cohort/metadata.csv \
  --write-config config/my_cohort.toml

# 2. Validate, run LymphoMap + EcoTyper + locked archetype model (if [trained_classifier] set)
uv run transcriptome-classifier --config config/my_cohort.toml validate-inputs
uv run transcriptome-classifier --config config/my_cohort.toml run-all
```

## Locked elastic-net archetype classifier

Configure `[trained_classifier]` in TOML:

```toml
[trained_classifier]
model = "models/cluster_assignment_elasticnet_model.joblib"
lo_unlikely_max_prob = 0.1
lo_unlikely_sample_fraction = 0.95
```

- Runs automatically in `run-all` when `model` is set.
- Standalone: `transcriptome-classifier run-trained-classifier --config …`
- Writes `results/.../trained_classifier_predictions.csv` and `trained_classifier_qc.json`
- `patient_classifications.tsv` includes `trained_classifier_*` columns and P(low immune)
- Emits a **cohort-shift warning** when no LO assignments and most samples have P(LO) &lt; 0.1

## Quick start from h5ad

```bash
# 1. Export CSV inputs + config from embedded adata.uns["validation_cohort"]
uv run transcriptome-classifier export-h5ad \
  --adata /path/to/cohort.h5ad \
  --out-dir data/classifier_inputs \
  --write-config config/my_cohort.toml

# 2. Validate (checks scale + profile)
uv run transcriptome-classifier --config config/my_cohort.toml validate-inputs

# 3. Run classifiers
uv run transcriptome-classifier --config config/my_cohort.toml run-all

# 4. Patient-level table
uv run transcriptome-classifier --config config/my_cohort.toml summarize
# -> results/.../patient_classifications.tsv
```

Or from an on-disk CSV bundle (`validation_gep.csv`, `validation_gep_raw.csv`, …):

```bash
uv run transcriptome-classifier export-bundle \
  --src-dir /path/to/validation_csv_bundle \
  --out-dir data/classifier_inputs \
  --write-config config/my_cohort.toml
```

## Quick start (manual config)

```bash
uv run transcriptome-classifier profiles
uv run transcriptome-classifier --config config/example_nanostring_log2.toml validate-inputs
uv run transcriptome-classifier --config config/example_nanostring_log2.toml run-all --dry-run
```

Clone EcoTyper once:

```bash
uv run transcriptome-classifier clone-ecotyper
```

## Input file formats

| File | Format |
|------|--------|
| **normalized** | CSV: `Probe` + patient columns; this is the matrix passed to LymphoMapR |
| **raw** | CSV: `Probe,Accession,Code.Class` + patient columns |
| **metadata** | CSV with `patient_alias` + EcoTyper annotation columns |
| **id_map** | CSV with `gep_id` and `patient_alias` (column order flexible) |

## Outputs

- `work/normalized_matrix.tsv`, `work/raw_endogenous_matrix.tsv`, `work/annotation.tsv`
- `results/lymphomap/predictions.tsv`
- `results/ecotyper/` (EcoTyper recovery tree)
- `results/patient_classifications.tsv` — LymphoMAP + EcoTyper + B-cell state + trained classifier per patient
- `results/trained_classifier_predictions.csv` — archetype probabilities (when `[trained_classifier]` configured)
- `results/trained_classifier_qc.json` — missing genes, P(LO) summary, cohort-shift warnings

## What is intentionally not committed

This repository ignores cohort inputs, work matrices, results, and cloned external
tools:

- `data/`
- `work/`
- `results/`
- `external/`
- local `config/*.toml` files except checked-in examples

Keep patient/cohort data and generated classifier outputs outside Git.

## Optional h5ad export dependency

```bash
uv sync --extra h5ad
```

Without `anndata`, use `export-bundle` on pre-exported CSVs instead of `export-h5ad`.
