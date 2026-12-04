# Phase XXI — public PIV/FEA benchmark workflow

Selected source: Bohling, S.; Tanikella, S. S.; Raimondi, J.; Jones, N.; Dressaire, E. (2026), Creeping flows through confined arrays of cylinders, Dryad, https://doi.org/10.5061/dryad.xksn02vwk (published 2026-03-20). Repository CC0 policy: https://datadryad.org/help/guides/best_practices. The dataset README describes PIV midplane experimental flow rates and COMSOL numerical results for corresponding array configurations. The two selected filenames and published download links are recorded in examples/public_benchmark_source.json. Raw downloads were inaccessible during implementation; exact headers, hashes, available matched rows and actual numerical comparisons remain unverified.

The offline adapter compares the dimensionless ratio Qin/Q for selected 5×5 cylinder arrays from the two tables. This is comparison of published numerical and experimental values, not a prediction from the project's periodic solvers. Those solvers do not model the confined cylinder geometry. No fabricated uncertainty, measured result or source hash is supplied.

## Acquisition and mapping protocol

1. Download both original files from the dataset landing page; confirm the selected version, citation, license and documented physical units. Record their SHA-256 values (for example with sha256sum).
2. Inspect the actual CSV headers, including whitespace, grouping and geometry labels. Make a manifest following the schema below. Column names are exact strings as stored in the CSV. Select only the documented 5×5 cases. Multiple column groups can be declared when the original table is wide. Do not rename or edit raw source files. If source formatting is incompatible with the strict parser, document the mismatch and extend the adapter rather than silently changing data.
3. Map width and spacing in mm, dimensionless confinement, porosity and Reynolds number. Map the total and entering flow rate in common units within each ratio; experimental spreads must share the same units. Confirm that both tables refer to the same midplane quantities. Do not map other flow-rate definitions or mix array sizes.
4. Run ingestion and inspect unmatched conditions, row numbers, residuals and spread sensitivity. No interpolation, fuzzy matching, averaging of duplicate conditions or imputation is performed.

Manifest schema (placeholder labels, NOT actual downloaded headers):

```json
{
  "schema_version": 1,
  "source_doi": "10.5061/dryad.xksn02vwk",
  "data_kind": "declared_public_download",
  "geometry": "5x5",
  "flow_rate_unit_note": "Document verified units here",
  "experiment": {
    "filename": "Experimental_flowrates_Figure2.csv",
    "sha256": "REPLACE_WITH_ACTUAL_SHA256",
    "groups": [{
      "selectors": {"GEOMETRY_HEADER": "ACTUAL_5x5_LABEL"},
      "columns": {
        "width_mm": "WIDTH_HEADER", "spacing_mm": "SPACING_HEADER",
        "confinement": "CONFINEMENT_HEADER", "porosity": "POROSITY_HEADER",
        "reynolds": "RE_HEADER", "total": "Q_HEADER", "entering": "QIN_HEADER",
        "spread_total": "SD_Q_HEADER", "spread_entering": "SD_QIN_HEADER"
      }
    }]
  },
  "simulation": {
    "filename": "Numerical_flowrates_5x5arrays_Comparison_with_experiments_Figure2.csv",
    "sha256": "REPLACE_WITH_ACTUAL_SHA256",
    "groups": [{
      "selectors": {"GEOMETRY_HEADER": "ACTUAL_5x5_LABEL"},
      "columns": {
        "width_mm": "WIDTH_HEADER", "spacing_mm": "SPACING_HEADER",
        "confinement": "CONFINEMENT_HEADER", "porosity": "POROSITY_HEADER",
        "reynolds": "RE_HEADER", "total": "Q_HEADER", "entering": "QIN_HEADER"
      }
    }]
  }
}
```

```sh
python -m tect_fluids.public_benchmark ingest manifest.json Experimental_flowrates_Figure2.csv Numerical_flowrates_5x5arrays_Comparison_with_experiments_Figure2.csv --output public-run
python -m tect_fluids.public_benchmark verify public-run
python -m unittest discover -s tests -p 'test_public_benchmark.py' -v
```

## Metrics and scientific boundaries

For each exactly matched condition the adapter reports measured and predicted Qin/Q, prediction-minus-measurement residual, RMSE, MAE and signed bias across matched conditions. The source README calls the experimental dispersion standard deviation; it must not be substituted for standard uncertainty of a mean without supporting information. First-order ratio spread sensitivity is evaluated at assumed correlation −1, 0 and +1 using a=sd(Qin)/Q and b=Qin*sd(Q)/Q²: sqrt(a²+b²−2ρab). No confidence interval, statistical significance or model uncertainty is inferred. No acceptance limit is chosen after observing results.

The standalone bundle records original UTF-8 CSV bytes as text, manifest, comparison and fingerprints. Source authenticity and external reproduction are not established. The existing unified study remains synthetic-only (18 cases, schema v11). Tests exercise fabricated tables only; no actual source compatibility, real-data run, geometry-matched TECT solver or empirical validation is claimed.
