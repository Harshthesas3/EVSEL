# Tox21 assay-activity baseline - run report

Generated: 2026-12-04T05:32:38.985423+00:00

## Scope

This run predicts **measured in-vitro Tox21 assay activity** for NR-ER, NR-ER-LBD and NR-Aromatase. It does not predict teratogenicity, female-specific risk, pregnancy risk, or a safe exposure level.

## Data and split

- Input rows: 7831
- Unique standardized compounds: 7587
- Invalid SMILES rows: 9
- Duplicate rows removed: 235
- Scaffolds: 2267
- Split method: Bemis-Murcko scaffold groups; greedy allocation targeting 70%/15%/15% train/validation/test; seeds scanned for at least 5 positives and 5 negatives per assay per split when possible
- Scaffold overlaps (must all be 0): {'train__validation': 0, 'train__test': 0, 'validation__test': 0}

## Held-out test results (selected model per assay)

| Assay | Selected model | Threshold | Test AP | Test balanced accuracy | Test F1 | Test pos/neg | TN/FP/FN/TP |
|---|---|---:|---:|---:|---:|---|---|
| NR-ER | xgboost | 0.379 | 0.471 | 0.699 | 0.448 | 114/606 | 481/125/45/69 |
| NR-ER-LBD | random_forest | 0.095 | 0.485 | 0.752 | 0.296 | 38/787 | 687/100/14/24 |
| NR-Aromatase | random_forest | 0.128 | 0.329 | 0.731 | 0.388 | 46/602 | 540/62/20/26 |

## Model comparison

| Assay | Model | Val AP | Test AP | Test BA | Test F1 |
|---|---|---:|---:|---:|---:|
| NR-ER | logreg | 0.445 | 0.317 | 0.619 | 0.347 |
| NR-ER | random_forest | 0.528 | 0.459 | 0.673 | 0.397 |
| NR-ER | xgboost | 0.540 | 0.471 | 0.699 | 0.448 |
| NR-ER-LBD | logreg | 0.536 | 0.338 | 0.682 | 0.323 |
| NR-ER-LBD | random_forest | 0.635 | 0.485 | 0.752 | 0.296 |
| NR-ER-LBD | xgboost | 0.614 | 0.454 | 0.758 | 0.348 |
| NR-Aromatase | logreg | 0.164 | 0.200 | 0.622 | 0.245 |
| NR-Aromatase | random_forest | 0.376 | 0.329 | 0.731 | 0.388 |
| NR-Aromatase | xgboost | 0.298 | 0.375 | 0.702 | 0.362 |

## Guardrails

- Labels are assay activity, not organism-level teratogenicity or pregnancy outcome.
- Missing labels are excluded per assay; they are never imputed as inactive.
- Scaffolds are disjoint across train/validation/test; thresholds use validation only.
- SHAP values are model feature attributions, not causal claims.
- CERAPP/OPERA predictions are reference predictions, not measured labels, and are not mixed into training.
- Do not derive a female-risk score or safe exposure level from these probabilities.

Model artifacts: `models`
