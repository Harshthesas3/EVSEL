# Extended module results - PR, teratogenicity proxy, BCF and CYP

Generated: 2026-12-08T16:19:26.014571+00:00

## Scope

Six measured public endpoints. PR and TERATOSCORE are ToxCast assay hits; TERATOSCORE is a **zebrafish developmental proxy**, not human or mammalian teratogenicity. BCF is measured fish logBCF (OPERA curated data). CYP inhibition and CYP3A4 substrate are separate endpoints and are never merged.

## Data and scaffold splits

| Endpoint | Task | Unique compounds | Scaffolds | Train | Validation | Test |
|---|---|---:|---:|---:|---:|---:|
| PR | binary | 279 | 141 | 178 (63/115) | 62 (13/49) | 39 (10/29) |
| TERATOSCORE | binary | 695 | 320 | 506 (342/164) | 95 (63/32) | 94 (72/22) |
| CYP1A2_inhibition | binary | 12548 | 7483 | 8782 (4037/4745) | 1882 (909/973) | 1884 (875/1009) |
| CYP3A4_inhibition | binary | 12295 | 7378 | 8574 (3651/4923) | 1884 (639/1245) | 1837 (816/1021) |
| CYP3A4_substrate | binary | 667 | 453 | 465 (259/206) | 100 (53/47) | 102 (42/60) |
| BCF | regression | 624 | 123 | 408 | 87 | 129 |

Binary split cells show `compounds (positive/negative)`. Scaffold overlap between every pair of splits is zero (see `verification.json`).

## Held-out test results (selected model)

| Endpoint | Model | Threshold | AP | Balanced accuracy | F1 | Precision | Recall | Pos/Neg | TN/FP/FN/TP |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| PR | logreg | 0.500 | 0.300 | 0.545 | 0.348 | 0.308 | 0.400 | 10/29 | 20/9/6/4 |
| TERATOSCORE | xgboost | 0.565 | 0.878 | 0.674 | 0.847 | 0.847 | 0.847 | 72/22 | 11/11/11/61 |
| CYP1A2_inhibition | xgboost | 0.548 | 0.905 | 0.840 | 0.826 | 0.846 | 0.807 | 875/1009 | 880/129/169/706 |
| CYP3A4_inhibition | xgboost | 0.501 | 0.865 | 0.807 | 0.788 | 0.767 | 0.810 | 816/1021 | 820/201/155/661 |
| CYP3A4_substrate | xgboost | 0.232 | 0.581 | 0.595 | 0.574 | 0.492 | 0.690 | 42/60 | 30/30/13/29 |

## Held-out test results (regression)

| Endpoint | Model | R2 | MAE | RMSE | Pearson | n |
|---|---|---:|---:|---:|---:|---:|
| BCF | ridge | 0.273 | 0.747 | 0.906 | 0.714 | 129 |

## Model comparison

| Endpoint | Model | Validation AP/RMSE | Test AP/RMSE | Test BA/R2 | Test F1/MAE | Selected |
|---|---|---:|---:|---:|---:|---|
| PR | logreg | AP 0.737 | AP 0.300 | BA 0.545 | F1 0.348 | yes |
| PR | random_forest | AP 0.718 | AP 0.409 | BA 0.610 | F1 0.444 |  |
| PR | xgboost | AP 0.668 | AP 0.480 | BA 0.493 | F1 0.308 |  |
| TERATOSCORE | logreg | AP 0.810 | AP 0.828 | BA 0.586 | F1 0.786 |  |
| TERATOSCORE | random_forest | AP 0.863 | AP 0.879 | BA 0.721 | F1 0.841 |  |
| TERATOSCORE | xgboost | AP 0.880 | AP 0.878 | BA 0.674 | F1 0.847 | yes |
| CYP1A2_inhibition | logreg | AP 0.891 | AP 0.852 | BA 0.795 | F1 0.786 |  |
| CYP1A2_inhibition | random_forest | AP 0.918 | AP 0.900 | BA 0.837 | F1 0.823 |  |
| CYP1A2_inhibition | xgboost | AP 0.922 | AP 0.905 | BA 0.840 | F1 0.826 | yes |
| CYP3A4_inhibition | logreg | AP 0.766 | AP 0.817 | BA 0.769 | F1 0.760 |  |
| CYP3A4_inhibition | random_forest | AP 0.824 | AP 0.857 | BA 0.801 | F1 0.787 |  |
| CYP3A4_inhibition | xgboost | AP 0.834 | AP 0.865 | BA 0.807 | F1 0.788 | yes |
| CYP3A4_substrate | logreg | AP 0.620 | AP 0.590 | BA 0.565 | F1 0.438 |  |
| CYP3A4_substrate | random_forest | AP 0.635 | AP 0.616 | BA 0.646 | F1 0.600 |  |
| CYP3A4_substrate | xgboost | AP 0.653 | AP 0.581 | BA 0.595 | F1 0.574 | yes |
| BCF | ridge | RMSE 1.066 | RMSE 0.906 | R2 0.273 | MAE 0.747 | yes |
| BCF | random_forest | RMSE 1.470 | RMSE 0.935 | R2 0.226 | MAE 0.824 |  |
| BCF | xgboost | RMSE 1.121 | RMSE 0.690 | R2 0.579 | MAE 0.527 |  |

## Reading the results honestly

- PR has only 39 test compounds (10 positive). Its test AP 0.300 is much lower than validation AP 0.737; the selected model was chosen on validation only, and Random Forest/XGBoost happened to score higher on the tiny test set. Do not treat the selection as evidence that logistic regression generalises best.
- TERATOSCORE's F1 is inflated by the 72/22 positive/negative test balance. It is a zebrafish developmental model, not a human teratogen classifier. In the demo screening, thalidomide (a known human teratogen) is not flagged, which is exactly the kind of failure the proxy cannot rule out.
- CYP1A2 and CYP3A4 inhibition are the strongest modules. CYP3A4 substrate is weaker (test AP 0.581), so substrate calls should not be read as confidently.
- BCF validation RMSE selected Ridge, but XGBoost had a much lower test RMSE (0.690 vs 0.906). The test split is shifted to lower logBCF values (mean 1.29 vs 2.01 train), so the held-out R2 understates rank correlation (Pearson 0.714).
- SHAP values are model feature attributions, not causal effects or proven toxicophores.

## Explicit gaps

- No human/mammalian developmental toxicity classifier: ToxRefDB v3.0 could not be retrieved (Clowder API 401), and the public v2.0 summary has only effect-positive developmental/reproductive chemicals, so it cannot supply negatives.
- No CYP1A2 substrate dataset was available in TDC; the CYP1A2 arm is inhibition only.
- No validated sex-specific or pregnancy outcome dataset; no female-risk score is claimed.
- No GNN; the CPU baseline modules above are the Phase 1 deliverable.

