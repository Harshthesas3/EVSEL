# All Phase 1 benchmarks

Generated: 2026-12-08T16:23:18.856200+00:00

One consolidated view of every held-out benchmark in this project: **9 endpoints, 27 model-endpoint pairs**, the selected model per endpoint, fusion/screening results, weight sensitivity and SHAP attribution. Regenerate with `teratogen-screen report-benchmarks`.

All models are evaluated once on a Bemis-Murcko scaffold-disjoint test split. The model and probability threshold are chosen on the validation split only; the test split is never used for selection. Missing labels are excluded per endpoint and are never imputed as inactive.

## 1. Headline: selected model per binary endpoint

| Endpoint | Group | Selected model | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | Test n (pos/neg) | Prevalence | AP / prevalence |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| NR-ER | core endocrine | xgboost | 0.471 | 0.749 | 0.699 | 0.448 | 0.356 | 0.605 | 720 (114/606) | 0.158 | 2.97x |
| NR-ER-LBD | core endocrine | random_forest | 0.485 | 0.843 | 0.752 | 0.296 | 0.194 | 0.632 | 825 (38/787) | 0.046 | 10.52x |
| NR-Aromatase | core endocrine | random_forest | 0.329 | 0.825 | 0.731 | 0.388 | 0.295 | 0.565 | 648 (46/602) | 0.071 | 4.63x |
| PR | endocrine | logreg | 0.300 | 0.552 | 0.545 | 0.348 | 0.308 | 0.400 | 39 (10/29) | 0.256 | 1.17x |
| TERATOSCORE | teratogen | xgboost | 0.878 | 0.700 | 0.674 | 0.847 | 0.847 | 0.847 | 94 (72/22) | 0.766 | 1.15x |
| CYP1A2_inhibition | cyp | xgboost | 0.905 | 0.915 | 0.840 | 0.826 | 0.846 | 0.807 | 1,884 (875/1,009) | 0.464 | 1.95x |
| CYP3A4_inhibition | cyp | xgboost | 0.865 | 0.896 | 0.807 | 0.788 | 0.767 | 0.810 | 1,837 (816/1,021) | 0.444 | 1.95x |
| CYP3A4_substrate | cyp | xgboost | 0.581 | 0.640 | 0.595 | 0.574 | 0.492 | 0.690 | 102 (42/60) | 0.412 | 1.41x |

`Prevalence` is the positive fraction of the labelled test set. `AP / prevalence` is the average-precision lift over random ranking at that prevalence. AP is prevalence-sensitive, so a high AP on a 77%-positive test set (TERATOSCORE) is not comparable to a high AP on a 5%-positive test set. ROC-AUC is the more prevalence-stable column.

### BCF regression (selected model)

| Endpoint | Selected model | Test R2 | Test MAE | Test RMSE | Test Pearson | Test n |
|---|---|---:|---:|---:|---:|---:|
| BCF | ridge | 0.273 | 0.747 | 0.906 | 0.714 | 129 |

## 2. Selection honesty: validation to test

The selection rule is validation-only. A large negative delta is evidence that the validation estimate did not transfer, not a reason to re-pick on test.

| Endpoint | Validation metric | Test metric | Delta | Comment |
|---|---:|---:|---:|---|
| NR-ER | AP 0.540 | AP 0.471 | -0.070 | Validation-only selection held up |
| NR-ER-LBD | AP 0.635 | AP 0.485 | -0.150 | Validation-only selection held up |
| NR-Aromatase | AP 0.376 | AP 0.329 | -0.048 | Validation-only selection held up |
| PR | AP 0.737 | AP 0.300 | -0.437 | Collapse on 39 test compounds; split-sensitive |
| TERATOSCORE | AP 0.880 | AP 0.878 | -0.003 | Stable, but zebrafish proxy and 77% test prevalence |
| CYP1A2_inhibition | AP 0.922 | AP 0.905 | -0.017 | Validation-only selection held up |
| CYP3A4_inhibition | AP 0.834 | AP 0.865 | +0.031 | Validation-only selection held up |
| CYP3A4_substrate | AP 0.653 | AP 0.581 | -0.072 | Validation-only selection held up |
| BCF | RMSE 1.066 | RMSE 0.906 | -0.160 | Test split shifted low; Pearson 0.714 |

## 3. Core Tox21 benchmarks: all 9 model pairs

Three assays x three models. The selected row is the same model reported in `reports/results.md`; the full grid shows how much model choice mattered.

| Assay | Model | Selected | Val AP | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | TN/FP/FN/TP |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| NR-ER | xgboost | yes | 0.540 | 0.471 | 0.749 | 0.699 | 0.448 | 0.356 | 0.605 | 481/125/45/69 |
| NR-ER | logreg |  | 0.445 | 0.317 | 0.700 | 0.619 | 0.347 | 0.274 | 0.474 | 463/143/60/54 |
| NR-ER | random_forest |  | 0.528 | 0.459 | 0.746 | 0.673 | 0.397 | 0.284 | 0.658 | 417/189/39/75 |
| NR-ER-LBD | random_forest | yes | 0.635 | 0.485 | 0.843 | 0.752 | 0.296 | 0.194 | 0.632 | 687/100/14/24 |
| NR-ER-LBD | logreg |  | 0.536 | 0.338 | 0.707 | 0.682 | 0.323 | 0.262 | 0.421 | 742/45/22/16 |
| NR-ER-LBD | xgboost |  | 0.614 | 0.454 | 0.807 | 0.758 | 0.348 | 0.245 | 0.605 | 716/71/15/23 |
| NR-Aromatase | random_forest | yes | 0.376 | 0.329 | 0.825 | 0.731 | 0.388 | 0.295 | 0.565 | 540/62/20/26 |
| NR-Aromatase | logreg |  | 0.164 | 0.200 | 0.779 | 0.622 | 0.245 | 0.183 | 0.370 | 526/76/29/17 |
| NR-Aromatase | xgboost |  | 0.298 | 0.375 | 0.865 | 0.702 | 0.362 | 0.284 | 0.500 | 544/58/23/23 |

## 4. Extended benchmarks: all 15 binary model pairs

PR and TERATOSCORE are ToxCast assay hits. TERATOSCORE is a zebrafish developmental proxy, not human or mammalian teratogenicity. CYP inhibition and CYP3A4 substrate are separate endpoints and are never merged.

| Endpoint | Group | Model | Selected | Val AP | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | TN/FP/FN/TP |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| PR | endocrine | logreg | yes | 0.737 | 0.300 | 0.552 | 0.545 | 0.348 | 0.308 | 0.400 | 20/9/6/4 |
| PR | endocrine | random_forest |  | 0.718 | 0.409 | 0.634 | 0.610 | 0.444 | 0.353 | 0.600 | 18/11/4/6 |
| PR | endocrine | xgboost |  | 0.668 | 0.480 | 0.576 | 0.493 | 0.308 | 0.250 | 0.400 | 17/12/6/4 |
| TERATOSCORE | teratogen | xgboost | yes | 0.880 | 0.878 | 0.700 | 0.674 | 0.847 | 0.847 | 0.847 | 11/11/11/61 |
| TERATOSCORE | teratogen | logreg |  | 0.810 | 0.828 | 0.658 | 0.586 | 0.786 | 0.809 | 0.764 | 9/13/17/55 |
| TERATOSCORE | teratogen | random_forest |  | 0.863 | 0.879 | 0.760 | 0.721 | 0.841 | 0.879 | 0.806 | 14/8/14/58 |
| CYP1A2_inhibition | cyp | xgboost | yes | 0.922 | 0.905 | 0.915 | 0.840 | 0.826 | 0.846 | 0.807 | 880/129/169/706 |
| CYP1A2_inhibition | cyp | logreg |  | 0.891 | 0.852 | 0.872 | 0.795 | 0.786 | 0.756 | 0.818 | 778/231/159/716 |
| CYP1A2_inhibition | cyp | random_forest |  | 0.918 | 0.900 | 0.912 | 0.837 | 0.823 | 0.840 | 0.807 | 875/134/169/706 |
| CYP3A4_inhibition | cyp | xgboost | yes | 0.834 | 0.865 | 0.896 | 0.807 | 0.788 | 0.767 | 0.810 | 820/201/155/661 |
| CYP3A4_inhibition | cyp | logreg |  | 0.766 | 0.817 | 0.855 | 0.769 | 0.760 | 0.681 | 0.862 | 691/330/113/703 |
| CYP3A4_inhibition | cyp | random_forest |  | 0.824 | 0.857 | 0.887 | 0.801 | 0.787 | 0.733 | 0.849 | 768/253/123/693 |
| CYP3A4_substrate | cyp | xgboost | yes | 0.653 | 0.581 | 0.640 | 0.595 | 0.574 | 0.492 | 0.690 | 30/30/13/29 |
| CYP3A4_substrate | cyp | logreg |  | 0.620 | 0.590 | 0.616 | 0.565 | 0.438 | 0.516 | 0.381 | 45/15/26/16 |
| CYP3A4_substrate | cyp | random_forest |  | 0.635 | 0.616 | 0.686 | 0.646 | 0.600 | 0.562 | 0.643 | 39/21/15/27 |

## 5. Extended benchmarks: all 3 BCF regression pairs

BCF is measured fish log10 bioconcentration factor (L/kg) from OPERA's curated `BCF_QR.sdf`. It is not a human body-burden endpoint.

| Endpoint | Model | Selected | Val RMSE | Test R2 | Test MAE | Test RMSE | Test Pearson | Test n |
|---|---|---|---:|---:|---:|---:|---:|---:|
| BCF | ridge | yes | 1.066 | 0.273 | 0.747 | 0.906 | 0.714 | 129 |
| BCF | random_forest |  | 1.470 | 0.226 | 0.824 | 0.935 | 0.746 | 129 |
| BCF | xgboost |  | 1.121 | 0.579 | 0.527 | 0.690 | 0.836 | 129 |

## 6. Data splits and leakage checks

Binary cells show `compounds (positive/negative)`; BCF cells show `compounds (mean logBCF)`. Every split is Bemis-Murcko scaffold-disjoint.

| Scope | Endpoint | Unique compounds | Scaffolds | Train | Validation | Test |
|---|---|---:|---:|---|---|---|
| core | NR-ER | 7,587 | 2,267 | 5,655 (531/4,036) | 966 (120/588) | 966 (114/606) |
| core | NR-ER-LBD | 7,587 | 2,267 | 5,655 (243/4,857) | 966 (55/762) | 966 (38/787) |
| core | NR-Aromatase | 7,587 | 2,267 | 5,655 (182/4,131) | 966 (55/611) | 966 (46/602) |
| extended | PR | 279 | 141 | 178 (63/115) | 62 (13/49) | 39 (10/29) |
| extended | TERATOSCORE | 695 | 320 | 506 (342/164) | 95 (63/32) | 94 (72/22) |
| extended | CYP1A2_inhibition | 12,548 | 7,483 | 8,782 (4,037/4,745) | 1,882 (909/973) | 1,884 (875/1,009) |
| extended | CYP3A4_inhibition | 12,295 | 7,378 | 8,574 (3,651/4,923) | 1,884 (639/1,245) | 1,837 (816/1,021) |
| extended | CYP3A4_substrate | 667 | 453 | 465 (259/206) | 100 (53/47) | 102 (42/60) |
| extended | BCF | 624 | 123 | 408 (mean 2.01) | 87 (mean 3.03) | 129 (mean 1.29) |

### Reload verification

Every saved `selected.joblib` was reloaded, the test set was re-scored, and the stored metrics were compared. The command is `teratogen-screen verify`; raw output is in `results/core_verification.json` and `results/modules/verification.json`.

| Endpoint | Reloaded model | Stored test metrics reproduced | Max pairwise scaffold overlap | Test n |
|---|---|---|---:|---:|
| NR-ER | xgboost | yes | 0 | 720 |
| NR-ER-LBD | random_forest | yes | 0 | 825 |
| NR-Aromatase | random_forest | yes | 0 | 648 |
| PR | logreg | yes | 0 | 39 |
| TERATOSCORE | xgboost | yes | 0 | 94 |
| CYP1A2_inhibition | xgboost | yes | 0 | 1,884 |
| CYP3A4_inhibition | xgboost | yes | 0 | 1,837 |
| CYP3A4_substrate | xgboost | yes | 0 | 102 |
| BCF | ridge | yes | 0 | 129 |

## 7. Fusion / composite screening benchmark

The composite index is an **unvalidated, unitless weighted sum** of module outputs. It is not a probability, not a female-specific or pregnancy-risk score, and not a safe-exposure determination. Body-fat columns are illustrative partition scenarios, not PBPK.

### Ranked screening output (smoke test, 7 compounds)

| Rank | Compound | Index | Band | Driver | Endocrine | Teratogen | BCF | CYP inhibition | Available components |
|---:|---|---:|---|---|---:|---:|---:|---:|---:|
| 1 | genistein | 0.764 | high | endocrine | 0.984 | 0.935 | 0.017 | 0.889 | 4 |
| 2 | bisphenol_A | 0.757 | high | teratogen | 0.959 | 0.998 | 0.074 | 0.569 | 4 |
| 3 | tamoxifen | 0.629 | moderate | teratogen | 0.684 | 0.988 | 0.102 | 0.238 | 4 |
| 4 | caffeine | 0.289 | low | endocrine | 0.592 | 0.166 | 0.021 | 0.199 | 4 |
| 5 | atrazine | 0.208 | low | teratogen | 0.150 | 0.220 | 0.007 | 0.768 | 4 |
| 6 | thalidomide | 0.119 | low | endocrine | 0.261 | 0.038 | 0.016 | 0.114 | 4 |
| 7 | aspirin | 0.091 | low | endocrine | 0.185 | 0.051 | 0.006 | 0.076 | 4 |

**Integrity check:** thalidomide, a known human teratogen, ranks low because the TERATOSCORE module measures a zebrafish developmental response. The index can miss real human hazards.

### Weight sensitivity

| Scheme | Spearman rho vs base | Kendall tau | Top-3 overlap | n scored |
|---|---:|---:|---:|---:|
| base | 1.000 | 1.000 | 3 | 7 |
| endocrine_heavy | 1.000 | 1.000 | 3 | 7 |
| teratogen_heavy | 0.964 | 0.905 | 3 | 7 |
| equal | 0.964 | 0.905 | 3 | 7 |

Seven compounds are a smoke test, not a ranking-stability benchmark. Re-check sensitivity on a larger screening set before relying on rank order.

## 8. Cross-endpoint SHAP attribution

Top-20 SHAP features per endpoint, aggregated across all nine endpoints. This is **model attribution, not a proven toxicophore list** and not causal evidence.

| Rank | Feature | Endpoints present | Mean normalised importance | Best rank |
|---:|---|---:|---:|---:|
| 1 | MolLogP | 9 | 0.970 | 1 |
| 2 | MolWt | 9 | 0.654 | 1 |
| 3 | TPSA | 9 | 0.287 | 2 |
| 4 | NumHAcceptors | 8 | 0.148 | 3 |
| 5 | morgan_1750 | 7 | 0.174 | 3 |
| 6 | morgan_0807 | 7 | 0.157 | 4 |
| 7 | NumHDonors | 5 | 0.152 | 9 |
| 8 | morgan_0001 | 5 | 0.134 | 10 |
| 9 | morgan_0389 | 5 | 0.108 | 8 |
| 10 | morgan_1873 | 4 | 0.257 | 3 |

The dominance of lipophilicity (MolLogP) and size (MolWt) is a warning that the models lean on generic physicochemical properties. Morgan bits remain unnamed substructures in this representation.

## 9. Where the benchmarks are weak

- **PR:** only 39 test compounds (10 positive); test AP 0.300 vs validation AP 0.737. Treat it as a feasibility result, not a usable PR classifier.
- **TERATOSCORE:** the test split is 72 positive / 22 negative (77% prevalence), so F1 and AP look high. It is a zebrafish proxy; thalidomide is not flagged.
- **CYP3A4 substrate:** test AP 0.581, clearly weaker than the two inhibition models. Do not read substrate and inhibition calls with the same confidence.
- **BCF:** the test split is shifted low (test mean 1.29 vs 2.01 train), so R2 0.273 understates the rank correlation (Pearson 0.714). Validation selected Ridge; XGBoost scored better on test, which is a split-sensitivity warning.
- **Fusion weights:** documented and fixed, not fitted. Sensitivity is measured on only seven compounds.
- **No human/mammalian DART classifier:** ToxRefDB v3.0 was inaccessible and the public v2.0 summary has no negatives.

## 10. Reproduce these benchmarks

From `C:\Project\EVSEL\baseline`:

```powershell
..\.venv\Scripts\teratogen-screen.exe verify
..\.venv\Scripts\teratogen-screen.exe report-benchmarks
```

`report-benchmarks` reads the existing metric, screening, sensitivity and SHAP artifacts; it does not retrain or re-score. Retrain with the commands in `README.md`.

## 11. Artifact index

| Artifact | Path |
|---|---|
| This consolidated report | `reports/benchmarks.md` |
| Flat all-model table (27 rows) | `baseline/results/benchmarks_all.csv` |
| Core metrics | `baseline/results/metrics_by_assay.csv` |
| Extended metrics | `baseline/results/modules/metrics_by_endpoint.csv` |
| Core reload verification | `baseline/results/core_verification.json` |
| Extended reload verification | `baseline/results/modules/verification.json` |
| Screening output | `baseline/results/screening.csv` |
| Weight sensitivity | `baseline/results/screening_weight_sensitivity.csv` |
| SHAP ranking | `baseline/results/toxicophore_ranking.csv` |
| Module report | `baseline/results/modules/module_report.md` |
| Narrative results | `reports/results.md` |
