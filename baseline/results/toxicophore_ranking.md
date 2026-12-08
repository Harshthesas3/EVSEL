# Ranked SHAP features (model-attribution shortlist)

**Not a proven toxicophore list.** Features are ranked by how often they appear near the top of an endpoint's SHAP table and by their normalised mean absolute SHAP value. Morgan bits are unnamed substructures unless a separate bit-to-substructure analysis is run.

| Rank | Feature | Endpoints | Mean normalised importance | Best rank |
|---:|---|---:|---:|---:|
| 1 | `MolLogP` | 9 | 0.970 | 1 |
| 2 | `MolWt` | 9 | 0.654 | 1 |
| 3 | `TPSA` | 9 | 0.287 | 2 |
| 4 | `NumHAcceptors` | 8 | 0.148 | 3 |
| 5 | `morgan_1750` | 7 | 0.174 | 3 |
| 6 | `morgan_0807` | 7 | 0.157 | 4 |
| 7 | `NumHDonors` | 5 | 0.152 | 9 |
| 8 | `morgan_0001` | 5 | 0.134 | 10 |
| 9 | `morgan_0389` | 5 | 0.108 | 8 |
| 10 | `morgan_1873` | 4 | 0.257 | 3 |
| 11 | `morgan_1152` | 4 | 0.248 | 4 |
| 12 | `morgan_1060` | 4 | 0.218 | 6 |
| 13 | `morgan_0080` | 4 | 0.182 | 4 |
| 14 | `morgan_1057` | 4 | 0.179 | 3 |
| 15 | `morgan_0926` | 4 | 0.176 | 5 |
| 16 | `morgan_0875` | 4 | 0.174 | 5 |
| 17 | `morgan_1917` | 4 | 0.126 | 7 |
| 18 | `morgan_1602` | 3 | 0.498 | 3 |
| 19 | `morgan_0519` | 3 | 0.376 | 4 |
| 20 | `morgan_0745` | 3 | 0.373 | 5 |
| 21 | `morgan_1313` | 3 | 0.278 | 7 |
| 22 | `morgan_0932` | 3 | 0.211 | 9 |
| 23 | `morgan_0366` | 3 | 0.125 | 8 |
| 24 | `morgan_0378` | 3 | 0.097 | 9 |
| 25 | `morgan_1274` | 2 | 0.523 | 2 |
| 26 | `morgan_1603` | 2 | 0.271 | 3 |
| 27 | `morgan_0881` | 2 | 0.226 | 4 |
| 28 | `morgan_1019` | 2 | 0.213 | 7 |
| 29 | `morgan_1145` | 2 | 0.202 | 6 |
| 30 | `morgan_0695` | 2 | 0.176 | 14 |

Source tables: `results/shap/<assay>/shap_top_features.csv` and `results/modules/shap/<endpoint>/shap_top_features.csv`.

