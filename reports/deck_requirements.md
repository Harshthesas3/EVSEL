# Deck requirements extracted from slides 7-11

Source: `EL_Phase1_Teratogen_Exclusion_ML.pptx` (15 slides). The deck was read
locally by extracting `ppt/slides/slideN.xml` text; it was not uploaded to any
third-party service.

## Slide 7 - Objectives

- Collect public toxicology data relevant to female biology: Tox21, CERAPP,
  ToxRefDB, ChEMBL; convert SMILES to numerical features; filter for female
  hormones, pregnancy pathways, and liver enzymes.
- Build models for bioaccumulation in body fat, hormone disruption, and harm to
  female organs / fetal development.
- Compare model outputs with regulatory limits (e.g., EPA RfD) to flag limits
  that may understate female risk.
- Deliver an open, reproducible, sex-aware screening pipeline.

## Slide 8 - Methodology

- Quantitative in-silico QSAR/ML study; no human or animal experiments.
- Data: Tox21/ToxCast (ER, PR, aromatase), CERAPP (32,464 chemicals),
  ToxRefDB (reproductive/developmental), ChEMBL/PubChem (ESR1, CYP450).
- Features: standardized SMILES; ECFP4 2,048-bit fingerprints; LogP, TPSA,
  molecular weight, H-bond donors/acceptors.
- Imbalance handling: class weights or SMOTE.
- Scaffold split; report PR-AUC, balanced accuracy, F1; SHAP.
- Compare predicted risk with published limits.
- Tools: Python, RDKit, pandas, scikit-learn, XGBoost, SHAP, optional PyTorch
  Geometric.

## Slide 9 - Workflow

1. Literature review and thresholds.
2. Data collection from Tox21, CERAPP, ToxRefDB, ChEMBL.
3. Cleaning: canonical SMILES, remove salts and duplicates.
4. Feature engineering: ECFP4 + physicochemical descriptors.
5. Split and balance: scaffold split, class weights/SMOTE.
6. Model training: Random Forest, XGBoost, GNN.
7. Evaluation: PR-AUC, balanced accuracy, F1.
8. Explainability: SHAP, toxicophore highlights.
9. Compare with regulatory limits; flag understated female risk; report.
10. Loop back to tune features/hyperparameters if performance is unacceptable.

## Slide 10 - Three modules and fusion

- **Module 1 - endocrine/teratogen classifier:** ER-alpha / PR / aromatase
  active vs inactive; Random Forest, XGBoost, GNN.
- **Module 2 - bioaccumulation regressor:** logBCF / logKow; scenarios with
  lower vs higher body-fat fraction.
- **Module 3 - CYP metabolism classifier:** substrate/inhibitor profile;
  CYP3A4 (higher in women) vs CYP1A2 (higher in men).
- **Fusion:** weighted female-risk score from the three module outputs.
- **Output:** risk class + SHAP map + comparison with regulatory limits.

## Slide 11 - Proposed outcomes

- Working classifier for ER-related and teratogenic endpoints, reported with
  PR-AUC, balanced accuracy, F1.
- Female-risk scores.
- Ranked toxicophores.
- Chemicals whose current limits may understate female risk.
- Future: sex-specific PBPK, more CYP isoforms, placental transfer, external
  validation, web tool.

## What this implementation does and does not claim

| Deck item | Status in this workspace |
|---|---|
| Measured Tox21 NR-ER, NR-ER-LBD, NR-Aromatase activity | **Implemented and evaluated** on a scaffold-disjoint split. |
| Progesterone receptor (PR) | **Implemented** from ToxCast `NVS_NR_hPR` (279 compounds, 10 positive in test). Small-sample caveat is explicit. |
| Teratogen / developmental classifier | **Implemented as a proxy** from ToxCast `NHEERL_ZF_144hpf_TERATOSCORE_up` (695 compounds). Zebrafish, not human/mammalian teratogenicity. |
| ToxRefDB developmental/reproductive labels | **Not used.** v3.0 access was blocked (Clowder API 401); the public v2.0 summary contains only effect-positive chemicals, so it cannot train a binary classifier. |
| ECFP4-equivalent 2,048-bit Morgan fingerprint + MW/LogP/TPSA/HBD/HBA | **Implemented.** |
| Class-weighted Random Forest, XGBoost, simple baseline | **Implemented.** SMOTE was not used; class weights were. |
| PR-AUC / average precision, balanced accuracy, F1, class counts, confusion matrices | **Implemented per endpoint, per split.** |
| Scaffold-disjoint train/validation/test | **Implemented and checked**; zero overlap for all endpoints. |
| Missing labels kept missing | **Implemented**; per-endpoint missing labels are excluded, never imputed as inactive. |
| Duplicate/conflicting-label handling | **Implemented**; conflicting duplicates are dropped for that endpoint and counted. |
| Bioaccumulation (logBCF) regressor | **Implemented** from OPERA `BCF_QR.sdf` measured fish logBCF (624 compounds). |
| Lower/higher body-fat scenarios | **Implemented as illustrative partition offsets**, explicitly not PBPK and not human body burden. |
| CYP3A4 vs CYP1A2 inhibition | **Implemented** from TDC Veith datasets. |
| CYP3A4 substrate | **Implemented** from TDC Carbon-Mangels; weaker than inhibition and reported separately. |
| CYP1A2 substrate | **Gap:** no TDC dataset. Inhibitor and substrate are never merged. |
| Weighted fusion / "female-risk score" | **Implemented as a documented composite screening index.** It is not a validated female-specific or pregnancy-risk score. Four weight schemes plus rank-sensitivity are reported. |
| Risk class + SHAP map + regulatory comparison | **Implemented:** low/moderate/high screening bands, SHAP for every module, and a context-only RfD table. |
| SHAP | **Implemented** for all six extended modules plus the three core assays; model attributions, not proven toxicophores. |
| Regulatory RfD/NOAEL comparison | **Context only.** Values are reported with units/route/duration. No index value is compared numerically to an RfD, and no "understated female risk" claim is made. |
| CERAPP / OPERA ER predictions | **Not run.** OPERA's BCF measurements were used as labels; its predictor was not executed. CERAPP predictions would be reference predictions, not measured labels. |
| GNN | **Deferred.** The CPU modules, fusion, SHAP and report are verified; a GNN is optional in the deck. |
| Female-risk score / pregnancy-risk score | **Not validated.** No sex-specific or pregnancy outcome dataset was available. The composite index is a heuristic, not a validated risk score. |
| Toxicophore maps | **Ranked attribution shortlist implemented, not claimed as proof.** `rank-toxicophores` aggregates top SHAP features across all nine endpoints; MolLogP and MolWt dominate. SHAP identifies model features/bits, not causal toxicophores. |

## How the slides map to artifacts

| Slide | Artifact |
|---|---|
| Working interactive model (live demo) | `baseline/src/teratogen_screen/demo.py`, `run_demo.bat`, `reports/demo_guide.md` |
| All slides - benchmark evidence | `reports/benchmarks.md` (all 27 model pairs), `baseline/results/benchmarks_all.csv` |
| 7 Objectives / data collection | `baseline/src/teratogen_screen/extended.py`, `baseline/data/processed/modules/`, `baseline/data/processed/modules/modules_summary.json` |
| 8 Methodology | `baseline/src/teratogen_screen/features.py`, `modeling.py`, `extended.py`; `reports/results.md` |
| 9 Workflow | `prepare` / `prepare-modules` -> `train` / `train-modules` -> `explain` / `explain-modules` -> `screen` |
| 10 Three modules + fusion | `baseline/src/teratogen_screen/fusion.py`, `baseline/results/screening.csv`, `screening_report.md` |
| 11 Outcomes | `baseline/results/modules/module_report.md`, `baseline/results/screening_report.md`, `reports/results.md` |
