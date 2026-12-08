# EVSEL - Phase 1 teratogen-exclusion screening pipeline

Reproducible, CPU-only implementation of the deck
`EL_Phase1_Teratogen_Exclusion_ML.pptx` (slides 7-11). SMILES are standardised
and featurised with Morgan fingerprints + physicochemical descriptors, then used
to predict measured public endpoints for four modules:

1. **Endocrine:** Tox21 NR-ER, NR-ER-LBD, NR-Aromatase, plus ToxCast PR.
2. **Teratogen proxy:** ToxCast zebrafish 144 hpf TERATOSCORE (not human
   teratogenicity).
3. **Bioaccumulation:** measured fish logBCF from OPERA's curated BCF data.
4. **CYP metabolism:** CYP1A2 inhibition, CYP3A4 inhibition, CYP3A4 substrate
   (inhibition and substrate stay separate).

The modules are combined into a documented, **unvalidated composite screening
index** with weight-sensitivity analysis, SHAP maps, and an RfD context table.

## Scope and guardrails

- Core labels are Tox21 **in-vitro assay activity**. PR and TERATOSCORE are
  ToxCast assay hits; TERATOSCORE is a **zebrafish developmental proxy**, not
  human or mammalian teratogenicity.
- BCF is a **fish** bioconcentration endpoint. Body-fat columns are illustrative
  partition scenarios, **not PBPK and not human body burden**.
- CYP inhibition and substrate are separate endpoints and are never merged.
- The composite screening index is a **unitless prioritisation heuristic**, not
  a validated female-specific or pregnancy-risk score, not a probability, and
  not a safe-exposure determination.
- Missing labels stay missing per endpoint; no imputation as inactive.
- RfD/NOAEL values are reported as **context only**
  (`reports/regulatory_context.md`); they are never fused with model
  probabilities into an exposure claim.
- The deck was read locally. It was not uploaded to any third-party service.

## Live model demo

Double-click `run_demo.bat` at the project root, or run:

```powershell
Set-Location C:\Project\EVSEL\baseline
..\.venv\Scripts\teratogen-screen.exe demo
```

The browser opens at `http://127.0.0.1:8000`. Type a SMILES string or click an
example. The page scores it with the saved models and the same fusion code path
as `screen`, then shows the endpoint probabilities, fish BCF estimate, composite
index, regulatory context and held-out test evidence. It runs offline.

- Different port: `teratogen-screen demo --port 8010`
- No browser: `teratogen-screen demo --no-browser`
- Presentation walkthrough and likely questions: `reports/demo_guide.md`

## Results at a glance

**All benchmarks in one place:** `reports/benchmarks.md` shows all 9 endpoints and
all 27 model-endpoint pairs (not only the selected models), plus splits, reload
verification, fusion/screening, weight sensitivity and SHAP. The same table is
machine-readable in `baseline/results/benchmarks_all.csv`; regenerate both with
`teratogen-screen report-benchmarks`.

Scaffold-disjoint held-out test sets (zero scaffold overlap with train):

### Core endocrine baseline

| Assay | Selected model | Test AP | Test BA | Test F1 | Pos/Neg |
|---|---|---:|---:|---:|---|
| NR-ER | XGBoost | 0.471 | 0.699 | 0.448 | 114/606 |
| NR-ER-LBD | Random Forest | 0.485 | 0.752 | 0.296 | 38/787 |
| NR-Aromatase | Random Forest | 0.329 | 0.731 | 0.388 | 46/602 |

### Extended modules

| Endpoint | Selected model | Test metric | Pos/Neg |
|---|---|---|---|
| PR | Logistic regression | AP 0.300, BA 0.545, F1 0.348 | 10/29 |
| TERATOSCORE | XGBoost | AP 0.878, BA 0.674, F1 0.847 | 72/22 |
| CYP1A2 inhibition | XGBoost | AP 0.905, BA 0.840, F1 0.826 | 875/1,009 |
| CYP3A4 inhibition | XGBoost | AP 0.865, BA 0.807, F1 0.788 | 816/1,021 |
| CYP3A4 substrate | XGBoost | AP 0.581, BA 0.595, F1 0.574 | 42/60 |
| BCF (regression) | Ridge | R2 0.273, MAE 0.747, RMSE 0.906, Pearson 0.714 | n=129 |

The PR test set is tiny and split-sensitive; the BCF test split is shifted to
lower logBCF values. See `reports/results.md` and
`baseline/results/modules/module_report.md` for the honest read.

### Example screening (7 compounds)

| Rank | Compound | Index | Band | Dominant driver |
|---:|---|---:|---|---|
| 1 | genistein | 0.764 | high | endocrine |
| 2 | bisphenol_A | 0.757 | high | teratogen |
| 3 | tamoxifen | 0.629 | moderate | teratogen |
| 4 | caffeine | 0.289 | low | endocrine |
| 5 | atrazine | 0.208 | low | teratogen |
| 6 | thalidomide | 0.119 | low | endocrine |
| 7 | aspirin | 0.091 | low | endocrine |

**Thalidomide ranks low.** A known human teratogen is not rescued by the
zebrafish TERATOSCORE proxy, which is exactly why the index is not a safety
filter.

## Clone and run

If you are an AI agent or a developer upgrading the UI, read `AGENTS.md` first:
it documents the API contract, where the UI lives, the prediction path and the
guardrails that must not change.

The saved models, processed data and results are committed, so a fresh clone can
run the demo without retraining:

```powershell
git clone https://github.com/Harshthesas3/EVSEL.git
Set-Location EVSEL
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r baseline\requirements.txt
Set-Location baseline
..\.venv\Scripts\python.exe -m pip install -e .
Set-Location ..
.\run_demo.bat
```

The `upstream/` OPERA archive is not committed (it contains third-party files
over GitHub's size limit). `teratogen-screen download-modules` fetches it on
demand if you want to rebuild the BCF data.

## Reproduction (exact commands, PowerShell, Windows)

```powershell
Set-Location EVSEL
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r baseline\requirements.txt
Set-Location baseline
..\.venv\Scripts\python.exe -m pip install -e .
```

### Core Tox21 baseline

```powershell
# 1. Download the public Tox21 CSV (~120 KB)
..\.venv\Scripts\teratogen-screen.exe download

# 2. Standardize, deduplicate, scaffold-split
..\.venv\Scripts\teratogen-screen.exe prepare

# 3. Train 3 assays x 3 models, evaluate, write SHAP + report
..\.venv\Scripts\teratogen-screen.exe train --seed 42 --shap-samples 120

# 4. (optional) Recompute only the SHAP artifacts
..\.venv\Scripts\teratogen-screen.exe explain --seed 42 --shap-samples 120

# 5. Batch scoring smoke test
..\.venv\Scripts\teratogen-screen.exe predict --input examples\example_input.csv --output results\example_predictions.csv
```

### Extended modules (PR, TERATOSCORE, BCF, CYP)

```powershell
# 1. Download ToxCast, TDC CYP files, and OPERA's BCF_QR.sdf (~91 MB total)
#    Files already present are kept unless --force is passed.
..\.venv\Scripts\teratogen-screen.exe download-modules

# 2. Standardize, deduplicate, scaffold-split each endpoint
..\.venv\Scripts\teratogen-screen.exe prepare-modules

# 3. Train 6 endpoints x 3 models, evaluate, write SHAP + module report
..\.venv\Scripts\teratogen-screen.exe train-modules --seed 42 --shap-samples 120

# 4. (optional) Rebuild the report or recompute SHAP from saved models
..\.venv\Scripts\teratogen-screen.exe report-modules
..\.venv\Scripts\teratogen-screen.exe explain-modules --seed 42 --shap-samples 120

# 5. Score compounds, fuse modules, rank, and attach RfD context
..\.venv\Scripts\teratogen-screen.exe screen --input examples\example_input.csv --output results\screening.csv --regulatory ..\reports\regulatory_context.csv

# 6. Rank cross-endpoint SHAP features (attribution shortlist, not proof)
..\.venv\Scripts\teratogen-screen.exe rank-toxicophores

# 7. Reload every saved model, confirm stored test metrics and zero overlap
..\.venv\Scripts\teratogen-screen.exe verify

# 8. Build the consolidated all-benchmarks report + flat 27-row CSV
..\.venv\Scripts\teratogen-screen.exe report-benchmarks
```

`screen` writes `results/screening.csv`, `results/screening_report.md`, and
`results/screening_weight_sensitivity.csv`. It renormalises weights over
available components and marks invalid SMILES as `unknown` rather than scoring
them.

## Preflight checks that the saved models reload

```powershell
Set-Location C:\Project\EVSEL\baseline
..\.venv\Scripts\teratogen-screen.exe verify
```

`verify` reloads every `selected.joblib`, re-scores the saved test split, and
compares the recomputed metrics with the stored values. It also re-checks every
pairwise scaffold overlap and the invalid-SMILES guardrail. Results are written
to `baseline/results/core_verification.json` and
`baseline/results/modules/verification.json`; all recomputed test metrics match
the stored values exactly, and all pairwise scaffold overlaps are zero.

## Layout

```
EL_Phase1_Teratogen_Exclusion_ML.pptx   source deck (read locally)
deck_text.txt                            extracted slide text
extract_deck.py                          local PPTX text extractor
run_demo.bat                             one-click launch for the live demo
AGENTS.md                                handoff notes for an AI coding agent
baseline/
  pyproject.toml, requirements.txt
  src/teratogen_screen/
    data.py, features.py, modeling.py, explain.py   core Tox21 baseline
    extended.py                                     PR/TERATOSCORE/BCF/CYP
    fusion.py                                       weighted screening index
    demo.py                                         local interactive web demo
    cli.py                                          all commands
  data/raw/tox21.csv.gz                  raw Tox21
  data/raw/tdc/toxcast.csv               ToxCast PR + TERATOSCORE source
  data/raw/tdc/CYP*.csv                  TDC CYP endpoints
  data/raw/opera/BCF_QR.sdf              measured fish logBCF
  data/processed/tox21_clean.csv         core standardized/split dataset
  data/processed/modules/<endpoint>.csv  module standardized/split datasets
  models/<assay>/                        core models
  models/modules/<endpoint>/             module models
  results/                               core metrics, predictions, SHAP, run report
  results/modules/                       module metrics, SHAP, module report, verification
  results/benchmarks_all.csv             flat 27-row all-model benchmark table
  results/core_verification.json         core reload/scaffold/invalid-SMILES checks
  results/screening*.csv/.md             fused screening output + sensitivity
  results/toxicophore_ranking.csv/.md     cross-endpoint SHAP attribution shortlist
  examples/example_input.csv             7-compound scoring smoke test
reports/
  benchmarks.md                          consolidated all-benchmark report (generated)
  demo_guide.md                          live-presentation walkthrough and Q&A
  deck_requirements.md                   slide-by-slide support/gap matrix
  candidate_comparison.md                repo/licence/endpoint comparison
  results.md                             measured results and caveats
  screening_results.md                   composite screening output and caveats
  regulatory_context.csv/.md             EPA IRIS RfD context only
upstream/                                not committed; fetched by download-modules
```

## Provenance and licenses

- **Tox21 / ToxCast:** public-domain U.S. EPA measurements. Core CSV from
  DeepChem/MoleculeNet (MIT code); ToxCast table from TDC Dataverse file
  `4259613`.
- **TDC CYP:** `CYP1A2_Veith` (`4259573`), `CYP3A4_Veith` (`4259582`),
  `CYP3A4_Substrate_CarbonMangels` (`4259581`). TDC code is MIT; dataset terms
  follow the upstream public sources.
- **OPERA:** MIT repository. `BCF_QR.sdf` supplies measured fish logBCF labels;
  no OPERA predictor output is reported as measured data.
- **ChEMBL:** CC BY-SA 4.0. PR activities were downloaded for feasibility only;
  only 68 inactive compounds at pChEMBL <= 5 made a balanced classifier
  infeasible, so no ChEMBL rows were used in training.
- **ToxRefDB:** v3.0 access blocked (Clowder API 401); public v2.0 summary has
  only effect-positive developmental/reproductive chemicals, so it was not used
  for a binary classifier.
- Environment recorded in `baseline/results/run_summary.json` and
  `baseline/results/modules/run_summary.json`: Python 3.12.10, rdkit 2026.9.3,
  scikit-learn 1.9.1, xgboost 3.4.1, shap 0.54.1, numpy 2.5.5, pandas 3.1.2.

## Known gaps

- No human/mammalian developmental toxicity classifier; TERATOSCORE is a
  zebrafish proxy, and ToxRefDB could not supply a trainable binary dataset.
- No validated female-specific or pregnancy-risk score; the composite index is
  a heuristic.
- No demonstration that current regulatory limits understate female risk.
- No PBPK; body-fat scenarios are illustrative only.
- No CYP1A2 substrate dataset; only CYP1A2 inhibition is modelled.
- No GNN; the CPU modules, fusion, SHAP and report are the verified deliverable.
- CERAPP/OPERA ER predictions were not run; they would be reference predictions,
  not measured labels.
