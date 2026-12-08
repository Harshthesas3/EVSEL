# Live demo guide

This is the presentation flow for the interactive model. It needs no slides:
the audience watches real predictions come out of the saved models.

## Start it

Double-click `run_demo.bat` at the project root, or run:

```powershell
Set-Location C:\Project\EVSEL\baseline
..\.venv\Scripts\teratogen-screen.exe demo
```

The browser opens at `http://127.0.0.1:8000`. The terminal must stay open.
Everything runs locally; nothing is uploaded.

If port 8000 is busy:

```powershell
..\.venv\Scripts\teratogen-screen.exe demo --port 8010
```

## 4-minute walkthrough

### 1. Start with genistein (already loaded)

- Index **0.764**, band **high**, dominant driver **endocrine**.
- Point at the component cards: endocrine **0.984**, developmental proxy **0.935**,
  BCF **0.017**, CYP inhibition **0.889**.
- The individual endpoint table shows NR-ER **98.4%**, PR **73.2%**,
  TERATOSCORE **93.5%**.
- Say: *"These are probabilities for measured public endpoints, not a diagnosis."*

### 2. Try bisphenol A

Click the **bisphenol A** chip.

- Index **0.757**, high; dominant driver becomes **teratogen**.
- Scroll to regulatory context: EPA IRIS RfD **0.05 mg/kg-day**, oral chronic.
- Say: *"The RfD is shown as external context. I do not compare it numerically
  with the unitless index, because that would be invalid."*

### 3. Try thalidomide — the honest failure case

Click **thalidomide**.

- Index **0.119**, band **low**.
- This is the most important slide-free moment: a known human teratogen is not
  flagged.
- Say: *"The developmental model is a zebrafish assay proxy, not human
  teratogenicity. This is exactly why the index is a prioritisation heuristic,
  not a safety filter. The failure is visible, not hidden."*

### 4. Show the guardrail

Replace the SMILES with `not_a_smiles` and click **Run model**.

- The app rejects it and produces no prediction.
- Say: *"Invalid structures are never silently scored."*

### 5. Show the benchmark evidence

Click **Show held-out test performance**.

- The table shows the selected model per endpoint with test AP, ROC-AUC,
  balanced accuracy/R², and test n.
- The summary above it: **9 endpoints, 27 model-endpoint pairs, 0 scaffold
  overlaps**.
- Say: *"Models and thresholds were chosen on validation only. The test split
  was scored once."*

## Questions the audience may ask

**"Is this a validated female-risk score?"**
No. There is no validated sex-specific or pregnancy outcome dataset in this
work. The composite index is a documented weighted sum of measured-endpoint
model outputs. It is unitless, not a probability, and not a safety decision.

**"Why is the index high for genistein?"**
Genistein is a known phytoestrogen and scores high on the endocrine models. That
is a consistency check, not proof of human harm at any particular dose.

**"Why is thalidomide low if it is a teratogen?"**
The developmental model measures a zebrafish 144 hpf assay response. It cannot
represent all human developmental mechanisms. The low score demonstrates the
proxy's limitation and is reported prominently.

**"Which result is weakest?"**
PR: only 39 test compounds (10 positive), test AP 0.300. The CYP3A4 substrate
model is also weaker (test AP 0.581). Both are labelled in the app.

**"Can it screen many chemicals at once?"**
Yes, from the command line:

```powershell
..\.venv\Scripts\teratogen-screen.exe screen --input examples\example_input.csv --output results\demo_screening.csv
```

That writes a ranked CSV plus `results/screening_report.md`. The web page is the
single-molecule view of the same code path.

**"How do I know the saved models still work?"**
Run:

```powershell
..\.venv\Scripts\teratogen-screen.exe verify
```

It reloads every saved model, re-scores the test split, and confirms the stored
metrics and zero scaffold overlap.

## What not to say

- Do not call the index a **female-risk score**, **pregnancy-risk score**, or
  **probability**.
- Do not say a low score means a chemical is **safe**.
- Do not say the model predicts **human teratogenicity**; it uses a zebrafish
  proxy.
- Do not compare the unitless index numerically with an RfD.

## Backup if the browser or port fails

The batch path produces the same predictions:

```powershell
Set-Location C:\Project\EVSEL\baseline
..\.venv\Scripts\teratogen-screen.exe screen --input examples\example_input.csv --output results\demo_screening.csv --regulatory ..\reports\regulatory_context.csv
notepad results\screening_report.md
```

Full benchmark evidence is in `reports/benchmarks.md`.
