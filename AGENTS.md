# AGENTS.md — notes for an AI coding agent

This file is a handoff for an AI agent (or developer) cloning this repo to work
on it. Read it before changing the demo or the models.

## What this project is

EVSEL Phase 1: a CPU-only screening pipeline that maps a SMILES string to
measured public toxicity endpoints and combines them into a documented,
**unvalidated composite screening index**.

There is a working local web demo (`teratogen-screen demo`) that runs the saved
models offline. The most likely task is **upgrading the UI without changing the
prediction semantics**.

## Read these first

- `README.md` — overview, scope, setup, exact reproduction commands.
- `reports/demo_guide.md` — live-presentation walkthrough and likely questions.
- `reports/benchmarks.md` — all 9 endpoints / 27 model-endpoint pairs, splits,
  verification, sensitivity, SHAP, caveats.
- `reports/results.md` and `reports/screening_results.md` — measured results and
  limitations.
- `baseline/results/benchmarks_all.csv` — flat 27-row benchmark table consumed
  by the demo.

## Setup and run

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r baseline\requirements.txt
Set-Location baseline
..\.venv\Scripts\python.exe -m pip install -e .
Set-Location ..
.\run_demo.bat
```

The browser opens at `http://127.0.0.1:8000`. Useful flags:
`--port 8010`, `--no-browser`, `--host`, `--regulatory <path>`.

Saved models, processed data and results are committed, so **do not retrain**
just to run or restyle the demo.

## Where the UI lives

The whole page is the `HTML` string in
`baseline/src/teratogen_screen/demo.py`. It contains inline CSS and vanilla JS
(no framework, no CDN, no build step).

Options for an upgrade:

1. Edit the `HTML` string in place (smallest change).
2. Move HTML/CSS/JS into `baseline/src/teratogen_screen/static/` and serve those
   files from `make_handler` / `DemoHandler` (keep it stdlib-only and offline).
3. Replace the frontend entirely, but keep calling the JSON API unchanged.

If you split files, remember the demo must still run offline via
`teratogen-screen demo` with no npm/Vite/Flask dependency.

## API contract (keep this stable)

The server is `http.server.ThreadingHTTPServer`; no Flask/FastAPI.

- `GET /` — the single-page UI.
- `GET /api/health` — `{ok, endpoints, models_loaded, examples, disclaimer}`.
- `GET /api/examples` — `{examples: [{name, smiles}]}` from
  `baseline/examples/example_input.csv`.
- `GET /api/benchmarks` — `{benchmarks: [...]}` selected model per endpoint,
  read from `baseline/results/benchmarks_all.csv`.
- `POST /api/predict` with `{"smiles": "...", "name": "..."}`.

Prediction response (abridged):

```json
{
  "ok": true,
  "valid": true,
  "input": {"name": "genistein", "smiles": "...", "standardized": "..."},
  "score": {
    "index": 0.764,
    "band": "high",
    "driver": "endocrine",
    "available_components": 4,
    "total_components": 4
  },
  "components": [
    {"key": "endocrine", "label": "Endocrine", "weight": 0.35,
     "value": 0.984, "detail": "...", "in_index": true}
  ],
  "endpoints": [
    {"key": "NR-ER", "label": "Estrogen receptor (NR-ER)",
     "group": "Core endocrine", "task": "binary", "value": 0.984,
     "threshold": 0.5, "call": "active", "model": "xgboost",
     "note": "...", "evidence": {"test_ap": 0.47, "test_roc_auc": 0.75,
     "test_n": 720, "prevalence": 0.158}}
  ],
  "regulatory": {"matched": true, "rfd": 0.05, "authority": "US EPA IRIS", "...": "..."},
  "missing_modules": [],
  "disclaimer": "..."
}
```

For an invalid SMILES the server returns HTTP 200 with `valid: false`, `score`
values `null`, `band: "unknown"`, and every endpoint `call: "unknown"`. It must
never return a numeric prediction for an unparseable structure.

## Prediction path — do not fork it

`DemoScorer.score` calls `fusion.score_frame(...)`, which is the **same function**
used by the batch `screen` command. If you need new fields, add them in
`score_frame` and both paths stay consistent.

- Core models: `baseline/models/<assay>/selected.joblib` via
  `modeling.predict_dataframe`.
- Extended models: `baseline/models/modules/<endpoint>/selected.joblib` via
  `extended.predict_bundle`.
- Fusion, bands, driver, components: `fusion.add_fusion` / `fusion.score_frame`.
- RfD context: `reports/regulatory_context.csv` via
  `fusion.merge_regulatory_context` (context only).

If you change any prediction code, verify consistency:

```powershell
Set-Location baseline
..\.venv\Scripts\teratogen-screen.exe screen --input examples\example_input.csv `
  --output results\screening.csv --regulatory ..\reports\regulatory_context.csv
..\.venv\Scripts\teratogen-screen.exe verify
```

Genistein should still score index `0.764`, band `high`, driver `endocrine`.

## Guardrails (frozen — do not weaken in a redesign)

- **Composite index is not a risk score.** It is unitless, not a probability,
  and not a validated female-specific or pregnancy-risk score.
- A low index is **not evidence of safety**.
- **TERATOSCORE is a zebrafish 144 hpf proxy**, not human teratogenicity.
- **BCF is fish log10 bioconcentration** (L/kg), not human body burden/PBPK.
- **CYP inhibition and CYP3A4 substrate stay separate**; never merge or
  relabel substrate as inhibition.
- RfD/NOAEL values are **external context only**; never compare the unitless
  index numerically with an RfD or present it as a safe dose.
- Invalid SMILES are rejected before scoring — never silently impute or score.
- Keep the disclaimer visible on any prediction view.

Keep the wording in `fusion.DISCLAIMER`, the per-endpoint `note` fields, and the
`reports/` caveats intact unless the project owner asks for a change.

## Known honest limitations (surface them, don't hide them)

- Thalidomide scores low (`0.119`, band `low`) despite being a known human
  teratogen — the zebrafish proxy cannot represent all human mechanisms. This is
  a deliberate, visible failure case.
- PR is weak: 39 test compounds, 10 positive, test AP ~0.30.
- CYP3A4 substrate is moderate: test AP ~0.58.
- No validated human/mammalian DART dataset and no sex-specific/pregnancy
  outcome dataset were available in this workspace.

## Conventions

- Windows/PowerShell is the primary environment; Python 3.10+ (tested on 3.12).
- CPU-only, offline, stdlib-only for the demo server; no CDN or external assets.
- Model/data paths are relative to `baseline/` when running the CLI.
- `teratogen-screen` is the console entry point; equivalent module path is
  `python -m teratogen_screen` if installed editable.
- Do not commit `.venv/` or `upstream/` (already in `.gitignore`).

## Quick UI checklist before you push

1. `teratogen-screen demo --no-browser --port 8766` starts.
2. Page auto-loads genistein with index `0.764`, band `high`.
3. Try `not_a_smiles` → rejected, no numeric score, calls `unknown`.
4. The nine endpoint rows, the separate substrate card, and the held-out test
   evidence all still render.
5. Disclaimer is visible in the result view.
6. `reports/benchmarks.md` numbers still match `results/benchmarks_all.csv`.
