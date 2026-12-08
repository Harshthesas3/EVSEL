# Regulatory context (not a risk or safe-exposure determination)

Source: US EPA IRIS. Values were read from the IRIS RfD toxicity-value table and
chemical landing pages on 2026-12-04. Machine-readable copy:
`reports/regulatory_context.csv`.

| Chemical | CASRN | Value | Route | Duration | POD | Critical effect | UF |
|---|---|---|---|---|---|---|---|
| Bisphenol A | 80-05-7 | RfD 0.05 mg/kg-day | oral | chronic | LOAEL 50 mg/kg-day | Reduced mean body weight (rat chronic oral bioassay) | 1000 |
| Atrazine | 1912-24-9 | RfD 0.035 mg/kg-day | oral | chronic | NOAEL 3.5 mg/kg-day | Decreased body weight gain in adult rats; supporting developmental studies | 100 |
| Genistein | 446-72-0 | No IRIS RfD identified | oral | chronic | — | — | — |

## How this may and may not be used

- These values are **screening-level noncancer toxicity values for oral chronic
  exposure**. They are reported with units, route and duration so they cannot be
  mistaken for an inhalation value, an acute value, or a cancer slope factor.
- An RfD is derived from an apical effect in an animal study (body weight), with
  uncertainty factors applied. It is **not** derived from estrogen-receptor
  binding, aromatase inhibition, or any in-vitro Tox21 assay.
- The model outputs in `baseline/` are **probabilities of measured assay
  activity** plus a unitless composite screening index. They have no dose
  dimension. Dividing, multiplying, or ranking an RfD by an assay probability or
  a screening index is not a valid exposure assessment.
- Therefore this project does **not** produce a "safe dose", a "female-specific
  limit", or a claim that a current limit understates risk. The deck's proposed
  regulatory comparison (slide 7 and slide 9 step 9) remains an explicit gap:
  it needs measured exposure data, a validated sex-specific dosimetry model, and
  an independently validated outcome, none of which are present here.
- Atrazine's IRIS entry is preserved for pesticide chemicals that EPA announced
  in 2004 would not be reassessed by IRIS; this is noted rather than treated as
  a current review.
- Genistein appears in the example input file. No IRIS RfD row was found for it
  during this search. Absence of a value is **not** evidence of safety.

## What would be needed before any regulatory claim

1. Measured or modelled external exposure (mg/kg-day) per chemical and scenario.
2. A validated PBPK/sex-specific dosimetry model, or measured biomonitoring.
3. A validated apical outcome (e.g. developmental or reproductive endpoint) with
   sex-stratified labels — not an in-vitro receptor assay.
4. Prospective external validation and a pre-registered decision rule.

None of items 1-4 exist in this workspace, so no regulatory claim is made.
