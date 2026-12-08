# Composite screening output (deck slide 10-11)

Generated from `baseline/examples/example_input.csv` with the verified core and
module models (seed 42). Full machine-readable output:
`baseline/results/screening.csv`; full report:
`baseline/results/screening_report.md`; sensitivity:
`baseline/results/screening_weight_sensitivity.csv`. All model benchmarks,
including screening and sensitivity, are consolidated in
`reports/benchmarks.md`.

## What the score is

A documented weighted sum of four module components:

| Component | Weight | Definition |
|---|---:|---|
| Endocrine | 0.35 | maximum predicted probability across NR-ER, NR-ER-LBD, NR-Aromatase and PR |
| Teratogen | 0.35 | ToxCast zebrafish TERATOSCORE probability |
| BCF | 0.20 | fish logBCF mapped to 0-1, midpoint log10BCF = 3.0 |
| CYP inhibition | 0.10 | maximum of CYP1A2 and CYP3A4 inhibition probabilities |

CYP3A4 substrate is reported separately and is not folded into the index.

**This is not a validated female-specific or pregnancy-risk score.** It is a
unitless prioritisation heuristic. The weights are a project decision, not a
fitted or validated quantity.

## Ranked example output

| Rank | Compound | Index | Band | Dominant driver | Endocrine | Teratogen | BCF | CYP inhibition |
|---:|---|---:|---|---|---:|---:|---:|---:|
| 1 | genistein | 0.764 | high | endocrine | 0.984 | 0.935 | 0.017 | 0.889 |
| 2 | bisphenol_A | 0.757 | high | teratogen | 0.959 | 0.998 | 0.074 | 0.569 |
| 3 | tamoxifen | 0.629 | moderate | teratogen | 0.684 | 0.988 | 0.102 | 0.238 |
| 4 | caffeine | 0.289 | low | endocrine | 0.592 | 0.166 | 0.021 | 0.199 |
| 5 | atrazine | 0.208 | low | teratogen | 0.150 | 0.220 | 0.007 | 0.768 |
| 6 | thalidomide | 0.119 | low | endocrine | 0.261 | 0.038 | 0.016 | 0.114 |
| 7 | aspirin | 0.091 | low | endocrine | 0.185 | 0.051 | 0.006 | 0.076 |

## Weight sensitivity

| Scheme | Spearman rho vs base | Kendall tau | Top-3 overlap |
|---|---:|---:|---:|
| base | 1.000 | 1.000 | 3 |
| endocrine_heavy | 1.000 | 1.000 | 3 |
| teratogen_heavy | 0.964 | 0.905 | 3 |
| equal | 0.964 | 0.905 | 3 |

Seven compounds are a smoke test, not a stability study. Re-run
`screen` on a larger set before drawing ranking conclusions.

## The key integrity check

Thalidomide, a known human teratogen, ranks 6/7 with a low index because the
zebrafish TERATOSCORE model does not flag it. That is a real limitation of the
proxy, not a bug to tune away. The index can miss human hazards; it is not a
safety filter and must not be presented as one.

## Regulatory context (not a numeric comparison)

| Chemical | Authority | RfD | Route/duration | POD |
|---|---|---:|---|---|
| Bisphenol A | US EPA IRIS | 0.05 mg/kg-day | oral, chronic | LOAEL 50 mg/kg-day (UF 1000) |
| Atrazine | US EPA IRIS | 0.035 mg/kg-day | oral, chronic | NOAEL 3.5 mg/kg-day (UF 100) |
| Genistein | US EPA IRIS | No IRIS RfD identified | oral, chronic | n/a |

An RfD is an external dose in mg/kg-day; the screening index is unitless. No
numeric comparison is made, and no claim is made that these limits understate
female risk.

## Body-fat scenario columns

`bcf_component_low_fat` (20%) and `bcf_component_high_fat` (35%) apply a log10
partition offset to the predicted fish logBCF around a 25% reference. These are
illustrative sensitivity columns, not PBPK and not human body-burden estimates.
