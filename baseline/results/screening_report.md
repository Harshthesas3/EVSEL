# Composite screening output

Generated: 2026-12-08T16:19:50.680682+00:00

**Composite screening index only. It is a documented weighted sum of measured-endpoint model outputs, not a validated female-specific or pregnancy risk score, not a probability, and not a safe-exposure determination. Inhibitor and substrate calls are separate and not interchangeable.**

## Components

- Endocrine: maximum predicted probability across the three core Tox21 assays and PR.
- Teratogen: ToxCast NHEERL zebrafish 144 hpf TERATOSCORE probability (species proxy).
- BCF: fish logBCF mapped to 0-1 with midpoint logBCF=3.0; low/high body-fat columns are illustrative, not PBPK.
- CYP inhibition: maximum of CYP1A2 and CYP3A4 inhibition probabilities; substrate is reported separately.

## Weights

| Scheme | Weights |
|---|---|
| base | endocrine 0.35, teratogen 0.35, bcf 0.20, cyp_inhibition 0.10 |
| endocrine_heavy | endocrine 0.55, teratogen 0.25, bcf 0.10, cyp_inhibition 0.10 |
| teratogen_heavy | endocrine 0.25, teratogen 0.55, bcf 0.10, cyp_inhibition 0.10 |
| equal | endocrine 0.25, teratogen 0.25, bcf 0.25, cyp_inhibition 0.25 |

## Ranked results

| Rank | Name | Index | Band | Driver | Endocrine | Teratogen | BCF | CYP inhibition | Valid |
|---:|---|---:|---|---|---:|---:|---:|---:|---|
| 1 | genistein | 0.764 | high | endocrine | 0.984 | 0.935 | 0.017 | 0.889 | True |
| 2 | bisphenol_A | 0.757 | high | teratogen | 0.959 | 0.998 | 0.074 | 0.569 | True |
| 3 | tamoxifen | 0.629 | moderate | teratogen | 0.684 | 0.988 | 0.102 | 0.238 | True |
| 4 | caffeine | 0.289 | low | endocrine | 0.592 | 0.166 | 0.021 | 0.199 | True |
| 5 | atrazine | 0.208 | low | teratogen | 0.150 | 0.220 | 0.007 | 0.768 | True |
| 6 | thalidomide | 0.119 | low | endocrine | 0.261 | 0.038 | 0.016 | 0.114 | True |
| 7 | aspirin | 0.091 | low | endocrine | 0.185 | 0.051 | 0.006 | 0.076 | True |

## Weight sensitivity

| Scheme | Spearman rho vs base | Kendall tau | Top-3 overlap |
|---|---:|---:|---:|
| base | 1.000 | 1.000 | 3 |
| endocrine_heavy | 1.000 | 1.000 | 3 |
| teratogen_heavy | 0.964 | 0.905 | 3 |
| equal | 0.964 | 0.905 | 3 |

## Regulatory context

RfD/NOAEL values are listed only where a curated local row matches the input name.
No model probability is compared numerically with an RfD, because the index is
unitless while an RfD is an external dose in mg/kg-day.

| Name | RfD (mg/kg-day) | Authority | Route / duration | POD | Note |
|---|---:|---|---|---|---|
| genistein | n/a | US EPA IRIS | oral / chronic | n/a | No IRIS RfD row was found for genistein in the IRIS RfD toxicity-value table during this search. Absence of an RfD is not evidence of safety. |
| bisphenol_A | 0.05 | US EPA IRIS | oral / chronic | LOAEL 50.0 mg/kg-day | Value is a screening-level noncancer toxicity value for oral chronic exposure; it is not a safe-exposure determination for any individual and does not encode... |
| tamoxifen | n/a | n/a | n/a / n/a | n/a | No curated RfD row in the local regulatory_context.csv. |
| caffeine | n/a | n/a | n/a / n/a | n/a | No curated RfD row in the local regulatory_context.csv. |
| atrazine | 0.035 | US EPA IRIS | oral / chronic | NOAEL 3.5 mg/kg-day | IRIS entry preserved; EPA announced in 2004 that pesticide chemicals would not be reassessed by IRIS. Not a safe-exposure determination. |
| thalidomide | n/a | n/a | n/a / n/a | n/a | No curated RfD row in the local regulatory_context.csv. |
| aspirin | n/a | n/a | n/a / n/a | n/a | No curated RfD row in the local regulatory_context.csv. |

## Guardrails

- The index is an unvalidated prioritisation heuristic, not a probability and not a female-risk or pregnancy-risk estimate.
- BCF is a fish bioconcentration endpoint; body-fat columns are illustrative scenarios, not human PBPK or body burden.
- TERATOSCORE is a zebrafish developmental proxy, not mammalian/human teratogenicity.
- CYP1A2 and CYP3A4 inhibition are separate from CYP3A4 substrate; no CYP1A2 substrate dataset was available.
- Missing values stay missing; weights are renormalised over available components and `available_components` records coverage.

Scored CSV: `results\screening.csv`
