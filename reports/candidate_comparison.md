# Candidate repository comparison

Search date: 2026-12-04. Target runtime: Windows 11, Python 3.12, CPU only.
Scope searched: SMILES -> fingerprints/descriptors -> endocrine activity,
bioaccumulation, CYP metabolism, and a regulatory-context report.

**Bottom line:** no single public repository implements the deck's full
workflow. OPERA is the closest licensed upstream for CERAPP estrogen-receptor
and fish-BCF predictions. DeepChem/MoleculeNet is the canonical Tox21 benchmark
and data access path. ADMET-AI is a closer partial match for Tox21 endocrine
assays plus CYP inhibition/substrate models, but it does not cover BCF,
developmental toxicity, sex-specific outcomes, or a validated female-risk
fusion score. The reproducible pipeline in `baseline/` therefore combines
verified public sources: measured Tox21 NR-ER/NR-ER-LBD/NR-Aromatase activity,
ToxCast PR and zebrafish TERATOSCORE, OPERA's curated measured BCF data, and TDC
CYP inhibition/substrate data, with a documented (unvalidated) fusion index.

## Comparison

| Candidate | Endpoint coverage relevant to the deck | License / code | Data terms | Model availability and commands | Windows / CPU | Verdict |
|---|---|---|---|---|---|---|
| **OPERA** `kmansouri/OPERA` commit `01b07c769dd86eadb71843e057783a64a364c885` (master), release `v2.9.6.1` | CERAPP ER binding/agonist/antagonist; CoMPARA AR; BCF (log); CATMoS acute toxicity; physchem, ADME, environmental fate | **MIT** (`LICENSE`, copyright 2016 kmansouri). Repo contains MATLAB source and compiled Windows/Linux releases. | Models built on curated public-domain data; predictions run locally. No Tox21 measured assay labels for NR-ER/NR-ER-LBD/Aromatase. | Compiled CLI. Documented flags include `-s`, `-e`, `-o`; endpoints include `CERAPP`/`ER` and `BCF`/`LogBCF`. Requires Java 8-11. | Yes: Windows/Linux 64-bit CLI; CPU; no GPU. Windows CLI artifact is ~1.04 GB. | **Selected upstream reference** for CERAPP/BCF. Source, license, commit, and endpoint inventory verified. Runtime smoke test not completed: the official Windows CLI download was throttled to ~0.2-0.3 MB/s and would take ~1 hour; Docker daemon was not running. No OPERA prediction is reported as measured data. |
| **DeepChem / MoleculeNet Tox21** `deepchem/deepchem` commit `455d07f3e17e880a4d980b5b0365e4a02b417e14` | Tox21 12 assays (8,014 compounds in paper; 7,831 rows in hosted CSV), including NR-ER, NR-ER-LBD, NR-Aromatase; scaffold splitter; ECFP featurizer | **MIT** (`LICENSE`, PandeLab). | Tox21 measurements are public-domain U.S. EPA data. DeepChem code is MIT; check any third-party dataset terms separately. | Python package and `dc.molnet.load_tox21(...)`; scaffold splitter available. Docs recommend a random split for Tox21, which is weaker than the scaffold split required here. | Yes: pip/CPU. | **Used as dataset definition and source.** Baseline reads the DeepChem-hosted CSV directly, documents its SHA-256, and uses a scaffold-disjoint split rather than the recommended random split. |
| **ADMET-AI** `swansonk14/admet_ai` commit `c65bf0418e19c65d7228f9e40da5d0152aade756` | Tox21 NR-ER, NR-ER-LBD, NR-Aromatase, other NR/SR assays; CYP1A2/3A4 inhibition; CYP3A4 substrate; many ADME/Tox endpoints | **MIT** | Models trained on Therapeutics Data Commons (TDC) datasets; TDC code is MIT but individual dataset terms must be checked per dataset. | Pretrained Chemprop v2 models; `pip install admet-ai`; CLI `admet_predict --data_path data.csv --save_path preds.csv --smiles_column smiles`; Python API `ADMETModel().predict(...)`. Published TDC AUPRC for NR-ER 0.458, NR-ER-LBD 0.484, NR-Aromatase 0.475 (not directly comparable to this scaffold-split baseline). | Yes: pip/CPU; GPU optional. Install is heavy because it pulls PyTorch/Chemprop. | **Closer partial match for endocrine + CYP.** Not selected for execution because the measured-label baseline already covers the three core assays and the install would add a large deep-learning stack. Its predictions would be reference predictions, never measured labels. |
| **TDC** `mims-harvard/TDC` commit `c310c35f27e3f506411018ac43d97b8ba23ca652` | Benchmark datasets/loaders for Tox21, CYP inhibition/substrate, ADME/Tox | **MIT** (code) | Individual dataset licenses vary; TDC aggregates public sources. | Python library; dataset loaders; not a complete screening application. | Yes: pip/CPU. | **Data/benchmark reference only.** No BCF, DART, sex-specific, or fusion module. |
| **DARTQSAR_GCN** `My-nong/DARTQSAR_GCN` | Reproductive/developmental toxicity (4,514 compounds; GHS categories; 81.19% test accuracy in paper) | **No LICENSE file in repo; GitHub API license = null.** README claims MIT; the article is **CC BY-NC-ND 4.0**. | Supplementary dataset and article are CC BY-NC-ND 4.0. | Repo contains README/screenshots and links to a **Google Drive GUI binary** (`DART_Predictor.exe`); no training source code. | Windows 10/11 GUI binary; CPU. | **Excluded from reuse.** Public visibility and a README sentence are not a clear reusable code license, and no source is provided. It is a DART model, not an endocrine/BCF/CYP/sex-specific model. |

## Evidence and links

- OPERA repository: <https://github.com/kmansouri/OPERA>
- OPERA license: <https://github.com/kmansouri/OPERA/blob/master/LICENSE>
- OPERA release `v2.9.6.1`: <https://github.com/kmansouri/OPERA/releases/tag/v2.9.6.1>
- OPERA endpoint inventory: <https://github.com/kmansouri/OPERA/blob/master/README.md>
- NIEHS OPERA overview: <https://ntp.niehs.nih.gov/whatwestudy/niceatm/comptox/ct-opera/opera>
- DeepChem repository: <https://github.com/deepchem/deepchem>
- DeepChem license: <https://github.com/deepchem/deepchem/blob/master/LICENSE>
- DeepChem Tox21 docs: <https://deepchem.readthedocs.io/en/stable/api_reference/moleculenet.html>
- DeepChem Tox21 loader source: <https://github.com/deepchem/deepchem/blob/master/deepchem/molnet/load_function/tox21_datasets.py>
- ADMET-AI repository: <https://github.com/swansonk14/admet_ai>
- ADMET-AI endpoint/metadata table: <https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv>
- TDC repository: <https://github.com/mims-harvard/TDC>
- DARTQSAR_GCN repository: <https://github.com/My-nong/DARTQSAR_GCN>
- DARTQSAR_GCN article: <https://www.nature.com/articles/s41598-025-02590-y>
- DARTQSAR_GCN article license: <https://pmc.ncbi.nlm.nih.gov/articles/PMC12104357/>
- EPA data license: <https://edg.epa.gov/data/EPA_Data_License.html>

## Implementation update (final Phase 1 run)

The final pipeline uses these verified sources and does **not** rely on an
unverified candidate for measured labels:

| Module | Source actually used | Why |
|---|---|---|
| Endocrine core | DeepChem-hosted Tox21 CSV (EPA public domain) | NR-ER, NR-ER-LBD, NR-Aromatase measured labels |
| PR | TDC `toxcast.csv`, column `NVS_NR_hPR` (Dataverse `4259613`) | 279 labelled compounds; ChEMBL PR had only 68 inactive molecules at pChEMBL <= 5, so it was rejected for training |
| Teratogen proxy | TDC `toxcast.csv`, column `NHEERL_ZF_144hpf_TERATOSCORE_up` | 695 labelled compounds; explicitly a zebrafish proxy, not human teratogenicity |
| BCF | OPERA `BCF_QR.sdf` from `OPERA_Data.zip` (MIT) | 624 unique measured fish logBCF values; used as labels, not as OPERA predictions |
| CYP | TDC `CYP1A2_Veith`, `CYP3A4_Veith`, `CYP3A4_Substrate_CarbonMangels` | 12.5k / 12.3k / 667 compounds; inhibition and substrate kept separate |

Still not used: CERAPP/OPERA ER predictions (not run), ToxRefDB (v3.0 Clowder API
401; v2.0 summary has no negatives), and DARTQSAR_GCN (no reusable license/source).
The deck's fusion slot is implemented as a documented composite screening index,
not a validated female-risk score.

## What was actually verified

- **OPERA:** repository commit, MIT license text, README endpoint inventory, Java requirement, and release asset size were checked. The 1.04 GB Windows CLI artifact was started but deliberately stopped after ~152 MB because the transfer rate implied over an hour; no OPERA prediction was produced.
- **DeepChem:** MIT license, Tox21 loader documentation, 12-assay/8,014-compound description, recommended random split, and public-domain EPA data provenance were checked. The hosted CSV actually has 7,831 rows; this discrepancy is recorded in `baseline/data/processed/prepare_summary.json`.
- **ADMET-AI:** MIT license, installation/CLI commands, CPU support, and the exact Tox21/CYP endpoint rows and published AUPRC values were checked from the repository's own metadata file. It was not installed or executed.
- **DARTQSAR_GCN:** GitHub API returned `license: null`; the repository has no `LICENSE` file; the README points to an external GUI binary; the article is CC BY-NC-ND 4.0. It was not cloned or executed.

## Search queries used

- GitHub repository search: `tox21 scaffold machine learning`, `tox21 QSAR RDKit`,
  `admet prediction QSAR python`.
- Web/primary-source searches: OPERA command-line documentation and release
  notes; OPERA endpoint list; DeepChem Tox21 loader docs; DARTQSAR_GCN article
  and license; EPA data license; ADMET-AI repository and endpoint metadata.

Low-star Tox21 notebooks were screened but not treated as serious reusable
projects because they lacked a published model, a clear license, or a
reproducible evaluation protocol.
