from __future__ import annotations

ASSAYS = ["NR-ER", "NR-ER-LBD", "NR-Aromatase"]

ASSAY_LABELS = {
    "NR-ER": "Tox21 NR-ER (estrogen receptor) in-vitro assay activity",
    "NR-ER-LBD": "Tox21 NR-ER-LBD (estrogen receptor ligand-binding domain) in-vitro assay activity",
    "NR-Aromatase": "Tox21 NR-Aromatase in-vitro assay activity",
}

TOX21_URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/tox21.csv.gz"

FP_BITS = 2048
FP_RADIUS = 2
SEED = 42
VAL_FRACTION = 0.15
TEST_FRACTION = 0.15

DESCRIPTOR_NAMES = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors"]
FEATURE_NAMES = [f"morgan_{i:04d}" for i in range(FP_BITS)] + DESCRIPTOR_NAMES
DESCRIPTOR_START = FP_BITS

# Schema and methodology text stored inside every model bundle.
SCHEMA_VERSION = "1.0"
