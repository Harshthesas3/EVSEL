from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .config import DESCRIPTOR_NAMES, DESCRIPTOR_START, FP_BITS, FP_RADIUS

_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    radius=FP_RADIUS, fpSize=FP_BITS
)


def featurize_smiles(smiles: str) -> np.ndarray | None:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    fp = _GENERATOR.GetFingerprintAsNumPy(mol).astype(np.float32)
    desc = np.asarray(
        [
            Descriptors.MolWt(mol),
            Descriptors.MolLogP(mol),
            Descriptors.TPSA(mol),
            float(Lipinski.NumHDonors(mol)),
            float(Lipinski.NumHAcceptors(mol)),
        ],
        dtype=np.float32,
    )
    return np.concatenate([fp, desc])


def featurize_frame(df: pd.DataFrame, smiles_col: str = "smiles_std") -> tuple[np.ndarray, np.ndarray]:
    """Return (features, valid_mask). Invalid rows are filled with NaN."""
    n = len(df)
    n_features = FP_BITS + len(DESCRIPTOR_NAMES)
    X = np.full((n, n_features), np.nan, dtype=np.float32)
    valid = np.zeros(n, dtype=bool)
    for i, smiles in enumerate(df[smiles_col].tolist()):
        features = featurize_smiles(smiles)
        if features is not None:
            X[i] = features
            valid[i] = True
    return X, valid


def build_preprocessor() -> ColumnTransformer:
    fp_idx = list(range(FP_BITS))
    desc_idx = list(range(DESCRIPTOR_START, DESCRIPTOR_START + len(DESCRIPTOR_NAMES)))
    return ColumnTransformer(
        transformers=[
            ("fingerprint", "passthrough", fp_idx),
            (
                "descriptors",
                Pipeline(
                    [
                        ("impute", SimpleImputer(strategy="median", keep_empty_features=True)),
                        ("scale", StandardScaler()),
                    ]
                ),
                desc_idx,
            ),
        ],
        remainder="drop",
        verbose_feature_names_out=False,
    )
