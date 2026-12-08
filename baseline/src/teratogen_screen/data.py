from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

from .config import ASSAYS, SEED, TEST_FRACTION, VAL_FRACTION

_UNCHARGER = rdMolStandardize.Uncharger()
_METADATA_COLUMNS = {"mol_id", "smiles"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def standardize_smiles(smiles: str) -> str | None:
    """Parse, keep the largest organic fragment, uncharge, and canonicalize."""
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.FragmentParent(mol)
        mol = _UNCHARGER.uncharge(mol)
        mol = rdMolStandardize.Cleanup(mol)
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    except Exception:
        return None


def murcko_scaffold(smiles_std: str) -> str:
    mol = Chem.MolFromSmiles(smiles_std)
    if mol is None:
        return "__INVALID__"
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    # Acyclic molecules have no ring scaffold. Keeping one shared bucket makes
    # the split conservative (no acyclic compound crosses split boundaries).
    return scaffold or "__ACYCLIC__"


def _resolve_label(values: pd.Series) -> tuple[float, bool]:
    observed = pd.to_numeric(values, errors="coerce").dropna().unique()
    if len(observed) == 0:
        return np.nan, False
    if len(observed) == 1:
        return float(observed[0]), False
    return np.nan, True


def prepare_dataset(raw_path: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    raw = pd.read_csv(raw_path)
    if "smiles" not in raw.columns:
        raise ValueError(f"{raw_path} has no 'smiles' column")

    endpoints = [c for c in raw.columns if c not in _METADATA_COLUMNS]
    if not all(a in endpoints for a in ASSAYS):
        raise ValueError(f"Missing required assays. Found: {endpoints}")

    records: list[dict[str, Any]] = []
    invalid = 0
    for idx, row in raw.iterrows():
        smiles_std = standardize_smiles(row["smiles"])
        if smiles_std is None:
            invalid += 1
            continue
        rec: dict[str, Any] = {
            "source_index": int(idx),
            "mol_id": str(row.get("mol_id", f"row_{idx}")),
            "smiles": str(row["smiles"]),
            "smiles_std": smiles_std,
            "scaffold": murcko_scaffold(smiles_std),
        }
        for ep in endpoints:
            rec[ep] = pd.to_numeric(row.get(ep), errors="coerce")
        records.append(rec)

    work = pd.DataFrame(records)
    if work.empty:
        raise ValueError("No valid molecules after SMILES parsing")

    conflicts = {ep: 0 for ep in endpoints}
    deduped: list[dict[str, Any]] = []
    for smiles_std, group in work.groupby("smiles_std", sort=False):
        rec: dict[str, Any] = {
            "mol_id": group.iloc[0]["mol_id"],
            "smiles": group.iloc[0]["smiles"],
            "smiles_std": smiles_std,
            "scaffold": group.iloc[0]["scaffold"],
            "n_source_rows": int(len(group)),
        }
        for ep in endpoints:
            label, conflicted = _resolve_label(group[ep])
            rec[ep] = label
            if conflicted:
                conflicts[ep] += 1
        deduped.append(rec)

    clean = pd.DataFrame(deduped).sort_values("mol_id").reset_index(drop=True)
    clean = assign_scaffold_split(clean)

    summary: dict[str, Any] = {
        "source_file": str(raw_path),
        "source_sha256": sha256_file(raw_path),
        "input_rows": int(len(raw)),
        "input_columns": list(raw.columns),
        "invalid_smiles_rows": int(invalid),
        "unique_compounds": int(len(clean)),
        "duplicate_rows_removed": int(len(work) - len(clean)),
        "duplicate_groups_with_conflicting_labels": {
            ep: int(n) for ep, n in conflicts.items()
        },
        "label_definition": {
            ep: "Tox21 in-vitro assay activity: 1=active, 0=inactive; blank/NaN=not measured"
            for ep in endpoints
        },
        "missing_labels": {ep: int(clean[ep].isna().sum()) for ep in endpoints},
        "label_counts": {
            ep: {
                "active": int((clean[ep] == 1).sum()),
                "inactive": int((clean[ep] == 0).sum()),
                "missing": int(clean[ep].isna().sum()),
            }
            for ep in endpoints
        },
        "scaffold_count": int(clean["scaffold"].nunique()),
        "split_method": (
            "Bemis-Murcko scaffold groups; greedy allocation targeting "
            f"{1 - VAL_FRACTION - TEST_FRACTION:.0%}/{VAL_FRACTION:.0%}/{TEST_FRACTION:.0%} "
            "train/validation/test; seeds scanned for at least 5 positives and "
            "5 negatives per assay per split when possible"
        ),
        "split_counts": {},
        "split_scaffold_overlap": {},
        "assays_used": ASSAYS,
    }
    for split in ["train", "validation", "test"]:
        sub = clean[clean["split"] == split]
        summary["split_counts"][split] = {
            "compounds": int(len(sub)),
            "scaffolds": int(sub["scaffold"].nunique()),
            "assays": {
                ep: {
                    "active": int((sub[ep] == 1).sum()),
                    "inactive": int((sub[ep] == 0).sum()),
                    "missing": int(sub[ep].isna().sum()),
                }
                for ep in endpoints
            },
        }
    for a, b in [("train", "validation"), ("train", "test"), ("validation", "test")]:
        sa = set(clean.loc[clean["split"] == a, "scaffold"])
        sb = set(clean.loc[clean["split"] == b, "scaffold"])
        summary["split_scaffold_overlap"][f"{a}__{b}"] = int(len(sa & sb))
    return clean, summary


def _assign_groups(clean: pd.DataFrame, seed: int) -> pd.Series:
    groups = (
        clean.groupby("scaffold", sort=False)
        .size()
        .reset_index(name="n")
        .sort_values("scaffold")
        .reset_index(drop=True)
    )
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(groups))
    targets = {
        "train": 1.0 - VAL_FRACTION - TEST_FRACTION,
        "validation": VAL_FRACTION,
        "test": TEST_FRACTION,
    }
    counts = {k: 0 for k in targets}
    total = float(len(clean))
    assignment: dict[str, str] = {}
    for i in order:
        scaffold = str(groups.loc[i, "scaffold"])
        n = int(groups.loc[i, "n"])
        # Fill each split in proportion to its target. Comparing absolute
        # deviations would starve the 70% train split because a small group is
        # always numerically closer to 15% than to 70%.
        best = min(targets, key=lambda k: counts[k] / targets[k])
        assignment[scaffold] = best
        counts[best] += n
    return clean["scaffold"].map(assignment)


def assign_scaffold_split(clean: pd.DataFrame, seed: int = SEED) -> pd.DataFrame:
    """Assign scaffold-disjoint train/validation/test splits.

    Several seeds are tried so each split has at least 5 examples of both
    classes for the three core assays when the data make that possible.
    """
    best_split = None
    best_score = (-1, -1)
    for candidate_seed in range(seed, seed + 30):
        split = _assign_groups(clean, candidate_seed)
        min_pos, min_neg = 10**9, 10**9
        for assay in ASSAYS:
            for name in ["train", "validation", "test"]:
                sub = clean.loc[split == name, assay].dropna()
                min_pos = min(min_pos, int((sub == 1).sum()))
                min_neg = min(min_neg, int((sub == 0).sum()))
        score = (min_pos, min_neg)
        if score > best_score:
            best_score = score
            best_split = split
            best_seed = candidate_seed
        if min_pos >= 5 and min_neg >= 5:
            best_split = split
            best_seed = candidate_seed
            break

    assert best_split is not None
    out = clean.copy()
    out["split"] = best_split.values
    out.attrs["split_seed"] = int(best_seed)
    out.attrs["min_pos_any_assay_split"] = int(best_score[0])
    out.attrs["min_neg_any_assay_split"] = int(best_score[1])
    return out


def load_clean(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    for col in ["mol_id", "smiles", "smiles_std", "scaffold", "split"]:
        if col not in df.columns:
            raise ValueError(f"Missing {col} in {path}")
    return df


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
