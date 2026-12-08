"""Extended modules for the Phase 1 deck: PR, teratogenicity, BCF and CYP.

Every endpoint here is a *measured* public label. The module deliberately keeps
inhibition and substrate endpoints separate and never turns an assay probability
into a female-specific risk claim.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    mean_absolute_error,
    mean_squared_error,
    precision_score,
    r2_score,
    recall_score,
    roc_auc_score,
)
from xgboost import XGBClassifier, XGBRegressor

from .config import FEATURE_NAMES, SCHEMA_VERSION, SEED
from .data import (
    _assign_groups,
    murcko_scaffold,
    standardize_smiles,
    write_json,
)
from .features import build_preprocessor, featurize_frame
from .modeling import binary_metrics, make_model, select_threshold

# ---------------------------------------------------------------- endpoint registry

BINARY_ENDPOINTS: dict[str, dict[str, Any]] = {
    "PR": {
        "label": "ToxCast NVS_NR_hPR human progesterone-receptor binding (binary hit)",
        "source": "ToxCast (EPA, public domain), TDC toxcast file dataverse 4259613",
        "column": "NVS_NR_hPR",
        "kind": "toxcast",
        "group": "endocrine",
        "caveat": (
            "Measured PR binding hit in the ToxCast NVS panel. n is small (281 labelled "
            "compounds); metrics are correspondingly uncertain."
        ),
    },
    "TERATOSCORE": {
        "label": "ToxCast NHEERL zebrafish 144 hpf teratoscore (binary hit)",
        "source": "ToxCast (EPA, public domain), TDC toxcast file dataverse 4259613",
        "column": "NHEERL_ZF_144hpf_TERATOSCORE_up",
        "kind": "toxcast",
        "group": "teratogen",
        "caveat": (
            "Zebrafish embryo developmental-toxicity (teratoscore), NOT mammalian or human "
            "teratogenicity and NOT ToxRefDB. Species translation is unvalidated."
        ),
    },
}

TDC_ENDPOINTS: dict[str, dict[str, Any]] = {
    "CYP1A2_inhibition": {
        "label": "CYP1A2 inhibition (Veith et al., binary)",
        "source": "TDC CYP1A2_Veith, dataverse 4259573",
        "file": "CYP1A2_Veith.csv",
        "group": "cyp",
        "caveat": "Inhibition only; not a substrate call and not in-vivo clearance.",
    },
    "CYP3A4_inhibition": {
        "label": "CYP3A4 inhibition (Veith et al., binary)",
        "source": "TDC CYP3A4_Veith, dataverse 4259582",
        "file": "CYP3A4_Veith.csv",
        "group": "cyp",
        "caveat": "Inhibition only; not a substrate call and not in-vivo clearance.",
    },
    "CYP3A4_substrate": {
        "label": "CYP3A4 substrate (Carbon-Mangels et al., binary)",
        "source": "TDC CYP3A4_Substrate_CarbonMangels, dataverse 4259581",
        "file": "CYP3A4_Substrate_CarbonMangels.csv",
        "group": "cyp",
        "caveat": (
            "Substrate status, not inhibition. TDC has no CYP1A2 substrate dataset, so the "
            "CYP1A2 arm is inhibition-only."
        ),
    },
}

REGRESSION_ENDPOINTS: dict[str, dict[str, Any]] = {
    "BCF": {
        "label": "Fish bioconcentration factor, log10 L/kg (measured)",
        "source": "OPERA BCF_QR.sdf (MIT repository; curated public BCF data)",
        "group": "bioaccumulation",
        "caveat": (
            "Measured fish logBCF. A structure-based BCF estimate is not a body-burden or "
            "human exposure estimate."
        ),
    }
}

ALL_ENDPOINTS = list(BINARY_ENDPOINTS) + list(TDC_ENDPOINTS) + list(REGRESSION_ENDPOINTS)


# ---------------------------------------------------------------- loaders


def load_toxcast(path: Path, column: str, endpoint: str) -> pd.DataFrame:
    raw = pd.read_csv(path, sep="\t", low_memory=False)
    if column not in raw.columns:
        raise ValueError(f"{column} not in {path}")
    frame = pd.DataFrame(
        {
            "source_id": raw["ID"].astype(str) if "ID" in raw.columns else raw.index.astype(str),
            "smiles": raw["X"].astype(str),
            "label": pd.to_numeric(raw[column], errors="coerce"),
        }
    )
    frame = frame[frame["label"].isin([0, 1])].copy()
    frame["label"] = frame["label"].astype(int)
    frame["source"] = endpoint
    return frame.reset_index(drop=True)


def load_tdc(path: Path, endpoint: str) -> pd.DataFrame:
    raw = pd.read_csv(path, sep="\t")
    if "Drug" not in raw.columns or "Y" not in raw.columns:
        raise ValueError(f"Unexpected TDC schema in {path}: {list(raw.columns)}")
    frame = pd.DataFrame(
        {
            "source_id": raw.get("Drug_ID", pd.Series(range(len(raw)))).astype(str),
            "smiles": raw["Drug"].astype(str),
            "label": pd.to_numeric(raw["Y"], errors="coerce"),
        }
    )
    frame = frame[frame["label"].isin([0, 1])].copy()
    frame["label"] = frame["label"].astype(int)
    frame["source"] = endpoint
    return frame.reset_index(drop=True)


def load_bcf_sdf(path: Path) -> pd.DataFrame:
    supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    rows: list[dict[str, Any]] = []
    for mol in supplier:
        if mol is None:
            continue
        try:
            value = float(mol.GetProp("LogBCF"))
        except Exception:
            continue
        smiles = mol.GetProp("Original_SMILES") if mol.HasProp("Original_SMILES") else None
        if not smiles:
            smiles = Chem.MolToSmiles(mol)
        rows.append(
            {
                "source_id": mol.GetProp("dsstox_substance_id")
                if mol.HasProp("dsstox_substance_id")
                else "",
                "smiles": smiles,
                "label": value,
            }
        )
    frame = pd.DataFrame(rows)
    frame["source"] = "BCF"
    return frame.reset_index(drop=True)


# ---------------------------------------------------------------- preparation


def _dedupe_binary(work: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    conflicts = 0
    out: list[dict[str, Any]] = []
    for smiles_std, group in work.groupby("smiles_std", sort=False):
        values = group["label"].dropna().unique()
        if len(values) == 0:
            continue
        if len(values) > 1:
            conflicts += 1  # conflicting duplicate labels are set missing
            continue
        out.append(
            {
                "source_id": str(group.iloc[0]["source_id"]),
                "smiles": str(group.iloc[0]["smiles"]),
                "smiles_std": smiles_std,
                "scaffold": group.iloc[0]["scaffold"],
                "label": int(values[0]),
                "n_source_rows": int(len(group)),
            }
        )
    return pd.DataFrame(out), {"duplicate_groups_with_conflicting_labels": int(conflicts)}


def _dedupe_regression(work: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    conflicts = 0
    out: list[dict[str, Any]] = []
    for smiles_std, group in work.groupby("smiles_std", sort=False):
        values = pd.to_numeric(group["label"], errors="coerce").dropna()
        if len(values) == 0:
            continue
        spread = float(values.max() - values.min())
        if spread > 1.0:
            conflicts += 1
            continue
        out.append(
            {
                "source_id": str(group.iloc[0]["source_id"]),
                "smiles": str(group.iloc[0]["smiles"]),
                "smiles_std": smiles_std,
                "scaffold": group.iloc[0]["scaffold"],
                "label": float(values.median()),
                "n_source_rows": int(len(group)),
            }
        )
    return pd.DataFrame(out), {"duplicate_groups_with_conflicting_labels": int(conflicts)}


def _work_frame(frame: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    rows: list[dict[str, Any]] = []
    invalid = 0
    for _, row in frame.iterrows():
        smiles_std = standardize_smiles(row["smiles"])
        if smiles_std is None:
            invalid += 1
            continue
        rows.append(
            {
                "source_id": str(row.get("source_id", "")),
                "smiles": str(row["smiles"]),
                "smiles_std": smiles_std,
                "scaffold": murcko_scaffold(smiles_std),
                "label": float(row["label"]),
            }
        )
    return pd.DataFrame(rows), invalid


def assign_binary_split(clean: pd.DataFrame, seed: int = SEED) -> pd.DataFrame:
    best_split, best_seed = None, seed
    best_min = (-1, -1)
    for candidate in range(seed, seed + 40):
        split = _assign_groups(clean, candidate)
        min_pos = min_neg = 10**9
        for name in ["train", "validation", "test"]:
            y = clean.loc[split == name, "label"]
            min_pos = min(min_pos, int((y == 1).sum()))
            min_neg = min(min_neg, int((y == 0).sum()))
        if (min_pos, min_neg) > best_min:
            best_min, best_split, best_seed = (min_pos, min_neg), split, candidate
        if min_pos >= 5 and min_neg >= 5:
            best_split, best_seed = split, candidate
            break
    if best_split is None:
        raise ValueError("Could not build a scaffold split")
    out = clean.copy()
    out["split"] = best_split.to_numpy()
    out.attrs["split_seed"] = int(best_seed)
    out.attrs["min_positives_any_split"] = int(best_min[0])
    out.attrs["min_negatives_any_split"] = int(best_min[1])
    return out


def assign_regression_split(clean: pd.DataFrame, seed: int = SEED) -> pd.DataFrame:
    """Scaffold-disjoint split for a continuous label.

    The binary splitter's extra class-balance scan does not apply to a continuous
    endpoint, so this keeps the same scaffold grouping and only requires every
    split to hold at least 20 compounds.
    """
    best_split: pd.Series | None = None
    best_seed = seed
    best_min = -1
    for candidate in range(seed, seed + 40):
        split = _assign_groups(clean, candidate)
        sizes = [int((split == name).sum()) for name in ["train", "validation", "test"]]
        smallest = min(sizes)
        if smallest > best_min:
            best_split, best_seed, best_min = split, candidate, smallest
        if smallest >= 20:
            break
    if best_split is None:
        raise ValueError("Could not build a scaffold split")
    out = clean.copy()
    out["split"] = best_split.to_numpy()
    out.attrs["split_seed"] = int(best_seed)
    out.attrs["min_compounds_any_split"] = int(best_min)
    return out


def prepare_endpoint(
    frame: pd.DataFrame,
    name: str,
    kind: str,
    out_dir: Path,
    seed: int = SEED,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    work, invalid = _work_frame(frame)
    if work.empty:
        raise ValueError(f"{name}: no valid molecules")
    if kind == "binary":
        clean, extra = _dedupe_binary(work)
        clean = assign_binary_split(clean, seed=seed)
    else:
        clean, extra = _dedupe_regression(work)
        clean = assign_regression_split(clean, seed=seed)
    clean = clean.sort_values("source_id").reset_index(drop=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    clean.to_csv(out_dir / f"{name}.csv", index=False)
    summary = {
        "endpoint": name,
        "kind": kind,
        "input_rows": int(len(frame)),
        "invalid_smiles_rows": int(invalid),
        "unique_compounds": int(len(clean)),
        "duplicate_rows_removed": int(len(work) - len(clean)),
        **extra,
        "scaffold_count": int(clean["scaffold"].nunique()),
        "split_seed": int(clean.attrs.get("split_seed", seed)),
        "min_positives_any_split": int(clean.attrs.get("min_positives_any_split", -1)),
        "min_negatives_any_split": int(clean.attrs.get("min_negatives_any_split", -1)),
        "min_compounds_any_split": int(clean.attrs.get("min_compounds_any_split", -1)),
        "split_counts": {},
        "split_scaffold_overlap": {},
    }
    for split in ["train", "validation", "test"]:
        sub = clean[clean["split"] == split]
        summary["split_counts"][split] = {
            "compounds": int(len(sub)),
            "scaffolds": int(sub["scaffold"].nunique()),
        }
        if kind == "binary":
            summary["split_counts"][split].update(
                {
                    "positive": int((sub["label"] == 1).sum()),
                    "negative": int((sub["label"] == 0).sum()),
                }
            )
        else:
            summary["split_counts"][split].update(
                {
                    "label_min": float(sub["label"].min()) if len(sub) else None,
                    "label_max": float(sub["label"].max()) if len(sub) else None,
                    "label_mean": float(sub["label"].mean()) if len(sub) else None,
                }
            )
    for a, b in [("train", "validation"), ("train", "test"), ("validation", "test")]:
        sa = set(clean.loc[clean["split"] == a, "scaffold"])
        sb = set(clean.loc[clean["split"] == b, "scaffold"])
        summary["split_scaffold_overlap"][f"{a}__{b}"] = int(len(sa & sb))
    write_json(out_dir / f"{name}_summary.json", summary)
    return clean, summary


# ---------------------------------------------------------------- training


def _binary_fit(
    clean: pd.DataFrame,
    name: str,
    label_definition: str,
    model_dir: Path,
    seed: int,
    n_estimators: int,
) -> dict[str, Any]:
    train = clean[clean["split"] == "train"]
    val = clean[clean["split"] == "validation"]
    test = clean[clean["split"] == "test"]
    if min(len(train), len(val), len(test)) == 0:
        raise ValueError(f"{name}: empty split")

    X_raw, valid = featurize_frame(clean, "smiles_std")
    if not valid.all():
        raise ValueError(f"{name}: invalid SMILES reached training")
    mask = {k: (clean["split"] == k).to_numpy() for k in ["train", "validation", "test"]}
    pre = build_preprocessor()
    X_train = pre.fit_transform(X_raw[mask["train"]])
    X_val = pre.transform(X_raw[mask["validation"]])
    X_test = pre.transform(X_raw[mask["test"]])
    y_train = train["label"].to_numpy(dtype=int)
    y_val = val["label"].to_numpy(dtype=int)
    y_test = test["label"].to_numpy(dtype=int)
    pos = max(int((y_train == 1).sum()), 1)
    neg = max(int((y_train == 0).sum()), 1)

    assay_dir = model_dir / name
    assay_dir.mkdir(parents=True, exist_ok=True)
    metrics: dict[str, Any] = {
        "endpoint": name,
        "label_definition": label_definition,
        "task": "binary",
        "selection_rule": "highest validation average precision; tie-break balanced accuracy",
        "threshold_rule": "maximise balanced accuracy on validation split",
        "splits": {
            "train": {"n": int(len(train)), "pos": int((y_train == 1).sum()), "neg": int((y_train == 0).sum())},
            "validation": {"n": int(len(val)), "pos": int((y_val == 1).sum()), "neg": int((y_val == 0).sum())},
            "test": {"n": int(len(test)), "pos": int((y_test == 1).sum()), "neg": int((y_test == 0).sum())},
        },
        "models": {},
    }
    metadata = {
        "seed": seed,
        "feature_set": "Morgan radius-2 2048 bits + MolWt, MolLogP, TPSA, HBD, HBA",
        "preprocessing": "descriptor median impute + standard scale fit on train only",
    }
    fitted: dict[str, Any] = {}
    for model_name in ["logreg", "random_forest", "xgboost"]:
        if model_name == "random_forest":
            model = RandomForestClassifier(
                n_estimators=n_estimators,
                max_features="sqrt",
                class_weight="balanced_subsample",
                n_jobs=-1,
                random_state=seed,
            )
        else:
            model = make_model(model_name, neg / pos, seed=seed)
        model.fit(X_train, y_train)
        val_prob = model.predict_proba(X_val)[:, 1]
        threshold = select_threshold(y_val, val_prob)
        model_metrics = {
            "train": binary_metrics(y_train, model.predict_proba(X_train)[:, 1], threshold),
            "validation": binary_metrics(y_val, val_prob, threshold),
            "test": binary_metrics(y_test, model.predict_proba(X_test)[:, 1], threshold),
        }
        metrics["models"][model_name] = model_metrics
        fitted[model_name] = model
        joblib.dump(
            {
                "schema_version": SCHEMA_VERSION,
                "endpoint": name,
                "label_definition": label_definition,
                "task": "binary",
                "model_name": model_name,
                "model": model,
                "preprocessor": pre,
                "threshold": float(threshold),
                "feature_names": FEATURE_NAMES,
                "metadata": metadata,
            },
            assay_dir / f"{model_name}.joblib",
            compress=3,
        )

    def key(model_name: str) -> tuple[float, float]:
        vm = metrics["models"][model_name]["validation"]
        ap = vm["average_precision"] if vm["average_precision"] is not None else -1.0
        return (float(ap), float(vm["balanced_accuracy"]))

    selected = max(["logreg", "random_forest", "xgboost"], key=key)
    metrics["selected_model"] = selected
    metrics["selected_threshold"] = metrics["models"][selected]["validation"]["threshold"]
    metrics["shap_model"] = max(["random_forest", "xgboost"], key=key)
    joblib.dump(
        {
            "schema_version": SCHEMA_VERSION,
            "endpoint": name,
            "label_definition": label_definition,
            "task": "binary",
            "model_name": selected,
            "model": fitted[selected],
            "preprocessor": pre,
            "threshold": float(metrics["selected_threshold"]),
            "feature_names": FEATURE_NAMES,
            "metadata": {**metadata, "selected_by": "validation average precision"},
        },
        assay_dir / "selected.joblib",
        compress=3,
    )
    write_json(assay_dir / "metrics.json", metrics)
    return metrics


def _regression_fit(
    clean: pd.DataFrame,
    name: str,
    label_definition: str,
    model_dir: Path,
    seed: int,
    n_estimators: int,
) -> dict[str, Any]:
    train = clean[clean["split"] == "train"]
    val = clean[clean["split"] == "validation"]
    test = clean[clean["split"] == "test"]
    X_raw, valid = featurize_frame(clean, "smiles_std")
    if not valid.all():
        raise ValueError(f"{name}: invalid SMILES reached training")
    mask = {k: (clean["split"] == k).to_numpy() for k in ["train", "validation", "test"]}
    pre = build_preprocessor()
    X_train = pre.fit_transform(X_raw[mask["train"]])
    X_val = pre.transform(X_raw[mask["validation"]])
    X_test = pre.transform(X_raw[mask["test"]])
    y_train = train["label"].to_numpy(dtype=float)
    y_val = val["label"].to_numpy(dtype=float)
    y_test = test["label"].to_numpy(dtype=float)

    models = {
        "ridge": Ridge(alpha=1.0, random_state=seed),
        "random_forest": RandomForestRegressor(
            n_estimators=n_estimators, max_features="sqrt", n_jobs=-1, random_state=seed
        ),
        "xgboost": XGBRegressor(
            n_estimators=n_estimators,
            max_depth=6,
            learning_rate=0.05,
            subsample=0.8,
            colsample_bytree=0.8,
            reg_lambda=1.0,
            tree_method="hist",
            n_jobs=-1,
            random_state=seed,
        ),
    }

    def reg_metrics(y: np.ndarray, pred: np.ndarray) -> dict[str, Any]:
        return {
            "n": int(len(y)),
            "r2": float(r2_score(y, pred)) if len(y) > 2 else None,
            "mae": float(mean_absolute_error(y, pred)),
            "rmse": float(np.sqrt(mean_squared_error(y, pred))),
            "pearson": float(np.corrcoef(y, pred)[0, 1]) if len(y) > 2 and np.std(pred) > 0 else None,
            "label_mean": float(np.mean(y)),
            "label_sd": float(np.std(y)),
        }

    assay_dir = model_dir / name
    assay_dir.mkdir(parents=True, exist_ok=True)
    metrics: dict[str, Any] = {
        "endpoint": name,
        "label_definition": label_definition,
        "task": "regression",
        "selection_rule": "lowest validation RMSE",
        "splits": {
            "train": {"n": int(len(train))},
            "validation": {"n": int(len(val))},
            "test": {"n": int(len(test))},
        },
        "models": {},
    }
    metadata = {
        "seed": seed,
        "feature_set": "Morgan radius-2 2048 bits + MolWt, MolLogP, TPSA, HBD, HBA",
        "preprocessing": "descriptor median impute + standard scale fit on train only",
    }
    fitted: dict[str, Any] = {}
    for model_name, model in models.items():
        model.fit(X_train, y_train)
        pred_tr = model.predict(X_train)
        pred_va = model.predict(X_val)
        pred_te = model.predict(X_test)
        metrics["models"][model_name] = {
            "train": reg_metrics(y_train, pred_tr),
            "validation": reg_metrics(y_val, pred_va),
            "test": reg_metrics(y_test, pred_te),
        }
        fitted[model_name] = model
        joblib.dump(
            {
                "schema_version": SCHEMA_VERSION,
                "endpoint": name,
                "label_definition": label_definition,
                "task": "regression",
                "model_name": model_name,
                "model": model,
                "preprocessor": pre,
                "threshold": None,
                "feature_names": FEATURE_NAMES,
                "metadata": metadata,
            },
            assay_dir / f"{model_name}.joblib",
            compress=3,
        )

    selected = min(metrics["models"], key=lambda m: metrics["models"][m]["validation"]["rmse"])
    metrics["selected_model"] = selected
    metrics["shap_model"] = min(
        ["random_forest", "xgboost"],
        key=lambda m: metrics["models"][m]["validation"]["rmse"],
    )
    joblib.dump(
        {
            "schema_version": SCHEMA_VERSION,
            "endpoint": name,
            "label_definition": label_definition,
            "task": "regression",
            "model_name": selected,
            "model": fitted[selected],
            "preprocessor": pre,
            "threshold": None,
            "feature_names": FEATURE_NAMES,
            "metadata": {**metadata, "selected_by": "validation RMSE"},
        },
        assay_dir / "selected.joblib",
        compress=3,
    )
    write_json(assay_dir / "metrics.json", metrics)
    return metrics


def train_endpoint(
    clean: pd.DataFrame,
    name: str,
    label_definition: str,
    model_dir: Path,
    seed: int = SEED,
    n_estimators: int = 300,
) -> dict[str, Any]:
    kind = "regression" if name in REGRESSION_ENDPOINTS else "binary"
    if kind == "binary":
        return _binary_fit(clean, name, label_definition, model_dir, seed, n_estimators)
    return _regression_fit(clean, name, label_definition, model_dir, seed, n_estimators)


def load_bundle(path: Path) -> dict[str, Any]:
    bundle = joblib.load(path)
    required = {"endpoint", "model", "preprocessor", "feature_names", "task"}
    missing = required - set(bundle)
    if missing:
        raise ValueError(f"{path} missing keys: {sorted(missing)}")
    return bundle


def predict_bundle(bundle: dict[str, Any], smiles: list[str]) -> tuple[np.ndarray, np.ndarray]:
    frame = pd.DataFrame({"smiles": smiles})
    standardized = [standardize_smiles(s) for s in smiles]
    frame["smiles"] = [s if s is not None else "" for s in standardized]
    X_raw, valid = featurize_frame(frame, "smiles")
    out = np.full(len(frame), np.nan, dtype=float)
    if valid.any():
        X = bundle["preprocessor"].transform(X_raw[valid])
        if bundle["task"] == "binary":
            out[valid] = bundle["model"].predict_proba(X)[:, 1]
        else:
            out[valid] = bundle["model"].predict(X)
    return out, valid


# ---------------------------------------------------------------- SHAP

def explain_endpoint(
    clean: pd.DataFrame,
    endpoint: str,
    model_dir: Path,
    out_dir: Path,
    max_samples: int = 120,
    seed: int = SEED,
) -> pd.DataFrame:
    """Tree-SHAP attributions for one extended endpoint.

    Binary endpoints explain the positive-class probability; the regression
    endpoint explains the predicted logBCF value directly.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import shap

    metrics = json.loads((model_dir / endpoint / "metrics.json").read_text(encoding="utf-8"))
    model_name = metrics["shap_model"]
    bundle = load_bundle(model_dir / endpoint / f"{model_name}.joblib")
    task = bundle["task"]

    test = clean[(clean["split"] == "test") & clean["label"].notna()].copy()
    if test.empty:
        raise ValueError(f"{endpoint}: no labeled test rows for SHAP")
    X_raw, valid = featurize_frame(test, "smiles_std")
    test = test.loc[valid].reset_index(drop=True)
    X_raw = X_raw[valid]
    X = bundle["preprocessor"].transform(X_raw)

    rng = np.random.default_rng(seed)
    n = min(max_samples, len(test))
    idx = np.sort(rng.choice(len(test), size=n, replace=False))
    X_sample = X[idx]
    smiles_sample = test.iloc[idx]["smiles_std"].tolist()

    model = bundle["model"]
    if model_name == "random_forest":
        background = clean[(clean["split"] == "train") & clean["label"].notna()]
        background = background.sample(n=min(100, len(background)), random_state=seed)
        X_bg_raw, bg_valid = featurize_frame(background, "smiles_std")
        X_background = bundle["preprocessor"].transform(X_bg_raw[bg_valid])
        explainer = shap.TreeExplainer(
            model, data=X_background, feature_perturbation="interventional"
        )
    else:
        explainer = shap.TreeExplainer(model)

    raw_values = explainer.shap_values(X_sample, check_additivity=False)
    if isinstance(raw_values, list):
        values = np.asarray(raw_values[1] if len(raw_values) > 1 else raw_values[0])
    else:
        values = np.asarray(raw_values)
    if values.ndim == 3:
        values = values[:, :, 1]
    if values.ndim != 2:
        raise ValueError(f"Unexpected SHAP shape: {values.shape}")
    values = values.astype(float)

    mean_abs = np.abs(values).mean(axis=0)
    top = (
        pd.DataFrame({"feature": FEATURE_NAMES, "mean_abs_shap": mean_abs})
        .sort_values("mean_abs_shap", ascending=False)
        .head(30)
        .reset_index(drop=True)
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    top.to_csv(out_dir / "shap_top_features.csv", index=False)

    top_idx = np.argsort(mean_abs)[-10:][::-1]
    sample_values = pd.DataFrame(
        values[:, top_idx], columns=[FEATURE_NAMES[i] for i in top_idx]
    )
    sample_values.insert(0, "smiles_std", smiles_sample)
    sample_values.to_csv(out_dir / "shap_values_sample.csv", index=False)

    plt.figure(figsize=(9, 6))
    shap.summary_plot(
        values,
        X_sample,
        feature_names=FEATURE_NAMES,
        max_display=20,
        show=False,
        plot_type="bar",
    )
    plt.tight_layout()
    plt.savefig(out_dir / "shap_summary.png", dpi=160, bbox_inches="tight")
    plt.close()

    metadata = {
        "endpoint": endpoint,
        "task": task,
        "model": model_name,
        "n_explained_samples": int(n),
        "feature_count": len(FEATURE_NAMES),
        "note": (
            "SHAP values are model feature attributions for the fitted tree model. "
            "They are not causal effects, toxicophore proof, or a safe-exposure estimate."
        ),
    }
    (out_dir / "shap_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    return top
