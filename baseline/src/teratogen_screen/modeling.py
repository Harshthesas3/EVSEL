from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from xgboost import XGBClassifier

from .config import ASSAY_LABELS, ASSAYS, FEATURE_NAMES, SCHEMA_VERSION, SEED
from .data import write_json
from .features import build_preprocessor, featurize_frame

MODEL_NAMES = ["logreg", "random_forest", "xgboost"]


def select_threshold(y_true: np.ndarray, prob: np.ndarray) -> float:
    """Choose the validation threshold that maximises balanced accuracy."""
    y_true = np.asarray(y_true).astype(int)
    prob = np.asarray(prob, dtype=float)
    if len(np.unique(y_true)) < 2:
        return 0.5
    candidates = np.unique(np.clip(np.concatenate(([0.5], prob)), 0.0, 1.0))
    best_threshold, best_key = 0.5, (-1.0, -1.0)
    for threshold in candidates:
        pred = (prob >= threshold).astype(int)
        ba = balanced_accuracy_score(y_true, pred)
        f1 = f1_score(y_true, pred, zero_division=0)
        key = (float(ba), float(f1))
        if key > best_key:
            best_key = key
            best_threshold = float(threshold)
    return best_threshold


def binary_metrics(y_true: np.ndarray, prob: np.ndarray, threshold: float) -> dict[str, Any]:
    y_true = np.asarray(y_true).astype(int)
    prob = np.asarray(prob, dtype=float)
    pred = (prob >= threshold).astype(int)
    out: dict[str, Any] = {
        "threshold": float(threshold),
        "n": int(len(y_true)),
        "n_positive": int((y_true == 1).sum()),
        "n_negative": int((y_true == 0).sum()),
    }
    if len(np.unique(y_true)) == 2:
        out["average_precision"] = float(average_precision_score(y_true, prob))
        out["roc_auc"] = float(roc_auc_score(y_true, prob))
    else:
        out["average_precision"] = None
        out["roc_auc"] = None
    out["balanced_accuracy"] = float(balanced_accuracy_score(y_true, pred))
    out["f1"] = float(f1_score(y_true, pred, zero_division=0))
    out["precision"] = float(precision_score(y_true, pred, zero_division=0))
    out["recall"] = float(recall_score(y_true, pred, zero_division=0))
    tn, fp, fn, tp = confusion_matrix(y_true, pred, labels=[0, 1]).ravel()
    out["confusion_matrix"] = {
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }
    return out


def make_model(name: str, scale_pos_weight: float, seed: int = SEED):
    if name == "logreg":
        return LogisticRegression(
            max_iter=3000,
            solver="liblinear",
            class_weight="balanced",
            random_state=seed,
        )
    if name == "random_forest":
        return RandomForestClassifier(
            n_estimators=400,
            max_features="sqrt",
            min_samples_leaf=1,
            class_weight="balanced_subsample",
            n_jobs=-1,
            random_state=seed,
        )
    if name == "xgboost":
        return XGBClassifier(
            n_estimators=400,
            max_depth=6,
            learning_rate=0.05,
            subsample=0.8,
            colsample_bytree=0.8,
            reg_lambda=1.0,
            min_child_weight=1,
            objective="binary:logistic",
            eval_metric="aucpr",
            tree_method="hist",
            scale_pos_weight=max(float(scale_pos_weight), 1e-6),
            n_jobs=-1,
            random_state=seed,
        )
    raise ValueError(f"Unknown model: {name}")


def _bundle(
    assay: str,
    model_name: str,
    model: Any,
    preprocessor: Any,
    threshold: float,
    metadata: dict[str, Any],
) -> dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "assay": assay,
        "label_definition": ASSAY_LABELS.get(assay, assay),
        "model_name": model_name,
        "model": model,
        "preprocessor": preprocessor,
        "threshold": float(threshold),
        "feature_names": FEATURE_NAMES,
        "metadata": metadata,
    }


def train_assay(
    clean: pd.DataFrame,
    assay: str,
    model_dir: Path,
    seed: int = SEED,
) -> tuple[dict[str, Any], pd.DataFrame, dict[str, Any]]:
    if assay not in ASSAYS:
        raise ValueError(f"Unsupported assay {assay}; expected one of {ASSAYS}")

    labeled = clean[clean[assay].notna()].copy()
    labeled[assay] = labeled[assay].astype(int)
    train = labeled[labeled["split"] == "train"]
    val = labeled[labeled["split"] == "validation"]
    test = labeled[labeled["split"] == "test"]
    if min(len(train), len(val), len(test)) == 0:
        raise ValueError(f"{assay}: empty split after dropping missing labels")

    X_raw, valid = featurize_frame(labeled, "smiles_std")
    if not valid.all():
        raise ValueError(f"{assay}: invalid standardized SMILES reached training")
    preprocessor = build_preprocessor()
    X_train = preprocessor.fit_transform(X_raw[labeled["split"].eq("train").to_numpy()])
    X_val = preprocessor.transform(X_raw[labeled["split"].eq("validation").to_numpy()])
    X_test = preprocessor.transform(X_raw[labeled["split"].eq("test").to_numpy()])

    y_train = train[assay].to_numpy(dtype=int)
    y_val = val[assay].to_numpy(dtype=int)
    y_test = test[assay].to_numpy(dtype=int)
    pos = max(int((y_train == 1).sum()), 1)
    neg = max(int((y_train == 0).sum()), 1)
    scale_pos_weight = neg / pos

    assay_dir = model_dir / assay
    assay_dir.mkdir(parents=True, exist_ok=True)

    metrics: dict[str, Any] = {
        "assay": assay,
        "label_definition": ASSAY_LABELS[assay],
        "selection_rule": (
            "highest validation average precision; tie-break by validation balanced accuracy"
        ),
        "threshold_rule": "maximise balanced accuracy on the validation split",
        "train_scale_pos_weight": float(scale_pos_weight),
        "splits": {
            "train": {"n": int(len(train)), "pos": int((y_train == 1).sum()), "neg": int((y_train == 0).sum())},
            "validation": {"n": int(len(val)), "pos": int((y_val == 1).sum()), "neg": int((y_val == 0).sum())},
            "test": {"n": int(len(test)), "pos": int((y_test == 1).sum()), "neg": int((y_test == 0).sum())},
        },
        "models": {},
    }
    prediction_rows: list[pd.DataFrame] = []
    fitted: dict[str, Any] = {}

    metadata = {
        "seed": seed,
        "n_train": int(len(train)),
        "n_validation": int(len(val)),
        "n_test": int(len(test)),
        "feature_set": "ECFP4-equivalent Morgan radius-2 2048 bits + MolWt, MolLogP, TPSA, HBD, HBA",
        "preprocessing": "descriptors: median impute + standard scale fit on train only; fingerprint passthrough",
        "dataset": "DeepChem-hosted MoleculeNet Tox21 CSV (public-domain EPA Tox21 measurements)",
    }

    for name in MODEL_NAMES:
        model = make_model(name, scale_pos_weight, seed=seed)
        model.fit(X_train, y_train)
        val_prob = model.predict_proba(X_val)[:, 1]
        threshold = select_threshold(y_val, val_prob)
        train_prob = model.predict_proba(X_train)[:, 1]
        test_prob = model.predict_proba(X_test)[:, 1]
        model_metrics = {
            "train": binary_metrics(y_train, train_prob, threshold),
            "validation": binary_metrics(y_val, val_prob, threshold),
            "test": binary_metrics(y_test, test_prob, threshold),
        }
        metrics["models"][name] = model_metrics
        fitted[name] = model

        bundle = _bundle(assay, name, model, preprocessor, threshold, metadata)
        joblib.dump(bundle, assay_dir / f"{name}.joblib", compress=3)

        pred = test[["mol_id", "smiles_std", assay, "split"]].copy()
        pred = pred.rename(columns={assay: "y_true"})
        pred["y_prob"] = test_prob
        pred["y_pred"] = (test_prob >= threshold).astype(int)
        pred["model"] = name
        pred["assay"] = assay
        pred["threshold"] = threshold
        prediction_rows.append(pred)

    def selection_key(name: str) -> tuple[float, float]:
        vm = metrics["models"][name]["validation"]
        ap = vm["average_precision"] if vm["average_precision"] is not None else -1.0
        return (float(ap), float(vm["balanced_accuracy"]))

    selected = max(MODEL_NAMES, key=selection_key)
    metrics["selected_model"] = selected
    metrics["selected_threshold"] = metrics["models"][selected]["validation"]["threshold"]
    metrics["shap_model"] = max(
        ["random_forest", "xgboost"], key=selection_key
    )
    joblib.dump(
        _bundle(
            assay,
            selected,
            fitted[selected],
            preprocessor,
            metrics["selected_threshold"],
            {**metadata, "selected_by": "validation average precision"},
        ),
        assay_dir / "selected.joblib",
        compress=3,
    )
    write_json(assay_dir / "metrics.json", metrics)
    predictions = pd.concat(prediction_rows, ignore_index=True)
    return metrics, predictions, metrics


def fit_all(
    clean: pd.DataFrame,
    model_dir: Path,
    assays: list[str] | None = None,
    seed: int = SEED,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    assays = assays or ASSAYS
    metric_rows: list[dict[str, Any]] = []
    prediction_frames: list[pd.DataFrame] = []
    all_metrics: dict[str, Any] = {}
    for assay in assays:
        metrics, predictions, _ = train_assay(clean, assay, model_dir, seed=seed)
        all_metrics[assay] = metrics
        prediction_frames.append(predictions)
        for model_name in MODEL_NAMES:
            row: dict[str, Any] = {
                "assay": assay,
                "model": model_name,
                "selected": model_name == metrics["selected_model"],
                "threshold": metrics["models"][model_name]["validation"]["threshold"],
            }
            for split in ["train", "validation", "test"]:
                m = metrics["models"][model_name][split]
                for key in [
                    "average_precision",
                    "balanced_accuracy",
                    "f1",
                    "precision",
                    "recall",
                    "roc_auc",
                    "n_positive",
                    "n_negative",
                    "n",
                ]:
                    row[f"{split}_{key}"] = m.get(key)
                for cm_key, cm_val in m["confusion_matrix"].items():
                    row[f"{split}_{cm_key}"] = cm_val
            metric_rows.append(row)

    metrics_df = pd.DataFrame(metric_rows)
    predictions_df = pd.concat(prediction_frames, ignore_index=True)
    write_json(model_dir / "all_metrics.json", all_metrics)
    return metrics_df, predictions_df, all_metrics


def load_bundle(path: Path) -> dict[str, Any]:
    bundle = joblib.load(path)
    required = {"assay", "model", "preprocessor", "threshold", "feature_names"}
    missing = required - set(bundle)
    if missing:
        raise ValueError(f"{path} missing bundle keys: {sorted(missing)}")
    return bundle


def predict_dataframe(
    input_df: pd.DataFrame,
    model_dir: Path,
    assays: list[str] | None = None,
) -> pd.DataFrame:
    from .data import standardize_smiles

    assays = assays or ASSAYS
    if "smiles" not in input_df.columns:
        raise ValueError("Input CSV must contain a 'smiles' column")
    out = input_df.copy()
    standardized: list[str | None] = [standardize_smiles(s) for s in out["smiles"]]
    out["smiles_std"] = standardized
    out["valid_smiles"] = [s is not None for s in standardized]
    out["smiles_for_features"] = out["smiles_std"].fillna("")
    X_raw, valid = featurize_frame(out, "smiles_for_features")
    valid = valid & out["valid_smiles"].to_numpy()

    for assay in assays:
        bundle = load_bundle(model_dir / assay / "selected.joblib")
        probs = np.full(len(out), np.nan, dtype=float)
        if valid.any():
            X = bundle["preprocessor"].transform(X_raw[valid])
            probs[valid] = bundle["model"].predict_proba(X)[:, 1]
        out[f"{assay}_probability"] = probs
        out[f"{assay}_active"] = np.where(
            np.isnan(probs), np.nan, (probs >= bundle["threshold"]).astype(float)
        )
        out[f"{assay}_threshold"] = bundle["threshold"]
        out[f"{assay}_model"] = bundle["model_name"]
    return out.drop(columns=["smiles_for_features"])
