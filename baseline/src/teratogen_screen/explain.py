from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap

from .config import FEATURE_NAMES, SEED
from .features import featurize_frame
from .modeling import load_bundle


def _normalise_shap_values(values: Any) -> np.ndarray:
    if isinstance(values, list):
        values = values[1] if len(values) > 1 else values[0]
    arr = np.asarray(values)
    if arr.ndim == 3:
        arr = arr[:, :, 1]
    if arr.ndim != 2:
        raise ValueError(f"Unexpected SHAP shape: {arr.shape}")
    return arr.astype(float)


def explain_assay(
    clean: pd.DataFrame,
    assay: str,
    model_dir: Path,
    out_dir: Path,
    max_samples: int = 120,
    seed: int = SEED,
) -> pd.DataFrame:
    metrics = json.loads((model_dir / assay / "metrics.json").read_text(encoding="utf-8"))
    model_name = metrics["shap_model"]
    bundle = load_bundle(model_dir / assay / f"{model_name}.joblib")

    test = clean[(clean["split"] == "test") & clean[assay].notna()].copy()
    if test.empty:
        raise ValueError(f"{assay}: no labeled test rows for SHAP")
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
        # shap's default tree-path-dependent path returns corrupt values for
        # scikit-learn 1.9 random forests (values ~1e15 instead of probabilities).
        # Interventional TreeSHAP with a train-only background restores additivity.
        background = clean[(clean["split"] == "train") & clean[assay].notna()]
        background = background.sample(
            n=min(100, len(background)), random_state=seed
        )
        X_bg_raw, bg_valid = featurize_frame(background, "smiles_std")
        X_background = bundle["preprocessor"].transform(X_bg_raw[bg_valid])
        explainer = shap.TreeExplainer(
            model, data=X_background, feature_perturbation="interventional"
        )
    else:
        explainer = shap.TreeExplainer(model)
    values = _normalise_shap_values(
        explainer.shap_values(X_sample, check_additivity=False)
    )

    mean_abs = np.abs(values).mean(axis=0)
    top = (
        pd.DataFrame({"feature": FEATURE_NAMES, "mean_abs_shap": mean_abs})
        .sort_values("mean_abs_shap", ascending=False)
        .head(30)
        .reset_index(drop=True)
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    top.to_csv(out_dir / "shap_top_features.csv", index=False)

    # Per-compound attributions for the top 10 features, useful for audit.
    top_idx = np.argsort(mean_abs)[-10:][::-1]
    sample_values = pd.DataFrame(
        values[:, top_idx],
        columns=[FEATURE_NAMES[i] for i in top_idx],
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
        "assay": assay,
        "model": model_name,
        "n_background_and_explained_samples": int(n),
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


def aggregate_shap_ranking(
    shap_roots: list[Path],
    out_csv: Path,
    out_md: Path,
    top_n: int = 20,
) -> pd.DataFrame:
    """Rank features by how often they appear near the top of each endpoint.

    This is a model-attribution ranking, not a list of proven toxicophores. A
    feature (for example a Morgan bit) can be important to a model for reasons
    other than a causal toxic mechanism.
    """
    frames: list[pd.DataFrame] = []
    for root in shap_roots:
        if not root.exists():
            continue
        for endpoint_dir in sorted(root.iterdir()):
            path = endpoint_dir / "shap_top_features.csv"
            if not path.exists():
                continue
            d = pd.read_csv(path).head(top_n).copy()
            if d.empty:
                continue
            d["endpoint"] = endpoint_dir.name
            d["rank"] = np.arange(1, len(d) + 1)
            maximum = float(d["mean_abs_shap"].max())
            d["normalized_importance"] = (
                d["mean_abs_shap"] / maximum if maximum > 0 else 0.0
            )
            frames.append(
                d[["endpoint", "feature", "rank", "mean_abs_shap", "normalized_importance"]]
            )
    if not frames:
        raise ValueError(f"No shap_top_features.csv files found under {shap_roots}")

    combined = pd.concat(frames, ignore_index=True)
    ranking = (
        combined.groupby("feature")
        .agg(
            n_endpoints=("endpoint", "nunique"),
            mean_normalized_importance=("normalized_importance", "mean"),
            best_rank=("rank", "min"),
            endpoints=("endpoint", lambda values: ", ".join(sorted(set(values)))),
        )
        .reset_index()
        .sort_values(
            ["n_endpoints", "mean_normalized_importance", "best_rank"],
            ascending=[False, False, True],
        )
        .reset_index(drop=True)
    )
    ranking.insert(0, "overall_rank", np.arange(1, len(ranking) + 1))
    ranking["evidence_note"] = (
        "Model feature attribution, not a proven toxicophore or causal mechanism."
    )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    ranking.to_csv(out_csv, index=False)

    lines = [
        "# Ranked SHAP features (model-attribution shortlist)",
        "",
        "**Not a proven toxicophore list.** Features are ranked by how often they "
        "appear near the top of an endpoint's SHAP table and by their normalised "
        "mean absolute SHAP value. Morgan bits are unnamed substructures unless a "
        "separate bit-to-substructure analysis is run.",
        "",
        "| Rank | Feature | Endpoints | Mean normalised importance | Best rank |",
        "|---:|---|---:|---:|---:|",
    ]
    for row in ranking.head(30).itertuples():
        lines.append(
            f"| {row.overall_rank} | `{row.feature}` | {row.n_endpoints} | "
            f"{row.mean_normalized_importance:.3f} | {row.best_rank} |"
        )
    lines += [
        "",
        "Source tables: `results/shap/<assay>/shap_top_features.csv` and "
        "`results/modules/shap/<endpoint>/shap_top_features.csv`.",
        "",
    ]
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return ranking
