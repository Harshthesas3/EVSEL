from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)

from .data import write_json
from .modeling import binary_metrics, load_bundle as load_core_bundle, predict_dataframe

CORE_ASSAYS = ["NR-ER", "NR-ER-LBD", "NR-Aromatase"]
SPLITS = ["train", "validation", "test"]


def _fmt(value: Any, digits: int = 3) -> str:
    if value is None:
        return "n/a"
    try:
        if pd.isna(value):
            return "n/a"
    except (TypeError, ValueError):
        pass
    return f"{float(value):.{digits}f}"


def _int(value: Any) -> str:
    if value is None or pd.isna(value):
        return "n/a"
    return f"{int(value):,}"


def _cm_text(row: pd.Series, prefix: str = "test") -> str:
    keys = ["tn", "fp", "fn", "tp"]
    if any(pd.isna(row.get(f"{prefix}_{key}")) for key in keys):
        return "n/a"
    return "/".join(str(int(row[f"{prefix}_{key}"])) for key in keys)


def _prevalence(row: pd.Series) -> float | None:
    pos = row.get("test_n_positive")
    neg = row.get("test_n_negative")
    if pos is None or neg is None or pd.isna(pos) or pd.isna(neg):
        return None
    total = float(pos) + float(neg)
    return float(pos) / total if total else None


def collect_model_rows(results_dir: Path) -> pd.DataFrame:
    """Normalise the core and extended metric tables into one 27-row frame."""
    core = pd.read_csv(results_dir / "metrics_by_assay.csv")
    core = core.rename(columns={"assay": "endpoint"})
    core["scope"] = "core"
    core["task"] = "binary"
    core["group"] = "core endocrine"

    module = pd.read_csv(results_dir / "modules" / "metrics_by_endpoint.csv")
    module["scope"] = "extended"

    columns = [
        "scope",
        "endpoint",
        "task",
        "group",
        "model",
        "selected",
        "threshold",
    ]
    for split in SPLITS:
        columns += [
            f"{split}_average_precision",
            f"{split}_roc_auc",
            f"{split}_balanced_accuracy",
            f"{split}_f1",
            f"{split}_precision",
            f"{split}_recall",
            f"{split}_r2",
            f"{split}_mae",
            f"{split}_rmse",
            f"{split}_pearson",
            f"{split}_n",
            f"{split}_n_positive",
            f"{split}_n_negative",
            f"{split}_tn",
            f"{split}_fp",
            f"{split}_fn",
            f"{split}_tp",
        ]
    combined = pd.concat([core, module], ignore_index=True, sort=False)
    for column in columns:
        if column not in combined:
            combined[column] = np.nan
    combined["selected"] = combined["selected"].astype(bool)
    endpoint_order = {
        endpoint: index
        for index, endpoint in enumerate(
            [
                *CORE_ASSAYS,
                "PR",
                "TERATOSCORE",
                "CYP1A2_inhibition",
                "CYP3A4_inhibition",
                "CYP3A4_substrate",
                "BCF",
            ]
        )
    }
    combined["_endpoint_order"] = combined["endpoint"].map(endpoint_order)
    combined = combined.sort_values(
        ["_endpoint_order", "selected", "model"],
        ascending=[True, False, True],
    )
    return combined[columns].reset_index(drop=True)


def _verification(results_dir: Path) -> dict[str, Any]:
    core_path = results_dir / "core_verification.json"
    module_path = results_dir / "modules" / "verification.json"
    merged: dict[str, Any] = {}
    if core_path.exists():
        merged.update(json.loads(core_path.read_text(encoding="utf-8")))
    if module_path.exists():
        merged.update(json.loads(module_path.read_text(encoding="utf-8")))
    return merged


def _headline_table(rows: pd.DataFrame) -> list[str]:
    selected = rows[rows["selected"]].copy()
    binary = selected[selected["task"] == "binary"]
    lines = [
        "| Endpoint | Group | Selected model | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | Test n (pos/neg) | Prevalence | AP / prevalence |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|",
    ]
    for _, row in binary.iterrows():
        prevalence = _prevalence(row)
        ap = row["test_average_precision"]
        lift = (
            float(ap) / prevalence
            if prevalence and ap is not None and not pd.isna(ap)
            else None
        )
        lines.append(
            f"| {row['endpoint']} | {row['group']} | {row['model']} | "
            f"{_fmt(ap)} | {_fmt(row['test_roc_auc'])} | "
            f"{_fmt(row['test_balanced_accuracy'])} | {_fmt(row['test_f1'])} | "
            f"{_fmt(row['test_precision'])} | {_fmt(row['test_recall'])} | "
            f"{_int(row['test_n'])} ({_int(row['test_n_positive'])}/{_int(row['test_n_negative'])}) | "
            f"{_fmt(prevalence)} | {_fmt(lift, 2)}x |"
        )
    return lines


def _core_all_models(rows: pd.DataFrame) -> list[str]:
    core = rows[rows["scope"] == "core"].copy()
    lines = [
        "| Assay | Model | Selected | Val AP | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | TN/FP/FN/TP |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for _, row in core.iterrows():
        lines.append(
            f"| {row['endpoint']} | {row['model']} | {'yes' if row['selected'] else ''} | "
            f"{_fmt(row['validation_average_precision'])} | "
            f"{_fmt(row['test_average_precision'])} | {_fmt(row['test_roc_auc'])} | "
            f"{_fmt(row['test_balanced_accuracy'])} | {_fmt(row['test_f1'])} | "
            f"{_fmt(row['test_precision'])} | {_fmt(row['test_recall'])} | {_cm_text(row)} |"
        )
    return lines


def _extended_binary_all_models(rows: pd.DataFrame) -> list[str]:
    extended = rows[(rows["scope"] == "extended") & (rows["task"] == "binary")]
    lines = [
        "| Endpoint | Group | Model | Selected | Val AP | Test AP | Test ROC-AUC | Test BA | Test F1 | Precision | Recall | TN/FP/FN/TP |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for _, row in extended.iterrows():
        lines.append(
            f"| {row['endpoint']} | {row['group']} | {row['model']} | "
            f"{'yes' if row['selected'] else ''} | "
            f"{_fmt(row['validation_average_precision'])} | "
            f"{_fmt(row['test_average_precision'])} | {_fmt(row['test_roc_auc'])} | "
            f"{_fmt(row['test_balanced_accuracy'])} | {_fmt(row['test_f1'])} | "
            f"{_fmt(row['test_precision'])} | {_fmt(row['test_recall'])} | {_cm_text(row)} |"
        )
    return lines


def _regression_all_models(rows: pd.DataFrame) -> list[str]:
    regression = rows[rows["task"] == "regression"]
    lines = [
        "| Endpoint | Model | Selected | Val RMSE | Test R2 | Test MAE | Test RMSE | Test Pearson | Test n |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, row in regression.iterrows():
        lines.append(
            f"| {row['endpoint']} | {row['model']} | {'yes' if row['selected'] else ''} | "
            f"{_fmt(row['validation_rmse'])} | {_fmt(row['test_r2'])} | "
            f"{_fmt(row['test_mae'])} | {_fmt(row['test_rmse'])} | "
            f"{_fmt(row['test_pearson'])} | {_int(row['test_n'])} |"
        )
    return lines


def _selection_delta(rows: pd.DataFrame) -> list[str]:
    selected = rows[rows["selected"]].copy()
    lines = [
        "| Endpoint | Validation metric | Test metric | Delta | Comment |",
        "|---|---:|---:|---:|---|",
    ]
    for _, row in selected.iterrows():
        if row["task"] == "binary":
            val = row["validation_average_precision"]
            test = row["test_average_precision"]
            delta = float(test) - float(val)
            if row["endpoint"] == "PR":
                comment = "Collapse on 39 test compounds; split-sensitive"
            elif row["endpoint"] == "TERATOSCORE":
                comment = "Stable, but zebrafish proxy and 77% test prevalence"
            else:
                comment = "Validation-only selection held up"
            lines.append(
                f"| {row['endpoint']} | AP {_fmt(val)} | AP {_fmt(test)} | "
                f"{delta:+.3f} | {comment} |"
            )
        else:
            val = row["validation_rmse"]
            test = row["test_rmse"]
            delta = float(test) - float(val)
            lines.append(
                f"| {row['endpoint']} | RMSE {_fmt(val)} | RMSE {_fmt(test)} | "
                f"{delta:+.3f} | Test split shifted low; Pearson {_fmt(row['test_pearson'])} |"
            )
    return lines


def _split_table(
    core_summary: dict[str, Any], module_summary: dict[str, Any]
) -> list[str]:
    lines = [
        "| Scope | Endpoint | Unique compounds | Scaffolds | Train | Validation | Test |",
        "|---|---|---:|---:|---|---|---|",
    ]
    core_split = core_summary.get("split_counts", {})
    for assay in CORE_ASSAYS:
        cells = []
        for split in SPLITS:
            info = core_split.get(split, {})
            assays = info.get("assays", {}).get(assay, {})
            cells.append(
                f"{_int(info.get('compounds'))} "
                f"({_int(assays.get('active'))}/{_int(assays.get('inactive'))})"
            )
        lines.append(
            f"| core | {assay} | {_int(core_summary.get('unique_compounds'))} | "
            f"{_int(core_summary.get('scaffold_count'))} | "
            + " | ".join(cells)
            + " |"
        )
    for name, info in module_summary.get("endpoints", {}).items():
        cells = []
        for split in SPLITS:
            detail = info.get("split_counts", {}).get(split, {})
            cell = _int(detail.get("compounds"))
            if "positive" in detail:
                cell += f" ({_int(detail.get('positive'))}/{_int(detail.get('negative'))})"
            elif "label_mean" in detail:
                cell += f" (mean {_fmt(detail.get('label_mean'), 2)})"
            cells.append(cell)
        lines.append(
            f"| extended | {name} | {_int(info.get('unique_compounds'))} | "
            f"{_int(info.get('scaffold_count'))} | "
            + " | ".join(cells)
            + " |"
        )
    return lines


def _verification_table(verification: dict[str, Any], rows: pd.DataFrame) -> list[str]:
    lines = [
        "| Endpoint | Reloaded model | Stored test metrics reproduced | Max pairwise scaffold overlap | Test n |",
        "|---|---|---|---:|---:|",
    ]
    for endpoint in rows["endpoint"].drop_duplicates():
        info = verification.get(endpoint)
        if not info:
            lines.append(f"| {endpoint} | n/a | not checked | n/a | n/a |")
            continue
        overlap = info.get("scaffold_overlap", {})
        max_overlap = max(overlap.values()) if overlap else None
        lines.append(
            f"| {endpoint} | {info.get('model', 'n/a')} | "
            f"{'yes' if info.get('reload_metrics_match') else 'NO'} | "
            f"{_int(max_overlap)} | {_int(info.get('n_test'))} |"
        )
    return lines


def _screening_lines(results_dir: Path) -> list[str]:
    csv_path = results_dir / "screening.csv"
    if not csv_path.exists():
        return ["Screening output not found. Run `screen` first.", ""]
    screening = pd.read_csv(csv_path)
    lines = [
        "| Rank | Compound | Index | Band | Driver | Endocrine | Teratogen | BCF | CYP inhibition | Available components |",
        "|---:|---|---:|---|---|---:|---:|---:|---:|---:|",
    ]
    for _, row in screening.iterrows():
        rank = row["rank_screening_index"]
        lines.append(
            f"| {_int(rank)} | {row['name']} | {_fmt(row['composite_screening_index'])} | "
            f"{row['risk_band']} | {row['dominant_driver']} | "
            f"{_fmt(row['endocrine_component'])} | {_fmt(row['teratogen_component'])} | "
            f"{_fmt(row['bcf_component'])} | {_fmt(row['cyp_inhibition_component'])} | "
            f"{_int(row.get('available_components'))} |"
        )
    return lines


def _sensitivity_lines(results_dir: Path) -> list[str]:
    path = results_dir / "screening_weight_sensitivity.csv"
    if not path.exists():
        return ["Weight sensitivity not found. Run `screen` first.", ""]
    table = pd.read_csv(path)
    lines = [
        "| Scheme | Spearman rho vs base | Kendall tau | Top-3 overlap | n scored |",
        "|---|---:|---:|---:|---:|",
    ]
    for _, row in table.iterrows():
        lines.append(
            f"| {row['scheme']} | {_fmt(row['spearman_rho_vs_base'])} | "
            f"{_fmt(row['kendall_tau_vs_base'])} | "
            f"{_int(row['top3_overlap_with_base'])} | {_int(row['n_scored'])} |"
        )
    return lines


def _feature_lines(results_dir: Path, limit: int = 10) -> list[str]:
    path = results_dir / "toxicophore_ranking.csv"
    if not path.exists():
        return ["Feature ranking not found. Run `rank-toxicophores` first.", ""]
    table = pd.read_csv(path).head(limit)
    lines = [
        "| Rank | Feature | Endpoints present | Mean normalised importance | Best rank |",
        "|---:|---|---:|---:|---:|",
    ]
    for _, row in table.iterrows():
        lines.append(
            f"| {_int(row['overall_rank'])} | {row['feature']} | "
            f"{_int(row['n_endpoints'])} | {_fmt(row['mean_normalized_importance'])} | "
            f"{_int(row['best_rank'])} |"
        )
    return lines


def build_benchmark_markdown(
    results_dir: Path,
    data_dir: Path,
    rows: pd.DataFrame,
    verification: dict[str, Any],
) -> str:
    core_summary = json.loads(
        (data_dir / "processed" / "prepare_summary.json").read_text(encoding="utf-8")
    )
    module_summary = json.loads(
        (data_dir / "processed" / "modules" / "modules_summary.json").read_text(
            encoding="utf-8"
        )
    )
    n_pairs = len(rows)
    n_endpoints = rows["endpoint"].nunique()

    lines: list[str] = [
        "# All Phase 1 benchmarks",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        "",
        "One consolidated view of every held-out benchmark in this project: "
        f"**{n_endpoints} endpoints, {n_pairs} model-endpoint pairs**, the selected "
        "model per endpoint, fusion/screening results, weight sensitivity and SHAP "
        "attribution. Regenerate with `teratogen-screen report-benchmarks`.",
        "",
        "All models are evaluated once on a Bemis-Murcko scaffold-disjoint test split. "
        "The model and probability threshold are chosen on the validation split only; "
        "the test split is never used for selection. Missing labels are excluded per "
        "endpoint and are never imputed as inactive.",
        "",
        "## 1. Headline: selected model per binary endpoint",
        "",
        *_headline_table(rows),
        "",
        "`Prevalence` is the positive fraction of the labelled test set. `AP / prevalence` "
        "is the average-precision lift over random ranking at that prevalence. AP is "
        "prevalence-sensitive, so a high AP on a 77%-positive test set (TERATOSCORE) is "
        "not comparable to a high AP on a 5%-positive test set. ROC-AUC is the more "
        "prevalence-stable column.",
        "",
        "### BCF regression (selected model)",
        "",
        "| Endpoint | Selected model | Test R2 | Test MAE | Test RMSE | Test Pearson | Test n |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    bcf = rows[(rows["task"] == "regression") & rows["selected"]]
    for _, row in bcf.iterrows():
        lines.append(
            f"| {row['endpoint']} | {row['model']} | {_fmt(row['test_r2'])} | "
            f"{_fmt(row['test_mae'])} | {_fmt(row['test_rmse'])} | "
            f"{_fmt(row['test_pearson'])} | {_int(row['test_n'])} |"
        )

    lines += [
        "",
        "## 2. Selection honesty: validation to test",
        "",
        "The selection rule is validation-only. A large negative delta is evidence that "
        "the validation estimate did not transfer, not a reason to re-pick on test.",
        "",
        *_selection_delta(rows),
        "",
        "## 3. Core Tox21 benchmarks: all 9 model pairs",
        "",
        "Three assays x three models. The selected row is the same model reported in "
        "`reports/results.md`; the full grid shows how much model choice mattered.",
        "",
        *_core_all_models(rows),
        "",
        "## 4. Extended benchmarks: all 15 binary model pairs",
        "",
        "PR and TERATOSCORE are ToxCast assay hits. TERATOSCORE is a zebrafish "
        "developmental proxy, not human or mammalian teratogenicity. CYP inhibition and "
        "CYP3A4 substrate are separate endpoints and are never merged.",
        "",
        *_extended_binary_all_models(rows),
        "",
        "## 5. Extended benchmarks: all 3 BCF regression pairs",
        "",
        "BCF is measured fish log10 bioconcentration factor (L/kg) from OPERA's curated "
        "`BCF_QR.sdf`. It is not a human body-burden endpoint.",
        "",
        *_regression_all_models(rows),
        "",
        "## 6. Data splits and leakage checks",
        "",
        "Binary cells show `compounds (positive/negative)`; BCF cells show "
        "`compounds (mean logBCF)`. Every split is Bemis-Murcko scaffold-disjoint.",
        "",
        *_split_table(core_summary, module_summary),
        "",
        "### Reload verification",
        "",
        "Every saved `selected.joblib` was reloaded, the test set was re-scored, and the "
        "stored metrics were compared. The command is `teratogen-screen verify`; raw "
        "output is in `results/core_verification.json` and "
        "`results/modules/verification.json`.",
        "",
        *_verification_table(verification, rows),
        "",
        "## 7. Fusion / composite screening benchmark",
        "",
        "The composite index is an **unvalidated, unitless weighted sum** of module "
        "outputs. It is not a probability, not a female-specific or pregnancy-risk score, "
        "and not a safe-exposure determination. Body-fat columns are illustrative "
        "partition scenarios, not PBPK.",
        "",
        "### Ranked screening output (smoke test, 7 compounds)",
        "",
        *_screening_lines(results_dir),
        "",
        "**Integrity check:** thalidomide, a known human teratogen, ranks low because the "
        "TERATOSCORE module measures a zebrafish developmental response. The index can "
        "miss real human hazards.",
        "",
        "### Weight sensitivity",
        "",
        *_sensitivity_lines(results_dir),
        "",
        "Seven compounds are a smoke test, not a ranking-stability benchmark. Re-check "
        "sensitivity on a larger screening set before relying on rank order.",
        "",
        "## 8. Cross-endpoint SHAP attribution",
        "",
        "Top-20 SHAP features per endpoint, aggregated across all nine endpoints. This is "
        "**model attribution, not a proven toxicophore list** and not causal evidence.",
        "",
        *_feature_lines(results_dir),
        "",
        "The dominance of lipophilicity (MolLogP) and size (MolWt) is a warning that the "
        "models lean on generic physicochemical properties. Morgan bits remain unnamed "
        "substructures in this representation.",
        "",
        "## 9. Where the benchmarks are weak",
        "",
        "- **PR:** only 39 test compounds (10 positive); test AP 0.300 vs validation AP "
        "0.737. Treat it as a feasibility result, not a usable PR classifier.",
        "- **TERATOSCORE:** the test split is 72 positive / 22 negative (77% prevalence), "
        "so F1 and AP look high. It is a zebrafish proxy; thalidomide is not flagged.",
        "- **CYP3A4 substrate:** test AP 0.581, clearly weaker than the two inhibition "
        "models. Do not read substrate and inhibition calls with the same confidence.",
        "- **BCF:** the test split is shifted low (test mean 1.29 vs 2.01 train), so R2 "
        "0.273 understates the rank correlation (Pearson 0.714). Validation selected "
        "Ridge; XGBoost scored better on test, which is a split-sensitivity warning.",
        "- **Fusion weights:** documented and fixed, not fitted. Sensitivity is measured "
        "on only seven compounds.",
        "- **No human/mammalian DART classifier:** ToxRefDB v3.0 was inaccessible and the "
        "public v2.0 summary has no negatives.",
        "",
        "## 10. Reproduce these benchmarks",
        "",
        "From `C:\\Project\\EVSEL\\baseline`:",
        "",
        "```powershell",
        "..\\.venv\\Scripts\\teratogen-screen.exe verify",
        "..\\.venv\\Scripts\\teratogen-screen.exe report-benchmarks",
        "```",
        "",
        "`report-benchmarks` reads the existing metric, screening, sensitivity and SHAP "
        "artifacts; it does not retrain or re-score. Retrain with the commands in "
        "`README.md`.",
        "",
        "## 11. Artifact index",
        "",
        "| Artifact | Path |",
        "|---|---|",
        "| This consolidated report | `reports/benchmarks.md` |",
        "| Flat all-model table (27 rows) | `baseline/results/benchmarks_all.csv` |",
        "| Core metrics | `baseline/results/metrics_by_assay.csv` |",
        "| Extended metrics | `baseline/results/modules/metrics_by_endpoint.csv` |",
        "| Core reload verification | `baseline/results/core_verification.json` |",
        "| Extended reload verification | `baseline/results/modules/verification.json` |",
        "| Screening output | `baseline/results/screening.csv` |",
        "| Weight sensitivity | `baseline/results/screening_weight_sensitivity.csv` |",
        "| SHAP ranking | `baseline/results/toxicophore_ranking.csv` |",
        "| Module report | `baseline/results/modules/module_report.md` |",
        "| Narrative results | `reports/results.md` |",
        "",
    ]
    return "\n".join(lines)


def write_benchmark_report(
    results_dir: Path,
    data_dir: Path,
    reports_dir: Path,
) -> tuple[Path, Path]:
    rows = collect_model_rows(results_dir)
    csv_path = results_dir / "benchmarks_all.csv"
    rows.to_csv(csv_path, index=False)
    verification = _verification(results_dir)
    markdown = build_benchmark_markdown(results_dir, data_dir, rows, verification)
    reports_dir.mkdir(parents=True, exist_ok=True)
    md_path = reports_dir / "benchmarks.md"
    md_path.write_text(markdown, encoding="utf-8")
    return csv_path, md_path


# ---------------------------------------------------------------- verification


def _regression_metrics(y_true: np.ndarray, pred: np.ndarray) -> dict[str, Any]:
    return {
        "r2": float(r2_score(y_true, pred)) if len(y_true) > 2 else None,
        "mae": float(mean_absolute_error(y_true, pred)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, pred))),
        "pearson": (
            float(np.corrcoef(y_true, pred)[0, 1])
            if len(y_true) > 2 and np.std(pred) > 0
            else None
        ),
    }


def _match(recomputed: dict[str, Any], stored: dict[str, Any]) -> tuple[bool, dict[str, Any]]:
    checks: dict[str, Any] = {}
    ok = True
    for key, value in recomputed.items():
        expected = stored.get(key)
        if value is None or expected is None or pd.isna(value) or pd.isna(expected):
            same = value is None and expected is None
        else:
            same = math.isclose(float(value), float(expected), rel_tol=0.0, abs_tol=1e-9)
        checks[key] = {"recomputed": value, "stored": expected}
        ok = ok and same
    return ok, checks


def _overlap(frame: pd.DataFrame) -> dict[str, int]:
    out: dict[str, int] = {}
    for a, b in [("train", "validation"), ("train", "test"), ("validation", "test")]:
        sa = set(frame.loc[frame["split"] == a, "scaffold"])
        sb = set(frame.loc[frame["split"] == b, "scaffold"])
        out[f"{a}__{b}"] = int(len(sa & sb))
    return out


def verify_saved_models(
    data_dir: Path,
    model_dir: Path,
    module_model_dir: Path,
    results_dir: Path,
) -> dict[str, Any]:
    """Reload every core/module selected model and confirm stored test metrics."""
    from .extended import load_bundle as load_module_bundle, predict_bundle
    from .features import featurize_frame

    results: dict[str, Any] = {}
    core_metrics = pd.read_csv(results_dir / "metrics_by_assay.csv")
    clean = pd.read_csv(data_dir / "processed" / "tox21_clean.csv")

    for assay in CORE_ASSAYS:
        bundle = load_core_bundle(model_dir / assay / "selected.joblib")
        labeled = clean[clean[assay].notna()].copy()
        labeled[assay] = labeled[assay].astype(int)
        test = labeled[labeled["split"] == "test"]
        X_raw, valid = featurize_frame(labeled, "smiles_std")
        if not valid.all():
            raise ValueError(f"{assay}: invalid standardized SMILES in saved data")
        test_mask = labeled["split"].eq("test").to_numpy()
        X_test = bundle["preprocessor"].transform(X_raw[test_mask])
        prob = bundle["model"].predict_proba(X_test)[:, 1]
        recomputed = binary_metrics(test[assay].to_numpy(dtype=int), prob, bundle["threshold"])
        stored_row = core_metrics[
            (core_metrics["assay"] == assay) & core_metrics["selected"]
        ].iloc[0]
        stored = {
            "average_precision": stored_row["test_average_precision"],
            "balanced_accuracy": stored_row["test_balanced_accuracy"],
            "f1": stored_row["test_f1"],
            "precision": stored_row["test_precision"],
            "recall": stored_row["test_recall"],
        }
        ok, checks = _match(
            {key: recomputed[key] for key in stored},
            stored,
        )
        results[assay] = {
            "model": bundle["model_name"],
            "task": "binary",
            "reload_metrics_match": bool(ok),
            "checks": checks,
            "scaffold_overlap": _overlap(labeled),
            "n_test": int(len(test)),
        }

    # Invalid-SMILES guardrail: never silently score an unparseable structure.
    probe = pd.DataFrame(
        {"name": ["invalid_probe"], "smiles": ["not_a_smiles"]}
    )
    scored_probe = predict_dataframe(probe, model_dir, assays=CORE_ASSAYS)
    invalid_is_nan = bool(
        scored_probe[[f"{assay}_probability" for assay in CORE_ASSAYS]]
        .isna()
        .all()
        .all()
    )
    write_json(
        results_dir / "core_verification.json",
        results,
    )
    core_guard = {
        "invalid_smiles_yields_nan": invalid_is_nan,
        "invalid_smiles_marked_invalid": bool(
            not scored_probe["valid_smiles"].iloc[0]
        ),
    }

    module_metrics = pd.read_csv(results_dir / "modules" / "metrics_by_endpoint.csv")
    module_results: dict[str, Any] = {}
    processed = data_dir / "processed" / "modules"
    for path in sorted(processed.glob("*.csv")):
        name = path.stem
        if name == "modules":
            continue
        selected_rows = module_metrics[
            (module_metrics["endpoint"] == name) & module_metrics["selected"]
        ]
        if selected_rows.empty:
            continue
        bundle = load_module_bundle(module_model_dir / name / "selected.joblib")
        frame = pd.read_csv(path)
        test = frame[frame["split"] == "test"].reset_index(drop=True)
        prob, valid = predict_bundle(bundle, test["smiles_std"].tolist())
        if not valid.all():
            raise ValueError(f"{name}: invalid standardized SMILES in saved test data")
        if bundle["task"] == "binary":
            recomputed = binary_metrics(
                test["label"].to_numpy(dtype=int), prob, float(bundle["threshold"])
            )
            stored_row = selected_rows.iloc[0]
            stored = {
                "average_precision": stored_row["test_average_precision"],
                "balanced_accuracy": stored_row["test_balanced_accuracy"],
                "f1": stored_row["test_f1"],
                "precision": stored_row["test_precision"],
                "recall": stored_row["test_recall"],
            }
            recomputed = {key: recomputed[key] for key in stored}
        else:
            recomputed = _regression_metrics(
                test["label"].to_numpy(dtype=float), prob
            )
            stored_row = selected_rows.iloc[0]
            stored = {
                "r2": stored_row["test_r2"],
                "mae": stored_row["test_mae"],
                "rmse": stored_row["test_rmse"],
                "pearson": stored_row["test_pearson"],
            }
        ok, checks = _match(recomputed, stored)
        module_results[name] = {
            "model": bundle["model_name"],
            "task": bundle["task"],
            "reload_metrics_match": bool(ok),
            "checks": checks,
            "scaffold_overlap": _overlap(frame),
            "n_test": int(len(test)),
        }

    write_json(results_dir / "modules" / "verification.json", module_results)

    module_guard: dict[str, Any] = {"checked": False}
    probe_name = "PR" if "PR" in module_results else next(iter(module_results), None)
    if probe_name is not None:
        probe_bundle = load_module_bundle(
            module_model_dir / probe_name / "selected.joblib"
        )
        probe_prob, probe_valid = predict_bundle(probe_bundle, ["not_a_smiles"])
        module_guard = {
            "checked": True,
            "endpoint": probe_name,
            "invalid_smiles_yields_nan": bool(np.isnan(probe_prob).all()),
            "invalid_smiles_marked_invalid": bool(not probe_valid.any()),
        }
    guardrails = {"core": core_guard, "module": module_guard}
    write_json(results_dir / "guardrail_checks.json", guardrails)
    return {"core": results, "modules": module_results, "guardrails": guardrails}
