from __future__ import annotations

import argparse
import json
import platform
import shutil
import sys
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import __version__
from .benchmarks import verify_saved_models, write_benchmark_report
from .config import ASSAYS, SEED, TOX21_URL
from .demo import add_demo_parser
from .data import load_clean, prepare_dataset, sha256_file, write_json
from .explain import aggregate_shap_ranking, explain_assay
from .extended import (
    ALL_ENDPOINTS,
    BINARY_ENDPOINTS,
    REGRESSION_ENDPOINTS,
    TDC_ENDPOINTS,
    explain_endpoint,
    load_bcf_sdf,
    load_tdc,
    load_toxcast,
    prepare_endpoint,
    train_endpoint,
)
from .fusion import (
    DISCLAIMER,
    WEIGHT_SCHEMES,
    score_frame,
    weight_sensitivity,
)
from .modeling import fit_all, predict_dataframe


def _download(url: str, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url}\n  -> {out}")
    request = urllib.request.Request(
        url,
        headers={"User-Agent": f"teratogen-screen/{__version__} (public research)"},
    )
    with urllib.request.urlopen(request, timeout=120) as response, open(out, "wb") as fh:
        shutil.copyfileobj(response, fh)
    print(f"Downloaded {out.stat().st_size:,} bytes")


def _require_raw(path: Path) -> Path:
    if not path.exists():
        _download(TOX21_URL, path)
    return path


def _prepare(raw: Path, data_dir: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    clean, summary = prepare_dataset(raw)
    processed = data_dir / "processed"
    processed.mkdir(parents=True, exist_ok=True)
    clean.to_csv(processed / "tox21_clean.csv", index=False)
    summary["split_seed"] = int(clean.attrs.get("split_seed", SEED))
    summary["min_positives_any_assay_split"] = int(
        clean.attrs.get("min_pos_any_assay_split", -1)
    )
    summary["min_negatives_any_assay_split"] = int(
        clean.attrs.get("min_neg_any_assay_split", -1)
    )
    write_json(processed / "prepare_summary.json", summary)
    return clean, summary


def _markdown_report(metrics_df: pd.DataFrame, summary: dict[str, Any], model_dir: Path) -> str:
    selected = metrics_df[metrics_df["selected"]].copy()
    lines = [
        "# Tox21 assay-activity baseline - run report",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        "",
        "## Scope",
        "",
        "This run predicts **measured in-vitro Tox21 assay activity** for NR-ER, "
        "NR-ER-LBD and NR-Aromatase. It does not predict teratogenicity, "
        "female-specific risk, pregnancy risk, or a safe exposure level.",
        "",
        "## Data and split",
        "",
        f"- Input rows: {summary['input_rows']}",
        f"- Unique standardized compounds: {summary['unique_compounds']}",
        f"- Invalid SMILES rows: {summary['invalid_smiles_rows']}",
        f"- Duplicate rows removed: {summary['duplicate_rows_removed']}",
        f"- Scaffolds: {summary['scaffold_count']}",
        f"- Split method: {summary['split_method']}",
        f"- Scaffold overlaps (must all be 0): {summary['split_scaffold_overlap']}",
        "",
        "## Held-out test results (selected model per assay)",
        "",
        "| Assay | Selected model | Threshold | Test AP | Test balanced accuracy | Test F1 | Test pos/neg | TN/FP/FN/TP |",
        "|---|---|---:|---:|---:|---:|---|---|",
    ]
    for _, row in selected.iterrows():
        cm = f"{int(row['test_tn'])}/{int(row['test_fp'])}/{int(row['test_fn'])}/{int(row['test_tp'])}"
        ap = row["test_average_precision"]
        ap_txt = "n/a" if pd.isna(ap) else f"{float(ap):.3f}"
        lines.append(
            f"| {row['assay']} | {row['model']} | {float(row['threshold']):.3f} | "
            f"{ap_txt} | {float(row['test_balanced_accuracy']):.3f} | "
            f"{float(row['test_f1']):.3f} | {int(row['test_n_positive'])}/{int(row['test_n_negative'])} | {cm} |"
        )
    lines += [
        "",
        "## Model comparison",
        "",
        "| Assay | Model | Val AP | Test AP | Test BA | Test F1 |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for _, row in metrics_df.iterrows():
        vap = row["validation_average_precision"]
        tap = row["test_average_precision"]
        lines.append(
            f"| {row['assay']} | {row['model']} | "
            f"{'n/a' if pd.isna(vap) else f'{float(vap):.3f}'} | "
            f"{'n/a' if pd.isna(tap) else f'{float(tap):.3f}'} | "
            f"{float(row['test_balanced_accuracy']):.3f} | {float(row['test_f1']):.3f} |"
        )
    lines += [
        "",
        "## Guardrails",
        "",
        "- Labels are assay activity, not organism-level teratogenicity or pregnancy outcome.",
        "- Missing labels are excluded per assay; they are never imputed as inactive.",
        "- Scaffolds are disjoint across train/validation/test; thresholds use validation only.",
        "- SHAP values are model feature attributions, not causal claims.",
        "- CERAPP/OPERA predictions are reference predictions, not measured labels, and are not mixed into training.",
        "- Do not derive a female-risk score or safe exposure level from these probabilities.",
        "",
        f"Model artifacts: `{model_dir}`",
    ]
    return "\n".join(lines) + "\n"


def _versions() -> dict[str, str]:
    import rdkit
    import shap
    import sklearn
    import xgboost

    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "rdkit": rdkit.__version__,
        "scikit_learn": sklearn.__version__,
        "xgboost": xgboost.__version__,
        "shap": shap.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "teratogen_screen": __version__,
    }


def _module_label(name: str) -> str:
    for registry in (BINARY_ENDPOINTS, TDC_ENDPOINTS, REGRESSION_ENDPOINTS):
        if name in registry:
            return registry[name]["label"]
    raise ValueError(f"Unknown module endpoint: {name}")


def _module_summary_row(name: str) -> dict[str, Any]:
    for registry in (BINARY_ENDPOINTS, TDC_ENDPOINTS, REGRESSION_ENDPOINTS):
        if name in registry:
            return registry[name]
    raise ValueError(f"Unknown module endpoint: {name}")


def _modules_processed_dir(data_dir: Path) -> Path:
    return data_dir / "processed" / "modules"


def cmd_download(args: argparse.Namespace) -> int:
    _download(args.url, Path(args.out))
    return 0


TDC_DATAVERSE_FILES = {
    "toxcast.csv": 4259613,
    "CYP1A2_Veith.csv": 4259573,
    "CYP3A4_Veith.csv": 4259582,
    "CYP3A4_Substrate_CarbonMangels.csv": 4259581,
}
OPERA_DATA_URL = "https://github.com/kmansouri/OPERA/raw/master/OPERA_Data.zip"


def cmd_download_modules(args: argparse.Namespace) -> int:
    tdc_dir = Path(args.tdc_dir)
    opera_dir = Path(args.opera_dir)
    tdc_dir.mkdir(parents=True, exist_ok=True)
    opera_dir.mkdir(parents=True, exist_ok=True)

    for name, file_id in TDC_DATAVERSE_FILES.items():
        out = tdc_dir / name
        if out.exists() and out.stat().st_size > 0 and not args.force:
            print(f"Keeping existing {out} ({out.stat().st_size:,} bytes)")
            continue
        _download(f"https://dataverse.harvard.edu/api/access/datafile/{file_id}", out)

    bcf = opera_dir / "BCF_QR.sdf"
    if bcf.exists() and bcf.stat().st_size > 0 and not args.force:
        print(f"Keeping existing {bcf} ({bcf.stat().st_size:,} bytes)")
        return 0

    zip_path = Path(args.opera_zip)
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    if not zip_path.exists() or args.force:
        _download(OPERA_DATA_URL, zip_path)
    else:
        print(f"Keeping existing {zip_path} ({zip_path.stat().st_size:,} bytes)")

    with zipfile.ZipFile(zip_path) as archive:
        member = "BCF_QR.sdf"
        if member not in archive.namelist():
            raise ValueError(f"{member} not found in {zip_path}")
        with archive.open(member) as src, open(bcf, "wb") as dst:
            shutil.copyfileobj(src, dst)
    print(f"Extracted {bcf} ({bcf.stat().st_size:,} bytes)")
    return 0


def cmd_prepare_modules(args: argparse.Namespace) -> int:
    toxcast = Path(args.toxcast)
    tdc_dir = Path(args.tdc_dir)
    bcf = Path(args.bcf)
    out_dir = _modules_processed_dir(Path(args.data_dir))
    out_dir.mkdir(parents=True, exist_ok=True)

    summaries: dict[str, dict[str, Any]] = {}
    source_hashes: dict[str, str] = {"toxcast": sha256_file(toxcast), "BCF": sha256_file(bcf)}
    for name, spec in TDC_ENDPOINTS.items():
        source_hashes[name] = sha256_file(tdc_dir / spec["file"])
    for name, spec in BINARY_ENDPOINTS.items():
        print(f"Preparing {name} from {toxcast}")
        frame = load_toxcast(toxcast, spec["column"], name)
        _, summary = prepare_endpoint(frame, name, "binary", out_dir, seed=args.seed)
        summaries[name] = summary
    for name, spec in TDC_ENDPOINTS.items():
        path = tdc_dir / spec["file"]
        print(f"Preparing {name} from {path}")
        frame = load_tdc(path, name)
        _, summary = prepare_endpoint(frame, name, "binary", out_dir, seed=args.seed)
        summaries[name] = summary
    for name in REGRESSION_ENDPOINTS:
        print(f"Preparing {name} from {bcf}")
        frame = load_bcf_sdf(bcf)
        _, summary = prepare_endpoint(frame, name, "regression", out_dir, seed=args.seed)
        summaries[name] = summary

    write_json(
        out_dir / "modules_summary.json",
        {
            "source_files": {
                "toxcast": str(toxcast),
                "tdc_dir": str(tdc_dir),
                "bcf": str(bcf),
            },
            "source_sha256": source_hashes,
            "endpoints": summaries,
            "note": (
                "PR and TERATOSCORE are ToxCast measured assay hits. BCF is measured "
                "fish logBCF from OPERA's curated BCF_QR.sdf. CYP endpoints come from "
                "TDC Veith/Carbon-Mangels datasets; inhibition and substrate remain "
                "separate."
            ),
        },
    )
    print(json.dumps({name: {
        "unique_compounds": s["unique_compounds"],
        "scaffold_count": s["scaffold_count"],
        "split_counts": s["split_counts"],
    } for name, s in summaries.items()}, indent=2))
    print(f"\nProcessed module data: {out_dir}")
    return 0


def cmd_train_modules(args: argparse.Namespace) -> int:
    data_dir = Path(args.data_dir)
    model_dir = Path(args.model_dir)
    results_dir = Path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    processed = _modules_processed_dir(data_dir)

    metric_rows: list[dict[str, Any]] = []
    all_metrics: dict[str, Any] = {}
    shap_status: dict[str, str] = {}
    for name in args.endpoints:
        path = processed / f"{name}.csv"
        if not path.exists():
            raise FileNotFoundError(
                f"{path} missing; run prepare-modules first"
            )
        clean = pd.read_csv(path)
        print(f"Training {name} ({_module_summary_row(name)['group']})")
        metrics = train_endpoint(
            clean,
            name,
            _module_label(name),
            model_dir,
            seed=args.seed,
            n_estimators=args.n_estimators,
        )
        all_metrics[name] = metrics
        task = metrics["task"]
        for model_name in metrics["models"]:
            row: dict[str, Any] = {
                "endpoint": name,
                "task": task,
                "group": _module_summary_row(name)["group"],
                "model": model_name,
                "selected": model_name == metrics["selected_model"],
            }
            for split in ["train", "validation", "test"]:
                m = metrics["models"][model_name][split]
                keys = (
                    ["average_precision", "balanced_accuracy", "f1", "precision", "recall", "roc_auc"]
                    if task == "binary"
                    else ["r2", "mae", "rmse", "pearson"]
                )
                for key in keys:
                    row[f"{split}_{key}"] = m.get(key)
                row[f"{split}_n"] = m.get("n")
                if task == "binary":
                    row[f"{split}_n_positive"] = m.get("n_positive")
                    row[f"{split}_n_negative"] = m.get("n_negative")
                    for cm_key, cm_val in m["confusion_matrix"].items():
                        row[f"{split}_{cm_key}"] = cm_val
            metric_rows.append(row)

        if args.no_shap:
            shap_status[name] = "skipped by --no-shap"
            continue
        try:
            explain_endpoint(
                clean,
                name,
                model_dir,
                results_dir / "shap" / name,
                max_samples=args.shap_samples,
                seed=args.seed,
            )
            shap_status[name] = "ok"
        except Exception as exc:  # pragma: no cover - defensive
            shap_status[name] = f"failed: {type(exc).__name__}: {exc}"
            (results_dir / "shap").mkdir(parents=True, exist_ok=True)
            (results_dir / "shap" / f"{name}_error.txt").write_text(
                repr(exc), encoding="utf-8"
            )

    metrics_df = pd.DataFrame(metric_rows)
    metrics_df.to_csv(results_dir / "metrics_by_endpoint.csv", index=False)
    write_json(results_dir / "all_metrics.json", all_metrics)
    write_json(
        results_dir / "run_summary.json",
        {
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "versions": _versions(),
            "command": " ".join(sys.argv),
            "endpoints": args.endpoints,
            "selected_models": {
                name: all_metrics[name]["selected_model"] for name in args.endpoints
            },
            "shap_status": shap_status,
            "guardrail": (
                "PR and TERATOSCORE are measured ToxCast assay hits; TERATOSCORE is "
                "a zebrafish developmental proxy, not human teratogenicity. BCF is "
                "measured fish logBCF. CYP inhibition and substrate are separate. "
                "None of these outputs is a female-specific risk or safe-exposure claim."
            ),
        },
    )

    selected = metrics_df[metrics_df["selected"]]
    summary_path = processed / "modules_summary.json"
    if summary_path.exists():
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        (results_dir / "module_report.md").write_text(
            _module_markdown_report(all_metrics, summary), encoding="utf-8"
        )
    print("\nSelected model, held-out test metrics")
    print(selected.to_string(index=False))
    print(f"\nReport data: {results_dir}")
    print(f"Models: {model_dir}")
    return 0


def _module_markdown_report(
    all_metrics: dict[str, Any],
    summary: dict[str, Any],
) -> str:
    endpoints = summary.get("endpoints", {})
    lines = [
        "# Extended module results - PR, teratogenicity proxy, BCF and CYP",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        "",
        "## Scope",
        "",
        "Six measured public endpoints. PR and TERATOSCORE are ToxCast assay hits; "
        "TERATOSCORE is a **zebrafish developmental proxy**, not human or mammalian "
        "teratogenicity. BCF is measured fish logBCF (OPERA curated data). CYP "
        "inhibition and CYP3A4 substrate are separate endpoints and are never merged.",
        "",
        "## Data and scaffold splits",
        "",
        "| Endpoint | Task | Unique compounds | Scaffolds | Train | Validation | Test |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for name, metrics in all_metrics.items():
        info = endpoints.get(name, {})
        split = info.get("split_counts", {})
        def count(key: str) -> str:
            value = split.get(key, {})
            if "positive" in value:
                return f"{value.get('compounds', '?')} ({value.get('positive')}/{value.get('negative')})"
            return f"{value.get('compounds', '?')}"
        lines.append(
            f"| {name} | {metrics['task']} | {info.get('unique_compounds', '?')} | "
            f"{info.get('scaffold_count', '?')} | {count('train')} | "
            f"{count('validation')} | {count('test')} |"
        )

    lines += [
        "",
        "Binary split cells show `compounds (positive/negative)`. Scaffold overlap "
        "between every pair of splits is zero (see `verification.json`).",
        "",
        "## Held-out test results (selected model)",
        "",
        "| Endpoint | Model | Threshold | AP | Balanced accuracy | F1 | Precision | Recall | Pos/Neg | TN/FP/FN/TP |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for name, metrics in all_metrics.items():
        if metrics["task"] != "binary":
            continue
        model = metrics["selected_model"]
        m = metrics["models"][model]["test"]
        cm = m["confusion_matrix"]
        lines.append(
            f"| {name} | {model} | {m['threshold']:.3f} | {m['average_precision']:.3f} | "
            f"{m['balanced_accuracy']:.3f} | {m['f1']:.3f} | {m['precision']:.3f} | "
            f"{m['recall']:.3f} | {m['n_positive']}/{m['n_negative']} | "
            f"{cm['tn']}/{cm['fp']}/{cm['fn']}/{cm['tp']} |"
        )

    lines += [
        "",
        "## Held-out test results (regression)",
        "",
        "| Endpoint | Model | R2 | MAE | RMSE | Pearson | n |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for name, metrics in all_metrics.items():
        if metrics["task"] != "regression":
            continue
        model = metrics["selected_model"]
        m = metrics["models"][model]["test"]
        lines.append(
            f"| {name} | {model} | {m['r2']:.3f} | {m['mae']:.3f} | {m['rmse']:.3f} | "
            f"{m['pearson']:.3f} | {m['n']} |"
        )

    lines += [
        "",
        "## Model comparison",
        "",
        "| Endpoint | Model | Validation AP/RMSE | Test AP/RMSE | Test BA/R2 | Test F1/MAE | Selected |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for name, metrics in all_metrics.items():
        for model, by_split in metrics["models"].items():
            if metrics["task"] == "binary":
                val = f"AP {by_split['validation']['average_precision']:.3f}"
                test = f"AP {by_split['test']['average_precision']:.3f}"
                ba = f"BA {by_split['test']['balanced_accuracy']:.3f}"
                f1 = f"F1 {by_split['test']['f1']:.3f}"
            else:
                val = f"RMSE {by_split['validation']['rmse']:.3f}"
                test = f"RMSE {by_split['test']['rmse']:.3f}"
                ba = f"R2 {by_split['test']['r2']:.3f}"
                f1 = f"MAE {by_split['test']['mae']:.3f}"
            lines.append(
                f"| {name} | {model} | {val} | {test} | {ba} | {f1} | "
                f"{'yes' if model == metrics['selected_model'] else ''} |"
            )

    lines += [
        "",
        "## Reading the results honestly",
        "",
        "- PR has only 39 test compounds (10 positive). Its test AP 0.300 is much "
        "lower than validation AP 0.737; the selected model was chosen on validation "
        "only, and Random Forest/XGBoost happened to score higher on the tiny test set. "
        "Do not treat the selection as evidence that logistic regression generalises best.",
        "- TERATOSCORE's F1 is inflated by the 72/22 positive/negative test balance. "
        "It is a zebrafish developmental model, not a human teratogen classifier. In the "
        "demo screening, thalidomide (a known human teratogen) is not flagged, which is "
        "exactly the kind of failure the proxy cannot rule out.",
        "- CYP1A2 and CYP3A4 inhibition are the strongest modules. CYP3A4 substrate is "
        "weaker (test AP 0.581), so substrate calls should not be read as confidently.",
        "- BCF validation RMSE selected Ridge, but XGBoost had a much lower test RMSE "
        "(0.690 vs 0.906). The test split is shifted to lower logBCF values (mean 1.29 "
        "vs 2.01 train), so the held-out R2 understates rank correlation (Pearson 0.714).",
        "- SHAP values are model feature attributions, not causal effects or proven toxicophores.",
        "",
        "## Explicit gaps",
        "",
        "- No human/mammalian developmental toxicity classifier: ToxRefDB v3.0 could not "
        "be retrieved (Clowder API 401), and the public v2.0 summary has only effect-positive "
        "developmental/reproductive chemicals, so it cannot supply negatives.",
        "- No CYP1A2 substrate dataset was available in TDC; the CYP1A2 arm is inhibition only.",
        "- No validated sex-specific or pregnancy outcome dataset; no female-risk score is claimed.",
        "- No GNN; the CPU baseline modules above are the Phase 1 deliverable.",
        "",
    ]
    return "\n".join(lines) + "\n"


def cmd_report_modules(args: argparse.Namespace) -> int:
    data_dir = Path(args.data_dir)
    results_dir = Path(args.results_dir)
    all_metrics = json.loads((results_dir / "all_metrics.json").read_text(encoding="utf-8"))
    summary = json.loads(
        (_modules_processed_dir(data_dir) / "modules_summary.json").read_text(encoding="utf-8")
    )
    report = _module_markdown_report(all_metrics, summary)
    (results_dir / "module_report.md").write_text(report, encoding="utf-8")
    print(f"Module report: {results_dir / 'module_report.md'}")
    return 0


def cmd_report_benchmarks(args: argparse.Namespace) -> int:
    csv_path, md_path = write_benchmark_report(
        Path(args.results_dir),
        Path(args.data_dir),
        Path(args.reports_dir),
    )
    print(f"All-model benchmark table: {csv_path}")
    print(f"Consolidated benchmark report: {md_path}")
    return 0


def cmd_verify(args: argparse.Namespace) -> int:
    results = verify_saved_models(
        Path(args.data_dir),
        Path(args.model_dir),
        Path(args.module_model_dir),
        Path(args.results_dir),
    )
    core_ok = all(info["reload_metrics_match"] for info in results["core"].values())
    module_ok = all(
        info["reload_metrics_match"] for info in results["modules"].values()
    )
    overlap_ok = all(
        value == 0
        for info in list(results["core"].values()) + list(results["modules"].values())
        for value in info["scaffold_overlap"].values()
    )
    core_guard = results["guardrails"]["core"]
    module_guard = results["guardrails"]["module"]
    guard_ok = bool(
        core_guard["invalid_smiles_yields_nan"]
        and module_guard.get("invalid_smiles_yields_nan", False)
    )
    print(f"Core reload metrics match: {core_ok}")
    print(f"Module reload metrics match: {module_ok}")
    print(f"All pairwise scaffold overlaps zero: {overlap_ok}")
    print(f"Invalid SMILES yields NaN (core/module): {guard_ok}")
    return 0 if core_ok and module_ok and overlap_ok and guard_ok else 1


def cmd_rank_toxicophores(args: argparse.Namespace) -> int:
    results_dir = Path(args.results_dir)
    roots = [results_dir / "shap", results_dir / "modules" / "shap"]
    out_csv = Path(args.output) if args.output else results_dir / "toxicophore_ranking.csv"
    out_md = out_csv.with_suffix(".md")
    ranking = aggregate_shap_ranking(roots, out_csv, out_md, top_n=args.top_n)
    print(f"Ranked features: {out_csv}")
    print(ranking.head(15).to_string(index=False))
    return 0


def cmd_explain_modules(args: argparse.Namespace) -> int:
    processed = _modules_processed_dir(Path(args.data_dir))
    for name in args.endpoints:
        clean = pd.read_csv(processed / f"{name}.csv")
        explain_endpoint(
            clean,
            name,
            Path(args.model_dir),
            Path(args.results_dir) / "shap" / name,
            max_samples=args.shap_samples,
            seed=args.seed,
        )
        print(f"SHAP written for {name}")
    return 0


def _resolve_regulatory(path: str | None) -> Path | None:
    if path:
        candidate = Path(path)
        return candidate if candidate.exists() else None
    for candidate in [
        Path("reports/regulatory_context.csv"),
        Path("../reports/regulatory_context.csv"),
    ]:
        if candidate.exists():
            return candidate
    return None


def cmd_screen(args: argparse.Namespace) -> int:
    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    frame = pd.read_csv(input_path)
    if "smiles" not in frame.columns:
        raise ValueError("Input CSV must contain a 'smiles' column")
    if "name" not in frame.columns:
        frame["name"] = [f"compound_{i + 1}" for i in range(len(frame))]

    scored, scored_modules, missing_modules = score_frame(
        frame,
        Path(args.model_dir),
        Path(args.module_model_dir),
        _resolve_regulatory(args.regulatory),
        assays=args.assays,
    )
    for endpoint in missing_modules:
        print(f"WARNING: {endpoint} model missing; left blank")

    results_dir = Path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    scored.to_csv(output, index=False)

    sensitivity = weight_sensitivity(scored)
    sensitivity.to_csv(results_dir / "screening_weight_sensitivity.csv", index=False)

    report_lines = [
        "# Composite screening output",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat()}",
        "",
        f"**{DISCLAIMER}**",
        "",
        "## Components",
        "",
        "- Endocrine: maximum predicted probability across the three core Tox21 assays and PR.",
        "- Teratogen: ToxCast NHEERL zebrafish 144 hpf TERATOSCORE probability (species proxy).",
        f"- BCF: fish logBCF mapped to 0-1 with midpoint logBCF={3.0}; low/high body-fat columns are illustrative, not PBPK.",
        "- CYP inhibition: maximum of CYP1A2 and CYP3A4 inhibition probabilities; substrate is reported separately.",
        "",
        "## Weights",
        "",
        "| Scheme | Weights |",
        "|---|---|",
    ]
    for scheme, weights in WEIGHT_SCHEMES.items():
        pretty = ", ".join(f"{k} {v:.2f}" for k, v in weights.items())
        report_lines.append(f"| {scheme} | {pretty} |")

    report_lines += [
        "",
        "## Ranked results",
        "",
        "| Rank | Name | Index | Band | Driver | Endocrine | Teratogen | BCF | CYP inhibition | Valid |",
        "|---:|---|---:|---|---|---:|---:|---:|---:|---|",
    ]
    for _, row in scored.iterrows():
        def fmt(value: Any) -> str:
            return "n/a" if pd.isna(value) else f"{float(value):.3f}"

        report_lines.append(
            f"| {int(row['rank_screening_index']) if pd.notna(row['rank_screening_index']) else 'n/a'} | "
            f"{row['name']} | {fmt(row['composite_screening_index'])} | {row['risk_band']} | "
            f"{row['dominant_driver']} | {fmt(row['endocrine_component'])} | "
            f"{fmt(row['teratogen_component'])} | {fmt(row['bcf_component'])} | "
            f"{fmt(row['cyp_inhibition_component'])} | {bool(row['valid_smiles'])} |"
        )

    report_lines += [
        "",
        "## Weight sensitivity",
        "",
        "| Scheme | Spearman rho vs base | Kendall tau | Top-3 overlap |",
        "|---|---:|---:|---:|",
    ]
    for _, row in sensitivity.iterrows():
        rho = "n/a" if pd.isna(row["spearman_rho_vs_base"]) else f"{float(row['spearman_rho_vs_base']):.3f}"
        tau = "n/a" if pd.isna(row["kendall_tau_vs_base"]) else f"{float(row['kendall_tau_vs_base']):.3f}"
        top3 = "n/a" if pd.isna(row["top3_overlap_with_base"]) else str(int(row["top3_overlap_with_base"]))
        report_lines.append(f"| {row['scheme']} | {rho} | {tau} | {top3} |")

    report_lines += [
        "",
        "## Regulatory context",
        "",
        "RfD/NOAEL values are listed only where a curated local row matches the input name.",
        "No model probability is compared numerically with an RfD, because the index is",
        "unitless while an RfD is an external dose in mg/kg-day.",
        "",
        "| Name | RfD (mg/kg-day) | Authority | Route / duration | POD | Note |",
        "|---|---:|---|---|---|---|",
    ]
    for _, row in scored.iterrows():
        rfd = "n/a" if pd.isna(row.get("regulatory_rfd_mg_kg_day")) else f"{float(row['regulatory_rfd_mg_kg_day']):.4g}"
        note = str(row.get("regulatory_note", ""))
        if len(note) > 160:
            note = note[:157] + "..."
        route = row.get("regulatory_route") or "n/a"
        duration = row.get("regulatory_duration") or "n/a"
        report_lines.append(
            f"| {row['name']} | {rfd} | {row.get('regulatory_authority') or 'n/a'} | "
            f"{route} / {duration} | {row.get('regulatory_pod') or 'n/a'} | {note} |"
        )

    report_lines += [
        "",
        "## Guardrails",
        "",
        "- The index is an unvalidated prioritisation heuristic, not a probability and not a female-risk or pregnancy-risk estimate.",
        "- BCF is a fish bioconcentration endpoint; body-fat columns are illustrative scenarios, not human PBPK or body burden.",
        "- TERATOSCORE is a zebrafish developmental proxy, not mammalian/human teratogenicity.",
        "- CYP1A2 and CYP3A4 inhibition are separate from CYP3A4 substrate; no CYP1A2 substrate dataset was available.",
        "- Missing values stay missing; weights are renormalised over available components and `available_components` records coverage.",
        "",
        f"Scored CSV: `{output}`",
    ]
    (results_dir / "screening_report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print(f"Scored {len(scored)} rows; modules scored: {', '.join(scored_modules) or 'none'}")
    print(f"Screening CSV: {output}")
    print(f"Screening report: {results_dir / 'screening_report.md'}")
    print(scored[[
        "name",
        "composite_screening_index",
        "risk_band",
        "dominant_driver",
    ]].to_string(index=False))
    return 0


def cmd_prepare(args: argparse.Namespace) -> int:
    raw = _require_raw(Path(args.raw))
    clean, summary = _prepare(raw, Path(args.data_dir))
    print(json.dumps(summary, indent=2))
    print(f"\nProcessed data: {Path(args.data_dir) / 'processed' / 'tox21_clean.csv'}")
    print(f"Rows: {len(clean)}")
    return 0


def cmd_train(args: argparse.Namespace) -> int:
    raw = _require_raw(Path(args.raw))
    data_dir = Path(args.data_dir)
    model_dir = Path(args.model_dir)
    results_dir = Path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    clean, summary = _prepare(raw, data_dir)

    metrics_df, predictions, all_metrics = fit_all(
        clean, model_dir, assays=args.assays, seed=args.seed
    )
    metrics_df.to_csv(results_dir / "metrics_by_assay.csv", index=False)
    predictions.to_csv(results_dir / "test_predictions.csv", index=False)
    write_json(results_dir / "all_metrics.json", all_metrics)

    shap_status: dict[str, str] = {}
    for assay in args.assays:
        if args.no_shap:
            shap_status[assay] = "skipped by --no-shap"
            continue
        try:
            explain_assay(
                clean,
                assay,
                model_dir,
                results_dir / "shap" / assay,
                max_samples=args.shap_samples,
                seed=args.seed,
            )
            shap_status[assay] = "ok"
        except Exception as exc:  # pragma: no cover - defensive for optional dependency
            shap_status[assay] = f"failed: {type(exc).__name__}: {exc}"
            (results_dir / "shap").mkdir(parents=True, exist_ok=True)
            (results_dir / "shap" / f"{assay}_error.txt").write_text(
                repr(exc), encoding="utf-8"
            )

    report = _markdown_report(metrics_df, summary, model_dir)
    (results_dir / "run_report.md").write_text(report, encoding="utf-8")

    run_summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "versions": _versions(),
        "command": " ".join(sys.argv),
        "data": summary,
        "assays": args.assays,
        "shap_status": shap_status,
        "selected_models": {
            assay: all_metrics[assay]["selected_model"] for assay in args.assays
        },
        "guardrail": (
            "Assay activity prediction only; not a teratogenicity, female-specific, "
            "pregnancy-risk, or safe-exposure model."
        ),
    }
    write_json(results_dir / "run_summary.json", run_summary)

    selected = metrics_df[metrics_df["selected"]]
    print("\nSelected model, held-out test metrics")
    print(
        selected[
            [
                "assay",
                "model",
                "threshold",
                "test_average_precision",
                "test_balanced_accuracy",
                "test_f1",
                "test_n_positive",
                "test_n_negative",
            ]
        ].to_string(index=False)
    )
    print(f"\nReport: {results_dir / 'run_report.md'}")
    print(f"Models: {model_dir}")
    return 0


def cmd_explain(args: argparse.Namespace) -> int:
    clean = load_clean(Path(args.data_dir) / "processed" / "tox21_clean.csv")
    for assay in args.assays:
        explain_assay(
            clean,
            assay,
            Path(args.model_dir),
            Path(args.results_dir) / "shap" / assay,
            max_samples=args.shap_samples,
            seed=args.seed,
        )
        print(f"SHAP written for {assay}")
    return 0


def cmd_predict(args: argparse.Namespace) -> int:
    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    df = pd.read_csv(input_path)
    out = predict_dataframe(df, Path(args.model_dir), assays=args.assays)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output, index=False)
    valid = int(out["valid_smiles"].sum())
    print(f"Scored {len(out)} rows ({valid} valid SMILES) -> {output}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="teratogen-screen",
        description=(
            "CPU-first Tox21 NR-ER / NR-ER-LBD / NR-Aromatase assay-activity baseline. "
            "Reports assay activity only; not teratogenicity or safe exposure."
        ),
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("download", help="Download the DeepChem-hosted Tox21 CSV")
    p.add_argument("--url", default=TOX21_URL)
    p.add_argument("--out", default="data/raw/tox21.csv.gz")
    p.set_defaults(func=cmd_download)

    p = sub.add_parser("prepare", help="Standardize, deduplicate and scaffold-split")
    p.add_argument("--raw", default="data/raw/tox21.csv.gz")
    p.add_argument("--data-dir", default="data")
    p.set_defaults(func=cmd_prepare)

    p = sub.add_parser("train", help="Train and evaluate baseline models")
    p.add_argument("--raw", default="data/raw/tox21.csv.gz")
    p.add_argument("--data-dir", default="data")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--results-dir", default="results")
    p.add_argument("--assays", nargs="+", default=ASSAYS, choices=ASSAYS)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--shap-samples", type=int, default=120)
    p.add_argument("--no-shap", action="store_true")
    p.set_defaults(func=cmd_train)

    p = sub.add_parser("explain", help="Recompute SHAP outputs from saved models")
    p.add_argument("--data-dir", default="data")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--results-dir", default="results")
    p.add_argument("--assays", nargs="+", default=ASSAYS, choices=ASSAYS)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--shap-samples", type=int, default=120)
    p.set_defaults(func=cmd_explain)

    p = sub.add_parser("predict", help="Score a CSV with a smiles column")
    p.add_argument("--input", required=True)
    p.add_argument("--output", default="results/predictions.csv")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--assays", nargs="+", default=ASSAYS, choices=ASSAYS)
    p.set_defaults(func=cmd_predict)

    p = sub.add_parser(
        "download-modules",
        help="Download ToxCast, TDC CYP and OPERA BCF source files",
    )
    p.add_argument("--tdc-dir", default="data/raw/tdc")
    p.add_argument("--opera-dir", default="data/raw/opera")
    p.add_argument("--opera-zip", default="upstream/OPERA_data/OPERA_Data.zip")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=cmd_download_modules)

    p = sub.add_parser(
        "prepare-modules",
        help="Prepare PR, TERATOSCORE, BCF and CYP module datasets",
    )
    p.add_argument("--toxcast", default="data/raw/tdc/toxcast.csv")
    p.add_argument("--tdc-dir", default="data/raw/tdc")
    p.add_argument("--bcf", default="data/raw/opera/BCF_QR.sdf")
    p.add_argument("--data-dir", default="data")
    p.add_argument("--seed", type=int, default=SEED)
    p.set_defaults(func=cmd_prepare_modules)

    p = sub.add_parser(
        "train-modules",
        help="Train PR, TERATOSCORE, BCF and CYP module models",
    )
    p.add_argument("--data-dir", default="data")
    p.add_argument("--model-dir", default="models/modules")
    p.add_argument("--results-dir", default="results/modules")
    p.add_argument("--endpoints", nargs="+", default=ALL_ENDPOINTS, choices=ALL_ENDPOINTS)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--n-estimators", type=int, default=300)
    p.add_argument("--shap-samples", type=int, default=120)
    p.add_argument("--no-shap", action="store_true")
    p.set_defaults(func=cmd_train_modules)

    p = sub.add_parser(
        "explain-modules",
        help="Recompute SHAP outputs for extended module models",
    )
    p.add_argument("--data-dir", default="data")
    p.add_argument("--model-dir", default="models/modules")
    p.add_argument("--results-dir", default="results/modules")
    p.add_argument("--endpoints", nargs="+", default=ALL_ENDPOINTS, choices=ALL_ENDPOINTS)
    p.add_argument("--seed", type=int, default=SEED)
    p.add_argument("--shap-samples", type=int, default=120)
    p.set_defaults(func=cmd_explain_modules)

    p = sub.add_parser(
        "report-modules",
        help="Rebuild the extended module markdown report from saved metrics",
    )
    p.add_argument("--data-dir", default="data")
    p.add_argument("--results-dir", default="results/modules")
    p.set_defaults(func=cmd_report_modules)

    p = sub.add_parser(
        "report-benchmarks",
        help="Build one consolidated benchmark report + flat all-model table",
    )
    p.add_argument("--data-dir", default="data")
    p.add_argument("--results-dir", default="results")
    p.add_argument("--reports-dir", default="../reports")
    p.set_defaults(func=cmd_report_benchmarks)

    p = sub.add_parser(
        "verify",
        help="Reload every saved model and confirm stored test metrics",
    )
    p.add_argument("--data-dir", default="data")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--module-model-dir", default="models/modules")
    p.add_argument("--results-dir", default="results")
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser(
        "rank-toxicophores",
        help="Rank features across endpoint SHAP tables (attribution, not proof)",
    )
    p.add_argument("--results-dir", default="results")
    p.add_argument("--output", default=None)
    p.add_argument("--top-n", type=int, default=20)
    p.set_defaults(func=cmd_rank_toxicophores)

    p = sub.add_parser(
        "screen",
        help="Score a CSV, fuse modules, and write a ranked screening table",
    )
    p.add_argument("--input", required=True)
    p.add_argument("--output", default="results/screening.csv")
    p.add_argument("--model-dir", default="models")
    p.add_argument("--module-model-dir", default="models/modules")
    p.add_argument("--results-dir", default="results")
    p.add_argument("--assays", nargs="+", default=ASSAYS, choices=ASSAYS)
    p.add_argument("--regulatory", default=None)
    p.set_defaults(func=cmd_screen)

    add_demo_parser(sub)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
