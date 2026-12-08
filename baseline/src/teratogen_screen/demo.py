"""Live, offline demo for the Phase 1 screening models.

Run ``teratogen-screen demo`` from ``baseline/`` and open the printed URL.
The page scores a SMILES string through the same saved models and the same
fusion code path as the batch ``screen`` command.
"""

from __future__ import annotations

import argparse
import json
import math
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import numpy as np
import pandas as pd

from .config import ASSAYS
from .fusion import DISCLAIMER, score_frame

CORE_MODEL_DIR = "models"
MODULE_MODEL_DIR = "models/modules"
RESULTS_DIR = "results"

ENDPOINT_META: list[dict[str, Any]] = [
    {
        "key": "NR-ER",
        "label": "Estrogen receptor (NR-ER)",
        "group": "Core endocrine",
        "task": "binary",
        "column": "NR-ER_probability",
        "threshold": "NR-ER_threshold",
        "active": "NR-ER_active",
        "model": "NR-ER_model",
        "note": "Tox21 in-vitro estrogen-receptor pathway activity.",
    },
    {
        "key": "NR-ER-LBD",
        "label": "Estrogen receptor LBD",
        "group": "Core endocrine",
        "task": "binary",
        "column": "NR-ER-LBD_probability",
        "threshold": "NR-ER-LBD_threshold",
        "active": "NR-ER-LBD_active",
        "model": "NR-ER-LBD_model",
        "note": "Tox21 in-vitro ligand-binding-domain activity.",
    },
    {
        "key": "NR-Aromatase",
        "label": "Aromatase",
        "group": "Core endocrine",
        "task": "binary",
        "column": "NR-Aromatase_probability",
        "threshold": "NR-Aromatase_threshold",
        "active": "NR-Aromatase_active",
        "model": "NR-Aromatase_model",
        "note": "Tox21 in-vitro aromatase activity.",
    },
    {
        "key": "PR",
        "label": "Progesterone receptor (PR)",
        "group": "Extended endocrine",
        "task": "binary",
        "column": "PR_probability",
        "threshold": "PR_threshold",
        "active": "PR_active",
        "model": "PR_model",
        "note": "ToxCast human PR binding hit; small test set.",
    },
    {
        "key": "TERATOSCORE",
        "label": "Zebrafish developmental score",
        "group": "Developmental proxy",
        "task": "binary",
        "column": "TERATOSCORE_probability",
        "threshold": "TERATOSCORE_threshold",
        "active": "TERATOSCORE_active",
        "model": "TERATOSCORE_model",
        "note": "ToxCast zebrafish 144 hpf assay. Species proxy, not human teratogenicity.",
    },
    {
        "key": "BCF",
        "label": "Fish bioaccumulation (BCF)",
        "group": "Bioaccumulation",
        "task": "regression",
        "column": "BCF_logBCF",
        "model": "BCF_model",
        "note": "Predicted fish log10 BCF (L/kg), not human body burden.",
    },
    {
        "key": "CYP1A2_inhibition",
        "label": "CYP1A2 inhibition",
        "group": "CYP metabolism",
        "task": "binary",
        "column": "CYP1A2_inhibition_probability",
        "threshold": "CYP1A2_inhibition_threshold",
        "active": "CYP1A2_inhibition_active",
        "model": "CYP1A2_inhibition_model",
        "note": "Inhibition only; not a substrate or clearance call.",
    },
    {
        "key": "CYP3A4_inhibition",
        "label": "CYP3A4 inhibition",
        "group": "CYP metabolism",
        "task": "binary",
        "column": "CYP3A4_inhibition_probability",
        "threshold": "CYP3A4_inhibition_threshold",
        "active": "CYP3A4_inhibition_active",
        "model": "CYP3A4_inhibition_model",
        "note": "Inhibition only; not a substrate or clearance call.",
    },
    {
        "key": "CYP3A4_substrate",
        "label": "CYP3A4 substrate",
        "group": "CYP metabolism",
        "task": "binary",
        "column": "CYP3A4_substrate_probability",
        "threshold": "CYP3A4_substrate_threshold",
        "active": "CYP3A4_substrate_active",
        "model": "CYP3A4_substrate_model",
        "note": "Substrate status, reported separately from inhibition.",
    },
]

META_BY_KEY = {item["key"]: item for item in ENDPOINT_META}

COMPONENT_DEFS = [
    {
        "key": "endocrine",
        "label": "Endocrine",
        "weight": 0.35,
        "column": "endocrine_component",
        "detail": "max of NR-ER, NR-ER-LBD, NR-Aromatase and PR",
    },
    {
        "key": "teratogen",
        "label": "Developmental proxy",
        "weight": 0.35,
        "column": "teratogen_component",
        "detail": "zebrafish TERATOSCORE probability; not human teratogenicity",
    },
    {
        "key": "bcf",
        "label": "Bioaccumulation",
        "weight": 0.20,
        "column": "bcf_component",
        "detail": "fish logBCF mapped to 0-1; not PBPK or body burden",
    },
    {
        "key": "cyp_inhibition",
        "label": "CYP inhibition",
        "weight": 0.10,
        "column": "cyp_inhibition_component",
        "detail": "max of CYP1A2 and CYP3A4 inhibition",
    },
    {
        "key": "cyp_substrate",
        "label": "CYP3A4 substrate",
        "weight": None,
        "column": "cyp_substrate_component",
        "detail": "reported separately; not folded into the index",
    },
]

EXAMPLE_ORDER = [
    "genistein",
    "bisphenol_A",
    "tamoxifen",
    "caffeine",
    "atrazine",
    "thalidomide",
    "aspirin",
]


def _num(value: Any) -> float | None:
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        return None
    return float(value)


def _text(value: Any) -> str | None:
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        return None
    return str(value)


def _json_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        number = float(value)
        return None if math.isnan(number) or math.isinf(number) else number
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    return value


def _find_regulatory(explicit: str | None) -> Path | None:
    if explicit:
        path = Path(explicit)
        return path if path.exists() else None
    for candidate in [
        Path("reports/regulatory_context.csv"),
        Path("../reports/regulatory_context.csv"),
    ]:
        if candidate.exists():
            return candidate
    return None


class DemoScorer:
    """Scores one molecule through the exact batch screening code path.

    ``score`` calls the same ``fusion.score_frame`` used by ``screen``, so the
    saved models, preprocessing, thresholds and fusion are identical. The
    benchmark table is loaded once at startup.
    """

    def __init__(
        self,
        data_dir: Path,
        model_dir: Path,
        module_model_dir: Path,
        results_dir: Path,
        regulatory_path: Path | None,
    ) -> None:
        self.data_dir = data_dir
        self.model_dir = model_dir
        self.module_model_dir = module_model_dir
        self.results_dir = results_dir
        self.regulatory_path = regulatory_path
        self.benchmarks = self._load_benchmarks()
        self.examples = self._load_examples()

    def _load_examples(self) -> list[dict[str, str]]:
        path = Path("examples/example_input.csv")
        if not path.exists():
            return []
        table = pd.read_csv(path)
        if not {"name", "smiles"}.issubset(table.columns):
            return []
        rows = [
            {"name": str(row["name"]), "smiles": str(row["smiles"])}
            for _, row in table.iterrows()
        ]
        rank = {name: index for index, name in enumerate(EXAMPLE_ORDER)}
        rows.sort(key=lambda item: (rank.get(item["name"], 999), item["name"]))
        return rows

    def _load_benchmarks(self) -> list[dict[str, Any]]:
        path = self.results_dir / "benchmarks_all.csv"
        if not path.exists():
            return []
        table = pd.read_csv(path)
        selected = table[table["selected"].astype(bool)]
        rows: list[dict[str, Any]] = []
        for _, row in selected.iterrows():
            meta = META_BY_KEY.get(str(row["endpoint"]), {})
            if row["task"] == "binary":
                pos = _num(row.get("test_n_positive")) or 0.0
                neg = _num(row.get("test_n_negative")) or 0.0
                prevalence = pos / (pos + neg) if (pos + neg) else None
                rows.append(
                    {
                        "endpoint": row["endpoint"],
                        "label": meta.get("label", row["endpoint"]),
                        "task": "binary",
                        "model": row["model"],
                        "test_ap": _num(row.get("test_average_precision")),
                        "test_roc_auc": _num(row.get("test_roc_auc")),
                        "test_balanced_accuracy": _num(
                            row.get("test_balanced_accuracy")
                        ),
                        "test_f1": _num(row.get("test_f1")),
                        "prevalence": prevalence,
                        "test_n": _num(row.get("test_n")),
                    }
                )
            else:
                rows.append(
                    {
                        "endpoint": row["endpoint"],
                        "label": meta.get("label", row["endpoint"]),
                        "task": "regression",
                        "model": row["model"],
                        "test_r2": _num(row.get("test_r2")),
                        "test_mae": _num(row.get("test_mae")),
                        "test_rmse": _num(row.get("test_rmse")),
                        "test_pearson": _num(row.get("test_pearson")),
                        "test_n": _num(row.get("test_n")),
                    }
                )
        rank = {item["key"]: index for index, item in enumerate(ENDPOINT_META)}
        rows.sort(key=lambda item: rank.get(item["endpoint"], 999))
        return rows

    def _evidence_for(self, endpoint: str) -> dict[str, Any]:
        for row in self.benchmarks:
            if row["endpoint"] == endpoint:
                return {
                    key: value
                    for key, value in row.items()
                    if key not in {"endpoint", "label", "task", "model"}
                }
        return {}

    def score(self, name: str, smiles: str) -> dict[str, Any]:
        frame = pd.DataFrame([{"name": name or "custom", "smiles": smiles}])
        scored, _, missing = score_frame(
            frame,
            self.model_dir,
            self.module_model_dir,
            self.regulatory_path,
            assays=ASSAYS,
        )
        row = scored.iloc[0]
        valid = bool(row.get("valid_smiles", False))

        endpoints: list[dict[str, Any]] = []
        for meta in ENDPOINT_META:
            value = _num(row.get(meta["column"]))
            threshold = (
                _num(row.get(meta["threshold"])) if meta.get("threshold") else None
            )
            active = _num(row.get(meta.get("active"))) if meta.get("active") else None
            if not valid:
                call = "unknown"
            elif meta["task"] == "binary":
                call = "active" if active == 1.0 else "inactive"
            else:
                call = "predicted"
            endpoints.append(
                {
                    "key": meta["key"],
                    "label": meta["label"],
                    "group": meta["group"],
                    "task": meta["task"],
                    "value": value,
                    "threshold": threshold,
                    "call": call,
                    "model": _text(row.get(meta["model"])),
                    "note": meta["note"],
                    "evidence": self._evidence_for(meta["key"]),
                }
            )

        bcf_log = _num(row.get("BCF_logBCF"))
        component_values = {
            meta["key"]: _num(row.get(meta["column"])) for meta in COMPONENT_DEFS
        }
        components = []
        for meta in COMPONENT_DEFS:
            detail = meta["detail"]
            if meta["key"] == "bcf" and bcf_log is not None:
                low = _num(row.get("bcf_component_low_fat"))
                high = _num(row.get("bcf_component_high_fat"))
                detail = (
                    f"predicted logBCF {bcf_log:.2f}; "
                    f"low-fat scenario {low:.3f}, high-fat {high:.3f}"
                )
            components.append(
                {
                    "key": meta["key"],
                    "label": meta["label"],
                    "weight": meta["weight"],
                    "value": component_values[meta["key"]],
                    "detail": detail,
                    "in_index": meta["weight"] is not None,
                }
            )

        regulatory = {
            "matched": _num(row.get("regulatory_rfd_mg_kg_day")) is not None,
            "rfd": _num(row.get("regulatory_rfd_mg_kg_day")),
            "authority": _text(row.get("regulatory_authority")),
            "value_type": _text(row.get("regulatory_value_type")),
            "route": _text(row.get("regulatory_route")),
            "duration": _text(row.get("regulatory_duration")),
            "pod": _text(row.get("regulatory_pod")),
            "note": _text(row.get("regulatory_note")),
            "comparison": _text(row.get("regulatory_comparison")),
            "source_url": _text(row.get("regulatory_source_url")),
        }

        payload = {
            "ok": True,
            "valid": valid,
            "input": {
                "name": name or "custom",
                "smiles": smiles,
                "standardized": _text(row.get("smiles_std")),
            },
            "score": {
                "index": _num(row.get("composite_screening_index")),
                "band": _text(row.get("risk_band")) or "unknown",
                "driver": _text(row.get("dominant_driver")) or "unavailable",
                "available_components": int(
                    _num(row.get("available_components")) or 0
                ),
                "total_components": 4,
            },
            "components": components,
            "endpoints": endpoints,
            "regulatory": regulatory,
            "missing_modules": missing,
            "disclaimer": DISCLAIMER,
        }
        return _json_safe(payload)


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>EVSEL - live screening demo</title>
<style>
:root{
  --paper:#f4f0e6;
  --card:#fffdf8;
  --ink:#14232b;
  --muted:#5d6b6f;
  --line:#ded6c5;
  --teal:#0d766e;
  --teal-dark:#0a5a55;
  --teal-soft:#e0f1ec;
  --coral:#bc5424;
  --coral-soft:#f8e5da;
  --amber:#a96d16;
  --amber-soft:#f7edd8;
  --shadow:0 18px 50px rgba(28,42,45,.08);
  --radius:18px;
}
*{box-sizing:border-box}
html{scroll-behavior:smooth}
body{
  margin:0;
  color:var(--ink);
  font-family:"Segoe UI",system-ui,-apple-system,BlinkMacSystemFont,sans-serif;
  background:
    radial-gradient(circle at 7% -4%, rgba(13,118,110,.12), transparent 34rem),
    radial-gradient(circle at 102% 8%, rgba(188,84,36,.09), transparent 32rem),
    var(--paper);
  min-height:100vh;
}
body::before{
  content:"";position:fixed;inset:0;pointer-events:none;opacity:.25;
  background-image:linear-gradient(rgba(20,35,43,.045) 1px,transparent 1px),
                   linear-gradient(90deg,rgba(20,35,43,.045) 1px,transparent 1px);
  background-size:44px 44px;mask-image:linear-gradient(to bottom,#000,transparent 75%);
}
.page{position:relative;max-width:1280px;margin:0 auto;padding:26px 34px 54px}
.topbar{display:flex;align-items:center;justify-content:space-between;gap:20px;padding-bottom:20px;border-bottom:1px solid rgba(20,35,43,.14)}
.brand{display:flex;align-items:center;gap:12px}
.mark{width:44px;height:44px;border-radius:13px;background:var(--ink);color:#f9f5ea;display:grid;place-items:center;font-family:Georgia,serif;font-size:19px;letter-spacing:-.06em}
.brand strong{display:block;font-size:15px;letter-spacing:.16em}
.brand span{display:block;font-size:11.5px;color:var(--muted);letter-spacing:.06em;margin-top:2px}
.topmeta{display:flex;align-items:center;gap:10px;flex-wrap:wrap;justify-content:flex-end}
.live{display:inline-flex;align-items:center;gap:7px;font-size:12px;color:var(--teal-dark);background:var(--teal-soft);border:1px solid rgba(13,118,110,.2);padding:7px 11px;border-radius:999px}
.live i{width:7px;height:7px;border-radius:50%;background:var(--teal);box-shadow:0 0 0 4px rgba(13,118,110,.14)}
.pill{font-size:11.5px;color:var(--muted);border:1px solid var(--line);padding:7px 11px;border-radius:999px;background:rgba(255,253,248,.6)}
.hero{display:grid;grid-template-columns:minmax(0,1.5fr) minmax(260px,.7fr);gap:40px;align-items:end;padding:52px 0 38px}
.eyebrow{margin:0 0 14px;font-size:11.5px;font-weight:700;letter-spacing:.18em;text-transform:uppercase;color:var(--teal)}
.hero h1{margin:0;font-size:clamp(42px,5.4vw,68px);line-height:.98;letter-spacing:-.045em;font-weight:750}
.hero h1 em{font-family:Georgia,"Times New Roman",serif;font-weight:400;color:var(--teal);letter-spacing:-.03em}
.lede{margin:20px 0 0;max-width:680px;font-size:16px;line-height:1.6;color:var(--muted)}
.hero-aside{border-left:2px solid var(--teal);padding:4px 0 4px 18px;font-size:12.5px;line-height:1.65;color:var(--muted)}
.hero-aside strong{display:block;color:var(--ink);font-size:12px;letter-spacing:.08em;text-transform:uppercase;margin-bottom:7px}
.workspace{display:grid;grid-template-columns:minmax(300px,390px) minmax(0,1fr);gap:20px;align-items:start}
.panel{background:var(--card);border:1px solid var(--line);border-radius:var(--radius);box-shadow:var(--shadow)}
.input-panel{padding:24px;position:sticky;top:20px}
label{display:block;font-size:11px;font-weight:700;letter-spacing:.13em;text-transform:uppercase;color:var(--muted);margin:0 0 8px}
.field{margin-bottom:18px}
input,textarea{
  width:100%;border:1px solid #cfc6b4;border-radius:11px;background:#fffefb;color:var(--ink);
  padding:12px 13px;font:inherit;font-size:14px;outline:none;transition:border-color .15s,box-shadow .15s;
}
textarea{min-height:94px;resize:vertical;font-family:Consolas,"SFMono-Regular",monospace;font-size:13px;line-height:1.55}
input:focus,textarea:focus{border-color:var(--teal);box-shadow:0 0 0 3px rgba(13,118,110,.12)}
.hint{font-size:11.5px;color:var(--muted);margin:7px 0 0;line-height:1.45}
.chips{display:flex;flex-wrap:wrap;gap:7px;margin-top:9px}
.chip{border:1px solid var(--line);background:#fffefb;color:var(--ink);border-radius:999px;padding:7px 11px;font:inherit;font-size:12px;cursor:pointer;transition:.15s}
.chip:hover{border-color:var(--teal);color:var(--teal-dark);background:var(--teal-soft)}
.chip.active{border-color:var(--teal);background:var(--teal);color:#fff}
.run{width:100%;border:0;border-radius:12px;background:var(--ink);color:#fffaf0;padding:14px 18px;font:inherit;font-size:14px;font-weight:700;letter-spacing:.01em;cursor:pointer;display:flex;align-items:center;justify-content:space-between;transition:.15s}
.run:hover{background:var(--teal-dark)}
.run:disabled{opacity:.62;cursor:wait}
.privacy{margin-top:14px;padding-top:14px;border-top:1px solid var(--line);font-size:11.5px;color:var(--muted);line-height:1.55}
.result-panel{padding:26px;min-height:580px;transition:opacity .15s}
.result-panel.loading{opacity:.55}
.empty{display:flex;flex-direction:column;justify-content:center;min-height:520px;max-width:560px}
.empty .kicker{font-size:11px;letter-spacing:.16em;text-transform:uppercase;color:var(--teal);font-weight:700}
.empty h2{font-family:Georgia,serif;font-weight:400;font-size:34px;letter-spacing:-.02em;margin:10px 0 10px}
.empty p{color:var(--muted);line-height:1.65;font-size:14.5px}
.pipeline{display:flex;flex-wrap:wrap;gap:8px;margin-top:22px;align-items:center;font-size:11.5px;color:var(--muted)}
.pipeline span{border:1px solid var(--line);background:#fffefb;padding:7px 10px;border-radius:8px}
.pipeline b{color:var(--teal);font-size:14px}
.result-head{display:flex;align-items:flex-start;justify-content:space-between;gap:24px;padding-bottom:22px;border-bottom:1px solid var(--line)}
.result-kicker{font-size:11px;font-weight:700;letter-spacing:.15em;text-transform:uppercase;color:var(--muted)}
.compound{font-family:Georgia,serif;font-weight:400;font-size:30px;letter-spacing:-.02em;margin:5px 0 3px;word-break:break-word}
.smiles-line{font-family:Consolas,monospace;font-size:11.5px;color:var(--muted);word-break:break-all;max-width:520px}
.score-wrap{display:flex;align-items:center;gap:15px;flex-shrink:0}
.score-ring{--pct:0%;--band:var(--teal);width:132px;height:132px;border-radius:50%;background:conic-gradient(var(--band) var(--pct),#e8e1d3 0);display:grid;place-items:center;position:relative}
.score-ring::before{content:"";position:absolute;inset:11px;background:var(--card);border-radius:50%}
.score-ring div{position:relative;text-align:center}
.score-ring strong{display:block;font-size:35px;letter-spacing:-.05em;line-height:1;font-variant-numeric:tabular-nums}
.score-ring small{display:block;font-size:9.5px;letter-spacing:.13em;text-transform:uppercase;color:var(--muted);margin-top:5px}
.band{display:inline-block;border-radius:999px;padding:5px 10px;font-size:10.5px;font-weight:800;letter-spacing:.11em;text-transform:uppercase}
.band-high{background:var(--coral-soft);color:var(--coral)}
.band-moderate{background:var(--amber-soft);color:var(--amber)}
.band-low{background:var(--teal-soft);color:var(--teal-dark)}
.band-unknown{background:#ece8dd;color:var(--muted)}
.driver{font-size:12.5px;color:var(--muted);margin-top:9px}
.driver strong{color:var(--ink)}
.meta-row{display:flex;gap:8px;flex-wrap:wrap;margin:16px 0 20px}
.meta{font-size:11px;color:var(--muted);border:1px solid var(--line);border-radius:999px;padding:5px 9px;background:#fffefb}
.meta.warn{border-color:#e8c9b7;color:var(--coral);background:var(--coral-soft)}
.components{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px;margin-bottom:22px}
.comp{border:1px solid var(--line);border-radius:12px;padding:13px 14px;background:#fffefb}
.comp.wide{grid-column:span 2}
.comp-top{display:flex;justify-content:space-between;gap:8px;align-items:baseline}
.comp-name{font-size:12px;font-weight:700}
.comp-val{font-size:17px;font-variant-numeric:tabular-nums;letter-spacing:-.02em}
.comp-bar{height:5px;border-radius:99px;background:#e9e2d4;margin:9px 0 7px;overflow:hidden}
.comp-bar i{display:block;height:100%;border-radius:99px;background:var(--teal)}
.comp-detail{font-size:10.5px;color:var(--muted);line-height:1.45}
.weight{font-size:10px;color:var(--teal-dark);background:var(--teal-soft);padding:2px 6px;border-radius:5px;margin-left:5px;white-space:nowrap}
.table-title{display:flex;align-items:baseline;justify-content:space-between;gap:12px;margin:0 0 8px}
.table-title h3{font-size:13px;letter-spacing:.06em;text-transform:uppercase;margin:0}
.table-title span{font-size:11px;color:var(--muted)}
.table-scroll{overflow-x:auto;border:1px solid var(--line);border-radius:12px}
table{width:100%;border-collapse:collapse;font-size:12.5px;min-width:620px}
th{font-size:10px;letter-spacing:.09em;text-transform:uppercase;color:var(--muted);text-align:left;padding:10px 11px;background:#f7f2e8;border-bottom:1px solid var(--line);white-space:nowrap}
td{padding:10px 11px;border-bottom:1px solid #ece6d9;vertical-align:top}
tr:last-child td{border-bottom:0}
td.num{font-variant-numeric:tabular-nums;white-space:nowrap}
.group-row td{background:#fbf8f1;font-size:10px;font-weight:800;letter-spacing:.12em;text-transform:uppercase;color:var(--teal-dark);padding-top:8px;padding-bottom:8px}
.call{font-size:10px;font-weight:800;letter-spacing:.08em;text-transform:uppercase;border-radius:999px;padding:3px 7px;white-space:nowrap}
.call-active{background:var(--coral-soft);color:var(--coral)}
.call-inactive{background:var(--teal-soft);color:var(--teal-dark)}
.call-predicted{background:#ece8dd;color:var(--muted)}
.call-unknown{background:#ece8dd;color:var(--muted)}
.evidence{font-size:10.5px;color:var(--muted);white-space:nowrap}
.note-box{margin-top:18px;padding:13px 15px;border-radius:11px;border:1px solid var(--line);background:#fbf8f1;font-size:11.5px;line-height:1.55;color:var(--muted)}
.note-box strong{color:var(--ink)}
.note-box .rfd{font-size:16px;color:var(--ink);font-variant-numeric:tabular-nums}
.disclaimer{margin-top:12px;padding:13px 15px;border-radius:11px;border:1px solid #e9d2c2;background:var(--coral-soft);font-size:11.5px;line-height:1.55;color:#7a3a1e}
.error-box{padding:26px;border:1px solid #e9c7b6;background:var(--coral-soft);border-radius:12px;color:#7a3a1e;line-height:1.6}
.error-box strong{display:block;font-size:15px;margin-bottom:6px}
.evidence-section{margin-top:22px;display:grid;grid-template-columns:minmax(0,1fr) minmax(300px,420px);gap:20px;align-items:start}
.evidence-card{padding:22px;background:var(--card);border:1px solid var(--line);border-radius:var(--radius);box-shadow:var(--shadow)}
.evidence-card h2{font-size:18px;letter-spacing:-.02em;margin:0 0 8px}
.evidence-card p{font-size:12.5px;line-height:1.6;color:var(--muted);margin:0}
.stats{display:grid;grid-template-columns:repeat(3,1fr);gap:10px;margin-top:16px}
.stat{border:1px solid var(--line);border-radius:10px;padding:11px;background:#fffefb}
.stat strong{display:block;font-size:20px;letter-spacing:-.03em}
.stat span{font-size:10.5px;color:var(--muted)}
details{background:var(--card);border:1px solid var(--line);border-radius:var(--radius);box-shadow:var(--shadow);padding:0 20px}
summary{cursor:pointer;padding:20px 0;font-size:13px;font-weight:700;list-style:none;display:flex;justify-content:space-between;align-items:center;gap:12px}
summary::-webkit-details-marker{display:none}
summary::after{content:"+";font-size:18px;color:var(--teal);font-weight:400}
details[open] summary::after{content:"-"}
.bench-table{font-size:11px;min-width:520px;margin-bottom:18px}
.bench-table th,.bench-table td{padding:8px 8px}
.footer{margin-top:34px;padding-top:18px;border-top:1px solid rgba(20,35,43,.14);display:flex;justify-content:space-between;gap:20px;color:var(--muted);font-size:11px;line-height:1.6}
.footer code{font-family:Consolas,monospace;color:var(--ink)}
@media(max-width:980px){
  .page{padding:20px 20px 40px}
  .hero{grid-template-columns:1fr;padding:38px 0 28px;gap:24px}
  .hero-aside{border-left:0;border-top:1px solid var(--line);padding:16px 0 0}
  .workspace{grid-template-columns:1fr}
  .input-panel{position:static}
  .evidence-section{grid-template-columns:1fr}
  .result-head{flex-direction:column}
  .score-wrap{align-self:flex-start}
}
@media(max-width:560px){
  .components{grid-template-columns:1fr}
  .comp.wide{grid-column:auto}
  .hero h1{font-size:40px}
  .result-panel{padding:20px}
  .topmeta .pill{display:none}
  .stats{grid-template-columns:1fr}
  .footer{flex-direction:column}
}
</style>
</head>
<body>
<div class="page">
  <header class="topbar">
    <div class="brand">
      <div class="mark">EV</div>
      <div><strong>EVSEL</strong><span>Teratogen exclusion screening</span></div>
    </div>
    <div class="topmeta">
      <span class="live"><i></i> local model</span>
      <span class="pill">Phase 1 · research prototype</span>
    </div>
  </header>

  <section class="hero">
    <div>
      <p class="eyebrow">SMILES → measured-endpoint predictions → screening index</p>
      <h1>Type a chemical.<br><em>See what the models flag.</em></h1>
      <p class="lede">Nine models score structure against public endocrine, developmental, bioaccumulation and CYP endpoints. The composite index is a prioritisation heuristic for review — not a probability, not a pregnancy-risk score, and not a safety determination.</p>
    </div>
    <div class="hero-aside">
      <strong>What is live</strong>
      The actual saved Phase 1 models. Same preprocessing, thresholds and fusion code as the batch pipeline. Runs entirely offline on this machine.
    </div>
  </section>

  <section class="workspace">
    <form class="panel input-panel" id="score-form">
      <div class="field">
        <label for="name">Chemical name <span style="text-transform:none;letter-spacing:0;font-weight:400">(optional)</span></label>
        <input id="name" name="name" autocomplete="off" placeholder="e.g. genistein">
      </div>
      <div class="field">
        <label for="smiles">SMILES structure</label>
        <textarea id="smiles" name="smiles" spellcheck="false" placeholder="O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)ccc12"></textarea>
        <p class="hint">Salts are stripped to the parent. Invalid structures are rejected, not silently scored.</p>
      </div>
      <div class="field">
        <label>Try an example</label>
        <div class="chips" id="examples"></div>
      </div>
      <button class="run" id="score-btn" type="submit"><span>Run model</span><span>→</span></button>
      <p class="privacy"><strong>Offline.</strong> Nothing is uploaded. Predictions are generated by the local saved models and are for research demonstration only.</p>
    </form>

    <section class="panel result-panel" id="result" aria-live="polite">
      <div class="empty">
        <span class="kicker">Ready</span>
        <h2>Start with a molecule.</h2>
        <p>Pick an example or paste a SMILES string. The model returns measured-endpoint probabilities, a fish BCF estimate, the fusion index, and the benchmark evidence behind each endpoint.</p>
        <div class="pipeline"><span>SMILES</span><b>→</b><span>RDKit</span><b>→</b><span>8 classifiers + 1 regressor</span><b>→</b><span>screening index</span></div>
      </div>
    </section>
  </section>

  <section class="evidence-section">
    <div class="evidence-card">
      <h2>Benchmark evidence, built in</h2>
      <p>Every prediction comes from a model evaluated on a Bemis-Murcko scaffold-disjoint test split. Models and thresholds were selected on validation only; the test split was scored once. All nine saved models reload and reproduce their stored metrics.</p>
      <div class="stats">
        <div class="stat"><strong>9</strong><span>measured endpoints</span></div>
        <div class="stat"><strong>27</strong><span>model-endpoint pairs</span></div>
        <div class="stat"><strong>0</strong><span>scaffold overlaps</span></div>
      </div>
    </div>
    <details>
      <summary>Show held-out test performance <span style="font-weight:400;color:var(--muted);font-size:11px">selected model per endpoint</span></summary>
      <div class="table-scroll">
        <table class="bench-table" id="bench-table">
          <thead><tr><th>Endpoint</th><th>Model</th><th>Test metric</th><th>Test n</th></tr></thead>
          <tbody></tbody>
        </table>
      </div>
    </details>
  </section>

  <footer class="footer">
    <div><strong>Research prototype.</strong> Not for clinical, regulatory or individual safety decisions. Read the caveats on each prediction.</div>
    <div><code>teratogen-screen demo</code> · local only</div>
  </footer>
</div>

<script>
const form = document.getElementById('score-form');
const smilesEl = document.getElementById('smiles');
const nameEl = document.getElementById('name');
const btn = document.getElementById('score-btn');
const result = document.getElementById('result');
const examplesEl = document.getElementById('examples');
let examples = [];
let benchmarks = [];
let activeExample = null;

const fmt = (value, digits = 3) => {
  if (value === null || value === undefined || Number.isNaN(Number(value))) return '—';
  return Number(value).toFixed(digits);
};
const pct = (value) => {
  if (value === null || value === undefined || Number.isNaN(Number(value))) return '—';
  return (Number(value) * 100).toFixed(1) + '%';
};
const esc = (value) => String(value ?? '').replace(/[&<>"']/g, (char) => ({
  '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'
}[char]));
const bandClass = (band) => ['low', 'moderate', 'high'].includes(band) ? 'band-' + band : 'band-unknown';
const bandColor = (band) => band === 'high' ? '#bc5424' : band === 'moderate' ? '#a96d16' : band === 'low' ? '#0d766e' : '#8a8375';

function renderExamples() {
  examplesEl.innerHTML = '';
  examples.forEach((example) => {
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'chip';
    button.textContent = example.name.replaceAll('_', ' ');
    button.addEventListener('click', () => {
      smilesEl.value = example.smiles;
      nameEl.value = example.name;
      activeExample = example.name;
      document.querySelectorAll('.chip').forEach((chip) => chip.classList.remove('active'));
      button.classList.add('active');
      runScore();
    });
    examplesEl.appendChild(button);
  });
}

function evidenceText(endpoint) {
  const e = endpoint.evidence || {};
  if (endpoint.task === 'regression') {
    if (e.test_r2 === undefined) return '—';
    return `R² ${fmt(e.test_r2, 2)} · r ${fmt(e.test_pearson, 2)} · n ${e.test_n ?? '—'}`;
  }
  if (e.test_ap === undefined) return '—';
  return `AP ${fmt(e.test_ap, 2)} · ROC ${fmt(e.test_roc_auc, 2)} · n ${e.test_n ?? '—'}`;
}

function componentCard(component) {
  const value = component.value;
  const width = value === null || value === undefined ? 0 : Math.max(0, Math.min(100, Number(value) * 100));
  const weight = component.weight === null || component.weight === undefined
    ? '<span class="weight">separate</span>'
    : `<span class="weight">w ${fmt(component.weight, 2)}</span>`;
  return `<div class="comp ${component.in_index ? '' : 'wide'}">
    <div class="comp-top"><span class="comp-name">${esc(component.label)}${weight}</span><span class="comp-val">${fmt(value)}</span></div>
    <div class="comp-bar"><i style="width:${width}%"></i></div>
    <div class="comp-detail">${esc(component.detail)}</div>
  </div>`;
}

function endpointRows(endpoints) {
  let rows = '';
  let currentGroup = null;
  endpoints.forEach((endpoint) => {
    if (endpoint.group !== currentGroup) {
      currentGroup = endpoint.group;
      rows += `<tr class="group-row"><td colspan="5">${esc(currentGroup)}</td></tr>`;
    }
    const value = endpoint.task === 'regression'
      ? (endpoint.value === null ? '—' : fmt(endpoint.value, 2) + ' log₁₀ L/kg')
      : pct(endpoint.value);
    const threshold = endpoint.threshold === null || endpoint.threshold === undefined
      ? '' : `<div class="evidence">thr ${fmt(endpoint.threshold, 2)}</div>`;
    rows += `<tr>
      <td><strong>${esc(endpoint.label)}</strong><div class="evidence">${esc(endpoint.note)}</div></td>
      <td class="num">${value}${threshold}</td>
      <td><span class="call call-${esc(endpoint.call)}">${esc(endpoint.call)}</span><div class="evidence">${esc(endpoint.model || '—')}</div></td>
      <td class="evidence">${esc(evidenceText(endpoint))}</td>
      <td class="evidence">${endpoint.task === 'binary' ? (endpoint.evidence?.prevalence ? pct(endpoint.evidence.prevalence) : '—') : '—'}</td>
    </tr>`;
  });
  return rows;
}

function regulatoryBox(regulatory) {
  if (!regulatory) return '';
  if (!regulatory.matched) {
    return `<div class="note-box"><strong>Regulatory context</strong><br>${esc(regulatory.note || 'No curated RfD row for this chemical. Absence of an RfD is not evidence of safety.')}</div>`;
  }
  const rfd = regulatory.rfd === null ? 'No numeric RfD' : `${fmt(regulatory.rfd, 4)} mg/kg-day`;
  return `<div class="note-box">
    <strong>External regulatory context — not a comparison</strong><br>
    <span class="rfd">${rfd}</span> · ${esc(regulatory.authority || 'authority not recorded')}<br>
    ${esc(regulatory.value_type || '')}${regulatory.route ? ' · ' + esc(regulatory.route) : ''}${regulatory.duration ? ' / ' + esc(regulatory.duration) : ''}${regulatory.pod ? ' · POD ' + esc(regulatory.pod) : ''}<br>
    <span>${esc(regulatory.note || '')}</span>
  </div>`;
}

function renderResult(data) {
  if (!data.valid) {
    result.innerHTML = `<div class="error-box">
      <strong>Could not parse that SMILES.</strong>
      The structure was rejected before scoring, so no prediction was produced. Check the syntax and try again. Example: <code>CC(=O)Oc1ccccc1C(=O)O</code> (aspirin).
      <div class="hint" style="margin-top:10px">Input: ${esc(data.input.smiles || '')}</div>
    </div>`;
    return;
  }
  const score = data.score;
  const index = score.index;
  const pctValue = index === null ? 0 : Math.max(0, Math.min(100, Number(index) * 100));
  const color = bandColor(score.band);
  const name = data.input.name && data.input.name !== 'custom' ? data.input.name.replaceAll('_', ' ') : 'Custom molecule';
  const missing = (data.missing_modules || []).length
    ? `<span class="meta warn">${data.missing_modules.length} module(s) missing</span>` : '';
  const comps = data.components.filter((c) => c.in_index).map(componentCard).join('');
  const substrate = data.components.find((c) => !c.in_index);
  const validity = `<span class="meta">${score.available_components}/${score.total_components} components available</span>`;

  result.innerHTML = `
    <div class="result-head">
      <div>
        <div class="result-kicker">Composite screening index</div>
        <div class="compound">${esc(name)}</div>
        <div class="smiles-line">${esc(data.input.standardized || data.input.smiles)}</div>
        <div class="driver">Dominant driver: <strong>${esc(score.driver)}</strong></div>
      </div>
      <div class="score-wrap">
        <div class="score-ring" style="--pct:${pctValue}%;--band:${color}">
          <div><strong>${fmt(index)}</strong><small>unitless index</small></div>
        </div>
        <div><span class="band ${bandClass(score.band)}">${esc(score.band)}</span><div class="hint" style="max-width:120px">higher = more flags to review, not more toxic</div></div>
      </div>
    </div>
    <div class="meta-row">
      ${validity}
      <span class="meta">SMILES parsed</span>
      <span class="meta">not a validated risk score</span>
      ${missing}
    </div>
    <div class="components">${comps}${substrate ? componentCard(substrate) : ''}</div>
    <div class="table-title"><h3>Measured-endpoint predictions</h3><span>thresholds were fixed on validation only</span></div>
    <div class="table-scroll">
      <table>
        <thead><tr><th>Endpoint</th><th>Prediction</th><th>Call</th><th>Held-out test</th><th title="positive fraction of the labelled test set">POS.</th></tr></thead>
        <tbody>${endpointRows(data.endpoints)}</tbody>
      </table>
    </div>
    <div class="evidence" style="margin-top:6px">POS. = positive fraction of the labelled test set; it is context for AP, not a model output.</div>
    ${regulatoryBox(data.regulatory)}
    <div class="disclaimer">${esc(data.disclaimer)}</div>
  `;
}

async function runScore() {
  const smiles = smilesEl.value.trim();
  if (!smiles) {
    result.innerHTML = `<div class="error-box"><strong>Enter a SMILES string.</strong>Pick an example on the left, or paste a structure such as <code>CC(=O)Oc1ccccc1C(=O)O</code>.</div>`;
    smilesEl.focus();
    return;
  }
  btn.disabled = true;
  btn.firstElementChild.textContent = 'Scoring…';
  result.classList.add('loading');
  try {
    const response = await fetch('/api/predict', {
      method: 'POST',
      headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({smiles, name: nameEl.value.trim()}),
    });
    const data = await response.json();
    if (!response.ok || !data.ok) throw new Error(data.error || 'Scoring failed');
    renderResult(data);
  } catch (error) {
    result.innerHTML = `<div class="error-box"><strong>Scoring failed.</strong>${esc(error.message)}<div class="hint" style="margin-top:8px">Check that the demo server is still running in the terminal.</div></div>`;
  } finally {
    btn.disabled = false;
    btn.firstElementChild.textContent = 'Run model';
    result.classList.remove('loading');
  }
}

function renderBenchmarks() {
  const tbody = document.querySelector('#bench-table tbody');
  if (!tbody) return;
  tbody.innerHTML = benchmarks.map((row) => {
    let metric;
    if (row.task === 'binary') {
      metric = `AP ${fmt(row.test_ap, 2)} · ROC ${fmt(row.test_roc_auc, 2)} · BA ${fmt(row.test_balanced_accuracy, 2)}`;
    } else {
      metric = `R² ${fmt(row.test_r2, 2)} · RMSE ${fmt(row.test_rmse, 2)} · r ${fmt(row.test_pearson, 2)}`;
    }
    return `<tr><td><strong>${esc(row.label)}</strong></td><td>${esc(row.model)}</td><td class="num">${metric}</td><td class="num">${row.test_n ?? '—'}</td></tr>`;
  }).join('');
}

async function boot() {
  try {
    const [examplesResponse, benchmarksResponse] = await Promise.all([
      fetch('/api/examples'), fetch('/api/benchmarks')
    ]);
    const examplesData = await examplesResponse.json();
    const benchmarksData = await benchmarksResponse.json();
    examples = examplesData.examples || [];
    benchmarks = benchmarksData.benchmarks || [];
    renderExamples();
    renderBenchmarks();
    const preferred = examples.find((item) => item.name === 'genistein') || examples[0];
    if (preferred) {
      smilesEl.value = preferred.smiles;
      nameEl.value = preferred.name;
      activeExample = preferred.name;
      const chip = [...document.querySelectorAll('.chip')].find((item) => item.textContent === preferred.name.replaceAll('_', ' '));
      if (chip) chip.classList.add('active');
      runScore();
    }
  } catch (error) {
    console.error(error);
  }
}

form.addEventListener('submit', (event) => { event.preventDefault(); runScore(); });
document.addEventListener('keydown', (event) => {
  if ((event.ctrlKey || event.metaKey) && event.key === 'Enter') runScore();
});
boot();
</script>
</body>
</html>
"""


def make_handler(scorer: DemoScorer):
    class DemoHandler(BaseHTTPRequestHandler):
        server_version = "EVSELDemo/1.0"

        def _send(self, status: int, body: bytes, content_type: str) -> None:
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, payload: Any) -> None:
            self._send(
                status,
                json.dumps(_json_safe(payload)).encode("utf-8"),
                "application/json; charset=utf-8",
            )

        def _path(self) -> str:
            return urlparse(self.path).path

        def do_GET(self) -> None:  # noqa: N802 - BaseHTTPRequestHandler API
            path = self._path()
            if path == "/":
                self._send(200, HTML.encode("utf-8"), "text/html; charset=utf-8")
                return
            if path == "/api/examples":
                self._json(200, {"examples": scorer.examples})
                return
            if path == "/api/benchmarks":
                self._json(200, {"benchmarks": scorer.benchmarks})
                return
            if path == "/api/health":
                self._json(
                    200,
                    {
                        "ok": True,
                        "endpoints": len(ENDPOINT_META),
                        "models_loaded": True,
                        "examples": len(scorer.examples),
                        "disclaimer": DISCLAIMER,
                    },
                )
                return
            self._json(404, {"ok": False, "error": "Not found"})

        def do_POST(self) -> None:  # noqa: N802 - BaseHTTPRequestHandler API
            if self._path() != "/api/predict":
                self._json(404, {"ok": False, "error": "Not found"})
                return
            length = int(self.headers.get("Content-Length", "0"))
            if length > 20_000:
                self._json(413, {"ok": False, "error": "Request too large"})
                return
            try:
                payload = json.loads(self.rfile.read(length) or b"{}")
            except json.JSONDecodeError:
                self._json(400, {"ok": False, "error": "Invalid JSON"})
                return
            smiles = str(payload.get("smiles", "")).strip()
            name = str(payload.get("name", "")).strip()[:120]
            if not smiles:
                self._json(400, {"ok": False, "error": "SMILES is required"})
                return
            try:
                scored = scorer.score(name, smiles)
            except Exception as exc:  # pragma: no cover - defensive for live demo
                self._json(
                    500,
                    {"ok": False, "error": f"{type(exc).__name__}: {exc}"},
                )
                return
            self._json(200, scored)

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            print(f"[demo] {self.address_string()} {format % args}")

    return DemoHandler


def serve(args: argparse.Namespace) -> int:
    data_dir = Path(args.data_dir)
    results_dir = Path(args.results_dir)
    scorer = DemoScorer(
        data_dir,
        Path(args.model_dir),
        Path(args.module_model_dir),
        results_dir,
        _find_regulatory(args.regulatory),
    )
    if not scorer.examples:
        print("WARNING: examples/example_input.csv not found; use a custom SMILES.")

    handler = make_handler(scorer)
    try:
        httpd = ThreadingHTTPServer((args.host, args.port), handler)
    except OSError as exc:
        raise SystemExit(
            f"Could not start on {args.host}:{args.port}: {exc}\n"
            f"Try another port: teratogen-screen demo --port {args.port + 1}"
        ) from exc
    httpd.daemon_threads = True

    url = f"http://{args.host}:{args.port}"
    print("\nEVSEL live screening demo")
    print(f"  URL:    {url}")
    print(f"  Models: {Path(args.model_dir)} + {Path(args.module_model_dir)}")
    print(f"  Data:   {data_dir}")
    print("  Press Ctrl+C to stop.\n")
    if not args.no_browser:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping demo.")
    finally:
        httpd.server_close()
    return 0


def add_demo_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "demo",
        help="Launch the local interactive screening demo",
    )
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--model-dir", default=CORE_MODEL_DIR)
    parser.add_argument("--module-model-dir", default=MODULE_MODEL_DIR)
    parser.add_argument("--results-dir", default=RESULTS_DIR)
    parser.add_argument(
        "--regulatory",
        default=None,
        help="Optional regulatory_context.csv path; auto-detected when omitted",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not open a browser window automatically",
    )
    parser.set_defaults(func=serve)


if __name__ == "__main__":
    raise SystemExit("Run with: teratogen-screen demo")
