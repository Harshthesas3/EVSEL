"""Weighted fusion for the Phase 1 deck.

The deck asks for a "female-risk score" fusing the three modules. There is no
validated sex-specific or pregnancy outcome dataset in this workspace, so this
module is deliberately named a **composite screening index**: a documented,
unitless prioritisation score, not a validated risk estimate, not a probability,
and not an exposure or safety determination.

Every component is either a measured-endpoint model probability or a monotone
transform of a predicted measured endpoint (fish logBCF). Inhibitor and
substrate calls remain separate columns and are never merged.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr

# Weights are a project decision, not a fitted or validated quantity. The
# sensitivity table makes the consequence of changing them explicit.
BASE_WEIGHTS = {
    "endocrine": 0.35,
    "teratogen": 0.35,
    "bcf": 0.20,
    "cyp_inhibition": 0.10,
}

WEIGHT_SCHEMES: dict[str, dict[str, float]] = {
    "base": BASE_WEIGHTS,
    "endocrine_heavy": {
        "endocrine": 0.55,
        "teratogen": 0.25,
        "bcf": 0.10,
        "cyp_inhibition": 0.10,
    },
    "teratogen_heavy": {
        "endocrine": 0.25,
        "teratogen": 0.55,
        "bcf": 0.10,
        "cyp_inhibition": 0.10,
    },
    "equal": {
        "endocrine": 0.25,
        "teratogen": 0.25,
        "bcf": 0.25,
        "cyp_inhibition": 0.25,
    },
}

# Illustrative fat-fraction scenarios. These are NOT PBPK and do not estimate a
# human body burden. They only show how a partition-flavoured reading of fish
# logBCF shifts under a lower/higher fat fraction.
FAT_REFERENCE = 0.25
FAT_LOW = 0.20
FAT_HIGH = 0.35
BCF_MIDPOINT = 3.0
BCF_SCALE = 0.5

RISK_BANDS = [(0.33, "low"), (0.66, "moderate"), (np.inf, "high")]

ENDOGENOUS_COLUMNS = [
    "NR-ER_probability",
    "NR-ER-LBD_probability",
    "NR-Aromatase_probability",
    "PR_probability",
]
TERATOGEN_COLUMN = "TERATOSCORE_probability"
BCF_COLUMN = "BCF_logBCF"
CYP_INHIBITION_COLUMNS = [
    "CYP1A2_inhibition_probability",
    "CYP3A4_inhibition_probability",
]
CYP_SUBSTRATE_COLUMN = "CYP3A4_substrate_probability"


def _row_max(frame: pd.DataFrame, columns: list[str]) -> pd.Series:
    present = [c for c in columns if c in frame.columns]
    if not present:
        return pd.Series(np.nan, index=frame.index, dtype=float)
    return frame[present].max(axis=1, skipna=True)


def _sigmoid(value: np.ndarray | pd.Series) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.asarray(value, dtype=float)))


def bcf_component(log_bcf: pd.Series, fat_fraction: float = FAT_REFERENCE) -> pd.Series:
    """Map fish logBCF to a 0-1 bioaccumulation-tendency component.

    The midpoint logBCF=3.0 (~1,000 L/kg) is a common screening benchmark. When
    ``fat_fraction`` differs from the reference, a log10 partition offset is
    added. This is an illustrative scenario, not a pharmacokinetic model.
    """
    offset = np.log10(float(fat_fraction) / FAT_REFERENCE)
    return pd.Series(
        _sigmoid((log_bcf.to_numpy(dtype=float) + offset - BCF_MIDPOINT) / BCF_SCALE),
        index=log_bcf.index,
        name=f"bcf_tendency_{fat_fraction:.2f}",
    )


def risk_band(score: pd.Series) -> pd.Series:
    values = score.to_numpy(dtype=float)
    bands = np.full(len(score), "unknown", dtype=object)
    valid = ~np.isnan(values)
    bands[valid & (values < 0.33)] = "low"
    bands[valid & (values >= 0.33) & (values < 0.66)] = "moderate"
    bands[valid & (values >= 0.66)] = "high"
    return pd.Series(bands, index=score.index, name="risk_band")


def add_components(frame: pd.DataFrame) -> pd.DataFrame:
    """Add the four module-level components and the fat-fraction scenarios."""
    out = frame.copy()
    out["endocrine_component"] = _row_max(out, ENDOGENOUS_COLUMNS)
    out["teratogen_component"] = (
        out[TERATOGEN_COLUMN] if TERATOGEN_COLUMN in out.columns else np.nan
    )
    if BCF_COLUMN in out.columns:
        out["bcf_component_reference_fat"] = bcf_component(out[BCF_COLUMN], FAT_REFERENCE)
        out["bcf_component_low_fat"] = bcf_component(out[BCF_COLUMN], FAT_LOW)
        out["bcf_component_high_fat"] = bcf_component(out[BCF_COLUMN], FAT_HIGH)
        out["bcf_component"] = out["bcf_component_reference_fat"]
    else:
        out["bcf_component"] = np.nan
    out["cyp_inhibition_component"] = _row_max(out, CYP_INHIBITION_COLUMNS)
    out["cyp_substrate_component"] = (
        out[CYP_SUBSTRATE_COLUMN] if CYP_SUBSTRATE_COLUMN in out.columns else np.nan
    )
    return out


def _weighted_available(frame: pd.DataFrame, weights: dict[str, float]) -> pd.Series:
    component_names = {
        "endocrine": "endocrine_component",
        "teratogen": "teratogen_component",
        "bcf": "bcf_component",
        "cyp_inhibition": "cyp_inhibition_component",
    }
    total = pd.Series(0.0, index=frame.index)
    available_weight = pd.Series(0.0, index=frame.index)
    for key, column in component_names.items():
        values = frame[column].to_numpy(dtype=float)
        weight = float(weights[key])
        mask = ~np.isnan(values)
        total.loc[mask] += values[mask] * weight
        available_weight.loc[mask] += weight
    score = total / available_weight.replace(0.0, np.nan)
    return score.clip(0.0, 1.0)


def add_fusion(frame: pd.DataFrame) -> pd.DataFrame:
    out = add_components(frame)
    for scheme, weights in WEIGHT_SCHEMES.items():
        out[f"screening_index_{scheme}"] = _weighted_available(out, weights)
    out["composite_screening_index"] = out["screening_index_base"]
    out["risk_band"] = risk_band(out["composite_screening_index"])

    contributions = pd.DataFrame(index=out.index)
    for key, column in {
        "endocrine": "endocrine_component",
        "teratogen": "teratogen_component",
        "bcf": "bcf_component",
        "cyp_inhibition": "cyp_inhibition_component",
    }.items():
        contributions[key] = out[column] * BASE_WEIGHTS[key]
    has_any = contributions.notna().any(axis=1)
    drivers = contributions.fillna(-np.inf).idxmax(axis=1)
    drivers = drivers.where(has_any, "unavailable")
    out["dominant_driver"] = drivers
    out["available_components"] = contributions.notna().sum(axis=1)
    return out


def weight_sensitivity(frame: pd.DataFrame) -> pd.DataFrame:
    """Compare each weighting scheme with the base ranking on the scored set."""
    base = frame["screening_index_base"]
    rows: list[dict[str, object]] = []
    for scheme in WEIGHT_SCHEMES:
        column = f"screening_index_{scheme}"
        other = frame[column]
        valid = base.notna() & other.notna()
        if int(valid.sum()) < 3:
            rho = tau = None
            top3_overlap = None
        else:
            rho = float(spearmanr(base[valid], other[valid]).statistic)
            tau = float(kendalltau(base[valid], other[valid]).statistic)
            top_base = set(base[valid].nlargest(3).index)
            top_other = set(other[valid].nlargest(3).index)
            top3_overlap = len(top_base & top_other)
        rows.append(
            {
                "scheme": scheme,
                "weights": "; ".join(f"{k}={v:.2f}" for k, v in WEIGHT_SCHEMES[scheme].items()),
                "spearman_rho_vs_base": rho,
                "kendall_tau_vs_base": tau,
                "top3_overlap_with_base": top3_overlap,
                "n_scored": int(valid.sum()),
            }
        )
    return pd.DataFrame(rows)


def _normalise_name(value: str) -> str:
    return "".join(ch for ch in str(value).lower() if ch.isalnum())


def merge_regulatory_context(frame: pd.DataFrame, path: Path) -> pd.DataFrame:
    """Attach local RfD rows by chemical name, strictly as external context.

    The resulting columns are not combined arithmetically with the screening
    index: an RfD is an external dose in mg/kg-day, while the index is a
    unitless structural prioritisation score.
    """
    out = frame.copy()
    default_note = "No curated RfD row in the local regulatory_context.csv."
    out["regulatory_rfd_mg_kg_day"] = np.nan
    out["regulatory_authority"] = None
    out["regulatory_value_type"] = None
    out["regulatory_route"] = None
    out["regulatory_duration"] = None
    out["regulatory_pod"] = None
    out["regulatory_source_url"] = None
    out["regulatory_note"] = default_note
    out["regulatory_comparison"] = (
        "Not performed: an RfD is an external dose in mg/kg-day and the screening "
        "index is a unitless structural score, so a numeric comparison would be invalid."
    )
    if path is None or not Path(path).exists():
        return out

    reg = pd.read_csv(path)
    if "chemical" not in reg.columns:
        return out
    reg = reg.copy()
    reg["_key"] = reg["chemical"].map(_normalise_name)
    lookup = {row["_key"]: row for _, row in reg.iterrows()}
    for idx, row in out.iterrows():
        key = _normalise_name(row.get("name", ""))
        match = lookup.get(key)
        if match is None:
            continue
        if pd.notna(match.get("value")):
            out.at[idx, "regulatory_rfd_mg_kg_day"] = float(match["value"])
        out.at[idx, "regulatory_authority"] = match.get("authority")
        out.at[idx, "regulatory_value_type"] = match.get("value_type")
        out.at[idx, "regulatory_route"] = match.get("route")
        out.at[idx, "regulatory_duration"] = match.get("duration")
        pod = match.get("pod_type")
        if pd.notna(pod):
            out.at[idx, "regulatory_pod"] = (
                f"{pod} {match.get('pod_value')} {match.get('unit_pod')}"
            )
        out.at[idx, "regulatory_source_url"] = match.get("source_url")
        note = match.get("notes")
        out.at[idx, "regulatory_note"] = (
            default_note if pd.isna(note) or str(note).strip() == "" else str(note)
        )
    return out


def rank_screening(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out["rank_screening_index"] = out["composite_screening_index"].rank(
        method="min", ascending=False
    )
    for scheme in WEIGHT_SCHEMES:
        out[f"rank_{scheme}"] = out[f"screening_index_{scheme}"].rank(
            method="min", ascending=False
        )
    return out.sort_values(
        ["composite_screening_index", "name"], ascending=[False, True], na_position="last"
    ).reset_index(drop=True)


MODULE_COLUMNS = {
    "PR": ("PR_probability", "binary"),
    "TERATOSCORE": ("TERATOSCORE_probability", "binary"),
    "BCF": ("BCF_logBCF", "regression"),
    "CYP1A2_inhibition": ("CYP1A2_inhibition_probability", "binary"),
    "CYP3A4_inhibition": ("CYP3A4_inhibition_probability", "binary"),
    "CYP3A4_substrate": ("CYP3A4_substrate_probability", "binary"),
}


def score_frame(
    frame: pd.DataFrame,
    core_model_dir: Path,
    module_model_dir: Path,
    regulatory_path: Path | None = None,
    assays: list[str] | None = None,
) -> tuple[pd.DataFrame, list[str], list[str]]:
    """Score a SMILES frame through the core and extended models and fuse them.

    This is the single code path used by both ``screen`` and the live demo, so
    a prediction shown in the demo is exactly what the batch command produces.
    """
    from .extended import load_bundle as load_module_bundle, predict_bundle
    from .modeling import predict_dataframe

    scored = predict_dataframe(frame, core_model_dir, assays=assays)
    scored_modules: list[str] = []
    missing_modules: list[str] = []
    for endpoint, (column, task) in MODULE_COLUMNS.items():
        bundle_path = module_model_dir / endpoint / "selected.joblib"
        if not bundle_path.exists():
            scored[column] = np.nan
            missing_modules.append(endpoint)
            continue
        bundle = load_module_bundle(bundle_path)
        predictions, _ = predict_bundle(bundle, scored["smiles"].tolist())
        scored[column] = predictions
        if task == "binary":
            threshold = float(bundle["threshold"])
            scored[f"{endpoint}_active"] = np.where(
                np.isnan(predictions), np.nan, (predictions >= threshold).astype(float)
            )
            scored[f"{endpoint}_threshold"] = threshold
        scored[f"{endpoint}_model"] = bundle["model_name"]
        scored_modules.append(endpoint)

    scored = merge_regulatory_context(scored, regulatory_path)
    scored = add_fusion(scored)
    scored = rank_screening(scored)
    scored["disclaimer"] = DISCLAIMER
    return scored, scored_modules, missing_modules


DISCLAIMER = (
    "Composite screening index only. It is a documented weighted sum of measured-"
    "endpoint model outputs, not a validated female-specific or pregnancy risk "
    "score, not a probability, and not a safe-exposure determination. Inhibitor "
    "and substrate calls are separate and not interchangeable."
)
