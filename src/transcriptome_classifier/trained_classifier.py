"""Locked elastic-net immune-archetype classifier scoring and cohort QC."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from .nanostring_norm import (
    load_validation_module,
    normalize_raw_dataframe,
    read_alias_order,
    read_raw_nanostring,
    relabel_sample_columns_by_position,
    fail_on_rotated_validation_aliases,
)

ARCHETYPE_LABELS = {
    1: "low immune",
    2: "cytotoxic predominant",
    3: "complex immune",
}


@dataclass(frozen=True)
class ClassifierQC:
    n_samples: int
    n_missing_model_genes: int
    missing_model_genes: tuple[str, ...]
    pred_low_immune: int
    max_prob_low_immune: float
    median_prob_low_immune: float
    cohort_shift_warning: bool
    warnings: tuple[str, ...]


def load_model_bundle(model_path: Path) -> dict:
    try:
        import joblib
    except ImportError as exc:
        raise ImportError("joblib is required for trained classifier scoring") from exc
    return joblib.load(model_path)


def standard_scaler_means(bundle: dict) -> dict[str, float]:
    gene_order = [str(gene) for gene in bundle["gene_order"]]
    pipeline = bundle["pipeline"]
    scaler = None
    if hasattr(pipeline, "named_steps"):
        scaler = pipeline.named_steps.get("standardscaler")
        if scaler is None:
            scaler = pipeline.named_steps.get("scaler")
    if scaler is None or not hasattr(scaler, "mean_"):
        return {}
    return dict(zip(gene_order, scaler.mean_, strict=True))


def align_expression_to_model(
    expression: pd.DataFrame,
    bundle: dict,
) -> tuple[pd.DataFrame, list[str]]:
    gene_order = [str(gene) for gene in bundle["gene_order"]]
    missing = [gene for gene in gene_order if gene not in expression.index]
    if missing:
        scaler_means = standard_scaler_means(bundle)
        if not all(gene in scaler_means for gene in missing):
            raise ValueError(
                f"{len(missing)} model genes are missing from the input, e.g. {missing[:5]}"
            )
        for gene in missing:
            expression.loc[gene] = scaler_means[gene]
    matrix = expression.loc[gene_order].T.apply(pd.to_numeric, errors="coerce")
    if matrix.isna().any().any():
        raise ValueError(f"Model matrix contains {int(matrix.isna().sum().sum())} NA")
    return matrix, missing


def score_expression_matrix(
    expression: pd.DataFrame,
    bundle: dict,
    *,
    lo_unlikely_max_prob: float = 0.1,
    lo_unlikely_sample_fraction: float = 0.95,
) -> tuple[pd.DataFrame, ClassifierQC]:
    matrix, missing = align_expression_to_model(expression.copy(), bundle)
    class_names = [int(value) for value in bundle["class_names"]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        probabilities = bundle["pipeline"].predict_proba(matrix.to_numpy())
    if not np.isfinite(probabilities).all():
        raise ValueError("Classifier returned non-finite probabilities")

    predicted = [class_names[index] for index in probabilities.argmax(axis=1)]
    output = pd.DataFrame({"patient_alias": matrix.index, "trained_classifier": predicted})
    output["trained_classifier_label"] = output["trained_classifier"].map(ARCHETYPE_LABELS)
    for index, class_name in enumerate(class_names):
        output[f"trained_classifier_prob_{class_name}"] = probabilities[:, index]
    output["trained_classifier_max_probability"] = probabilities.max(axis=1)

    prob_lo = probabilities[:, 0]
    low_fraction = float(np.mean(prob_lo < lo_unlikely_max_prob))
    no_lo_assigned = int((output["trained_classifier"] == 1).sum()) == 0
    max_prob_lo = float(prob_lo.max())
    cohort_shift = no_lo_assigned and (
        low_fraction >= lo_unlikely_sample_fraction or max_prob_lo < 0.35
    )
    qc_warnings: list[str] = []
    if missing:
        qc_warnings.append(f"Imputed missing model genes: {', '.join(missing)}")
    if cohort_shift:
        qc_warnings.append(
            f"Cohort shift: no samples assigned low immune (class 1); "
            f"max P(low immune)={max_prob_lo:.3f} and {low_fraction:.0%} of samples have "
            f"P(low immune) < {lo_unlikely_max_prob:g}. "
            "Archetype calls may not be comparable to discovery/validation."
        )

    qc = ClassifierQC(
        n_samples=len(output),
        n_missing_model_genes=len(missing),
        missing_model_genes=tuple(missing),
        pred_low_immune=int((output["trained_classifier"] == 1).sum()),
        max_prob_low_immune=max_prob_lo,
        median_prob_low_immune=float(np.median(prob_lo)),
        cohort_shift_warning=cohort_shift,
        warnings=tuple(qc_warnings),
    )
    return output, qc


def score_raw_nanostring(
    raw_path: Path,
    model_path: Path,
    *,
    validation_module_path: Path | None = None,
    sample_aliases_path: Path | None = None,
    lo_unlikely_max_prob: float = 0.1,
    lo_unlikely_sample_fraction: float = 0.95,
) -> tuple[pd.DataFrame, ClassifierQC]:
    raw = read_raw_nanostring(raw_path)
    if sample_aliases_path:
        raw = relabel_sample_columns_by_position(raw, read_alias_order(sample_aliases_path))
    else:
        fail_on_rotated_validation_aliases(raw)
    if validation_module_path is not None:
        load_validation_module(validation_module_path)
    expression = normalize_raw_dataframe(raw, validation_module_path=validation_module_path)
    bundle = load_model_bundle(model_path)
    return score_expression_matrix(
        expression,
        bundle,
        lo_unlikely_max_prob=lo_unlikely_max_prob,
        lo_unlikely_sample_fraction=lo_unlikely_sample_fraction,
    )


def qc_to_dict(qc: ClassifierQC) -> dict[str, object]:
    return {
        "n_samples": qc.n_samples,
        "n_missing_model_genes": qc.n_missing_model_genes,
        "missing_model_genes": list(qc.missing_model_genes),
        "pred_low_immune": qc.pred_low_immune,
        "max_prob_low_immune": qc.max_prob_low_immune,
        "median_prob_low_immune": qc.median_prob_low_immune,
        "cohort_shift_warning": qc.cohort_shift_warning,
        "warnings": list(qc.warnings),
    }
