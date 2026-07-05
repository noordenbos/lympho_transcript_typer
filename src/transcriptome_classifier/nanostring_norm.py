"""NanoString GeoMean + NanoNorm preprocessing used by the archetype model."""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from .io import read_csv_rows

ANNOTATION_COLUMNS = ("Probe", "Accession", "Code.Class")


def load_validation_module(path: Path | None = None):
    if path is None:
        return None
    module_path = Path(path) if path else DEFAULT_VALIDATION_MODULE
    if not module_path.exists():
        raise FileNotFoundError(
            f"validation_cohort module not found: {module_path}. "
            "Pass validation_module in config or --validation-module."
        )
    spec = importlib.util.spec_from_file_location("dlbcl_validation_cohort", module_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load validation module: {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sample_columns(df: pd.DataFrame) -> list[str]:
    return [column for column in df.columns if column not in ANNOTATION_COLUMNS]


def geomean_scale(df: pd.DataFrame) -> pd.DataFrame:
    """Positive-control geometric-mean scaling.

    This mirrors the validation-cohort preprocessing used to train the locked
    elastic-net archetype model: positive controls determine a per-sample scale
    factor, applied to Endogenous and Housekeeping probes.
    """
    out = df.copy()
    samples = sample_columns(out)
    positive = out.loc[out["Code.Class"] == "Positive", samples].apply(
        pd.to_numeric, errors="coerce"
    )
    if positive.empty:
        raise ValueError("Raw NanoString input has no Positive control probes")
    geo = np.exp(np.log(positive.replace(0, np.nan)).mean(axis=0))
    scale = geo.mean() / geo
    target_rows = out["Code.Class"].isin(["Endogenous", "Housekeeping"])
    values = out.loc[target_rows, samples].apply(pd.to_numeric, errors="coerce").astype(float)
    out.loc[target_rows, samples] = values.mul(scale, axis=1)
    return out


def nanonorm(df: pd.DataFrame, *, is_logged: bool = False, corr: float = 1e-4) -> pd.DataFrame:
    """Housekeeping-normalized log2 expression.

    Endogenous and Housekeeping probes are returned; controls are intentionally
    dropped from the model matrix.
    """
    samples = sample_columns(df)
    endo = df.loc[df["Code.Class"] == "Endogenous", samples].apply(pd.to_numeric, errors="coerce")
    hk = df.loc[df["Code.Class"] == "Housekeeping", samples].apply(pd.to_numeric, errors="coerce")
    if endo.empty:
        raise ValueError("Raw NanoString input has no Endogenous probes")
    if hk.empty:
        raise ValueError("Raw NanoString input has no Housekeeping probes")
    if is_logged:
        hk_means = hk.mean(axis=0)
        gx_norm = endo.sub(hk_means, axis=1)
        hk_norm = hk.sub(hk_means, axis=1)
    else:
        gx_log = np.log2(endo + corr)
        hk_log = np.log2(hk + corr)
        hk_means = hk_log.mean(axis=0)
        gx_norm = gx_log.sub(hk_means, axis=1)
        hk_norm = hk_log.sub(hk_means, axis=1)
    annot = df.loc[df["Code.Class"].isin(["Endogenous", "Housekeeping"]), list(ANNOTATION_COLUMNS)]
    values = pd.concat([gx_norm, hk_norm], axis=0)
    return pd.concat([annot.reset_index(drop=True), values.reset_index(drop=True)], axis=1)


def gene_expression_matrix(
    df: pd.DataFrame,
    *,
    normalized: bool = True,
) -> pd.DataFrame:
    """Return a genes × samples expression matrix."""
    samples = sample_columns(df)
    if normalized:
        mat = df.set_index("Probe")[samples].apply(pd.to_numeric, errors="coerce")
    else:
        keep = df["Code.Class"].isin(["Endogenous", "Housekeeping"])
        mat = df.loc[keep].set_index("Probe")[samples].apply(pd.to_numeric, errors="coerce")
    mat.index = mat.index.astype(str)
    return mat


def read_raw_nanostring(path: Path) -> pd.DataFrame:
    raw = pd.read_csv(path, sep=None, engine="python")
    if list(raw.columns[:4]) == ["Probe", "Probe.1", "Accession", "Code.Class"]:
        raw = raw.drop(columns=["Probe"]).rename(columns={"Probe.1": "Probe"})
    return raw


def read_alias_order(path: Path) -> list[str]:
    aliases = pd.read_csv(path, sep=None, engine="python")["patient_alias"].astype(str).tolist()
    if not aliases:
        raise ValueError(f"{path} does not contain patient aliases")
    if len(set(aliases)) != len(aliases):
        raise ValueError(f"{path} contains duplicate patient_alias values")
    return aliases


def relabel_sample_columns_by_position(raw: pd.DataFrame, aliases: list[str]) -> pd.DataFrame:
    sample_cols = [column for column in raw.columns if column not in ANNOTATION_COLUMNS]
    if len(sample_cols) != len(aliases):
        raise ValueError(
            f"Cannot relabel samples: raw input has {len(sample_cols)} sample columns "
            f"but alias file has {len(aliases)} aliases"
        )
    out = raw.copy()
    return out.rename(columns=dict(zip(sample_cols, aliases, strict=True)))


def fail_on_rotated_validation_aliases(raw: pd.DataFrame) -> None:
    sample_cols = [str(column) for column in raw.columns if column not in ANNOTATION_COLUMNS]
    expected = [f"V{i}" for i in range(1, len(sample_cols) + 1)]
    if set(sample_cols) == set(expected) and sample_cols != expected:
        raise ValueError(
            "Sample columns are a permutation of V1..Vn but not in sequential order. "
            "Pass --sample-aliases with a patient_alias table to relabel by position."
        )


def normalize_raw_dataframe(
    raw: pd.DataFrame,
    *,
    validation_module_path: Path | None = None,
) -> pd.DataFrame:
    """Return genes × patients log2-normalized matrix (Endogenous + Housekeeping)."""
    validation = load_validation_module(validation_module_path)
    if validation is None:
        scaled = geomean_scale(raw)
        normalized = nanonorm(scaled)
        return gene_expression_matrix(normalized)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        scaled = validation.geomean_scale(raw)
        normalized = validation.nanonorm(scaled)
    return validation.gene_expression_matrix(normalized)


def expression_to_probe_csv(expression: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = expression.copy()
    out.index = out.index.astype(str)
    out.index.name = "Probe"
    out.to_csv(path)


@dataclass(frozen=True)
class Log2ExportPaths:
    gep_log2: Path
    raw_with_controls: Path
    raw_endogenous: Path
    metadata: Path
    id_map: Path


def export_log2_inputs(
    raw_path: Path,
    output_dir: Path,
    *,
    prefix: str = "nanostring",
    metadata_path: Path | None = None,
    id_map_path: Path | None = None,
    sample_aliases_path: Path | None = None,
    validation_module_path: Path | None = None,
) -> Log2ExportPaths:
    """Export validation_cohort-parity CSV inputs from raw NanoString counts."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    raw = read_raw_nanostring(raw_path)
    if sample_aliases_path:
        raw = relabel_sample_columns_by_position(raw, read_alias_order(sample_aliases_path))
    else:
        fail_on_rotated_validation_aliases(raw)

    expression = normalize_raw_dataframe(raw, validation_module_path=validation_module_path)
    gep_log2 = output_dir / f"{prefix}_gep_log2.csv"
    expression_to_probe_csv(expression, gep_log2)

    raw_with_controls = output_dir / f"{prefix}_raw_with_controls.csv"
    raw.to_csv(raw_with_controls, index=False)

    sample_cols = [column for column in raw.columns if column not in ANNOTATION_COLUMNS]
    raw_endogenous = output_dir / f"{prefix}_raw_endogenous.csv"
    endogenous = raw.loc[raw["Code.Class"] == "Endogenous", ["Probe", *sample_cols]]
    endogenous.to_csv(raw_endogenous, index=False)

    metadata_out = output_dir / f"{prefix}_metadata.csv"
    if metadata_path and metadata_path.exists():
        header, meta_rows = read_csv_rows(metadata_path)
        if "patient_alias" not in header:
            raise ValueError("metadata must contain patient_alias")
        meta_by_id = {row["patient_alias"]: row for row in meta_rows}
        rows = [[meta_by_id.get(sample, {}).get(column, "") for column in header] for sample in sample_cols]
        pd.DataFrame(rows, columns=header).to_csv(metadata_out, index=False)
    else:
        pd.DataFrame(
            {"patient_alias": sample_cols, "origin": "", "disease_type": "", "coo_hans": ""}
        ).to_csv(metadata_out, index=False)

    id_map_out = output_dir / f"{prefix}_id_map.csv"
    if id_map_path and id_map_path.exists():
        pd.read_csv(id_map_path).to_csv(id_map_out, index=False)
    else:
        pd.DataFrame({"gep_id": sample_cols, "patient_alias": sample_cols}).to_csv(id_map_out, index=False)

    return Log2ExportPaths(
        gep_log2=gep_log2,
        raw_with_controls=raw_with_controls,
        raw_endogenous=raw_endogenous,
        metadata=metadata_out,
        id_map=id_map_out,
    )
