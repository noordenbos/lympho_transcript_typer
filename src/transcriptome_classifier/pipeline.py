from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import csv
import json
import shutil
import subprocess
import sys

from .config import Config, PROJECT_ROOT
from .io import (
    detect_normalized_schema,
    detect_raw_schema,
    read_csv_rows,
    read_sample_ids_from_tsv,
    read_tsv_dicts,
    validate_id_map_header,
    write_tsv,
)
from .profiles import get_profile
from .scale import detect_normalized_scale, detect_raw_endogenous_scale
from .trained_classifier import qc_to_dict, score_raw_nanostring


UNAVAILABLE_METHODS = [
    {
        "method": "lymph2cx",
        "requested_classes": "Lymph2Cx classes",
        "source": "No public runnable implementation supplied",
        "required_resource": "Runnable Lymph2Cx code/model and expected input specification",
    },
    {
        "method": "annonc_mdy450_hot_intermediate_cold",
        "requested_classes": "hot;intermediate;cold",
        "source": "https://doi.org/10.1093/annonc/mdy450",
        "required_resource": "Public signature/model and thresholding rules",
    },
    {
        "method": "cancer_discovery_cd200839_lme",
        "requested_classes": "depleted;GC-like;inflammatory;mesenchymal",
        "source": "https://doi.org/10.1158/2159-8290.CD-20-0839",
        "required_resource": "Public FGES signatures/model and subtype assignment rules",
    },
]


@dataclass(frozen=True)
class PreparedPaths:
    normalized_matrix: Path
    raw_endogenous_matrix: Path
    annotation: Path


def prepared_paths(config: Config) -> PreparedPaths:
    return PreparedPaths(
        normalized_matrix=config.paths.work_dir / "normalized_matrix.tsv",
        raw_endogenous_matrix=config.paths.work_dir / "raw_endogenous_matrix.tsv",
        annotation=config.paths.work_dir / "annotation.tsv",
    )


def validate_inputs(config: Config) -> dict[str, object]:
    for path in [config.inputs.normalized, config.inputs.raw, config.inputs.metadata, config.inputs.id_map]:
        if not path.exists():
            raise FileNotFoundError(path)

    normalized = detect_normalized_schema(config.inputs.normalized)
    raw = detect_raw_schema(config.inputs.raw)
    meta_header, meta_rows = read_csv_rows(config.inputs.metadata)
    id_header, id_rows = read_csv_rows(config.inputs.id_map)
    validate_id_map_header(id_header)

    if normalized.samples != raw.samples:
        raise ValueError("normalized and raw matrices have different sample columns")

    if "patient_alias" not in meta_header:
        raise ValueError("metadata must contain patient_alias")

    meta_ids = {row["patient_alias"] for row in meta_rows if row.get("patient_alias")}
    missing_meta = [sample for sample in normalized.samples if sample not in meta_ids]

    profile = get_profile(config.inputs.profile)
    norm_scale = detect_normalized_scale(config.inputs.normalized)
    raw_scale = detect_raw_endogenous_scale(config.inputs.raw)

    return {
        "config": str(config.path),
        "profile": {
            "name": profile.name,
            "description": profile.description,
            "lymphomap_data_type": config.lymphomap.data_type,
            "expected_normalized_scale": profile.expected_normalized_scale,
            "detected_normalized_scale": norm_scale,
            "detected_raw_endogenous_scale": raw_scale,
        },
        "normalized": {
            "path": str(normalized.path),
            "genes": normalized.rows,
            "samples": len(normalized.samples),
        },
        "raw": {
            "path": str(raw.path),
            "rows": raw.rows,
            "samples": len(raw.samples),
            "classes": raw.controls_by_class,
        },
        "metadata": {"path": str(config.inputs.metadata), "rows": len(meta_rows)},
        "id_map": {"path": str(config.inputs.id_map), "rows": len(id_rows), "columns": id_header},
        "missing_metadata_samples": missing_meta,
        "warnings": qc_warnings(config, norm_scale=norm_scale, raw_scale=raw_scale),
        "errors": qc_errors(config, norm_scale=norm_scale, raw_scale=raw_scale),
    }


def qc_errors(
    config: Config,
    *,
    norm_scale: str,
    raw_scale: str,
) -> list[str]:
    errors: list[str] = []
    profile = get_profile(config.inputs.profile)

    if profile.expected_normalized_scale == "log2" and norm_scale == "linear":
        errors.append(
            "Normalized matrix looks linear (large positive values) but profile "
            f"{profile.name!r} expects log2 GeoMean+NanoNorm input. "
            "Either provide a log2 expression matrix to [inputs].normalized or use a profile/data_type "
            "that matches the count-scale matrix."
        )
    if profile.expected_normalized_scale == "linear" and norm_scale == "log2":
        errors.append(
            "Normalized matrix looks log2-scaled but profile "
            f"{profile.name!r} expects linear counts."
        )
    if profile.ecotyper_input == "raw_counts" and raw_scale == "log2":
        errors.append(
            "Raw endogenous matrix looks log2-scaled; EcoTyper expects non-log counts "
            "(use gep_raw_probes / validation_gep_raw.csv with Code.Class, not validation_gep.csv)."
        )
    if config.lymphomap.data_type == "NanoString_norm_counts" and norm_scale == "log2":
        errors.append(
            "LymphoMapR data_type is NanoString_norm_counts but the normalized matrix looks log2. "
            "Use a count-scale gene-by-sample matrix, or set lymphomap.data_type = "
            "RNAseq_TPM_log2p1 for log2 expression."
        )
    if config.lymphomap.data_type == "RNAseq_TPM_log2p1" and norm_scale == "linear":
        errors.append(
            "LymphoMapR data_type is RNAseq_TPM_log2p1 but the normalized matrix looks linear. "
            "Use a log2 gene-by-sample matrix, or set lymphomap.data_type to a count-scale mode "
            "such as NanoString_norm_counts / RNAseq_counts."
        )
    return errors


def qc_warnings(config: Config, *, norm_scale: str = "unknown", raw_scale: str = "unknown") -> list[str]:
    warnings: list[str] = []
    profile = get_profile(config.inputs.profile)

    if norm_scale == "unknown":
        warnings.append(
            "Could not confidently infer normalized matrix scale; confirm profile and lymphomap.data_type."
        )
    if raw_scale == "unknown":
        warnings.append("Could not confidently infer raw endogenous scale for EcoTyper.")

    if config.lymphomap.data_type != profile.lymphomap_data_type:
        warnings.append(
            f"lymphomap.data_type ({config.lymphomap.data_type}) differs from the optional profile "
            f"default ({profile.lymphomap_data_type}); this is fine if it matches [inputs].normalized."
        )

    if config.lymphomap.data_type == "NanoString_norm_counts":
        warnings.append(
            "LymphoMapR will treat the normalized matrix as NanoString normalized counts and apply "
            "its internal variance-stabilizing transformation."
        )
    elif config.lymphomap.data_type == "RNAseq_TPM_log2p1":
        warnings.append(
            "LymphoMapR will treat the normalized matrix as log2 expression (RNAseq_TPM_log2p1)."
        )
    else:
        warnings.append(
            f"LymphoMapR will interpret the normalized matrix as {config.lymphomap.data_type}; "
            "confirm that this matches the input scale."
        )

    warnings.append(
        "EcoTyper expects TPM/FPKM or non-logarithmic microarray-like expression in the raw endogenous matrix."
    )
    raw = detect_raw_schema(config.inputs.raw)
    if raw.controls_by_class.get("Endogenous", 0) == 0:
        warnings.append("Raw input contains no rows with Code.Class == Endogenous.")

    qc_path = config.paths.results_dir / "trained_classifier_qc.json"
    if qc_path.exists():
        qc_data = json.loads(qc_path.read_text())
        warnings.extend(qc_data.get("warnings") or [])
    return warnings


def prepare(config: Config) -> PreparedPaths:
    paths = prepared_paths(config)
    config.paths.work_dir.mkdir(parents=True, exist_ok=True)
    config.paths.results_dir.mkdir(parents=True, exist_ok=True)

    norm_header, norm_rows = read_csv_rows(config.inputs.normalized)
    norm_samples = norm_header[1:]
    norm_out = [[row["Probe"], *[row[sample] for sample in norm_samples]] for row in norm_rows]
    write_tsv(paths.normalized_matrix, ["Gene", *norm_samples], norm_out)

    raw_header, raw_rows = read_csv_rows(config.inputs.raw)
    raw_samples = raw_header[3:]
    raw_out = [
        [row["Probe"], *[row[sample] for sample in raw_samples]]
        for row in raw_rows
        if row.get("Code.Class") == "Endogenous"
    ]
    write_tsv(paths.raw_endogenous_matrix, ["Gene", *raw_samples], raw_out)

    meta_header, meta_rows = read_csv_rows(config.inputs.metadata)
    requested = [column for column in config.ecotyper.annotation_columns if column in meta_header]
    meta_by_id = {row["patient_alias"]: row for row in meta_rows}
    annotation_rows = []
    for sample in norm_samples:
        meta = meta_by_id.get(sample, {})
        annotation_rows.append([sample, *[meta.get(column, "") for column in requested]])
    write_tsv(paths.annotation, ["ID", *requested], annotation_rows)

    write_unavailable_methods(config, norm_samples)
    return paths


def write_unavailable_methods(config: Config, sample_ids: list[str]) -> Path:
    rows = []
    for sample_id in sample_ids:
        for method in UNAVAILABLE_METHODS:
            rows.append(
                [
                    sample_id,
                    method["method"],
                    method["requested_classes"],
                    "not_available",
                    method["source"],
                    method["required_resource"],
                ]
            )
    output = config.paths.results_dir / "unavailable_methods.tsv"
    write_tsv(
        output,
        ["patient_alias", "method", "requested_classes", "status", "source", "required_resource"],
        rows,
    )
    return output


def run_lymphomap(config: Config, dry_run: bool = False, install: bool = False) -> dict[str, object]:
    paths = ensure_prepared(config)
    output_dir = config.paths.results_dir / "lymphomap"
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "predictions.tsv"
    script = PROJECT_ROOT / "scripts" / "run_lymphomap.R"
    command = [
        "Rscript",
        str(script),
        str(paths.normalized_matrix),
        str(output),
        config.lymphomap.data_type,
    ]

    package_available = r_package_available("LymphoMapR")
    if install and not package_available and not dry_run:
        install_cmd = "if (!requireNamespace('remotes', quietly=TRUE)) install.packages('remotes'); remotes::install_github('Green-Lab-MDACC/LymphoMapR')"
        subprocess.run(["Rscript", "-e", install_cmd], check=True)
        package_available = r_package_available("LymphoMapR")

    if dry_run:
        return {"status": "dry_run", "package_available": package_available, "command": command}
    if not package_available:
        return {
            "status": "tool_missing",
            "package_available": False,
            "required_resource": "Install R package Green-Lab-MDACC/LymphoMapR or rerun with --install.",
            "command": command,
        }

    subprocess.run(command, check=True)
    return {"status": "ok", "output": str(output), "command": command}


def run_ecotyper(config: Config, dry_run: bool = False) -> dict[str, object]:
    paths = ensure_prepared(config)
    script = config.paths.ecotyper_dir / "EcoTyper_recovery_bulk.R"
    output_dir = config.paths.results_dir / "ecotyper"
    command = [
        "Rscript",
        str(script),
        "-d",
        config.ecotyper.discovery,
        "-m",
        str(paths.raw_endogenous_matrix),
        "-a",
        str(paths.annotation),
        "-c",
        ",".join(config.ecotyper.annotation_columns),
        "-t",
        str(config.ecotyper.threads),
        "-o",
        str(output_dir),
    ]
    if dry_run:
        return {"status": "dry_run", "script_exists": script.exists(), "command": command}
    if not script.exists():
        return {
            "status": "tool_missing",
            "script_exists": False,
            "required_resource": f"Clone https://github.com/digitalcytometry/ecotyper to {config.paths.ecotyper_dir}",
            "command": command,
        }
    output_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(command, check=True, cwd=config.paths.ecotyper_dir)
    return {"status": "ok", "output": str(output_dir), "command": command}


def run_trained_classifier(config: Config) -> dict[str, object]:
    tc = config.trained_classifier
    if tc.model is None:
        return {"status": "skipped", "reason": "trained_classifier.model not configured"}
    if not tc.model.exists():
        return {
            "status": "error",
            "reason": f"Model not found: {tc.model}",
        }
    if not config.inputs.raw.exists():
        return {"status": "error", "reason": f"Raw input not found: {config.inputs.raw}"}

    output_dir = config.paths.results_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "trained_classifier_predictions.csv"
    qc_output = output_dir / "trained_classifier_qc.json"

    predictions, qc = score_raw_nanostring(
        config.inputs.raw,
        tc.model,
        validation_module_path=tc.validation_module,
        lo_unlikely_max_prob=tc.lo_unlikely_max_prob,
        lo_unlikely_sample_fraction=tc.lo_unlikely_sample_fraction,
    )
    predictions.to_csv(output, index=False)
    qc_output.write_text(json.dumps(qc_to_dict(qc), indent=2, sort_keys=True) + "\n")
    result: dict[str, object] = {
        "status": "ok",
        "output": str(output),
        "qc_output": str(qc_output),
        "qc": qc_to_dict(qc),
    }
    if qc.cohort_shift_warning:
        result["cohort_shift_warning"] = True
    return result


def read_trained_classifier_predictions(config: Config) -> dict[str, dict[str, str]]:
    path = config.paths.results_dir / "trained_classifier_predictions.csv"
    if not path.exists():
        return {}
    import pandas as pd

    df = pd.read_csv(path, dtype={"patient_alias": str})
    by_id: dict[str, dict[str, str]] = {}
    for row in df.to_dict(orient="records"):
        sample_id = str(row.get("patient_alias", ""))
        if not sample_id:
            continue
        by_id[sample_id] = {key: "" if value is None else str(value) for key, value in row.items()}
    return by_id


def run_all(config: Config, dry_run: bool = False, install: bool = False) -> dict[str, object]:
    prepare(config)
    result = {
        "lymphomap": run_lymphomap(config, dry_run=dry_run, install=install),
        "ecotyper": run_ecotyper(config, dry_run=dry_run),
    }
    if config.trained_classifier.model is not None:
        if dry_run:
            result["trained_classifier"] = {
                "status": "dry_run",
                "model": str(config.trained_classifier.model),
                "raw": str(config.inputs.raw),
            }
        else:
            result["trained_classifier"] = run_trained_classifier(config)
    result["summary"] = str(summarize(config))
    return result


def summarize(config: Config) -> Path:
    paths = ensure_prepared(config)
    sample_ids = read_sample_ids_from_tsv(paths.normalized_matrix)
    unavailable = config.paths.results_dir / "unavailable_methods.tsv"
    if not unavailable.exists():
        write_unavailable_methods(config, sample_ids)

    lymphomap_by_id = read_lymphomap_predictions(config.paths.results_dir / "lymphomap" / "predictions.tsv")
    ecotyper_by_id = read_ecotyper_assignments(config)
    bcell_state_by_id = read_bcell_state_maxprob(config)
    trained_by_id = read_trained_classifier_predictions(config)
    unavailable_by_id: dict[str, list[str]] = {sample_id: [] for sample_id in sample_ids}
    for row in read_tsv_dicts(unavailable):
        unavailable_by_id.setdefault(row["patient_alias"], []).append(row["method"])

    rows = []
    for sample_id in sample_ids:
        lymphomap = lymphomap_by_id.get(sample_id, {})
        ecotyper = ecotyper_by_id.get(sample_id, {})
        bcell_state = bcell_state_by_id.get(sample_id, {})
        trained = trained_by_id.get(sample_id, {})
        ecotyper_status = ecotyper.get("status") or ("not_run" if not ecotyper_has_outputs(config) else "unassigned")
        if trained:
            trained_status = "ok"
        elif config.trained_classifier.model is not None:
            trained_status = "not_run"
        else:
            trained_status = ""
        rows.append(
            [
                sample_id,
                lymphomap.get("lymphomap_label", ""),
                lymphomap.get("lymphomap_status", "not_run"),
                lymphomap.get("lymphomap_probability", ""),
                ecotyper.get("ecotype", ""),
                ecotyper.get("assignment_p", ""),
                ecotyper.get("assignment_q", ""),
                ecotyper_status,
                bcell_state.get("state", ""),
                bcell_state.get("maxprob", ""),
                trained.get("trained_classifier", ""),
                trained.get("trained_classifier_label", ""),
                trained.get("trained_classifier_prob_1", ""),
                trained.get("trained_classifier_prob_2", ""),
                trained.get("trained_classifier_prob_3", ""),
                trained.get("trained_classifier_max_probability", ""),
                trained_status,
                ";".join(sorted(unavailable_by_id.get(sample_id, []))),
                "ok",
            ]
        )

    output = config.paths.results_dir / "patient_classifications.tsv"
    write_tsv(
        output,
        [
            "patient_alias",
            "lymphomap_label",
            "lymphomap_status",
            "lymphomap_probability",
            "ecotyper_ecotype",
            "ecotyper_assignment_p",
            "ecotyper_assignment_q",
            "ecotyper_status",
            "ecotyper_bcell_state_max",
            "ecotyper_bcell_state_maxprob",
            "trained_classifier",
            "trained_classifier_label",
            "trained_classifier_prob_1",
            "trained_classifier_prob_2",
            "trained_classifier_prob_3",
            "trained_classifier_max_probability",
            "trained_classifier_status",
            "unavailable_methods",
            "pipeline_status",
        ],
        rows,
    )
    return output


def ensure_prepared(config: Config) -> PreparedPaths:
    paths = prepared_paths(config)
    if not paths.normalized_matrix.exists() or not paths.raw_endogenous_matrix.exists() or not paths.annotation.exists():
        return prepare(config)
    return paths


def r_package_available(package: str) -> bool:
    code = f"quit(status = ifelse(requireNamespace('{package}', quietly=TRUE), 0, 1))"
    result = subprocess.run(["Rscript", "-e", code], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return result.returncode == 0


def ecotyper_has_outputs(config: Config) -> bool:
    output_dir = config.paths.results_dir / "ecotyper"
    return output_dir.exists() and any(output_dir.iterdir())


def read_lymphomap_predictions(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    rows = read_tsv_dicts(path)
    by_id = {}
    for row in rows:
        sample_id = row.get("sample_id") or row.get("patient_alias") or row.get("sample") or row.get("ID") or row.get("id")
        if not sample_id:
            continue
        by_id[sample_id] = {
            "lymphomap_label": row.get("LymphoMAP") or row.get("prediction") or row.get("pred") or row.get("label") or row.get("State") or "",
            "lymphomap_probability": row.get("LymphoMAP_prob") or row.get("probability") or row.get("max_probability") or "",
            "lymphomap_status": row.get("status") or "ok",
        }
    return by_id


def read_ecotyper_assignments(config: Config) -> dict[str, dict[str, str]]:
    path = config.paths.results_dir / "ecotyper" / "raw_endogenous_matrix" / "Ecotypes" / "ecotype_assignment.txt"
    if not path.exists():
        path = (
            config.paths.ecotyper_dir
            / "EcoTyper"
            / config.ecotyper.discovery
            / f"{config.ecotyper.discovery}_Fractions"
            / "Ecotypes"
            / "recovery"
            / "raw_endogenous_matrix"
            / "initial_ecotype_assignment.txt"
        )
    if not path.exists():
        return {}

    sample_lookup = ecotyper_sample_lookup(config)
    by_id: dict[str, dict[str, str]] = {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        for values in reader:
            if len(values) == len(header) + 1:
                row = dict(zip(["rowname", *header], values))
            else:
                row = dict(zip(header, values))
            sample_id = row.get("ID") or row.get("rowname")
            if not sample_id:
                continue
            sample_id = sample_lookup.get(sample_id, sample_id)
            ecotype = row.get("Ecotype") or row.get("MaxEcotype") or ""
            by_id[sample_id] = {
                "ecotype": ecotype,
                "assignment_p": row.get("AssignmentP") or "",
                "assignment_q": row.get("AssignmentQ") or "",
                "status": "unassigned" if ecotype == "Unassigned" else "ok",
            }
    return by_id


def read_bcell_state_maxprob(config: Config) -> dict[str, dict[str, str]]:
    path = config.paths.results_dir / "ecotyper" / "raw_endogenous_matrix" / "B.cells" / "state_abundances.txt"
    if not path.exists():
        return {}

    sample_lookup = ecotyper_sample_lookup(config)
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        sample_ids = [sample_lookup.get(sample_id, sample_id) for sample_id in next(reader)]
        best_by_id = {sample_id: {"state": "", "maxprob": ""} for sample_id in sample_ids}
        best_values = {sample_id: float("-inf") for sample_id in sample_ids}

        for values in reader:
            if not values:
                continue
            state = values[0]
            for sample_id, raw_value in zip(sample_ids, values[1:]):
                if raw_value == "":
                    continue
                value = float(raw_value)
                if value > best_values[sample_id]:
                    best_values[sample_id] = value
                    best_by_id[sample_id] = {"state": state, "maxprob": raw_value}

    return best_by_id


def ecotyper_sample_lookup(config: Config) -> dict[str, str]:
    sample_ids = read_sample_ids_from_tsv(prepared_paths(config).raw_endogenous_matrix)
    return {sample_id.replace("-", "."): sample_id for sample_id in sample_ids}


def write_json_report(data: object, output: Path | None = None) -> None:
    text = json.dumps(data, indent=2, sort_keys=True)
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n")
    else:
        sys.stdout.write(text + "\n")


def clone_ecotyper_command(config: Config) -> list[str]:
    return ["git", "clone", "https://github.com/digitalcytometry/ecotyper", str(config.paths.ecotyper_dir)]
