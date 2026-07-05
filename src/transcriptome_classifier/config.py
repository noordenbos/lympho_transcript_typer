from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tomllib

from .profiles import DEFAULT_PROFILE, get_profile


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "example_nanostring_log2.toml"


@dataclass(frozen=True)
class Inputs:
    normalized: Path
    raw: Path
    metadata: Path
    id_map: Path
    profile: str = DEFAULT_PROFILE


@dataclass(frozen=True)
class Paths:
    work_dir: Path
    results_dir: Path
    ecotyper_dir: Path


@dataclass(frozen=True)
class EcoTyperConfig:
    discovery: str
    annotation_columns: tuple[str, ...]
    threads: int


@dataclass(frozen=True)
class LymphoMapConfig:
    data_type: str


@dataclass(frozen=True)
class TrainedClassifierConfig:
    model: Path | None
    validation_module: Path | None
    lo_unlikely_max_prob: float = 0.1
    lo_unlikely_sample_fraction: float = 0.95


@dataclass(frozen=True)
class Config:
    path: Path
    inputs: Inputs
    paths: Paths
    ecotyper: EcoTyperConfig
    lymphomap: LymphoMapConfig
    trained_classifier: TrainedClassifierConfig


def _resolve_project_path(value: str | Path) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    return PROJECT_ROOT / path


def resolve_lymphomap_data_type(profile_name: str, explicit: str | None) -> str:
    if explicit:
        return explicit
    return get_profile(profile_name).lymphomap_data_type


def load_config(path: str | Path | None = None) -> Config:
    config_path = Path(path) if path else DEFAULT_CONFIG
    with config_path.open("rb") as handle:
        raw = tomllib.load(handle)

    inputs = raw["inputs"]
    paths = raw["paths"]
    ecotyper = raw["ecotyper"]
    lymphomap = raw.get("lymphomap", {})
    trained = raw.get("trained_classifier", {})
    profile = str(inputs.get("profile", DEFAULT_PROFILE))

    trained_model = trained.get("model")
    trained_module = trained.get("validation_module")

    return Config(
        path=config_path,
        inputs=Inputs(
            normalized=_resolve_project_path(inputs["normalized"]),
            raw=_resolve_project_path(inputs["raw"]),
            metadata=_resolve_project_path(inputs["metadata"]),
            id_map=_resolve_project_path(inputs["id_map"]),
            profile=profile,
        ),
        paths=Paths(
            work_dir=_resolve_project_path(paths["work_dir"]),
            results_dir=_resolve_project_path(paths["results_dir"]),
            ecotyper_dir=_resolve_project_path(paths["ecotyper_dir"]),
        ),
        ecotyper=EcoTyperConfig(
            discovery=str(ecotyper.get("discovery", "Lymphoma")),
            annotation_columns=tuple(ecotyper.get("annotation_columns", [])),
            threads=int(ecotyper.get("threads", 10)),
        ),
        lymphomap=LymphoMapConfig(
            data_type=resolve_lymphomap_data_type(
                profile,
                lymphomap.get("data_type"),
            ),
        ),
        trained_classifier=TrainedClassifierConfig(
            model=_resolve_project_path(trained_model) if trained_model else None,
            validation_module=_resolve_project_path(trained_module) if trained_module else None,
            lo_unlikely_max_prob=float(trained.get("lo_unlikely_max_prob", 0.1)),
            lo_unlikely_sample_fraction=float(trained.get("lo_unlikely_sample_fraction", 0.95)),
        ),
    )
