"""NanoString / bulk expression normalization profiles for classifier inputs."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class NormalizationProfile:
    name: str
    lymphomap_data_type: str
    description: str
    expected_normalized_scale: str  # log2 | linear | any
    ecotyper_input: str  # raw_counts | linear_normalized


PROFILES: dict[str, NormalizationProfile] = {
    "nanostring_log2": NormalizationProfile(
        name="nanostring_log2",
        lymphomap_data_type="RNAseq_TPM_log2p1",
        description=(
            "GeoMean positive-control scaling + housekeeping NanoNorm log2 "
            "(DLBCL ``validation_cohort`` / ``adata.uns['validation_cohort']['gene_expression']``)."
        ),
        expected_normalized_scale="log2",
        ecotyper_input="raw_counts",
    ),
    "nanostring_linear": NormalizationProfile(
        name="nanostring_linear",
        lymphomap_data_type="NanoString_norm_counts",
        description=(
            "Linear/count-scale NanoString expression (not log2). "
            "For LymphoMapR NanoString_norm_counts this can be direct endogenous counts; "
            "LymphoMapR applies its own count-to-VST step."
        ),
        expected_normalized_scale="linear",
        ecotyper_input="linear_normalized",
    ),
}


DEFAULT_PROFILE = "nanostring_log2"


def get_profile(name: str | None) -> NormalizationProfile:
    key = (name or DEFAULT_PROFILE).strip().lower()
    if key == "auto":
        return PROFILES[DEFAULT_PROFILE]
    if key not in PROFILES:
        known = ", ".join(sorted(PROFILES))
        raise ValueError(f"Unknown normalization profile {name!r}; expected one of: auto, {known}")
    return PROFILES[key]
