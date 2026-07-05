"""Heuristic checks that expression matrices match the configured normalization profile."""

from __future__ import annotations

import random
from typing import Iterable

import csv
from pathlib import Path


def _sample_numeric_values(path: Path, *, max_values: int = 5000, rng: random.Random | None = None) -> list[float]:
    """Sample numeric matrix entries from a Probe × sample CSV."""
    rng = rng or random.Random(0)
    values: list[float] = []
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if not header or header[0] != "Probe":
            return values
        n_cols = len(header) - 1
        if n_cols <= 0:
            return values
        col_indices = list(range(n_cols))
        rng.shuffle(col_indices)
        col_indices = col_indices[: min(n_cols, 12)]

        for row in reader:
            if len(row) <= 1:
                continue
            for idx in col_indices:
                col = idx + 1
                if col >= len(row):
                    continue
                text = row[col].strip()
                if not text:
                    continue
                try:
                    values.append(float(text))
                except ValueError:
                    continue
                if len(values) >= max_values:
                    return values
    return values


def infer_expression_scale(values: Iterable[float]) -> str:
    """Return ``log2``, ``linear``, or ``unknown`` from sampled matrix values."""
    sample = [v for v in values if v == v]  # drop NaN
    if len(sample) < 20:
        return "unknown"

    negatives = sum(1 for v in sample if v < 0)
    positives = [v for v in sample if v > 0]
    if not positives:
        return "unknown"

    neg_frac = negatives / len(sample)
    max_val = max(sample)
    median = sorted(sample)[len(sample) // 2]

    if neg_frac >= 0.05 and -15 <= median <= 15 and max_val <= 25:
        return "log2"
    if neg_frac < 0.01 and max_val >= 20:
        return "linear"
    if neg_frac >= 0.2:
        return "log2"
    return "unknown"


def detect_normalized_scale(path: Path) -> str:
    return infer_expression_scale(_sample_numeric_values(path))


def detect_raw_endogenous_scale(path: Path) -> str:
    """EcoTyper expects non-log raw/linear endogenous counts."""
    values: list[float] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        sample_cols = [c for c in reader.fieldnames or [] if c not in {"Probe", "Accession", "Code.Class"}]
        sample_cols = sample_cols[:12]
        for row in reader:
            if row.get("Code.Class") != "Endogenous":
                continue
            for col in sample_cols:
                text = (row.get(col) or "").strip()
                if not text:
                    continue
                try:
                    values.append(float(text))
                except ValueError:
                    continue
                if len(values) >= 3000:
                    break
            if len(values) >= 3000:
                break
    return infer_expression_scale(values)
