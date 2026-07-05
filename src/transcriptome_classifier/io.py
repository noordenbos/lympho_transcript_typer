from __future__ import annotations

from dataclasses import dataclass
import csv
from pathlib import Path


@dataclass(frozen=True)
class MatrixSchema:
    path: Path
    kind: str
    rows: int
    samples: list[str]
    controls_by_class: dict[str, int]


def read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        sample = handle.read(8192)
        handle.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(handle, dialect=dialect)
        return list(reader.fieldnames or []), list(reader)


def detect_normalized_schema(path: Path) -> MatrixSchema:
    header, rows = read_csv_rows(path)
    if not header or header[0] != "Probe":
        raise ValueError(f"{path} must start with a Probe column")
    samples = header[1:]
    if not samples:
        raise ValueError(f"{path} does not contain sample columns")
    _assert_unique(samples, "sample")
    return MatrixSchema(path=path, kind="normalized", rows=len(rows), samples=samples, controls_by_class={})


def detect_raw_schema(path: Path) -> MatrixSchema:
    header, rows = read_csv_rows(path)
    expected = ["Probe", "Accession", "Code.Class"]
    if header[:3] != expected:
        raise ValueError(f"{path} must start with columns {expected}")
    samples = header[3:]
    if not samples:
        raise ValueError(f"{path} does not contain sample columns")
    _assert_unique(samples, "sample")
    counts: dict[str, int] = {}
    for row in rows:
        counts[row.get("Code.Class", "")] = counts.get(row.get("Code.Class", ""), 0) + 1
    return MatrixSchema(path=path, kind="raw", rows=len(rows), samples=samples, controls_by_class=counts)


def read_sample_ids_from_tsv(path: Path) -> list[str]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
    return header[1:]


def write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_tsv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _assert_unique(values: list[str], label: str) -> None:
    duplicates = sorted({value for value in values if values.count(value) > 1})
    if duplicates:
        raise ValueError(f"Duplicate {label} ids: {', '.join(duplicates[:10])}")


def validate_id_map_header(header: list[str]) -> None:
    """Accept ``gep_id,patient_alias`` or ``patient_alias,gep_id`` (optional ``NGS_ID``)."""
    if "patient_alias" not in header or "gep_id" not in header:
        raise ValueError("id_map must contain gep_id and patient_alias columns")


def id_map_rows_by_alias(path: Path) -> dict[str, dict[str, str]]:
    header, rows = read_csv_rows(path)
    validate_id_map_header(header)
    return {row["patient_alias"]: row for row in rows if row.get("patient_alias")}
