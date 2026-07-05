from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        sample = handle.read(8192)
        handle.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(handle, dialect=dialect)
        return list(reader.fieldnames or []), list(reader)


def read_raw(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    header, rows = read_table(path)
    if header[:4] == ["Probe", "Probe", "Accession", "Code.Class"]:
        header = header[1:]
        rows = [{key: value for key, value in row.items() if key is not None} for row in rows]
    expected = ["Probe", "Accession", "Code.Class"]
    if header[:3] != expected:
        raise ValueError(f"{path} must start with {expected}")
    return header, rows


def read_alias_order(path: Path) -> list[str]:
    header, rows = read_table(path)
    if "patient_alias" not in header:
        raise ValueError(f"{path} must contain patient_alias")
    aliases = [row["patient_alias"] for row in rows]
    if not aliases:
        raise ValueError(f"{path} does not contain patient aliases")
    if len(set(aliases)) != len(aliases):
        raise ValueError(f"{path} contains duplicate patient_alias values")
    return aliases


def relabel_header_samples_by_position(header: list[str], aliases: list[str]) -> list[str]:
    sample_cols = header[3:]
    if len(sample_cols) != len(aliases):
        raise ValueError(
            f"Cannot relabel samples: raw input has {len(sample_cols)} sample columns "
            f"but alias file has {len(aliases)} aliases"
        )
    return [*header[:3], *aliases]


def fail_on_rotated_validation_aliases(header: list[str]) -> None:
    sample_cols = header[3:]
    expected = [f"V{i}" for i in range(1, len(sample_cols) + 1)]
    if set(sample_cols) == set(expected) and sample_cols != expected:
        raise ValueError(
            "Sample columns are a permutation of V1..Vn but not in sequential order. "
            "This often means validation raw-count headers are rotated relative to the data. "
            "Pass --sample-aliases with a patient_alias table to relabel by position."
        )


def write_csv(path: Path, header: list[object], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument(
        "--sample-aliases",
        type=Path,
        help=(
            "Optional CSV/TSV with patient_alias column. If supplied, raw sample columns "
            "are relabeled by position before exporting."
        ),
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", default="nanostring")
    args = parser.parse_args()

    header, rows = read_raw(args.raw)
    original_samples = header[3:]
    if args.sample_aliases:
        header = relabel_header_samples_by_position(header, read_alias_order(args.sample_aliases))
    else:
        fail_on_rotated_validation_aliases(header)
    samples = header[3:]
    output_dir = args.output_dir

    raw_with_controls = output_dir / f"{args.prefix}_raw_with_controls.csv"
    raw_endogenous = output_dir / f"{args.prefix}_raw_endogenous.csv"
    metadata = output_dir / f"{args.prefix}_metadata.csv"
    id_map = output_dir / f"{args.prefix}_id_map.csv"

    write_csv(
        raw_with_controls,
        header,
        [[row[column] for column in header[:3]] + [row[column] for column in original_samples] for row in rows],
    )
    write_csv(
        raw_endogenous,
        ["Probe", *samples],
        [
            [row["Probe"], *[row[sample] for sample in original_samples]]
            for row in rows
            if row["Code.Class"] == "Endogenous"
        ],
    )

    if args.metadata:
        meta_header, meta_rows = read_table(args.metadata)
        if "patient_alias" not in meta_header:
            raise ValueError("metadata must contain patient_alias")
        meta_by_id = {row["patient_alias"]: row for row in meta_rows}
        write_csv(
            metadata,
            meta_header,
            [
                [meta_by_id.get(sample, {}).get(column, "") for column in meta_header]
                for sample in samples
            ],
        )
        missing_metadata = [sample for sample in samples if sample not in meta_by_id]
    else:
        write_csv(
            metadata,
            ["patient_alias", "origin", "disease_type", "coo_hans"],
            [[sample, "", "", ""] for sample in samples],
        )
        missing_metadata = []

    write_csv(id_map, ["gep_id", "patient_alias"], [[sample, sample] for sample in samples])

    print(f"samples={len(samples)}")
    print(f"endogenous_genes={sum(row['Code.Class'] == 'Endogenous' for row in rows)}")
    print(f"missing_metadata={','.join(missing_metadata)}")
    for path in (raw_with_controls, raw_endogenous, metadata, id_map):
        print(path)


if __name__ == "__main__":
    main()
