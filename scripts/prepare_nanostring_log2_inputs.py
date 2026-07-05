"""Export validation_cohort-parity log2 NanoString inputs from raw counts."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from transcriptome_classifier.export import ExportedInputs, write_config_template
from transcriptome_classifier.nanostring_norm import export_log2_inputs


def main() -> None:
    parser = argparse.ArgumentParser(
        description="GeoMean + NanoNorm log2 export (matches DLBCL validation_cohort GEP)."
    )
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", default="nanostring")
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--id-map", type=Path)
    parser.add_argument("--sample-aliases", type=Path)
    parser.add_argument("--validation-module", type=Path)
    parser.add_argument("--write-config", type=Path)
    args = parser.parse_args()

    exported = export_log2_inputs(
        args.raw,
        args.output_dir,
        prefix=args.prefix,
        metadata_path=args.metadata,
        id_map_path=args.id_map,
        sample_aliases_path=args.sample_aliases,
        validation_module_path=args.validation_module,
    )
    print(f"samples={len(exported.gep_log2.read_text().splitlines()) - 1} genes (rows)")
    for path in (
        exported.gep_log2,
        exported.raw_with_controls,
        exported.raw_endogenous,
        exported.metadata,
        exported.id_map,
    ):
        print(path)

    if args.write_config:
        template = ExportedInputs(
            normalized=exported.gep_log2,
            raw=exported.raw_with_controls,
            metadata=exported.metadata,
            id_map=exported.id_map,
            out_dir=args.output_dir,
            n_patients=0,
            n_genes_normalized=0,
        )
        cfg = write_config_template(template, args.write_config, profile="nanostring_log2")
        print(f"Wrote config: {cfg}")


if __name__ == "__main__":
    main()
