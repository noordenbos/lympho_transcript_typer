from __future__ import annotations

import argparse
import subprocess
import sys

from .config import load_config
from .export import export_from_bundle, export_from_h5ad, write_config_template
from .nanostring_norm import export_log2_inputs
from .pipeline import (
    clone_ecotyper_command,
    prepare,
    run_all,
    run_ecotyper,
    run_lymphomap,
    run_trained_classifier,
    summarize,
    validate_inputs,
    write_json_report,
)
from .profiles import PROFILES


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="transcriptome-classifier",
        description="Patient-level LymphoMAP + EcoTyper classification from NanoString/bulk GEP.",
    )
    parser.add_argument("--config", default=None, help="Path to TOML config file.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    subparsers.add_parser("validate-inputs", help="Validate inputs, detect scale, and report profile fit.")

    subparsers.add_parser("prepare", help="Create standardized work matrices and placeholder method outputs.")

    lymphomap = subparsers.add_parser("run-lymphomap", help="Run or dry-run LymphoMapR.")
    lymphomap.add_argument("--dry-run", action="store_true")
    lymphomap.add_argument("--install", action="store_true", help="Attempt to install LymphoMapR if missing.")

    ecotyper = subparsers.add_parser("run-ecotyper", help="Run or dry-run EcoTyper lymphoma recovery.")
    ecotyper.add_argument("--dry-run", action="store_true")

    all_cmd = subparsers.add_parser("run-all", help="Prepare, run methods, and summarize outputs.")
    all_cmd.add_argument("--dry-run", action="store_true")
    all_cmd.add_argument("--install", action="store_true", help="Attempt to install LymphoMapR if missing.")

    subparsers.add_parser("summarize", help="Create patient-level summary table.")

    clone = subparsers.add_parser("clone-ecotyper", help="Clone EcoTyper into the configured external directory.")
    clone.add_argument("--dry-run", action="store_true")

    export_h5ad = subparsers.add_parser(
        "export-h5ad",
        help="Export classifier CSV inputs from adata.uns['validation_cohort'] (or custom uns key).",
    )
    export_h5ad.add_argument("--adata", type=str, required=True, help="Path to .h5ad with embedded validation cohort.")
    export_h5ad.add_argument("--out-dir", type=str, required=True, help="Directory for exported CSV inputs.")
    export_h5ad.add_argument(
        "--uns-key",
        default="validation_cohort",
        help="AnnData uns key containing gene_expression / gep_raw_probes / meta.",
    )
    export_h5ad.add_argument(
        "--write-config",
        type=str,
        default=None,
        help="Optional path to write a ready-to-run TOML config for the exported inputs.",
    )
    export_h5ad.add_argument(
        "--profile",
        default="nanostring_log2",
        choices=sorted(PROFILES.keys()),
        help="Normalization profile for generated config (default: nanostring_log2).",
    )

    export_bundle = subparsers.add_parser(
        "export-bundle",
        help="Copy/normalize a DLBCL-style validation CSV bundle (validation_gep.csv + validation_gep_raw.csv + …).",
    )
    export_bundle.add_argument("--src-dir", type=str, required=True, help="Directory with validation_*.csv files.")
    export_bundle.add_argument("--out-dir", type=str, default=None, help="Output directory (default: src/classifier_inputs).")
    export_bundle.add_argument("--write-config", type=str, default=None, help="Optional TOML config output path.")
    export_bundle.add_argument(
        "--profile",
        default="nanostring_log2",
        choices=sorted(PROFILES.keys()),
    )

    profiles = subparsers.add_parser("profiles", help="List supported normalization profiles.")

    prepare_log2 = subparsers.add_parser(
        "prepare-log2-inputs",
        help="Export GeoMean + NanoNorm log2 CSV inputs from raw NanoString counts (validation_cohort parity).",
    )
    prepare_log2.add_argument("--raw", type=str, required=True, help="Raw NanoString CSV with controls.")
    prepare_log2.add_argument("--output-dir", type=str, required=True)
    prepare_log2.add_argument("--prefix", default="nanostring")
    prepare_log2.add_argument("--metadata", type=str, default=None)
    prepare_log2.add_argument("--id-map", type=str, default=None)
    prepare_log2.add_argument("--sample-aliases", type=str, default=None)
    prepare_log2.add_argument("--validation-module", type=str, default=None)
    prepare_log2.add_argument("--write-config", type=str, default=None, help="Optional TOML config output path.")

    trained = subparsers.add_parser(
        "run-trained-classifier",
        help="Score locked elastic-net archetype model from raw NanoString counts.",
    )
    trained.add_argument("--config", default=None, help="Config with [trained_classifier] and inputs.raw.")

    return parser


def _report_validation(config) -> int:
    report = validate_inputs(config)
    write_json_report(report)
    errors = report.get("errors") or []
    if errors:
        sys.stderr.write("\nInput validation failed:\n")
        for err in errors:
            sys.stderr.write(f"  - {err}\n")
        return 1
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "profiles":
        for name, prof in sorted(PROFILES.items()):
            print(f"{name}:")
            print(f"  lymphomap.data_type = {prof.lymphomap_data_type}")
            print(f"  {prof.description}")
        return 0

    if args.command == "prepare-log2-inputs":
        from pathlib import Path

        exported = export_log2_inputs(
            Path(args.raw),
            Path(args.output_dir),
            prefix=args.prefix,
            metadata_path=Path(args.metadata) if args.metadata else None,
            id_map_path=Path(args.id_map) if args.id_map else None,
            sample_aliases_path=Path(args.sample_aliases) if args.sample_aliases else None,
            validation_module_path=Path(args.validation_module) if args.validation_module else None,
        )
        payload = {
            "status": "ok",
            "gep_log2": str(exported.gep_log2),
            "raw_with_controls": str(exported.raw_with_controls),
            "raw_endogenous": str(exported.raw_endogenous),
            "metadata": str(exported.metadata) if exported.metadata else None,
            "id_map": str(exported.id_map) if exported.id_map else None,
        }
        write_json_report(payload)
        if args.write_config:
            from .export import ExportedInputs

            inputs = ExportedInputs(
                normalized=exported.gep_log2,
                raw=exported.raw_with_controls,
                metadata=exported.metadata or exported.raw_with_controls.parent / f"{args.prefix}_metadata.csv",
                id_map=exported.id_map or exported.raw_with_controls.parent / f"{args.prefix}_id_map.csv",
                out_dir=Path(args.output_dir),
                n_patients=0,
                n_genes_normalized=0,
            )
            cfg = write_config_template(inputs, args.write_config, profile="nanostring_log2")
            print(f"Wrote config: {cfg}", file=sys.stderr)
        return 0

    if args.command == "run-trained-classifier":
        config = load_config(args.config)
        write_json_report(run_trained_classifier(config))
        return 0

    if args.command == "export-h5ad":
        exported = export_from_h5ad(args.adata, args.out_dir, uns_key=args.uns_key)
        write_json_report(
            {
                "status": "ok",
                "out_dir": str(exported.out_dir),
                "n_patients": exported.n_patients,
                "n_genes_normalized": exported.n_genes_normalized,
                "files": {
                    "normalized": str(exported.normalized),
                    "raw": str(exported.raw),
                    "metadata": str(exported.metadata),
                    "id_map": str(exported.id_map),
                },
            }
        )
        if args.write_config:
            cfg = write_config_template(exported, args.write_config, profile=args.profile)
            print(f"Wrote config: {cfg}", file=sys.stderr)
        return 0

    if args.command == "export-bundle":
        exported = export_from_bundle(args.src_dir, args.out_dir)
        write_json_report(
            {
                "status": "ok",
                "out_dir": str(exported.out_dir),
                "n_patients": exported.n_patients,
                "n_genes_normalized": exported.n_genes_normalized,
            }
        )
        if args.write_config:
            cfg = write_config_template(exported, args.write_config, profile=args.profile)
            print(f"Wrote config: {cfg}", file=sys.stderr)
        return 0

    config = load_config(args.config)

    if args.command == "validate-inputs":
        return _report_validation(config)
    if args.command == "prepare":
        if _report_validation(config) != 0:
            return 1
        paths = prepare(config)
        write_json_report({name: str(path) for name, path in paths.__dict__.items()})
    elif args.command == "run-lymphomap":
        if _report_validation(config) != 0:
            return 1
        write_json_report(run_lymphomap(config, dry_run=args.dry_run, install=args.install))
    elif args.command == "run-ecotyper":
        if _report_validation(config) != 0:
            return 1
        write_json_report(run_ecotyper(config, dry_run=args.dry_run))
    elif args.command == "run-all":
        if _report_validation(config) != 0 and not args.dry_run:
            return 1
        write_json_report(run_all(config, dry_run=args.dry_run, install=args.install))
    elif args.command == "summarize":
        write_json_report({"output": str(summarize(config))})
    elif args.command == "clone-ecotyper":
        command = clone_ecotyper_command(config)
        if args.dry_run:
            write_json_report({"status": "dry_run", "command": command})
        else:
            subprocess.run(command, check=True)
            write_json_report({"status": "ok", "command": command})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
