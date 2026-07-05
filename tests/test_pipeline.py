from __future__ import annotations

import csv
from pathlib import Path
import tempfile
import unittest

from transcriptome_classifier.config import (
    Config,
    EcoTyperConfig,
    Inputs,
    LymphoMapConfig,
    Paths,
    TrainedClassifierConfig,
    load_config,
)
from transcriptome_classifier.io import detect_normalized_schema, detect_raw_schema, read_tsv_dicts, validate_id_map_header
from transcriptome_classifier.pipeline import prepare, qc_errors, summarize, validate_inputs
from transcriptome_classifier.profiles import get_profile
from transcriptome_classifier.scale import infer_expression_scale


def write_csv(path: Path, rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerows(rows)


class PipelineTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.normalized = root / "normalized.csv"
        self.raw = root / "raw.csv"
        self.meta = root / "meta.csv"
        self.id_map = root / "id_map.csv"

        write_csv(
            self.normalized,
            [
                ["Probe", "V1", "V2"],
                ["GENE1", "0.1", "0.2"],
                ["GENE2", "-1.0", "1.0"],
            ],
        )
        write_csv(
            self.raw,
            [
                ["Probe", "Accession", "Code.Class", "V1", "V2"],
                ["GENE1", "NM_1", "Endogenous", "10", "20"],
                ["POS1", "", "Positive", "1", "1"],
                ["GENE2", "NM_2", "Endogenous", "30", "40"],
            ],
        )
        write_csv(
            self.meta,
            [
                ["patient_alias", "origin", "disease_type", "coo_hans"],
                ["V1", "CNS", "Brain", "Non-GCB"],
                ["V2", "Testis", "Testicular", "GCB"],
            ],
        )
        write_csv(self.id_map, [["patient_alias", "gep_id"], ["V1", "B-1"], ["V2", "B-2"]])

        self.config = Config(
            path=root / "config.toml",
            inputs=Inputs(
                self.normalized,
                self.raw,
                self.meta,
                self.id_map,
                profile="nanostring_log2",
            ),
            paths=Paths(root / "work", root / "results", root / "external" / "ecotyper"),
            ecotyper=EcoTyperConfig("Lymphoma", ("origin", "disease_type", "coo_hans"), 2),
            lymphomap=LymphoMapConfig("RNAseq_TPM_log2p1"),
            trained_classifier=TrainedClassifierConfig(None, None),
        )

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_schema_detection(self) -> None:
        normalized = detect_normalized_schema(self.normalized)
        raw = detect_raw_schema(self.raw)
        self.assertEqual(normalized.rows, 2)
        self.assertEqual(normalized.samples, ["V1", "V2"])
        self.assertEqual(raw.controls_by_class["Endogenous"], 2)
        self.assertEqual(raw.controls_by_class["Positive"], 1)

    def test_flexible_id_map_header(self) -> None:
        header, _ = __import__("transcriptome_classifier.io", fromlist=["read_csv_rows"]).read_csv_rows(
            self.id_map
        )
        validate_id_map_header(header)

    def test_prepare_filters_raw_and_writes_annotation(self) -> None:
        paths = prepare(self.config)
        raw_rows = read_tsv_dicts(paths.raw_endogenous_matrix)
        annotation_rows = read_tsv_dicts(paths.annotation)
        self.assertEqual([row["Gene"] for row in raw_rows], ["GENE1", "GENE2"])
        self.assertEqual([row["ID"] for row in annotation_rows], ["V1", "V2"])
        self.assertEqual(annotation_rows[0]["origin"], "CNS")

    def test_validate_inputs_and_summary(self) -> None:
        report = validate_inputs(self.config)
        self.assertEqual(report["normalized"]["samples"], 2)
        self.assertEqual(report["profile"]["name"], "nanostring_log2")
        self.assertFalse(report["errors"])
        prepare(self.config)
        output = summarize(self.config)
        rows = read_tsv_dicts(output)
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["lymphomap_status"], "not_run")
        self.assertIn("lymph2cx", rows[0]["unavailable_methods"])

    def test_profile_mismatch_detected(self) -> None:
        linear_config = Config(
            path=self.config.path,
            inputs=Inputs(
                self.normalized,
                self.raw,
                self.meta,
                self.id_map,
                profile="nanostring_linear",
            ),
            paths=self.config.paths,
            ecotyper=self.config.ecotyper,
            lymphomap=LymphoMapConfig("NanoString_norm_counts"),
            trained_classifier=TrainedClassifierConfig(None, None),
        )
        errors = qc_errors(linear_config, norm_scale="log2", raw_scale="linear")
        self.assertTrue(any("log2-scaled" in err for err in errors))


class ProfileScaleTest(unittest.TestCase):
    def test_infer_log2(self) -> None:
        self.assertEqual(infer_expression_scale([-2.0, -1.0, 0.0, 1.5, 2.0] * 20), "log2")

    def test_infer_linear(self) -> None:
        self.assertEqual(infer_expression_scale([50, 120, 300, 800, 1000] * 20), "linear")

    def test_profile_defaults(self) -> None:
        prof = get_profile("nanostring_log2")
        self.assertEqual(prof.lymphomap_data_type, "RNAseq_TPM_log2p1")


class ConfigLoadTest(unittest.TestCase):
    def test_example_config_loads(self) -> None:
        path = Path(__file__).resolve().parents[1] / "config" / "example_nanostring_log2.toml"
        cfg = load_config(path)
        self.assertEqual(cfg.inputs.profile, "nanostring_log2")
        self.assertEqual(cfg.lymphomap.data_type, "RNAseq_TPM_log2p1")


if __name__ == "__main__":
    unittest.main()
