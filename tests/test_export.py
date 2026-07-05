from __future__ import annotations

import csv
from pathlib import Path
import tempfile
import unittest

from transcriptome_classifier.export import export_validation_cohort_uns, write_config_template


def write_csv(path: Path, rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        csv.writer(handle).writerows(rows)


class ExportTest(unittest.TestCase):
    def test_export_validation_cohort_uns(self) -> None:
        import pandas as pd

        patients = ["V1", "V2"]
        genes = ["G1", "G2"]
        gep = pd.DataFrame([[0.1, -0.5], [1.2, 0.3]], index=genes, columns=patients)
        raw = pd.DataFrame(
            {
                "Probe": genes,
                "Accession": ["NM1", "NM2"],
                "Code.Class": ["Endogenous", "Endogenous"],
                "V1": [10, 20],
                "V2": [30, 40],
            }
        )
        meta = pd.DataFrame(
            {"origin": ["testis", "brain"], "disease_type": ["Testis", "Brain"]},
            index=patients,
        )
        uns = {
            "gene_expression": gep,
            "gep_raw_probes": raw,
            "meta": meta,
            "id_map": pd.DataFrame({"gep_id": ["A", "B"], "patient_alias": patients}),
        }

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "inputs"
            exported = export_validation_cohort_uns(uns, out)
            self.assertEqual(exported.n_patients, 2)
            self.assertTrue(exported.normalized.exists())
            cfg = write_config_template(exported, out / "run.toml")
            text = cfg.read_text()
            self.assertIn('profile = "nanostring_log2"', text)
            self.assertIn("RNAseq_TPM_log2p1", text)


if __name__ == "__main__":
    unittest.main()
