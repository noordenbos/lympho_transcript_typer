from __future__ import annotations

import unittest

import numpy as np

from transcriptome_classifier.trained_classifier import score_expression_matrix


class DummyScaler:
    def transform(self, x):
        return x


class DummyPipeline:
    named_steps = {"standardscaler": DummyScaler()}

    def predict_proba(self, x):
        # Always favor class 2; low P(class 1)
        n = x.shape[0]
        return np.column_stack([np.full(n, 0.05), np.full(n, 0.75), np.full(n, 0.20)])


class TrainedClassifierQCTest(unittest.TestCase):
    def test_cohort_shift_warning_when_no_low_immune(self) -> None:
        import pandas as pd

        genes = ["G1", "G2"]
        expression = pd.DataFrame(
            [[0.0, 0.0], [1.0, 1.0]],
            index=genes,
            columns=["S1", "S2"],
        )
        bundle = {
            "gene_order": genes,
            "class_names": [1, 2, 3],
            "pipeline": DummyPipeline(),
        }
        output, qc = score_expression_matrix(
            expression,
            bundle,
            lo_unlikely_max_prob=0.1,
            lo_unlikely_sample_fraction=0.95,
        )
        self.assertEqual(qc.pred_low_immune, 0)
        self.assertTrue(qc.cohort_shift_warning)
        self.assertTrue(any("Cohort shift" in warning for warning in qc.warnings))
        self.assertEqual(set(output["trained_classifier_label"]), {"cytotoxic predominant"})


if __name__ == "__main__":
    unittest.main()
