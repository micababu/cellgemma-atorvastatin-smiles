"""Numerical unit tests for the supplementary metrics, with no model or study records."""
import math
import unittest

import numpy as np

from paired_analysis import measures, overlaps


class AnalysisMetricTests(unittest.TestCase):
    def test_inverted_effects(self):
        x = np.array([2.0, -1.0, 0.0, 0.0])
        m = measures(x, -x, np.array(["A", "B", "C", "D"]))
        self.assertAlmostEqual(m["rms_difference"], math.sqrt(5))
        self.assertAlmostEqual(m["mean_absolute_difference"], 1.5)
        for key in ("cosine", "spearman", "pearson"):
            self.assertAlmostEqual(m[key], -1)
        self.assertEqual(m["top25_a_size"], 2)
        self.assertEqual(m["top25_signed_intersection"], 0)
        self.assertEqual(m["top25_jaccard"], 0)

    def test_no_response(self):
        zeros = np.zeros(3)
        m = measures(zeros, zeros, np.array(["A", "B", "C"]))
        self.assertEqual(m["rms_difference"], 0)
        self.assertEqual(m["rms_a"], 0)
        for key in ("cosine", "spearman", "pearson", "top100_jaccard", "top100_fraction_of_smaller"):
            self.assertIsNone(m[key])

    def test_absolute_tie_resolves_by_gene_name(self):
        genes = np.array(["Z", "A"])
        m = overlaps(np.array([1., 1.]), np.array([1., -1.]), genes, 1)
        self.assertEqual(m["top1_a_size"], 1)
        self.assertEqual(m["top1_signed_intersection"], 0)

    def test_partial_signed_overlap(self):
        m = overlaps(np.array([2., -1., 0.]), np.array([3., 0., -0.5]), np.array(["A", "B", "C"]), 25)
        self.assertEqual(m["top25_signed_intersection"], 1)
        self.assertEqual(m["top25_fraction_of_smaller"], 0.5)
        self.assertAlmostEqual(m["top25_jaccard"], 1/3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
