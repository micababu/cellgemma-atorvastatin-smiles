"""Focused synthetic unit checks for the new post hoc sensitivity and ranks.

No synthetic values are written into the experimental results directory.
Run: python -m unittest discover -s atorvastatin/publication -p 'test_*.py'
"""

import unittest

import numpy as np

from analyze_publication import average_ranks, exclusion_reasons, measures, parse_response


class VocabularySensitivityTests(unittest.TestCase):
    def setUp(self):
        self.genes = {"HMGCR", "LDLR"}
        self.completed = dict(completed_with_eos=True, hit_token_cap_without_eos=False,
                              reconstruction_status="completed")

    def reasons(self, response, record=None, numeric_ok=True, filtered=False):
        _, _, flags = parse_response(response, self.genes)
        return exclusion_reasons(record or self.completed, flags, numeric_ok,
                                 vocabulary_filtered=filtered)

    def test_only_vocabulary_restriction_is_removed(self):
        text = "+HMGCR -LDLR +CIMAP1B +CIST1"
        self.assertEqual(self.reasons(text), ["outside_dataset_vocabulary"])
        self.assertEqual(self.reasons(text, filtered=True), [])
        up, down, flags = parse_response(text, self.genes)
        self.assertEqual((up, down), (["HMGCR"], ["LDLR"]))
        self.assertEqual(flags["outside_dataset_count"], 2)

    def test_direction_contradiction_still_excluded(self):
        text = "+HMGCR -HMGCR +CIST1"
        self.assertIn("direction_conflict", self.reasons(text, filtered=True))

    def test_noncompletion_still_excluded(self):
        truncated = {**self.completed, "completed_with_eos": False,
                     "hit_token_cap_without_eos": True, "reconstruction_status": None}
        self.assertEqual(self.reasons("+HMGCR +CIST1", record=truncated, filtered=True),
                         ["token_cap", "no_valid_numeric_reconstruction"])

    def test_malformed_token_still_excluded(self):
        self.assertEqual(self.reasons("+HMGCR explanation +CIST1", filtered=True),
                         ["malformed_token"])

    def test_invalid_numeric_reconstruction_still_excluded(self):
        self.assertEqual(self.reasons("+HMGCR +CIST1", numeric_ok=False, filtered=True),
                         ["no_valid_numeric_reconstruction"])

    def test_same_sign_repeats_are_not_a_new_exclusion(self):
        text = "+HMGCR +HMGCR -LDLR"
        self.assertEqual(parse_response(text, self.genes)[2]["repeated_same_sign_count"], 1)
        self.assertEqual(self.reasons(text), [])


class MetricTests(unittest.TestCase):
    def test_average_ties(self):
        np.testing.assert_array_equal(average_ranks([4, 1, 1, 3]), [4, 1.5, 1.5, 3])

    def test_zero_vector_correlations_are_undefined(self):
        values = measures([0, 0], [1, -1], np.asarray(["A", "B"]))
        self.assertIsNone(values["pearson"])
        self.assertIsNone(values["spearman"])
        self.assertIsNone(values["cosine"])
        self.assertEqual(values["rms_difference"], 1)


if __name__ == "__main__":
    unittest.main()
