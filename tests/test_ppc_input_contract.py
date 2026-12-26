import unittest
import numpy as np
from diachron.ppc import stats


class PredictiveInputContract(unittest.TestCase):
    def test_character_statistics_reject_inconsistent_roster_and_states(self):
        methods = (stats.class_size_spectrum, stats.missingness_rate,
                   stats.mean_pairwise_sharing, stats.singleton_fraction, stats.all_statistics)
        for columns in ([[0, 1], [0]], [[0, 2]], [[True, 0]], [[0.0, 1]]):
            for method in methods:
                with self.subTest(columns=columns, method=method.__name__), self.assertRaisesRegex(ValueError, "taxon counts|Character states"):
                    method(columns)

    def test_character_statistics_accept_numpy_integer_matrix_and_empty(self):
        columns = [[1, 0, -1], [1, 1, 0]]
        report = stats.all_statistics(columns)
        self.assertEqual(report, stats.all_statistics(np.asarray(columns, dtype=np.int8)))
        self.assertEqual(report["mean_class_size"], 1.5)
        self.assertEqual(report["missingness_rate"], 1/6)
        self.assertEqual(stats.all_statistics([])["n_characters"], 0)
