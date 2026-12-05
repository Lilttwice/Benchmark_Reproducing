"""Deterministic unit tests and optional checks against the public scoring CLIs."""

import csv
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from .metrics import evaluate, fit_threshold, spearman
from .run import paired_effects, write_table
from .scorers import METHODS, SETTINGS, Scorers, fasta, read_consensus
from .simulate import families, sequence_records, variants


class DesignTests(unittest.TestCase):
    def test_paired_inputs_keep_truth_and_residues(self):
        family = next(families("test", 1))
        blocks, masked, shuffled, shuffled_masked = list(variants(family))
        _, _, _, y, rates, clean = blocks
        self.assertEqual(y.mean(), 1 / 3)
        self.assertGreater(rates[y].min(), rates[~y].max())
        self.assertTrue(np.all((masked[-1] == "-") | (masked[-1] == clean)))
        self.assertTrue(np.all(masked[-3] == y))
        for source, permuted in ((blocks, shuffled), (masked, shuffled_masked)):
            order = permuted[2] - 1
            np.testing.assert_array_equal(permuted[-1], source[-1][:, order])
            np.testing.assert_array_equal(permuted[-2], source[-2][order])
            np.testing.assert_array_equal(permuted[-3], source[-3][order])

    def test_repeatable_disjoint_families(self):
        dev = list(families("development", 2))
        test = list(families("test", 2))
        self.assertEqual(len(set(f.name for f in dev + test)), 32)
        left = next(variants(dev[0]))[-1]
        np.testing.assert_array_equal(left, next(variants(dev[0]))[-1])
        self.assertFalse(np.array_equal(left, next(variants(test[0]))[-1]))

    def test_cutoff_uses_ties_as_a_group(self):
        self.assertEqual(fit_threshold([1, 1, 0, 0], [3, 3, 2, 1]), 3)
        self.assertGreater(fit_threshold([0, 1], [2, 2]), 2)
        with self.assertRaises(ValueError):
            fit_threshold([0, 0], [1, 2])

    def test_missing_score_changes_coverage_and_end_to_end_recall(self):
        values = np.array([1., np.nan, 0., 0.])
        result = evaluate(np.array([1, 1, 0, 0], dtype=bool), np.array([4, 3, 2, 1]),
                          values, np.isfinite(values), 0.5)
        self.assertEqual(result["sensitivity"], 1)
        self.assertEqual(result["specificity"], 1)
        self.assertEqual(result["all_positive_recall"], 0.5)
        self.assertEqual(result["coverage"], 0.75)

    def test_spearman_ties_and_constants(self):
        self.assertTrue(np.isnan(spearman([1, 1], [2, 3])))
        self.assertTrue(np.isnan(spearman([], [])))
        self.assertAlmostEqual(spearman([1, 1, 2], [1, 2, 3]), 3 ** 0.5 / 2)

    def test_clustal_blank_blocks_and_trailing_spaces(self):
        text = "CLUSTAL 2.1\n\ns1    AA\ns2    AI\n      * \n\ns1    TT\ns2    QQ\n        \n"
        records = {"s1": "AATT", "s2": "AIQQ"}
        np.testing.assert_array_equal(read_consensus(text, records), [0, 3, 3, 3])
        with self.assertRaises(ValueError):
            read_consensus(text, dict(s1="AAAT", s2="AIQQ"))

    def test_pairing_is_by_family(self):
        rows = []
        for tag, v in (("a", 0.1), ("b", 0.7)):
            for method, delta in (("RVNE", 0), ("SCAW-RVNE", 0.15)):
                rows.append(dict(layout="blocks", gap="clean", family=tag, N=10, L=10,
                                 divergence=0.5, method=method, spearman=v+delta,
                                 sensitivity=v+delta, specificity=v+delta))
        for effect in paired_effects(rows[::-1]):
            self.assertEqual(effect["families"], 2)
            for field in ("scaw_minus_rvne", "bootstrap_low", "bootstrap_high"):
                self.assertAlmostEqual(effect[field], 0.15)

    def test_cutoff_survives_tsv_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "thresholds.tsv"
            value = np.nextafter(3., np.inf)
            write_table(path, [dict(cutoff=value)])
            self.assertEqual(float(path.read_text().splitlines()[1]), value)


@unittest.skipUnless(os.environ.get("BMI3_UPSTREAM") and os.environ.get("BMI3_CLUSTALW"),
                     "Set BMI3_UPSTREAM and BMI3_CLUSTALW for the scorer CLI comparison.")
class IntegrationTests(unittest.TestCase):
    def test_adapters_agree_with_group_command_lines(self):
        root = Path(os.environ["BMI3_UPSTREAM"]).resolve()
        scorer = Scorers(root, os.environ["BMI3_CLUSTALW"])
        matrix = list(variants(next(families("test", 1))))[1][-1]
        records = sequence_records(matrix)
        observed, _ = scorer.score(records)
        self.assertEqual(tuple(observed), METHODS)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "family.fa"
            path.write_text(fasta(records))
            def call(module, *args):
                output = subprocess.check_output([sys.executable, "-m", module, *args],
                                                 cwd=root / "code", text=True)
                return list(csv.DictReader(io.StringIO(output), delimiter="\t"))
            def values(rows, column):
                return np.array([float(row[column]) if row[column] else np.nan for row in rows])
            rows = call("baseline.src.msa_conservation.cli", path, "--weights", "henikoff",
                        "--reference-baselines")
            for method, column in (("Shannon", "entropy_variability"), ("BLOSUM62-SOP", "blosum62_sop_variability"),
                                   ("JSD", "jsd_variability")):
                np.testing.assert_allclose(observed[method], values(rows, column), equal_nan=True)
            for method in ("RVNE", "SCAW-RVNE"):
                rows = call("rvne.src.msa_conservation.cli", "score", "--input", path, "--method",
                            method.lower(), "--settings", root / "code" / SETTINGS)
                np.testing.assert_allclose(observed[method], -values(rows, "score"),
                                           rtol=1e-10, atol=1e-12, equal_nan=True)


if __name__ == "__main__":
    unittest.main()
