#!/usr/bin/env python3
"""Tests for the GC quality gate and the acquired/point determinant split."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import pandas as pd

import determinant_classes
import qc_assemblies

BASE_THRESHOLDS = {
    "min_genome_length_bp": 2500000,
    "max_genome_length_bp": 3200000,
    "max_contigs": 500,
    "min_n50_bp": 20000,
    "max_n_fraction": 0.02,
}
GC_THRESHOLDS = {**BASE_THRESHOLDS, "min_gc_percent": 32.0, "max_gc_percent": 33.5}
GOOD_METRICS = {
    "total_length_bp": 2800000,
    "contig_count": 20,
    "n50_bp": 250000,
    "n_fraction": 0.001,
    "gc_percent": 32.8,
}


class TestGcGate(unittest.TestCase):
    def test_in_band_passes(self) -> None:
        ok, reasons = qc_assemblies.evaluate_qc(GOOD_METRICS, GC_THRESHOLDS)
        self.assertTrue(ok)
        self.assertEqual(reasons, [])

    def test_gc_too_low_and_too_high_are_rejected(self) -> None:
        low = {**GOOD_METRICS, "gc_percent": 30.5}
        high = {**GOOD_METRICS, "gc_percent": 40.0}
        ok_low, r_low = qc_assemblies.evaluate_qc(low, GC_THRESHOLDS)
        ok_high, r_high = qc_assemblies.evaluate_qc(high, GC_THRESHOLDS)
        self.assertFalse(ok_low)
        self.assertFalse(ok_high)
        self.assertTrue(any("gc_percent<" in x for x in r_low))
        self.assertTrue(any("gc_percent>" in x for x in r_high))

    def test_missing_gc_keys_raise_rather_than_skipping_the_gate(self) -> None:
        """A dropped or misspelled GC key used to disable the gate in silence.

        An earlier version of this test asserted the opposite: that an assembly at
        45% GC passes when the keys are absent. That locked in a silent failure.
        """
        out_of_band = {**GOOD_METRICS, "gc_percent": 45.0}
        with self.assertRaises(KeyError):
            qc_assemblies.evaluate_qc(out_of_band, BASE_THRESHOLDS)


class TestDeterminantClasses(unittest.TestCase):
    def _long(self) -> pd.DataFrame:
        return pd.DataFrame(
            [
                # mecA reported twice in one assembly: must count once
                {"accession": "A", "gene_symbol": "mecA", "subtype": "AMR"},
                {"accession": "A", "gene_symbol": "mecA", "subtype": "AMR"},
                {"accession": "A", "gene_symbol": "blaZ", "subtype": "AMR"},
                {"accession": "A", "gene_symbol": "gyrA_S84L", "subtype": "POINT"},
                {"accession": "B", "gene_symbol": "blaZ", "subtype": "AMR"},
            ]
        )

    def test_point_mutations_identified(self) -> None:
        self.assertEqual(determinant_classes.classify(self._long()), {"gyrA_S84L"})

    def test_counts_are_per_distinct_determinant_and_exclude_mec(self) -> None:
        long_df = self._long()
        point = determinant_classes.classify(long_df)
        out = determinant_classes.per_isolate(long_df, ["A", "B", "C"], point).set_index("accession")

        self.assertEqual(out.loc["A", "acquired_determinants"], 2)  # mecA, blaZ, counted once each
        self.assertEqual(out.loc["A", "acquired_non_mec"], 1)  # blaZ only
        self.assertEqual(out.loc["A", "point_mutations"], 1)
        self.assertEqual(out.loc["B", "acquired_non_mec"], 1)
        self.assertEqual(out.loc["C", "acquired_determinants"], 0)  # zero-hit assembly retained


if __name__ == "__main__":
    unittest.main()
