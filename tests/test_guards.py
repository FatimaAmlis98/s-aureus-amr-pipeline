#!/usr/bin/env python3
"""Tests for the guards that stop a wrong result from looking like a right one.

Each test here corresponds to a defect that passed every other test in this
repository: a filter that switched itself off, a determinant subtype that was
counted in the wrong class, and a control check that could not see the structure
it claimed to validate.
"""
from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import pandas as pd

import build_amr_tables
import determinant_classes
import mec_complex_classes


class TestAmrTypeFilterIsMandatory(unittest.TestCase):
    """The filter used to be skipped silently when the column was renamed."""

    def _frame(self, type_header: str) -> pd.DataFrame:
        return pd.DataFrame({
            "Gene symbol": ["mecA", "cspA"],
            type_header: ["AMR", "STRESS"],
            "Element subtype": ["AMR", "STRESS"],
            "Class": ["BETA-LACTAM", "NA"],
            "Subclass": ["METHICILLIN", "NA"],
            "Method": ["EXACTX", "EXACTX"],
            "% Coverage of reference sequence": [100.0, 100.0],
            "% Identity to reference sequence": [100.0, 100.0],
        })

    def test_stress_loci_are_dropped_when_the_column_is_present(self) -> None:
        out = build_amr_tables.normalize_amrfinder_df(
            self._frame("Element type"), "GCF_000000001.1")
        self.assertEqual(list(out["gene_symbol"]), ["mecA"])

    def test_missing_type_column_raises(self) -> None:
        with self.assertRaises(KeyError):
            build_amr_tables.normalize_amrfinder_df(
                self._frame("Element kind"), "GCF_000000001.1")


class TestPointSubtypes(unittest.TestCase):
    def test_point_disrupt_counts_as_a_point_mutation(self) -> None:
        long_df = pd.DataFrame({
            "accession": ["A", "A", "A"],
            "gene_symbol": ["blaZ", "gyrA_S84L", "uhpT_P10RfsTer23"],
            "subtype": ["AMR", "POINT", "POINT_DISRUPT"],
        })
        point = determinant_classes.classify(long_df)
        self.assertIn("uhpT_P10RfsTer23", point)
        self.assertIn("gyrA_S84L", point)
        self.assertNotIn("blaZ", point)


class TestMecComplexClasses(unittest.TestCase):
    def _long(self) -> pd.DataFrame:
        rows = [
            ("CLASS_A", "mecA", 100.0), ("CLASS_A", "mecR1", 100.0), ("CLASS_A", "mecI", 100.0),
            ("CLASS_B", "mecA", 100.0), ("CLASS_B", "mecR1", 54.0),
            ("ONLY_A", "mecA", 100.0),
            ("NEGATIVE", "blaZ", 100.0),
        ]
        return pd.DataFrame(rows, columns=["accession", "gene_symbol", "pct_coverage"])

    def test_truncated_mecR1_is_class_b_not_class_a(self) -> None:
        groups = mec_complex_classes.classify(self._long())
        self.assertEqual(groups["class_A"], {"CLASS_A"})
        self.assertEqual(groups["class_B"], {"CLASS_B"})
        self.assertEqual(groups["mecA_only"], {"ONLY_A"})
        self.assertEqual(groups["mec_positive"], {"CLASS_A", "CLASS_B", "ONLY_A"})

    def test_a_presence_only_view_cannot_separate_them(self) -> None:
        """The reason this script exists: binarising coverage merges the classes."""
        long_df = self._long()
        present = long_df[long_df.gene_symbol == "mecR1"].accession.tolist()
        self.assertEqual(sorted(present), ["CLASS_A", "CLASS_B"])


class TestCheckControlsRejectsAWrongClass(unittest.TestCase):
    def test_exit_code_is_nonzero_when_the_complex_class_is_wrong(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            # USA300 is class B. Claim it is class A and the check must fail.
            (tmp / "expected.tsv").write_text(
                "accession\tstrain_label\texpected_mecA_status\texpected_mec_complex\n"
                "GCF_000013465.1\tUSA300\tpositive\tclass_A\n")
            pd.DataFrame({"accession": ["GCF_000013465.1"], "mecA": [1], "mecR1": [1],
                          "mecI": [0]}).to_csv(tmp / "matrix.tsv", sep="\t", index=False)
            pd.DataFrame({"accession": ["GCF_000013465.1"] * 2,
                          "gene_symbol": ["mecA", "mecR1"],
                          "pct_coverage": [100.0, 55.56]}).to_csv(
                              tmp / "long.tsv", sep="\t", index=False)
            proc = subprocess.run(
                [sys.executable, str(SCRIPTS_DIR / "check_controls.py"),
                 "--expected", str(tmp / "expected.tsv"),
                 "--matrix", str(tmp / "matrix.tsv"),
                 "--long", str(tmp / "long.tsv")],
                capture_output=True, text=True, cwd=str(ROOT))
            self.assertNotEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertIn("MISMATCH", proc.stdout)


    def test_exit_code_is_zero_when_the_class_is_right(self) -> None:
        """The failure path alone cannot catch a comparison that always fails.

        A case-sensitivity bug made every class check report MISMATCH while the
        test above still passed, because it only asserted a nonzero exit.
        """
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "expected.tsv").write_text(
                "accession\tstrain_label\texpected_mecA_status\texpected_mec_complex\n"
                "GCF_000013465.1\tUSA300\tpositive\tclass_B\n"
                "GCF_000009665.1\tMu50\tpositive\tclass_a\n"
                "GCF_000013425.1\tNCTC8325\tnegative\tnone\n")
            pd.DataFrame({"accession": ["GCF_000013465.1", "GCF_000009665.1",
                                        "GCF_000013425.1"],
                          "mecA": [1, 1, 0], "mecR1": [1, 1, 0],
                          "mecI": [0, 1, 0]}).to_csv(tmp / "matrix.tsv", sep="\t", index=False)
            pd.DataFrame({
                "accession": ["GCF_000013465.1", "GCF_000013465.1",
                              "GCF_000009665.1", "GCF_000009665.1", "GCF_000009665.1"],
                "gene_symbol": ["mecA", "mecR1", "mecA", "mecR1", "mecI"],
                "pct_coverage": [100.0, 55.56, 100.0, 100.0, 100.0],
            }).to_csv(tmp / "long.tsv", sep="\t", index=False)
            proc = subprocess.run(
                [sys.executable, str(SCRIPTS_DIR / "check_controls.py"),
                 "--expected", str(tmp / "expected.tsv"),
                 "--matrix", str(tmp / "matrix.tsv"),
                 "--long", str(tmp / "long.tsv")],
                capture_output=True, text=True, cwd=str(ROOT))
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertNotIn("MISMATCH", proc.stdout)
            self.assertIn("class_a", proc.stdout)  # mixed case in the config is accepted


if __name__ == "__main__":
    unittest.main()
