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
            "Sequence name": ["methicillin-resistant PBP2a", "cold shock protein CspA"],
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
        """The reason this script exists: binarising coverage merges the classes.

        An earlier version of this test asserted the contents of its own fixture and
        called nothing in the module, so it would have passed with the module deleted.
        """
        long_df = self._long()
        groups = mec_complex_classes.classify(long_df)
        binarised = long_df.assign(pct_coverage=100.0)
        merged = mec_complex_classes.classify(binarised)
        self.assertEqual(groups["class_B"], {"CLASS_B"})
        self.assertEqual(merged["class_B"], set(),
                         "with coverage discarded, no class B complex is detectable")
        self.assertEqual(merged["class_A"], {"CLASS_A"},
                         "CLASS_B now looks like an incomplete class A rather than class B")
        self.assertNotEqual(groups, merged)


class TestMecLinkage(unittest.TestCase):
    """Proximity to mecA is measured per assembly, and the anchor is excluded."""

    def _long(self) -> pd.DataFrame:
        return pd.DataFrame([
            ("A", "mecA", "ctg1", 1000.0),
            ("A", "aadD1", "ctg1", 4000.0),      # same contig, 3 kb away
            ("A", "blaZ", "ctg2", 500.0),        # different contig
            ("B", "mecA", "ctg1", 2000.0),
            ("B", "aadD1", "ctg1", 5000.0),      # same contig, 3 kb away
            ("C", "aadD1", "ctg1", 9000.0),      # assembly carries no mecA at all
        ], columns=["accession", "gene_symbol", "contig_id", "start"])

    def test_distances_are_measured_per_contig(self) -> None:
        import mec_linkage

        table = mec_linkage.linkage_table(self._long()).set_index("gene_symbol")
        self.assertEqual(table.loc["aadD1", "same_contig_assemblies"], 2)
        self.assertEqual(table.loc["aadD1", "median_distance_bp"], 3000)
        self.assertEqual(table.loc["aadD1", "carriers_among_mec_positive"], 2,
                         "assembly C carries no mecA and must not be counted")
        self.assertEqual(table.loc["aadD1", "same_contig_pct"], 100.0)
        self.assertEqual(table.loc["blaZ", "same_contig_assemblies"], 0)
        self.assertEqual(table.loc["blaZ", "different_contig_calls"], 1)

    def test_the_anchor_is_not_measured_against_itself(self) -> None:
        import mec_linkage

        table = mec_linkage.linkage_table(self._long())
        self.assertNotIn("mecA", list(table.gene_symbol),
                         "mecA against itself is a distance of 0 that means nothing")

    def test_two_copies_summarise_to_the_nearest_not_their_mean(self) -> None:
        """Mu50 carries two Tn554 copies; the committed control table once reported
        the mean of 11 kb and 1.72 Mb as a median, which describes neither."""
        import mec_linkage

        long_df = pd.DataFrame([
            ("MU50", "mecA", "chr", 44995.0),
            ("MU50", "erm(A)", "chr", 55963.0),       # 10,968 bp away
            ("MU50", "erm(A)", "chr", 1762257.0),     # 1,717,262 bp away
        ], columns=["accession", "gene_symbol", "contig_id", "start"])
        row = mec_linkage.linkage_table(long_df).set_index("gene_symbol").loc["erm(A)"]
        self.assertEqual(row["median_distance_bp"], 10968)
        self.assertEqual(row["same_contig_calls"], 2)
        self.assertEqual(row["same_contig_assemblies"], 1)
        self.assertEqual(row["carriers_among_mec_positive"], 1)

    def test_contiguity_confound_is_reported(self) -> None:
        """A distance is only measurable where both genes landed on one contig, so
        the denominator and the contig counts must be visible in the output."""
        import mec_linkage

        long_df = pd.DataFrame([
            ("GOOD", "mecA", "ctg1", 1000.0), ("GOOD", "aadD1", "ctg1", 4000.0),
            ("FRAG", "mecA", "ctg1", 1000.0), ("FRAG", "aadD1", "ctg9", 4000.0),
        ], columns=["accession", "gene_symbol", "contig_id", "start"])
        qc = pd.DataFrame({"accession": ["GOOD", "FRAG"], "contig_count": [3, 200]})
        row = mec_linkage.linkage_table(long_df, qc).set_index("gene_symbol").loc["aadD1"]
        self.assertEqual(row["same_contig_pct"], 50.0)
        self.assertEqual(row["median_contigs_same"], 3.0)
        self.assertEqual(row["median_contigs_other"], 200.0)

    def test_no_mec_anchor_gives_an_empty_table(self) -> None:
        import mec_linkage

        long_df = pd.DataFrame([("A", "blaZ", "ctg1", 1.0)],
                               columns=["accession", "gene_symbol", "contig_id", "start"])
        self.assertTrue(mec_linkage.linkage_table(long_df).empty)



class TestBlaZAlias(unittest.TestCase):
    def test_blapc1_is_merged_into_blaz(self) -> None:
        """Two curated symbols for one penicillinase inflated the determinant count."""
        df = pd.DataFrame({
            "Gene symbol": ["blaPC1", "blaZ", "mecA"],
            "Sequence name": [
                "BlaZ family penicillin-hydrolyzing class A beta-lactamase PC1",
                "penicillin-hydrolyzing class A beta-lactamase BlaZ",
                "methicillin-resistant PBP2a",
            ],
            "Element type": ["AMR", "AMR", "AMR"],
            "Element subtype": ["AMR", "AMR", "AMR"],
            "Class": ["BETA-LACTAM", "BETA-LACTAM", "BETA-LACTAM"],
            "Subclass": ["PENICILLIN", "PENICILLIN", "METHICILLIN"],
            "Method": ["EXACTX"] * 3,
            "% Coverage of reference sequence": [100.0] * 3,
            "% Identity to reference sequence": [100.0] * 3,
        })
        out = build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")
        self.assertNotIn("blaPC1", list(out["gene_symbol"]))
        self.assertEqual(sorted(out["gene_symbol"]), ["blaZ", "blaZ", "mecA"])

    def test_underscored_drug_class_is_normalised(self) -> None:
        """FUSIDIC ACID and FUSIDIC_ACID would otherwise be two legend entries."""
        df = pd.DataFrame({
            "Gene symbol": ["fusA_V90A"],
            "Sequence name": ["elongation factor G mutant FusA"],
            "Element type": ["AMR"],
            "Element subtype": ["POINT"],
            "Class": ["FUSIDIC_ACID"],
            "Subclass": ["FUSIDIC ACID"],
            "Method": ["POINTX"],
            "% Coverage of reference sequence": [100.0],
            "% Identity to reference sequence": [100.0],
        })
        out = build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")
        self.assertEqual(out["drug_class"].iloc[0], "FUSIDIC ACID")


class TestCheckControlsRefusesToSkip(unittest.TestCase):
    def test_missing_complex_column_exits_two(self) -> None:
        """Skipping the structural check and then reporting success is the bug."""
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "expected.tsv").write_text(
                "accession\tstrain_label\texpected_mecA_status\n"
                "GCF_000013465.1\tUSA300\tpositive\n")
            pd.DataFrame({"accession": ["GCF_000013465.1"], "mecA": [1]}).to_csv(
                tmp / "matrix.tsv", sep="\t", index=False)
            pd.DataFrame({"accession": ["GCF_000013465.1"], "gene_symbol": ["mecA"],
                          "pct_coverage": [100.0]}).to_csv(
                              tmp / "long.tsv", sep="\t", index=False)
            proc = subprocess.run(
                [sys.executable, str(SCRIPTS_DIR / "check_controls.py"),
                 "--expected", str(tmp / "expected.tsv"),
                 "--matrix", str(tmp / "matrix.tsv"),
                 "--long", str(tmp / "long.tsv")],
                capture_output=True, text=True, cwd=str(ROOT))
            self.assertEqual(proc.returncode, 2, proc.stdout + proc.stderr)
            self.assertNotIn("All", proc.stdout)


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


class TestBlaZFamilyGuard(unittest.TestCase):
    """Shipped untested. Both of its fail-open paths are covered here."""

    def _frame(self, symbol: str, element_name: str, name_column: str = "Sequence name"):
        return pd.DataFrame({
            "Gene symbol": [symbol],
            "Element type": ["AMR"],
            "Element subtype": ["AMR"],
            name_column: [element_name],
            "Class": ["BETA-LACTAM"],
            "Subclass": ["PENICILLIN"],
            "Method": ["ALLELEX"],
            "% Coverage of reference sequence": [100.0],
            "% Identity to reference sequence": [100.0],
        })

    def test_an_unaliased_family_allele_raises(self) -> None:
        df = self._frame("blaPC2", "BlaZ family penicillin-hydrolyzing class A beta-lactamase PC2")
        with self.assertRaises(ValueError) as caught:
            build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")
        self.assertIn("blaPC2", str(caught.exception))

    def test_an_aliased_allele_passes(self) -> None:
        df = self._frame("blaPC1", "BlaZ family penicillin-hydrolyzing class A beta-lactamase PC1")
        out = build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")
        self.assertEqual(list(out["gene_symbol"]), ["blaZ"])

    def test_the_family_level_symbol_does_not_trip_it(self) -> None:
        df = self._frame("blaZ", "penicillin-hydrolyzing class A beta-lactamase BlaZ")
        out = build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")
        self.assertEqual(list(out["gene_symbol"]), ["blaZ"])

    def test_a_missing_element_name_column_raises_instead_of_disabling_the_check(self) -> None:
        """Without this the guard silently cannot fire, which is how the Type filter
        once failed."""
        df = self._frame("blaPC2", "BlaZ family beta-lactamase PC2", name_column="Protein name")
        with self.assertRaises(KeyError):
            build_amr_tables.normalize_amrfinder_df(df, "GCF_000000001.1")


class TestMetadataCoverageGuard(unittest.TestCase):
    def _amr_tsv(self, tmp: Path, accession: str) -> Path:
        path = tmp / f"{accession}.tsv"
        pd.DataFrame({
            "Gene symbol": ["blaZ"],
            "Element type": ["AMR"],
            "Element subtype": ["AMR"],
            "Sequence name": ["penicillin-hydrolyzing class A beta-lactamase BlaZ"],
            "Class": ["BETA-LACTAM"],
            "Subclass": ["PENICILLIN"],
            "Method": ["EXACTX"],
            "% Coverage of reference sequence": [100.0],
            "% Identity to reference sequence": [100.0],
        }).to_csv(path, sep="\t", index=False)
        return path

    def test_metadata_covering_fewer_accessions_raises(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = [self._amr_tsv(tmp, a) for a in ("GCF_1", "GCF_2")]
            meta = pd.DataFrame({"accession": ["GCF_1"], "metadata_mrsa_label": ["unlabeled"]})
            with self.assertRaises(RuntimeError) as caught:
                build_amr_tables.build_tables(paths, ["GCF_1", "GCF_2"], meta)
            self.assertIn("GCF_2", str(caught.exception))

    def test_full_coverage_passes(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = [self._amr_tsv(tmp, a) for a in ("GCF_1", "GCF_2")]
            meta = pd.DataFrame({"accession": ["GCF_1", "GCF_2"],
                                 "metadata_mrsa_label": ["unlabeled", "MRSA_labeled"]})
            _, matrix = build_amr_tables.build_tables(paths, ["GCF_1", "GCF_2"], meta)
            self.assertIn("metadata_mrsa_label", matrix.columns)

    def test_a_metadata_superset_is_allowed(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = [self._amr_tsv(tmp, "GCF_1")]
            meta = pd.DataFrame({"accession": ["GCF_1", "GCF_9"],
                                 "metadata_mrsa_label": ["unlabeled", "unlabeled"]})
            _, matrix = build_amr_tables.build_tables(paths, ["GCF_1"], meta)
            self.assertEqual(len(matrix), 1)
