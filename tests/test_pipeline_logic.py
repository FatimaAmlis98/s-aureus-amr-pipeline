#!/usr/bin/env python3
"""Unit tests for QC metrics, deterministic sampling, metadata audit, and AMR table logic."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import download_genomes  # noqa: E402
import qc_assemblies  # noqa: E402
import select_accessions  # noqa: E402

HAS_PANDAS = importlib.util.find_spec("pandas") is not None
if HAS_PANDAS:
    import pandas as pd
    import build_amr_tables


class TestAssemblyQC(unittest.TestCase):
    def test_n50_l50_standard(self) -> None:
        n50, l50 = qc_assemblies.compute_n50_l50([100, 200, 300, 400])
        self.assertEqual(n50, 300)
        self.assertEqual(l50, 2)

    def test_n50_l50_empty_and_single(self) -> None:
        self.assertEqual(qc_assemblies.compute_n50_l50([]), (0, 0))
        self.assertEqual(qc_assemblies.compute_n50_l50([2800000]), (2800000, 1))

    def test_parse_fasta_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "test.fna"
            fasta.write_text(">c1\nGGCC\nAATT\n>c2\nNNgg\n", encoding="utf-8")
            metrics = qc_assemblies.parse_fasta_metrics(fasta)
            self.assertEqual(metrics["total_length_bp"], 12)
            self.assertEqual(metrics["contig_count"], 2)
            self.assertEqual(metrics["n50_bp"], 8)
            self.assertEqual(metrics["l50"], 1)
            self.assertEqual(metrics["largest_contig_bp"], 8)
            self.assertEqual(metrics["gc_percent"], 50.0)
            self.assertAlmostEqual(metrics["n_fraction"], 2 / 12, places=4)

    def test_evaluate_qc_thresholds(self) -> None:
        thresholds = {
            "min_genome_length_bp": 2500000,
            "max_genome_length_bp": 3200000,
            "max_contigs": 500,
            "min_n50_bp": 20000,
            "max_n_fraction": 0.02,
            "min_gc_percent": 32.0,
            "max_gc_percent": 33.5,
        }
        good = {"total_length_bp": 2800000, "contig_count": 20, "n50_bp": 250000,
                "n_fraction": 0.001, "gc_percent": 32.8}
        ok, reasons = qc_assemblies.evaluate_qc(good, thresholds)
        self.assertTrue(ok)
        self.assertEqual(reasons, [])

        bad = {"total_length_bp": 1500000, "contig_count": 650, "n50_bp": 10000,
               "n_fraction": 0.05, "gc_percent": 32.8}  # in band: this case tests the other four gates
        ok_bad, bad_reasons = qc_assemblies.evaluate_qc(bad, thresholds)
        self.assertFalse(ok_bad)
        self.assertEqual(len(bad_reasons), 4)


class TestSamplingAndMetadata(unittest.TestCase):
    def test_sample_balanced_deterministic_and_capped(self) -> None:
        candidates = [
            {"accession": f"GCF_{i:09d}.1", "bioproject": f"PRJNA{i // 4}", "biosample": f"SAMN{i}", "release_date": "2024-01-01"}
            for i in range(1, 21)
        ]
        s1 = select_accessions.sample_balanced(candidates, n=6, seed=42, max_per_bioproject=2)
        s2 = select_accessions.sample_balanced(candidates, n=6, seed=42, max_per_bioproject=2)
        self.assertEqual([r["accession"] for r in s1], [r["accession"] for r in s2])
        counts: dict[str, int] = {}
        for row in s1:
            counts[row["bioproject"]] = counts.get(row["bioproject"], 0) + 1
        self.assertTrue(all(c <= 2 for c in counts.values()))

    def test_infer_metadata_label(self) -> None:
        self.assertEqual(download_genomes.infer_metadata_label("strain USA300 MRSA isolate"), "MRSA_labeled")
        self.assertEqual(download_genomes.infer_metadata_label("methicillin-susceptible clinical isolate"), "MSSA_labeled")
        self.assertEqual(download_genomes.infer_metadata_label("MRSA and MSSA control"), "ambiguous")
        self.assertEqual(download_genomes.infer_metadata_label("blood isolate"), "unlabeled")


@unittest.skipUnless(HAS_PANDAS, "pandas required for AMR table aggregation tests")
class TestAmrTableBuilder(unittest.TestCase):
    def test_build_tables_filters_non_amr_and_preserves_zero_hit_isolates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            t1 = tmp_dir / "GCF_000013465.1.tsv"
            t2 = tmp_dir / "GCF_000013425.1.tsv"
            header = "Protein identifier\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description\n"
            t1.write_text(
                header
                + "NA\tctg1\t10\t2000\t+\tmecA\tPBP2a\tcore\tAMR\tAMR\tBETA-LACTAM\tMETHICILLIN\tEXACTX\t668\t668\t100.0\t100.0\t668\tWP_000\tmecA\tNA\tNA\n"
                + "NA\tctg1\t3000\t3500\t+\tblaZ\tPC1\tcore\tAMR\tAMR\tBETA-LACTAM\tBETA-LACTAM\tBLASTX\t281\t281\t100.0\t99.6\t281\tWP_001\tblaZ\tNA\tNA\n"
                + "NA\tctg2\t100\t500\t+\tlukS-PV\tPVL\tplus\tVIRULENCE\tVIRULENCE\t\t\tBLASTX\t300\t300\t100.0\t100.0\t300\tWP_002\tlukS\tNA\tNA\n",
                encoding="utf-8",
            )
            t2.write_text(header, encoding="utf-8")

            long_df, matrix_df = build_amr_tables.build_tables(
                [t1, t2],
                passed_accessions=["GCF_000013465.1", "GCF_000013425.1"],
            )
            self.assertEqual(len(long_df), 2)
            self.assertNotIn("lukS-PV", set(long_df["gene_symbol"]))
            self.assertEqual(len(matrix_df), 2)

            r1 = matrix_df[matrix_df["accession"] == "GCF_000013465.1"].iloc[0]
            r2 = matrix_df[matrix_df["accession"] == "GCF_000013425.1"].iloc[0]
            self.assertEqual(r1["mec_status"], "mec_positive")
            self.assertEqual(r1["total_amr_determinants"], 2)
            self.assertEqual(r1["non_mec_amr_determinants"], 1)
            self.assertEqual(r2["mec_status"], "mec_negative")
            self.assertEqual(r2["total_amr_determinants"], 0)


if __name__ == "__main__":
    unittest.main()
