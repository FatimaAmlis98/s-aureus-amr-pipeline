#!/usr/bin/env python3
"""Tests for BioSample metadata extraction from the NCBI data report.

The report inside a download zip uses camelCase keys, while the output of
"datasets summary --as-json-lines" uses snake_case. Reading only snake_case
produced a metadata file in which every column except the accession was blank,
and the label audit defaulted every assembly to "unlabeled", with no error.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import download_genomes  # noqa: E402

CAMEL_RECORD = {
    "accession": "GCF_000013465.1",
    "assemblyInfo": {
        "assemblyName": "ASM1346v1",
        "assemblyLevel": "Complete Genome",
        "releaseDate": "2006-06-01",
        "biosample": {
            "accession": "SAMN02604235",
            "description": {"title": "Sample from Staphylococcus aureus USA300"},
            "attributes": [
                {"name": "strain", "value": "FPR3757"},
                {"name": "note", "value": "derived from methicillin-resistant clonal population USA300"},
                {"name": "isolation_source", "value": "wound"},
            ],
        },
    },
}

SNAKE_RECORD = {
    "accession": "GCF_000013425.1",
    "assembly_info": {
        "assembly_name": "ASM1342v1",
        "assembly_level": "Complete Genome",
        "release_date": "2006-01-01",
        "biosample": {
            "accession": "SAMN02604269",
            "attributes": [{"name": "note", "value": "methicillin-susceptible laboratory strain"}],
        },
    },
}


class TestReportParsing(unittest.TestCase):
    def _parse(self, records: list[dict]) -> dict:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "assembly_data_report.jsonl"
            p.write_text("\n".join(json.dumps(r) for r in records), encoding="utf-8")
            return download_genomes.parse_assembly_report(p)

    def test_camelcase_report_is_parsed(self) -> None:
        out = self._parse([CAMEL_RECORD])["GCF_000013465.1"]
        self.assertEqual(out["biosample"], "SAMN02604235")
        self.assertEqual(out["assembly_level"], "Complete Genome")
        self.assertEqual(out["release_date"], "2006-06-01")
        self.assertEqual(out["isolation_source"], "wound")
        self.assertEqual(out["metadata_mrsa_label"], "MRSA_labeled")

    def test_snakecase_report_still_parsed(self) -> None:
        out = self._parse([SNAKE_RECORD])["GCF_000013425.1"]
        self.assertEqual(out["assembly_level"], "Complete Genome")
        self.assertEqual(out["metadata_mrsa_label"], "MSSA_labeled")

    def test_missing_report_returns_empty(self) -> None:
        self.assertEqual(download_genomes.parse_assembly_report(Path("/nonexistent.jsonl")), {})


if __name__ == "__main__":
    unittest.main()
