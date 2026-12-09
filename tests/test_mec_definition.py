#!/usr/bin/env python3
"""Guard against the mec gene definition drifting between code and notebook.

The notebook cannot easily import from scripts/, so it keeps its own literal.
This asserts that literal still matches MEC_COMPLEX_GENES. An earlier revision
corrected the definition in the scripts but not the notebook, which left one
figure computing a different non-mec complement from the tables beside it.
"""

from __future__ import annotations

import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from mec_genes import MEC_COMPLEX_GENES  # noqa: E402


class TestMecDefinitionConsistency(unittest.TestCase):
    def test_notebook_literal_matches_module(self) -> None:
        nb = json.loads((ROOT / "notebooks" / "01_amr_analysis.ipynb").read_text())
        src = "\n".join(
            "".join(c["source"]) for c in nb["cells"] if c.get("cell_type") == "code"
        )
        lines = [l for l in src.split("\n") if "non_mec_genes" in l and "gene_cols" in l]
        self.assertEqual(len(lines), 1, f"expected one non_mec_genes definition, found {len(lines)}")
        found = set(re.findall(r'"(mec[A-Za-z0-9]+)"', lines[0]))
        self.assertEqual(
            found,
            set(MEC_COMPLEX_GENES),
            "notebook mec complex literal has drifted from scripts/mec_genes.py",
        )


if __name__ == "__main__":
    unittest.main()
