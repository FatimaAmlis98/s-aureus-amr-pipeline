#!/usr/bin/env python3
"""Assert that control genomes return their independently known mecA status.

config/accessions_test.tsv records the known methicillin status of each control
genome. This compares those expectations against the calls in a run's presence or
absence matrix and exits non-zero on any mismatch, so the validation is a check
the pipeline performs rather than something a reader has to verify by eye.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from mec_genes import MEC_COMPLEX_GENES

EXPECTED_COL = "expected_mecA_status"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--expected", type=Path, default=Path("config/accessions_test.tsv"))
    ap.add_argument("--matrix", type=Path, default=Path("results_test/amr_matrix.tsv"))
    ap.add_argument("--gene", default="mecA")
    args = ap.parse_args()

    expected = pd.read_csv(args.expected, sep="\t")
    if EXPECTED_COL not in expected.columns:
        print(f"ERROR: {args.expected} has no {EXPECTED_COL} column", file=sys.stderr)
        return 2

    matrix = pd.read_csv(args.matrix, sep="\t")
    if args.gene in matrix.columns:
        called = dict(zip(matrix["accession"], matrix[args.gene].astype(int)))
    else:
        # The gene was detected in no assembly, so it has no column in the matrix.
        called = {acc: 0 for acc in matrix["accession"]}

    failures = 0
    print(f"{'accession':<18} {'strain':<24} {'expected':<10} {'called':<10} result")
    for _, row in expected.iterrows():
        acc = str(row["accession"])
        strain = str(row.get("strain_label", ""))
        want = str(row[EXPECTED_COL]).strip().lower()
        if acc not in called:
            print(f"{acc:<18} {strain:<24} {want:<10} {'-':<10} NOT IN MATRIX")
            failures += 1
            continue
        got = "positive" if called[acc] else "negative"
        ok = want == got
        print(f"{acc:<18} {strain:<24} {want:<10} {got:<10} {'ok' if ok else 'MISMATCH'}")
        failures += 0 if ok else 1

    # A control expected negative should carry no component of the mec complex,
    # not merely no mecA. That is the other half of what makes the control useful.
    present_complex = [g for g in sorted(MEC_COMPLEX_GENES) if g in matrix.columns]
    for _, row in expected.iterrows():
        if str(row[EXPECTED_COL]).strip().lower() != "negative":
            continue
        acc = str(row["accession"])
        sub = matrix.loc[matrix["accession"] == acc]
        if sub.empty:
            continue
        hits = [g for g in present_complex if int(sub[g].iloc[0]) == 1]
        if hits:
            print(f"{acc:<18} {'':<24} {'no mec':<10} {','.join(hits):<10} MISMATCH")
            failures += 1

    print()
    if failures:
        print(f"FAILED: {failures} control(s) did not match expectation", file=sys.stderr)
        return 1
    print(f"All {len(expected)} controls match their expected {args.gene} status.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
