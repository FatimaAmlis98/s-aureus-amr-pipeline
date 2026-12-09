#!/usr/bin/env python3
"""Classify mec complexes from AMRFinderPlus coverage rather than presence alone.

A presence/absence matrix records mecR1 as present whether the gene is intact or
truncated by the IS1272 insertion that defines a class B complex, so the binary
table cannot distinguish the two. This script recovers the distinction from the
pct_coverage column of amr_long.tsv.

Class A: mecA/C with an intact mecR1 and mecI (SCCmec types II, III and VIII).
Class B: mecA/C with a truncated mecR1 and no mecI (SCCmec types I, IV and VI).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

INTACT_MIN_COVERAGE = 90.0


def carriers(long_df: pd.DataFrame, gene: str, intact_only: bool = False) -> set:
    sub = long_df[long_df["gene_symbol"] == gene]
    if intact_only:
        sub = sub[sub["pct_coverage"].astype(float) >= INTACT_MIN_COVERAGE]
    return set(sub["accession"])


def classify(long_df: pd.DataFrame) -> dict:
    mec_ac = carriers(long_df, "mecA") | carriers(long_df, "mecC")
    r1_intact = carriers(long_df, "mecR1", intact_only=True)
    r1_any = carriers(long_df, "mecR1")
    mec_i = carriers(long_df, "mecI")
    return {
        "class_A": mec_ac & r1_intact & mec_i,
        "class_B": (mec_ac - r1_intact - mec_i) & r1_any,
        "mecA_only": mec_ac - r1_any - mec_i,
        "intact_mecR1_without_mecI": (mec_ac & r1_intact) - mec_i,
        "mecI_without_intact_mecR1": (mec_ac & mec_i) - r1_intact,
        "complex_outside_mecA": (mec_i | r1_intact) - mec_ac,
        "mec_positive": mec_ac,
    }


def summarise(groups: dict) -> pd.DataFrame:
    rows = [
        ("class_A_complete", len(groups["class_A"]),
         "mecA/C with intact mecR1 and mecI"),
        ("class_B_truncated", len(groups["class_B"]),
         "mecA/C with truncated mecR1 and no mecI"),
        ("mecA_only_no_mecR1_call", len(groups["mecA_only"]),
         "mecA/C with no mecR1 call; deletion and contig break cannot be separated"),
        ("discordant_intact_mecR1_no_mecI", len(groups["intact_mecR1_without_mecI"]), "expected 0"),
        ("discordant_mecI_no_intact_mecR1", len(groups["mecI_without_intact_mecR1"]), "expected 0"),
        ("complex_component_outside_mecA", len(groups["complex_outside_mecA"]), "expected 0"),
        ("mec_positive_total", len(groups["mec_positive"]), "denominator"),
    ]
    return pd.DataFrame(rows, columns=["category", "assemblies", "definition"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--long", default="results/amr_long.tsv")
    ap.add_argument("--out", default="results/mec_complex_classes.tsv")
    args = ap.parse_args()

    path = Path(args.long)
    if not path.exists():
        print(f"ERROR: {path} not found", file=sys.stderr)
        return 1

    long_df = pd.read_csv(path, sep="\t")
    for column in ("gene_symbol", "accession", "pct_coverage"):
        if column not in long_df.columns:
            print(f"ERROR: {path} has no {column} column", file=sys.stderr)
            return 1

    groups = classify(long_df)
    out = summarise(groups)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(out.to_string(index=False))

    truncated = long_df[(long_df["gene_symbol"] == "mecR1")
                        & (long_df["pct_coverage"].astype(float) < INTACT_MIN_COVERAGE)]
    if len(truncated):
        print(f"\ntruncated mecR1: {len(truncated)} calls across "
              f"{truncated['accession'].nunique()} assemblies, coverage "
              f"{truncated['pct_coverage'].min():.2f} to "
              f"{truncated['pct_coverage'].max():.2f}%")
    print(f"\nWrote {args.out}")

    # A discordant assembly is a finding, not a crash. Report it and carry on:
    # run_all.sh uses set -e, so exiting non-zero here would abort the whole run
    # before the control assertions and the test suite had a chance to speak.
    classified = (len(groups["class_A"]) + len(groups["class_B"])
                  + len(groups["mecA_only"]))
    unclassified = (groups["mec_positive"] - groups["class_A"]
                    - groups["class_B"] - groups["mecA_only"])
    if unclassified:
        print(f"\nNOTE: {len(unclassified)} mec-positive assemblies fit no class "
              f"(intact mecR1 without mecI, or mecI without an intact mecR1): "
              f"{sorted(unclassified)}", file=sys.stderr)
        print("These are reported in the discordant rows of the output table.",
              file=sys.stderr)
    if classified + len(unclassified) != len(groups["mec_positive"]):
        print(f"ERROR: {classified + len(unclassified)} assemblies accounted for but "
              f"{len(groups['mec_positive'])} are mec positive", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
