#!/usr/bin/env python3
"""Measure physical linkage between each determinant and mecA/mecC.

Excluding the five genes of the mec complex is not the same as excluding SCCmec.
The cassette is 20 to 60 kb and its J regions carry resistance genes of their own:
pUB110 (aadD1, bleO) and Tn554 (erm(A), ant(9)-Ia) are integrated in SCCmec type II.
A determinant carried inside the element is not an independent correlate of mec
carriage, so an enrichment test that keeps it is still partly circular.

AMRFinderPlus reports a contig and a start coordinate for every call, so linkage can
be measured rather than assumed: for each determinant, how often it is called on the
same contig as mecA/mecC, and how far from it. Assemblies are mostly scaffolds, so a
different contig is uninformative, but a short same-contig distance is strong evidence
of carriage within the same element.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

MEC_STATUS_GENES = ("mecA", "mecC")


def linkage_table(long_df: pd.DataFrame) -> pd.DataFrame:
    anchors = long_df[long_df["gene_symbol"].isin(MEC_STATUS_GENES)]
    if anchors.empty:
        return pd.DataFrame(columns=["gene_symbol", "assemblies_with_mec", "same_contig",
                                     "different_contig", "median_distance_bp",
                                     "min_distance_bp"])
    by_contig: dict[tuple[str, str], list[float]] = {}
    for row in anchors.itertuples():
        by_contig.setdefault((row.accession, row.contig_id), []).append(float(row.start))
    mec_accessions = set(anchors["accession"])

    rows = []
    for gene, sub in long_df.groupby("gene_symbol"):
        sub = sub[sub["accession"].isin(mec_accessions)]
        if sub.empty:
            continue
        same, different, distances = 0, 0, []
        for row in sub.itertuples():
            starts = by_contig.get((row.accession, row.contig_id))
            if starts:
                same += 1
                distances.append(min(abs(float(row.start) - s) for s in starts))
            else:
                different += 1
        rows.append({
            "gene_symbol": gene,
            "assemblies_with_mec": sub["accession"].nunique(),
            "same_contig": same,
            "different_contig": different,
            "median_distance_bp": int(pd.Series(distances).median()) if distances else "",
            "min_distance_bp": int(min(distances)) if distances else "",
        })
    out = pd.DataFrame(rows)
    return out.sort_values(["same_contig", "gene_symbol"], ascending=[False, True])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--long", type=Path, default=Path("results/amr_long.tsv"))
    ap.add_argument("--out", type=Path, default=Path("results/mec_linkage.tsv"))
    ap.add_argument("--show", type=int, default=12, help="rows to print")
    args = ap.parse_args()

    if not args.long.exists():
        print(f"ERROR: {args.long} not found", file=sys.stderr)
        return 1
    long_df = pd.read_csv(args.long, sep="\t")
    for column in ("gene_symbol", "accession", "contig_id", "start"):
        if column not in long_df.columns:
            print(f"ERROR: {args.long} has no {column} column", file=sys.stderr)
            return 1

    table = linkage_table(long_df)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    print(table.head(args.show).to_string(index=False))
    print(f"\nWrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
