#!/usr/bin/env python3
"""Separate acquired resistance genes from chromosomal point mutations.

AMRFinderPlus reports both under Element type AMR, distinguished by subtype:
POINT for curated chromosomal point mutations, AMR for acquired genes. Pooling
them into a single determinant burden mixes horizontal acquisition with
chromosomal substitution under selection, which are not comparable units. This
script reports them separately and repeats the mec-stratified comparison on the
acquired complement alone.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import mannwhitneyu

# mec status is defined by carriage of the resistance determinant itself.
MEC_STATUS_GENES = {"mecA", "mecC"}

# The whole mec gene complex, excluded when counting the non-mec complement.
# mecR1 and mecI are SCCmec components and are reported as acquired genes, so
# leaving them in the non-mec count would inflate the mec-positive group with
# parts of the element that defines the grouping.
MEC_COMPLEX_GENES = {"mecA", "mecB", "mecC", "mecR1", "mecI"}


def classify(long_df: pd.DataFrame) -> set[str]:
    """Gene symbols reported as curated point mutations by AMRFinderPlus."""
    subtype = long_df["subtype"].astype(str).str.upper()
    return set(long_df.loc[subtype == "POINT", "gene_symbol"])


def per_isolate(long_df: pd.DataFrame, accessions: list[str], point_genes: set[str]) -> pd.DataFrame:
    # Count distinct determinants per assembly, not calls: a determinant can be
    # reported more than once in one assembly, which would otherwise be double counted.
    pairs = long_df[["accession", "gene_symbol"]].drop_duplicates()
    by_acc = pairs.groupby("accession")["gene_symbol"].apply(set).to_dict()

    rows = []
    for acc in accessions:
        genes = by_acc.get(acc, set())
        acquired = {g for g in genes if g not in point_genes}
        point = {g for g in genes if g in point_genes}
        rows.append(
            {
                "accession": acc,
                "acquired_determinants": len(acquired),
                "point_mutations": len(point),
                "acquired_non_mec": len(acquired - MEC_COMPLEX_GENES),
                "point_non_mec": len(point - MEC_COMPLEX_GENES),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--long", type=Path, default=Path("results/amr_long.tsv"))
    ap.add_argument("--matrix", type=Path, default=Path("results/amr_matrix.tsv"))
    ap.add_argument("--out", type=Path, default=Path("results/determinant_class_summary.tsv"))
    args = ap.parse_args()

    long_df = pd.read_csv(args.long, sep="\t")
    mec = pd.read_csv(args.matrix, sep="\t", usecols=["accession", "mec_status"])

    point_genes = classify(long_df)
    all_genes = set(long_df["gene_symbol"])
    acquired_genes = all_genes - point_genes

    summary = per_isolate(long_df, mec["accession"].tolist(), point_genes).merge(mec, on="accession")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out, sep="\t", index=False)

    print(f"Distinct determinants detected: {len(all_genes)}")
    print(f"  acquired genes:  {len(acquired_genes)}")
    print(f"  point mutations: {len(point_genes)}  {sorted(point_genes)}")
    print()

    pos = summary.loc[summary["mec_status"] == "mec_positive", "acquired_non_mec"]
    neg = summary.loc[summary["mec_status"] == "mec_negative", "acquired_non_mec"]
    print("Non-mec ACQUIRED determinant burden, mec-stratified")
    print(f"  mec positive: n={len(pos)}  median={pos.median():.1f}  IQR={pos.quantile(.25):.1f}-{pos.quantile(.75):.1f}")
    print(f"  mec negative: n={len(neg)}  median={neg.median():.1f}  IQR={neg.quantile(.25):.1f}-{neg.quantile(.75):.1f}")
    if len(pos) > 0 and len(neg) > 0:
        u, p = mannwhitneyu(pos, neg, alternative="two-sided")
        r = 2.0 * u / (len(pos) * len(neg)) - 1.0
        print(f"  Mann-Whitney U={u:.1f}  p={p:.4g}  rank-biserial r={r:+.3f}")

    ppos = summary.loc[summary["mec_status"] == "mec_positive", "point_non_mec"]
    pneg = summary.loc[summary["mec_status"] == "mec_negative", "point_non_mec"]
    print()
    print("Non-mec POINT MUTATION burden, mec-stratified")
    print(f"  mec positive: median={ppos.median():.1f}")
    print(f"  mec negative: median={pneg.median():.1f}")
    print()
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
