#!/usr/bin/env python3
"""Summarise BioSample metadata completeness into a committed table.

The README quotes per-field completeness ("isolation_source carries a real value
for 60 of 80") and the phenotypic label distribution. Those numbers came from
data/raw/metadata.tsv, which is gitignored, so nothing in the repository could
check them and a mutation of either passed the test suite silently.

This writes the counts to results/metadata_completeness.tsv so the claims are
checkable from the repository alone. "missing" is counted separately from blank
because NCBI records the literal string in some BioSample attributes, and a
reader comparing against a tool that treats it as a value would get a different
denominator.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

FIELDS = ("biosample", "assembly_level", "release_date", "isolation_source",
          "host", "geo_loc_name", "collection_date")
# Only the literal "missing" counts as a placeholder, because that is the claim the
# README makes and the two must agree. Other placeholder-like spellings are counted
# separately rather than folded in, so a cohort that contains them is visible instead
# of quietly shifting the denominator.
PLACEHOLDERS = {"missing"}
OTHER_PLACEHOLDER_LIKE = {"not collected", "not applicable", "unknown", "na", "n/a",
                          "none", "not determined", "not available", "-"}


def completeness(meta: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for field in FIELDS:
        if field not in meta.columns:
            continue
        values = meta[field].astype(str).str.strip()
        blank = int((values == "").sum())
        placeholder = int(values.str.lower().isin(PLACEHOLDERS).sum())
        other = int(values.str.lower().isin(OTHER_PLACEHOLDER_LIKE).sum())
        rows.append({
            "field": field,
            "records": len(meta),
            "non_empty": len(meta) - blank,
            "real_value": len(meta) - blank - placeholder,
            "placeholder": placeholder,
            "blank": blank,
            "other_placeholder_like": other,
        })
    return pd.DataFrame(rows)


def label_counts(meta: pd.DataFrame) -> pd.DataFrame:
    if "metadata_mrsa_label" not in meta.columns:
        return pd.DataFrame(columns=["label", "records"])
    counts = meta["metadata_mrsa_label"].value_counts()
    for label in ("MRSA_labeled", "MSSA_labeled", "unlabeled"):
        if label not in counts.index:
            counts[label] = 0
    return (counts.rename_axis("label").reset_index(name="records")
            .sort_values("label").reset_index(drop=True))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--metadata", type=Path, default=Path("data/raw/metadata.tsv"))
    ap.add_argument("--out", type=Path, default=Path("results/metadata_completeness.tsv"))
    args = ap.parse_args()

    if not args.metadata.exists():
        print(f"ERROR: {args.metadata} not found. It is gitignored, so it has to be "
              f"downloaded for this cohort first.", file=sys.stderr)
        return 1
    meta = pd.read_csv(args.metadata, sep="\t", dtype=str, keep_default_na=False)

    fields = completeness(meta)
    labels = label_counts(meta)
    combined = pd.concat([
        fields.assign(kind="field"),
        labels.rename(columns={"label": "field"}).assign(kind="label"),
    ], ignore_index=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(args.out, sep="\t", index=False)
    print(fields.to_string(index=False))
    print()
    print(labels.to_string(index=False))
    print(f"\nWrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
