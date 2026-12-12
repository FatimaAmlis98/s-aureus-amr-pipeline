#!/usr/bin/env python3
"""Aggregate per-isolate AMRFinderPlus TSV outputs into long and presence/absence matrix tables."""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd

from mec_genes import MEC_COMPLEX_GENES, MEC_STATUS_GENES

# Map AMRFinderPlus 3.x and 4.x header variations to canonical column names
COLUMN_ALIASES = {
    "Gene symbol": "Element symbol",
    "Sequence name": "Element name",
    "Element type": "Type",
    "Element subtype": "Subtype",
    "% Coverage of reference sequence": "% Coverage of reference",
    "% Identity to reference sequence": "% Identity to reference",
}

# AMRFinderPlus curates blaZ and blaPC1 as separate symbols for the same
# staphylococcal penicillinase (BlaZ and the BlaZ-family PC1 allele). Counting them
# separately inflates the determinant total, understates beta-lactamase prevalence,
# and makes the regulators blaI and blaR1 look more common than the enzyme they
# regulate. Merged carriage is 55 of 80, which equals blaI exactly.
SYMBOL_ALIASES = {
    "blaPC1": "blaZ",
}

LONG_COLUMNS = [
    "accession",
    "gene_symbol",
    "element_name",
    "type",
    "subtype",
    "drug_class",
    "subclass",
    "method",
    "pct_coverage",
    "pct_identity",
    "contig_id",
    "start",
    "stop",
]


def normalize_amrfinder_df(df: pd.DataFrame, accession: str) -> pd.DataFrame:
    """Normalize AMRFinderPlus columns and retain AMR-type determinants only.

    When --plus is enabled, AMRFinderPlus also reports STRESS (heat/biocide) and
    VIRULENCE loci. Filtering strictly to Type == 'AMR' prevents non-antibiotic
    loci from inflating resistance determinant counts.
    """
    renamed = df.rename(columns=COLUMN_ALIASES).copy()
    if "Type" not in renamed.columns:
        raise KeyError(
            "AMRFinderPlus output has no element-type column, so the AMR filter cannot "
            "be applied and --plus stress and virulence loci would be counted as "
            "resistance determinants. Check COLUMN_ALIASES against the real header: "
            f"{sorted(df.columns)}"
        )
    if df.empty:
        return pd.DataFrame(columns=LONG_COLUMNS)
    renamed = renamed[renamed["Type"].astype(str).str.upper() == "AMR"]

    # SYMBOL_ALIASES is a hand-written map, so a database release that adds another
    # allele of a gene already aliased here would silently go uncounted and the
    # determinant total would drift. Fail instead: the element name states the family.
    if "Element name" not in renamed.columns:
        raise KeyError(
            "AMRFinderPlus output has no element-name column, so the BlaZ-family check "
            "below cannot run and an unaliased allele would be counted as a separate "
            "determinant. Check COLUMN_ALIASES against the real header: "
            f"{sorted(df.columns)}"
        )
    names = renamed["Element name"].astype(str)
    symbols = renamed["Element symbol"].astype(str)
    stray = sorted(set(symbols[names.str.contains("BlaZ family", case=False, na=False)])
                   - set(SYMBOL_ALIASES) - {"blaZ"})
    if stray:
        raise ValueError(
            f"{stray} are BlaZ-family alleles with no entry in SYMBOL_ALIASES. "
            "Counting them separately would inflate the determinant total and "
            "understate beta-lactamase carriage, as blaPC1 once did. Add them to "
            "SYMBOL_ALIASES in this file, or decide deliberately that they are "
            "distinct genes and record why."
        )

    if renamed.empty:
        return pd.DataFrame(columns=LONG_COLUMNS)

    out = pd.DataFrame(
        {
            "accession": accession,
            "gene_symbol": renamed["Element symbol"].astype(str).replace(SYMBOL_ALIASES),
            "element_name": renamed.get("Element name", pd.Series("", index=renamed.index)).astype(str),
            "type": renamed["Type"].astype(str),
            "subtype": renamed.get("Subtype", pd.Series("", index=renamed.index)).astype(str),
            # AMRFinderPlus spells one class both FUSIDIC ACID and FUSIDIC_ACID, which
            # would become two legend entries of the same colour family in figure 2.
            "drug_class": renamed.get("Class", pd.Series("", index=renamed.index))
            .fillna("").astype(str).str.replace("_", " ", regex=False),
            "subclass": renamed.get("Subclass", pd.Series("", index=renamed.index)).fillna("").astype(str),
            "method": renamed.get("Method", pd.Series("", index=renamed.index)).astype(str),
            "pct_coverage": pd.to_numeric(renamed.get("% Coverage of reference"), errors="coerce"),
            "pct_identity": pd.to_numeric(renamed.get("% Identity to reference"), errors="coerce"),
            "contig_id": renamed.get("Contig id", pd.Series("", index=renamed.index)).astype(str),
            "start": pd.to_numeric(renamed.get("Start"), errors="coerce"),
            "stop": pd.to_numeric(renamed.get("Stop"), errors="coerce"),
        }
    )
    return out


def build_tables(
    amr_tsv_paths: list[Path],
    passed_accessions: list[str],
    metadata_df: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build tidy long-format AMR table and binary presence/absence matrix across all QC-passed isolates."""
    long_frames: list[pd.DataFrame] = []
    path_by_acc = {p.stem: p for p in amr_tsv_paths}

    for acc in sorted(passed_accessions):
        tsv_path = path_by_acc.get(acc)
        if tsv_path is None:
            raise FileNotFoundError(f"Missing AMRFinderPlus output for QC-passed accession {acc}")
        raw_df = pd.read_csv(tsv_path, sep="\t")
        norm_df = normalize_amrfinder_df(raw_df, acc)
        if not norm_df.empty:
            long_frames.append(norm_df)

    if long_frames:
        long_df = pd.concat(long_frames, ignore_index=True).sort_values(
            ["accession", "drug_class", "gene_symbol", "contig_id", "start"]
        )
    else:
        long_df = pd.DataFrame(columns=LONG_COLUMNS)

    # Start matrix with every QC-passed accession so zero-hit isolates remain in the denominator
    base_df = pd.DataFrame({"accession": sorted(passed_accessions)})
    if not long_df.empty:
        pivoted = (
            long_df.assign(present=1)
            .pivot_table(index="accession", columns="gene_symbol", values="present", aggfunc="max", fill_value=0)
            .reset_index()
        )
        pivoted.columns.name = None
        matrix_df = base_df.merge(pivoted, on="accession", how="left").fillna(0)
    else:
        matrix_df = base_df

    gene_cols = sorted([c for c in matrix_df.columns if c != "accession"])
    for col in gene_cols:
        matrix_df[col] = matrix_df[col].astype(int)

    # Define genotypic MRSA proxy strictly by mecA / mecC carriage
    mec_cols = [c for c in gene_cols if c in MEC_STATUS_GENES]
    if mec_cols:
        has_mec = matrix_df[mec_cols].sum(axis=1) > 0
    else:
        has_mec = pd.Series(False, index=matrix_df.index)

    # Excludes the whole mec gene complex, not only mecA and mecC: see scripts/mec_genes.py
    non_mec_cols = [c for c in gene_cols if c not in MEC_COMPLEX_GENES]
    matrix_df.insert(1, "mec_status", has_mec.map({True: "mec_positive", False: "mec_negative"}))
    matrix_df.insert(2, "total_amr_determinants", matrix_df[gene_cols].sum(axis=1) if gene_cols else 0)
    matrix_df.insert(3, "non_mec_amr_determinants", matrix_df[non_mec_cols].sum(axis=1) if non_mec_cols else 0)

    if metadata_df is not None and not metadata_df.empty and "metadata_mrsa_label" in metadata_df.columns:
        meta_slim = metadata_df[["accession", "metadata_mrsa_label"]].drop_duplicates("accession")
        # A left merge against metadata covering fewer accessions silently fills NaN.
        # That is reachable: both run modes write data/raw/metadata.tsv, so a main run
        # after a test run can meet a 4-row file and label 76 of 80 isolates with NaN.
        uncovered = sorted(set(matrix_df["accession"]) - set(meta_slim["accession"]))
        if uncovered:
            raise RuntimeError(
                f"{len(uncovered)} of {len(matrix_df)} accessions have no metadata row "
                f"(first: {uncovered[:3]}). Their labels would merge as NaN with no error. "
                "data/raw/metadata.tsv is shared by both run modes, so this usually means "
                "it was last written by a test run; re-download it for this cohort."
            )
        matrix_df = matrix_df.merge(meta_slim, on="accession", how="left")
        cols = ["accession", "mec_status", "metadata_mrsa_label", "total_amr_determinants", "non_mec_amr_determinants"] + gene_cols
        matrix_df = matrix_df[cols]

    return long_df, matrix_df


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amr-tsvs", type=Path, nargs="+", required=True)
    parser.add_argument("--passed-accessions", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=False)
    parser.add_argument("--long-out", type=Path, required=True)
    parser.add_argument("--matrix-out", type=Path, required=True)
    args = parser.parse_args()

    passed_df = pd.read_csv(args.passed_accessions, sep="\t")
    passed_accs = passed_df["accession"].dropna().astype(str).tolist()
    if args.metadata is not None and not args.metadata.exists():
        raise FileNotFoundError(
            f"{args.metadata} was given but does not exist. Continuing without it would "
            "write a matrix with no metadata_mrsa_label column at all, which is a "
            "quieter failure than the partial-metadata one guarded against below."
        )
    meta_df = pd.read_csv(args.metadata, sep="\t") if args.metadata else None

    long_df, matrix_df = build_tables(args.amr_tsvs, passed_accs, meta_df)
    args.long_out.parent.mkdir(parents=True, exist_ok=True)
    args.matrix_out.parent.mkdir(parents=True, exist_ok=True)
    long_df.to_csv(args.long_out, sep="\t", index=False)
    matrix_df.to_csv(args.matrix_out, sep="\t", index=False)
    print(f"Wrote {len(long_df)} AMR calls across {len(matrix_df)} QC-passed isolates.")


if __name__ == "__main__":
    main()
