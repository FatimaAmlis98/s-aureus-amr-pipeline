#!/usr/bin/env python3
"""Measure physical proximity between each determinant and mecA/mecC.

Excluding the five genes of the mec complex is not the same as excluding SCCmec.
The cassette is 20 to 60 kb and its J regions carry resistance genes of their own,
so a determinant can pass a gene-level exclusion and still sit inside the element.

AMRFinderPlus reports a contig and a start coordinate for every call, so proximity
can be measured rather than assumed. What this script does NOT establish is
carriage: proximity to mecA has at least three explanations, and they cannot be
separated from assemblies alone.

1. Carriage inside the cassette. Expected signature: a short distance AND a
   same-contig rate near 100% of carriers, which is what mecR1 (2.1 kb, 62/62) and
   mecI (3.9 kb, 40/40) show. Note that the rate only carries force at comparable
   contiguity: in a closed genome every gene is on "the same contig" trivially.
2. Residence on the chromosome near the SCCmec integration site at orfX/rlmH.
   gyrA_S84L is the worked example: 31.7 kb from mecA in 30 of 55 carriers, well
   inside the cassette's span, and a core gyrase that cannot be in SCCmec.
3. Residence on a separate replicon. pUB110, which carries aadD1 and bleO, exists
   both free and integrated in SCCmec. A plasmid-borne copy lands on its own contig
   in a draft assembly, which is indistinguishable from a fragmented cassette. This
   is the leading alternative for those two determinants, not a corner case.
4. Measurement bias. A distance can only be measured where both genes landed on
   one contig, and that happens overwhelmingly in the most contiguous assemblies,
   so every median here is conditional on contiguity. The same_contig_assemblies
   and carriers columns exist so the denominator is never hidden.

The honest reading of a short distance with a low same-contig rate is therefore
"inside the element in the assemblies where it can be seen", not "inside the
element". Interpretation belongs with the biology of the determinant, which the
coordinates can support but not supply.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

MEC_ANCHOR_GENES = ("mecA", "mecC")


def linkage_table(long_df: pd.DataFrame, qc_df: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per determinant, with proximity to the nearest mecA/mecC call.

    Distances are summarised per assembly, not per call: a determinant present in
    two copies (Tn554 in Mu50, for instance, at 11 kb and 1.7 Mb from mecA)
    contributes its nearest copy once, so the median describes a genome rather
    than averaging two unrelated loci into a number that describes neither.

    Where an assembly is a single closed contig, the shorter way round the circular
    chromosome is taken. Without this a gene 700 kb from mecA in a 2.97 Mb genome is
    reported at 2.27 Mb, which is not a distance any pair of loci can be at. The
    correction needs the replicon's length, so it is applied only to single-contig
    assemblies, where total_length_bp is that length; a closed genome carrying
    plasmids has more than one contig and is left uncorrected.

    One row per determinant carried by at least one mec-positive assembly. A
    determinant carried only by mec-negative assemblies has no anchor to measure
    against and is omitted.
    """
    columns = ["gene_symbol", "carriers_among_mec_positive", "same_contig_assemblies",
               "same_contig_calls", "different_contig_calls", "median_distance_bp",
               "min_distance_bp", "same_contig_pct", "median_contigs_same",
               "median_contigs_other", "circular_corrections"]
    anchors = long_df[long_df["gene_symbol"].isin(MEC_ANCHOR_GENES)]
    if anchors.empty:
        return pd.DataFrame(columns=columns)

    starts_by_contig: dict[tuple[str, str], list[float]] = {}
    for row in anchors.itertuples():
        starts_by_contig.setdefault((row.accession, row.contig_id), []).append(float(row.start))
    mec_accessions = set(anchors["accession"])
    contig_counts, replicon_length = {}, {}
    if qc_df is not None and "contig_count" in qc_df.columns:
        contig_counts = dict(zip(qc_df["accession"], qc_df["contig_count"]))
        if "total_length_bp" in qc_df.columns:
            # Only a single-contig assembly lets us treat total_length_bp as one
            # replicon's length, which is what the circular correction needs.
            replicon_length = {a: int(L) for a, c, L in
                               zip(qc_df["accession"], qc_df["contig_count"],
                                   qc_df["total_length_bp"]) if int(c) == 1}

    rows = []
    for gene, sub in long_df.groupby("gene_symbol"):
        if gene in MEC_ANCHOR_GENES:
            # The anchor cannot be measured against itself: the distance is zero by
            # construction and the row would say nothing.
            continue
        sub = sub[sub["accession"].isin(mec_accessions)]
        if sub.empty:
            continue
        nearest: dict[str, float] = {}
        same_calls = different_calls = wrapped = 0
        for row in sub.itertuples():
            starts = starts_by_contig.get((row.accession, row.contig_id))
            if starts:
                same_calls += 1
                distance = min(abs(float(row.start) - s) for s in starts)
                length = replicon_length.get(row.accession)
                if length and distance > length / 2:
                    distance = length - distance
                    wrapped += 1
                nearest[row.accession] = min(nearest.get(row.accession, distance), distance)
            else:
                different_calls += 1
        carriers = sub["accession"].nunique()
        same_assemblies = sorted(nearest)
        other_assemblies = sorted(set(sub["accession"]) - set(nearest))
        distances = pd.Series(list(nearest.values()), dtype="float64")

        def median_contigs(accessions: list[str]):
            values = [contig_counts[a] for a in accessions if a in contig_counts]
            return float(pd.Series(values).median()) if values else ""

        rows.append({
            "gene_symbol": gene,
            "carriers_among_mec_positive": carriers,
            "same_contig_assemblies": len(same_assemblies),
            "same_contig_calls": same_calls,
            "different_contig_calls": different_calls,
            "median_distance_bp": int(distances.median()) if len(distances) else "",
            "min_distance_bp": int(distances.min()) if len(distances) else "",
            "same_contig_pct": round(100.0 * len(same_assemblies) / carriers, 1),
            "median_contigs_same": median_contigs(same_assemblies),
            "median_contigs_other": median_contigs(other_assemblies),
            "circular_corrections": wrapped,
        })
    out = pd.DataFrame(rows, columns=columns)
    return out.sort_values(["same_contig_assemblies", "gene_symbol"], ascending=[False, True])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--long", type=Path, default=Path("results/amr_long.tsv"))
    ap.add_argument("--qc", type=Path, default=Path("results/qc_summary.tsv"),
                    help="optional, adds contig counts so the contiguity confound is visible")
    ap.add_argument("--out", type=Path, default=Path("results/mec_linkage.tsv"))
    ap.add_argument("--show", type=int, default=12)
    args = ap.parse_args()

    if not args.long.exists():
        print(f"ERROR: {args.long} not found", file=sys.stderr)
        return 1
    long_df = pd.read_csv(args.long, sep="\t")
    for column in ("gene_symbol", "accession", "contig_id", "start"):
        if column not in long_df.columns:
            print(f"ERROR: {args.long} has no {column} column", file=sys.stderr)
            return 1
    qc_df = pd.read_csv(args.qc, sep="\t") if args.qc.exists() else None

    table = linkage_table(long_df, qc_df)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    show = ["gene_symbol", "carriers_among_mec_positive", "same_contig_assemblies",
            "same_contig_pct", "median_distance_bp", "median_contigs_same",
            "median_contigs_other"]
    print(table.head(args.show)[show].to_string(index=False))
    print(f"\nWrote {args.out}")
    print("A short median distance with a low same_contig_pct means the determinant is "
          "near mecA\nin the assemblies where that can be measured, which are the most "
          "contiguous ones.\nIt is not on its own evidence of carriage inside SCCmec: "
          "see this script's docstring.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
