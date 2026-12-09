#!/usr/bin/env python3
"""Select a deterministic, BioProject-balanced sample of public S. aureus RefSeq assemblies."""

from __future__ import annotations

import argparse
import csv
import json
import random
import subprocess
from collections import defaultdict
from pathlib import Path


def fetch_refseq_summaries(taxon: str) -> list[dict]:
    """Query NCBI Datasets CLI for RefSeq assembly metadata as JSON Lines."""
    cmd = [
        "datasets",
        "summary",
        "genome",
        "taxon",
        taxon,
        "--assembly-source",
        "RefSeq",
        "--as-json-lines",
    ]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    records = []
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line:
            records.append(json.loads(line))
    return records


def extract_candidate_row(rec: dict) -> dict | None:
    """Extract normalized assembly and BioSample fields, filtering atypical entries."""
    accession = rec.get("accession")
    if not accession or not accession.startswith("GCF_"):
        return None

    # RefSeq excludes most contaminated assemblies, but NCBI still flags
    # partial/anomalous submissions under assembly_info.atypical.
    info = rec.get("assembly_info", {})
    if info.get("atypical", {}).get("is_atypical", False):
        return None
    if info.get("assembly_status", "").lower() in {"suppressed", "replaced"}:
        return None

    bioprojects = info.get("bioproject_accession") or []
    bioproject = bioprojects[0] if isinstance(bioprojects, list) and bioprojects else str(bioprojects or "UNKNOWN")

    biosample_obj = info.get("biosample", {})
    biosample = biosample_obj.get("accession", "UNKNOWN")
    attrs = {
        a.get("name", "").lower(): a.get("value", "")
        for a in biosample_obj.get("attributes", [])
        if isinstance(a, dict)
    }

    organism = rec.get("organism", {})
    infraspecific = organism.get("infraspecific_names", {})
    strain = infraspecific.get("strain") or attrs.get("strain") or attrs.get("isolate") or ""

    return {
        "accession": accession,
        "bioproject": bioproject,
        "biosample": biosample,
        "assembly_level": info.get("assembly_level", ""),
        "release_date": info.get("release_date", ""),
        "strain": strain,
        "isolation_source": attrs.get("isolation_source", ""),
        "host": attrs.get("host", ""),
    }


def sample_balanced(
    candidates: list[dict],
    n: int,
    seed: int,
    max_per_bioproject: int,
    released_before: str | None = None,
) -> list[dict]:
    """Deterministically sample assemblies while capping isolates per BioProject.

    Capping per BioProject reduces clonal outbreak over-representation that would
    artificially inflate gene co-occurrence and mecA-stratified effect sizes.
    """
    filtered = []
    seen_biosamples: set[str] = set()
    for row in sorted(candidates, key=lambda r: r["accession"]):
        if released_before and row["release_date"] and row["release_date"] > released_before:
            continue
        bs = row["biosample"]
        if bs != "UNKNOWN" and bs in seen_biosamples:
            continue
        if bs != "UNKNOWN":
            seen_biosamples.add(bs)
        filtered.append(row)

    rng = random.Random(seed)
    by_project: dict[str, list[dict]] = defaultdict(list)
    for row in filtered:
        by_project[row["bioproject"]].append(row)

    pool: list[dict] = []
    for proj in sorted(by_project):
        items = by_project[proj]
        rng.shuffle(items)
        pool.extend(items[:max_per_bioproject])

    if len(pool) < n:
        raise ValueError(
            f"Only {len(pool)} assemblies remain after BioProject capping (requested {n}). "
            "Increase --max-per-bioproject or decrease --n."
        )

    rng.shuffle(pool)
    selected = sorted(pool[:n], key=lambda r: r["accession"])
    return selected


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxon", default="Staphylococcus aureus")
    parser.add_argument("--n", type=int, default=80)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-per-bioproject", type=int, default=2)
    parser.add_argument("--released-before", default=None, help="Optional YYYY-MM-DD cutoff")
    parser.add_argument("--out", type=Path, default=Path("config/accessions_main.tsv"))
    args = parser.parse_args()

    raw_records = fetch_refseq_summaries(args.taxon)
    candidates = [row for rec in raw_records if (row := extract_candidate_row(rec)) is not None]
    selected = sample_balanced(
        candidates,
        n=args.n,
        seed=args.seed,
        max_per_bioproject=args.max_per_bioproject,
        released_before=args.released_before,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "accession",
        "bioproject",
        "biosample",
        "assembly_level",
        "release_date",
        "strain",
        "isolation_source",
        "host",
    ]
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)

    print(f"Wrote {len(selected)} accessions to {args.out} (from {len(candidates)} RefSeq candidates).")


if __name__ == "__main__":
    main()
