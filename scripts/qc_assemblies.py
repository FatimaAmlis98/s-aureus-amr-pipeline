#!/usr/bin/env python3
"""Compute assembly QC metrics (size, contigs, N50, L50, GC%, N-fraction) and filter."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def compute_n50_l50(lengths: list[int]) -> tuple[int, int]:
    """Compute N50 (contig length at >=50% cumulative assembly span) and L50 (contig count)."""
    if not lengths:
        return 0, 0
    ordered = sorted(lengths, reverse=True)
    half_total = sum(ordered) / 2.0
    running = 0
    for idx, length in enumerate(ordered, start=1):
        running += length
        if running >= half_total:
            return length, idx
    return ordered[-1], len(ordered)


def parse_fasta_metrics(fasta_path: Path) -> dict[str, float | int]:
    """Stream FASTA contigs without loading the full assembly into memory."""
    contig_lengths: list[int] = []
    current_len = 0
    gc_count = 0
    n_count = 0

    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_len > 0:
                    contig_lengths.append(current_len)
                current_len = 0
            else:
                upper = line.upper()
                current_len += len(upper)
                gc_count += upper.count("G") + upper.count("C")
                n_count += upper.count("N")
        if current_len > 0:
            contig_lengths.append(current_len)

    total_bp = sum(contig_lengths)
    n50, l50 = compute_n50_l50(contig_lengths)
    return {
        "total_length_bp": total_bp,
        "contig_count": len(contig_lengths),
        "n50_bp": n50,
        "l50": l50,
        "largest_contig_bp": max(contig_lengths) if contig_lengths else 0,
        "gc_percent": round((gc_count / total_bp) * 100.0, 2) if total_bp else 0.0,
        "n_fraction": round(n_count / total_bp, 5) if total_bp else 1.0,
    }


def evaluate_qc(metrics: dict[str, float | int], thresholds: dict) -> tuple[bool, list[str]]:
    """Apply S. aureus assembly quality gates and return pass flag plus explicit failure reasons."""
    reasons: list[str] = []
    total_bp = int(metrics["total_length_bp"])
    contigs = int(metrics["contig_count"])
    n50 = int(metrics["n50_bp"])
    n_frac = float(metrics["n_fraction"])

    if total_bp < thresholds["min_genome_length_bp"]:
        reasons.append(f"length<{thresholds['min_genome_length_bp']}")
    if total_bp > thresholds["max_genome_length_bp"]:
        reasons.append(f"length>{thresholds['max_genome_length_bp']}")
    if contigs > thresholds["max_contigs"]:
        reasons.append(f"contigs>{thresholds['max_contigs']}")
    if n50 < thresholds["min_n50_bp"]:
        reasons.append(f"n50<{thresholds['min_n50_bp']}")
    if n_frac > thresholds["max_n_fraction"]:
        reasons.append(f"n_fraction>{thresholds['max_n_fraction']}")

    # GC gate. S. aureus occupies a narrow band around 32.8 percent, so a shift in
    # GC is a cheap and sensitive indicator of contamination or a misassigned taxon.
    # Required: an absent key used to skip the gate silently, so it now raises.
    for key in ("min_gc_percent", "max_gc_percent"):
        if key not in thresholds:
            raise KeyError(
                f"config qc section has no {key}. This gate was optional once, which "
                "meant a dropped or misspelled key disabled a contamination check "
                "with no error and no record in the summary."
            )
    gc = float(metrics["gc_percent"])
    if gc < float(thresholds["min_gc_percent"]):
        reasons.append(f"gc_percent<{thresholds['min_gc_percent']}")
    if gc > float(thresholds["max_gc_percent"]):
        reasons.append(f"gc_percent>{thresholds['max_gc_percent']}")

    return len(reasons) == 0, reasons


def run_qc(fasta_paths: list[Path], thresholds: dict, summary_out: Path, passed_out: Path) -> None:
    rows: list[dict] = []
    passed_accs: list[str] = []

    for fasta_path in sorted(fasta_paths, key=lambda p: p.stem):
        acc = fasta_path.stem
        metrics = parse_fasta_metrics(fasta_path)
        passed, reasons = evaluate_qc(metrics, thresholds)
        if passed:
            passed_accs.append(acc)
        rows.append(
            {
                "accession": acc,
                **metrics,
                "qc_pass": str(passed).lower(),
                "qc_fail_reasons": ";".join(reasons) if reasons else "none",
            }
        )

    summary_out.parent.mkdir(parents=True, exist_ok=True)
    passed_out.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "accession",
        "total_length_bp",
        "contig_count",
        "n50_bp",
        "l50",
        "largest_contig_bp",
        "gc_percent",
        "n_fraction",
        "qc_pass",
        "qc_fail_reasons",
    ]
    with summary_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    with passed_out.open("w", encoding="utf-8") as fh:
        fh.write("accession\n")
        for acc in passed_accs:
            fh.write(f"{acc}\n")

    print(f"QC complete: {len(passed_accs)}/{len(rows)} assemblies passed.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--fastas", type=Path, nargs="+", required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--passed-out", type=Path, required=True)
    args = parser.parse_args()

    import yaml

    with args.config.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    run_qc(args.fastas, cfg["qc"], args.summary_out, args.passed_out)


if __name__ == "__main__":
    main()
