#!/usr/bin/env python3
"""Download pinned NCBI RefSeq genome assemblies and extract FASTAs + BioSample metadata."""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

MRSA_PATTERN = re.compile(r"\b(mrsa|methicillin[- ]resistant|oxacillin[- ]resistant)\b", re.I)
MSSA_PATTERN = re.compile(r"\b(mssa|methicillin[- ]susceptible|methicillin[- ]sensitive)\b", re.I)


def read_accessions(tsv_path: Path) -> list[str]:
    with tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or "accession" not in reader.fieldnames:
            raise ValueError(f"Expected 'accession' column in {tsv_path}")
        accs = sorted({row["accession"].strip() for row in reader if row.get("accession", "").strip()})
    if not accs:
        raise ValueError(f"No accessions found in {tsv_path}")
    return accs


def infer_metadata_label(text_blob: str) -> str:
    """Audit whether BioSample free-text mentions MRSA or MSSA (often missing/ambiguous)."""
    has_mrsa = bool(MRSA_PATTERN.search(text_blob))
    has_mssa = bool(MSSA_PATTERN.search(text_blob))
    if has_mrsa and not has_mssa:
        return "MRSA_labeled"
    if has_mssa and not has_mrsa:
        return "MSSA_labeled"
    if has_mrsa and has_mssa:
        return "ambiguous"
    return "unlabeled"


def parse_assembly_report(report_path: Path) -> dict[str, dict]:
    """Extract assembly and BioSample fields from NCBI Datasets assembly_data_report.jsonl."""
    metadata_by_acc: dict[str, dict] = {}
    if not report_path.exists():
        return metadata_by_acc

    with report_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            acc = rec.get("accession")
            if not acc:
                continue
            # The data report inside the download zip uses camelCase, while
            # "datasets summary --as-json-lines" uses snake_case. Accept both: reading
            # only snake_case here silently produced a metadata file of blanks.
            info = rec.get("assemblyInfo") or rec.get("assembly_info") or {}
            bs = info.get("biosample", {})
            attrs = {
                a.get("name", "").lower(): a.get("value", "")
                for a in bs.get("attributes", [])
                if isinstance(a, dict)
            }
            text_blob = " | ".join(
                [
                    str(info.get("assemblyName", info.get("assembly_name", ""))),
                    str(bs.get("description", {}).get("title", "")),
                    " ".join(f"{k}={v}" for k, v in attrs.items()),
                ]
            )
            metadata_by_acc[acc] = {
                "accession": acc,
                "biosample": bs.get("accession", ""),
                "assembly_level": info.get("assemblyLevel", info.get("assembly_level", "")),
                "release_date": info.get("releaseDate", info.get("release_date", "")),
                "isolation_source": attrs.get("isolation_source", ""),
                "host": attrs.get("host", ""),
                "geo_loc_name": attrs.get("geo_loc_name", ""),
                "collection_date": attrs.get("collection_date", ""),
                "metadata_mrsa_label": infer_metadata_label(text_blob),
            }
    return metadata_by_acc


def download_and_extract(accessions: list[str], out_fasta_dir: Path, out_metadata: Path) -> None:
    out_fasta_dir.mkdir(parents=True, exist_ok=True)
    out_metadata.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir_str:
        tmpdir = Path(tmpdir_str)
        input_list = tmpdir / "accessions.txt"
        input_list.write_text("\n".join(accessions) + "\n", encoding="utf-8")
        zip_path = tmpdir / "ncbi_dataset.zip"

        cmd = [
            "datasets",
            "download",
            "genome",
            "accession",
            "--inputfile",
            str(input_list),
            "--include",
            "genome",
            "--no-progressbar",
            "--filename",
            str(zip_path),
        ]
        subprocess.run(cmd, check=True)

        extract_dir = tmpdir / "unzipped"
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(extract_dir)

        data_root = extract_dir / "ncbi_dataset" / "data"
        missing: list[str] = []
        for acc in accessions:
            acc_dir = data_root / acc
            fna_files = sorted(acc_dir.glob("*_genomic.fna")) if acc_dir.exists() else []
            if not fna_files:
                missing.append(acc)
                continue
            target_fna = out_fasta_dir / f"{acc}.fna"
            shutil.copyfile(fna_files[0], target_fna)
            if target_fna.stat().st_size == 0:
                missing.append(acc)

        if missing:
            raise RuntimeError(f"Failed to retrieve non-empty genomic FASTA for: {', '.join(missing)}")

        meta_map = parse_assembly_report(data_root / "assembly_data_report.jsonl")
        # Fail loudly rather than writing a metadata file of blanks. An earlier version
        # read the wrong key case and emitted empty metadata while reporting success.
        if not meta_map or not any(r.get("biosample") for r in meta_map.values()):
            raise RuntimeError(
                "Parsed no usable metadata from assembly_data_report.jsonl. The report "
                "schema may have changed; compare its keys against parse_assembly_report()."
            )
        fieldnames = [
            "accession",
            "biosample",
            "assembly_level",
            "release_date",
            "isolation_source",
            "host",
            "geo_loc_name",
            "collection_date",
            "metadata_mrsa_label",
        ]
        with out_metadata.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            for acc in accessions:
                if acc not in meta_map:
                    # Defaulting to "unlabeled" without saying so would report a
                    # parsing miss as a genuine absence of any MRSA mention.
                    print(f"WARNING: {acc} has no record in the assembly data report; "
                          f"its metadata columns will be empty and its label defaults "
                          f"to unlabeled", file=sys.stderr)
                row = meta_map.get(acc, {"accession": acc, "metadata_mrsa_label": "unlabeled"})
                writer.writerow({k: row.get(k, "") for k in fieldnames})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accessions", type=Path, required=True)
    parser.add_argument("--fasta-dir", type=Path, required=True)
    parser.add_argument("--metadata-out", type=Path, required=True)
    args = parser.parse_args()

    accessions = read_accessions(args.accessions)
    download_and_extract(accessions, args.fasta_dir, args.metadata_out)
    print(f"Downloaded {len(accessions)} assemblies to {args.fasta_dir}.")


if __name__ == "__main__":
    main()
