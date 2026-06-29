#!/usr/bin/env python3
"""Prepare the phase-1 pilot set for the bovine ST1 seh paper."""

from __future__ import annotations

import csv
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
VOSS_JOINED = PROJECT_DIR / "results" / "voss_2025_msphere_st1" / "metadata" / "voss_2025_enterotoxin_with_ena_runs.tsv"
OUT_DIR = PROJECT_DIR / "metadata"
PILOT_TSV = OUT_DIR / "voss_2025_phase1_pilot_20_bovine_seh_positive.tsv"
PILOT_RUNS = OUT_DIR / "voss_2025_phase1_pilot_20_bovine_seh_positive_runs.txt"
MANIFEST = OUT_DIR / "seh_st1_bovine_phase1_manifest.tsv"

LOCAL_ST1_AUREUS = [
    ("cepa_17_barcode01", "17", "barcode01"),
    ("cepa_21_barcode03", "21", "barcode03"),
    ("cepa_30_barcode06", "30", "barcode06"),
    ("cepa_52_barcode09", "52", "barcode09"),
    ("cepa_98_barcode16", "98", "barcode16"),
    ("cepa_107_barcode19", "107", "barcode19"),
    ("cepa_202_barcode21", "202", "barcode21"),
]


def fastq_size_bytes(value: str) -> int:
    total = 0
    for part in value.split(";"):
        part = part.strip()
        if part:
            total += int(part)
    return total


def read_voss_rows() -> list[dict[str, str]]:
    with VOSS_JOINED.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    rows = read_voss_rows()
    candidates = [
        row for row in rows
        if row["source"] == "PRJNA1130542"
        and row["host"] == "Bovine"
        and row["seh"] == "1"
        and row["ena_run_accession"]
    ]
    candidates.sort(key=lambda row: (fastq_size_bytes(row["fastq_bytes"]), row["isolate"]))
    pilot = candidates[:20]

    pilot_fields = [
        "isolate", "host", "seh", "ena_run_accession", "sample_accession",
        "fastq_bytes", "estimated_fastq_gb", "fastq_ftp", "source",
    ]
    with PILOT_TSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=pilot_fields, delimiter="\t")
        writer.writeheader()
        for row in pilot:
            out = {field: row.get(field, "") for field in pilot_fields}
            out["estimated_fastq_gb"] = f"{fastq_size_bytes(row['fastq_bytes']) / 1e9:.3f}"
            writer.writerow(out)

    PILOT_RUNS.write_text(
        "\n".join(row["ena_run_accession"] for row in pilot) + "\n",
        encoding="utf-8",
    )

    manifest_fields = [
        "phase", "sample_id", "dataset", "data_type", "accession_or_run",
        "country", "host", "source", "st", "seh_expected", "assembly_or_fastq",
        "bakta_tsv", "analysis_status", "notes",
    ]
    manifest_rows: list[dict[str, str]] = []
    for sample_id, strain, barcode in LOCAL_ST1_AUREUS:
        manifest_rows.append({
            "phase": "1",
            "sample_id": sample_id,
            "dataset": "local_bovine",
            "data_type": "local_assembly",
            "accession_or_run": "",
            "country": "Uruguay",
            "host": "Bos taurus",
            "source": "milk/subclinical_mastitis",
            "st": "ST1",
            "seh_expected": "present",
            "assembly_or_fastq": f"results/medaka/{sample_id}/consensus.fasta",
            "bakta_tsv": f"results/bakta/{sample_id}/{sample_id}.tsv",
            "analysis_status": "locus_extracted",
            "notes": f"Local S. aureus ST1/seh-positive isolate; strain {strain}, {barcode}.",
        })

    manifest_rows.append(
        {
            "phase": "1",
            "sample_id": "23EV612",
            "dataset": "voss_2025_reference",
            "data_type": "complete_reference",
            "accession_or_run": "CP160024",
            "country": "New Zealand",
            "host": "Bos taurus",
            "source": "milk/mastitis",
            "st": "ST1",
            "seh_expected": "present",
            "assembly_or_fastq": "results/voss_2025_msphere_st1/reference/CP160024_23EV612.fna",
            "bakta_tsv": "",
            "analysis_status": "needs_bakta",
            "notes": "Complete bovine ST1 reference from Voss et al. 2025.",
        },
    )
    for row in pilot:
        manifest_rows.append({
            "phase": "1",
            "sample_id": row["isolate"],
            "dataset": "voss_2025_pilot",
            "data_type": "illumina_reads",
            "accession_or_run": row["ena_run_accession"],
            "country": "New Zealand",
            "host": "Bos taurus",
            "source": "bovine",
            "st": "ST1",
            "seh_expected": "present",
            "assembly_or_fastq": "",
            "bakta_tsv": "",
            "analysis_status": "needs_download_assembly_bakta",
            "notes": f"Pilot selected as one of the 20 smallest bovine seh-positive PRJNA1130542 read sets; estimated FASTQ {fastq_size_bytes(row['fastq_bytes']) / 1e9:.3f} GB.",
        })

    with MANIFEST.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(f"Wrote {PILOT_TSV.relative_to(PROJECT_DIR)}")
    print(f"Wrote {PILOT_RUNS.relative_to(PROJECT_DIR)}")
    print(f"Wrote {MANIFEST.relative_to(PROJECT_DIR)}")
    print(f"Pilot total compressed FASTQ: {sum(fastq_size_bytes(row['fastq_bytes']) for row in pilot) / 1e9:.2f} GB")


if __name__ == "__main__":
    main()
