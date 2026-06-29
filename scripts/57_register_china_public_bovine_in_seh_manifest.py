#!/usr/bin/env python3
"""Register annotated China public bovine assemblies in the seh ST1 manifest."""

from __future__ import annotations

import csv
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT_DIR / "metadata" / "seh_st1_bovine_accessions.tsv"
CHINA_TSV = PROJECT_DIR / "metadata" / "seh_st1_bovine_china_pending_accessions.tsv"
BAKTA_ROOT = PROJECT_DIR / "results" / "public_context_regional" / "bakta"

FIELDNAMES = [
    "sample_id", "assembly_accession", "dataset", "target_st", "country",
    "host", "source", "year", "local_bakta_tsv", "public_bakta_tsv", "notes",
]


def main() -> None:
    with MANIFEST.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    by_sample = {row["sample_id"]: row for row in rows}

    with CHINA_TSV.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            accession = row["assembly_accession"]
            bakta_tsv = BAKTA_ROOT / accession / f"{accession}.tsv"
            public_bakta_tsv = ""
            dataset = "public_bovine_pending"
            notes = row["notes"]
            if bakta_tsv.exists():
                public_bakta_tsv = str(bakta_tsv.relative_to(PROJECT_DIR))
                dataset = "public_bovine"
                notes = f"{notes} Re-annotated with Bakta for seh ST1 bovine paper."

            by_sample[accession] = {
                "sample_id": accession,
                "assembly_accession": accession,
                "dataset": dataset,
                "target_st": row["target_st"],
                "country": row["country"],
                "host": row["host"],
                "source": row["source"],
                "year": row["year"],
                "local_bakta_tsv": "",
                "public_bakta_tsv": public_bakta_tsv,
                "notes": notes,
            }

    with MANIFEST.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(by_sample.values())

    registered = sum(
        1 for accession in by_sample
        if accession.startswith("GCF_051") and by_sample[accession]["public_bakta_tsv"]
    )
    print(f"Wrote {MANIFEST.relative_to(PROJECT_DIR)}; China Bakta-linked rows: {registered}")


if __name__ == "__main__":
    main()
