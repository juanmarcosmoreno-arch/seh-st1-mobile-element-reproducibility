#!/usr/bin/env python3
"""Register annotated Voss phase-1 pilot assemblies in the seh ST1 manifest."""

from __future__ import annotations

import csv
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT_DIR / "metadata" / "seh_st1_bovine_accessions.tsv"
PILOT = PROJECT_DIR / "metadata" / "voss_2025_phase1_pilot_20_bovine_seh_positive.tsv"
BAKTA_ROOT = PROJECT_DIR / "results" / "voss_2025_msphere_st1" / "bakta" / "phase1_pilot"


def main() -> None:
    with MANIFEST.open(newline="", encoding="utf-8") as handle:
        existing = list(csv.DictReader(handle, delimiter="\t"))
        fields = handle.readline()

    fieldnames = [
        "sample_id", "assembly_accession", "dataset", "target_st", "country",
        "host", "source", "year", "local_bakta_tsv", "public_bakta_tsv", "notes",
    ]
    by_sample = {row["sample_id"]: row for row in existing}

    with PILOT.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run = row["ena_run_accession"]
            bakta_tsv = BAKTA_ROOT / run / f"{run}.tsv"
            if not bakta_tsv.exists():
                continue
            by_sample[row["isolate"]] = {
                "sample_id": row["isolate"],
                "assembly_accession": run,
                "dataset": "voss_2025_phase1_pilot",
                "target_st": "ST1",
                "country": "New Zealand",
                "host": "Bos taurus",
                "source": "bovine",
                "year": "2024",
                "local_bakta_tsv": "",
                "public_bakta_tsv": str(bakta_tsv.relative_to(PROJECT_DIR)),
                "notes": f"Voss et al. 2025 phase-1 pilot bovine ST1/seh-positive read set; ENA run {run}; SPAdes assembly re-annotated with Bakta.",
            }

    ordered = list(by_sample.values())
    with MANIFEST.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(ordered)
    print(f"Wrote {MANIFEST.relative_to(PROJECT_DIR)} with {len(ordered)} rows")


if __name__ == "__main__":
    main()
