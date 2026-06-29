#!/usr/bin/env python3
"""Compare IS3-seh spacer sequences against the 23EV612 reference spacer."""

from __future__ import annotations

import csv
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
FLANK_DIR = PROJECT_DIR / "results" / "seh_st1_bovine" / "flanks"
SPACER_FASTA = FLANK_DIR / "is3_seh_between_features.fasta"
SPACER_SUMMARY = FLANK_DIR / "is3_seh_intergenic_summary.tsv"
OUT_TSV = FLANK_DIR / "is3_seh_spacer_identity_vs_23EV612.tsv"
REFERENCE_SAMPLE = "23EV612"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split("|", 1)[0]
                records[current] = []
            elif current is not None:
                records[current].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")
    return seq.translate(table)[::-1]


def compare(query: str, reference: str) -> tuple[int, int, int, float]:
    length = min(len(query), len(reference))
    snps = sum(1 for i in range(length) if query[i] != reference[i])
    indels = abs(len(query) - len(reference))
    matches = length - snps
    denom = max(len(query), len(reference), 1)
    identity = matches / denom * 100
    return matches, snps, indels, identity


def main() -> None:
    rows = read_tsv(SPACER_SUMMARY)
    by_sample = {row["sample_id"]: row for row in rows}
    seqs = read_fasta(SPACER_FASTA)
    reference = seqs.get(REFERENCE_SAMPLE)
    if not reference:
        raise SystemExit(f"Reference spacer not found in {SPACER_FASTA}: {REFERENCE_SAMPLE}")

    out_rows: list[dict[str, str | int | float]] = []
    for sample, seq in seqs.items():
        same = compare(seq, reference)
        rc = compare(revcomp(seq), reference)
        if rc[3] > same[3]:
            matches, snps, indels, identity = rc
            orientation = "reverse_complement"
        else:
            matches, snps, indels, identity = same
            orientation = "same_as_fasta"
        meta = by_sample.get(sample, {})
        out_rows.append({
            "sample_id": sample,
            "dataset": meta.get("dataset", ""),
            "country": meta.get("country", ""),
            "coordinate_gap_bp": meta.get("coordinate_gap_bp", ""),
            "between_features_sequence_length_bp": len(seq),
            "best_orientation_vs_23EV612": orientation,
            "matches_vs_23EV612": matches,
            "snps_vs_23EV612": snps,
            "indels_vs_23EV612": indels,
            "identity_vs_23EV612_pct": f"{identity:.3f}",
            "identical_to_23EV612": "TRUE" if snps == 0 and indels == 0 else "FALSE",
        })

    fields = [
        "sample_id", "dataset", "country", "coordinate_gap_bp",
        "between_features_sequence_length_bp", "best_orientation_vs_23EV612",
        "matches_vs_23EV612", "snps_vs_23EV612", "indels_vs_23EV612",
        "identity_vs_23EV612_pct", "identical_to_23EV612",
    ]
    with OUT_TSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"Wrote {OUT_TSV}")


if __name__ == "__main__":
    main()
