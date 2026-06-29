#!/usr/bin/env python3
from __future__ import annotations

import csv
import re
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
METADATA = PROJECT_DIR / "metadata" / "seh_st1_bovine_accessions.tsv"
OUT_DIR = PROJECT_DIR / "results" / "seh_st1_bovine"
SUMMARY_TSV = OUT_DIR / "seh_locus_summary.tsv"
FEATURES_TSV = OUT_DIR / "seh_locus_features.tsv"

FLANK_BP = 8000
MOBILE_RE = re.compile(r"\b(IS3|transposase|transposon|insertion sequence|integrase|recombinase)\b", re.I)
IS3_RE = re.compile(r"\bIS3\b|IS3 family transposase", re.I)


def read_tsv(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    with path.open("r", encoding="utf-8", newline="") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith("#Sequence Id"):
                header = line.lstrip("#").split("\t")
                continue
            if line.startswith("#"):
                continue
            if header is None:
                continue
            vals = line.split("\t")
            vals += [""] * (len(header) - len(vals))
            rows.append(dict(zip(header, vals)))
    return rows


def as_int(row: dict[str, str], key: str) -> int:
    return int(row[key])


def clean(raw: str | None) -> str:
    return (raw or "").strip()


def feature_label(row: dict[str, str]) -> str:
    gene = clean(row.get("Gene"))
    product = clean(row.get("Product"))
    return gene or product


def classify(row: dict[str, str]) -> str:
    gene = clean(row.get("Gene"))
    product = clean(row.get("Product"))
    combined = f"{gene} {product}"
    if gene.lower() == "seh" or "enterotoxin type H" in product:
        return "seh"
    if IS3_RE.search(combined):
        return "is3_transposase"
    if MOBILE_RE.search(combined):
        return "mobile_element"
    if clean(row.get("Type")).lower() in {"trna", "rrna", "tmrna", "ncrna"}:
        return "rna"
    return "other"


def coordinate_gap_bp(a: dict[str, str], b: dict[str, str]) -> int:
    a_start, a_end = as_int(a, "Start"), as_int(a, "Stop")
    b_start, b_end = as_int(b, "Start"), as_int(b, "Stop")
    if a_end < b_start:
        return b_start - a_end
    if b_end < a_start:
        return a_start - b_end
    return 0


def signed_distance_bp(seh: dict[str, str], other: dict[str, str]) -> int:
    seh_mid = (as_int(seh, "Start") + as_int(seh, "Stop")) / 2
    other_mid = (as_int(other, "Start") + as_int(other, "Stop")) / 2
    sign = -1 if other_mid < seh_mid else 1
    return sign * coordinate_gap_bp(seh, other)


def metadata_rows() -> list[dict[str, str]]:
    with METADATA.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bakta_path(row: dict[str, str]) -> Path | None:
    for key in ("local_bakta_tsv", "public_bakta_tsv"):
        raw = clean(row.get(key))
        if raw:
            path = PROJECT_DIR / raw
            if path.exists():
                return path
    return None


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_rows: list[dict[str, str | int]] = []
    feature_rows: list[dict[str, str | int]] = []

    for meta in metadata_rows():
        sample_id = clean(meta.get("sample_id")) or clean(meta.get("assembly_accession"))
        path = bakta_path(meta)
        if path is None:
            summary_rows.append({
                "sample_id": sample_id,
                "dataset": clean(meta.get("dataset")),
                "target_st": clean(meta.get("target_st")),
                "country": clean(meta.get("country")),
                "host": clean(meta.get("host")),
                "source": clean(meta.get("source")),
                "seh_present": "FALSE",
                "status": "missing_bakta_tsv",
            })
            continue

        rows = read_tsv(path)
        seh_rows = [
            r for r in rows
            if clean(r.get("Gene")).lower() == "seh"
            or "staphylococcal enterotoxin type H" in clean(r.get("Product"))
        ]

        if not seh_rows:
            summary_rows.append({
                "sample_id": sample_id,
                "dataset": clean(meta.get("dataset")),
                "target_st": clean(meta.get("target_st")),
                "country": clean(meta.get("country")),
                "host": clean(meta.get("host")),
                "source": clean(meta.get("source")),
                "seh_present": "FALSE",
                "status": "seh_absent",
                "bakta_tsv": str(path.relative_to(PROJECT_DIR)),
            })
            continue

        seh = sorted(seh_rows, key=lambda r: (clean(r.get("Sequence Id")), as_int(r, "Start")))[0]
        contig = clean(seh.get("Sequence Id"))
        start = max(1, as_int(seh, "Start") - FLANK_BP)
        end = as_int(seh, "Stop") + FLANK_BP
        seh_near_contig_edge = as_int(seh, "Start") <= FLANK_BP
        flank = [
            r for r in rows
            if clean(r.get("Sequence Id")) == contig
            and as_int(r, "Stop") >= start
            and as_int(r, "Start") <= end
        ]
        for r in flank:
            category = classify(r)
            feature_rows.append({
                "sample_id": sample_id,
                "dataset": clean(meta.get("dataset")),
                "contig": contig,
                "region_start": start,
                "region_end": end,
                "feature_start": as_int(r, "Start"),
                "feature_end": as_int(r, "Stop"),
                "relative_start": as_int(r, "Start") - start + 1,
                "relative_end": as_int(r, "Stop") - start + 1,
                "strand": clean(r.get("Strand")),
                "type": clean(r.get("Type")),
                "locus_tag": clean(r.get("Locus Tag")),
                "gene": clean(r.get("Gene")),
                "product": clean(r.get("Product")),
                "label": feature_label(r),
                "category": category,
            })

        is3 = [r for r in flank if classify(r) == "is3_transposase"]
        nearest_is3 = min(is3, key=lambda r: abs(signed_distance_bp(seh, r))) if is3 else None
        if nearest_is3:
            is3_distance = signed_distance_bp(seh, nearest_is3)
            is3_gap = coordinate_gap_bp(seh, nearest_is3)
            is3_product = clean(nearest_is3.get("Product"))
            is3_strand = clean(nearest_is3.get("Strand"))
            is3_locus = clean(nearest_is3.get("Locus Tag"))
        else:
            is3_distance = ""
            is3_gap = ""
            is3_product = ""
            is3_strand = ""
            is3_locus = ""

        signature_parts = []
        for r in sorted(flank, key=lambda z: as_int(z, "Start")):
            cat = classify(r)
            if cat in {"seh", "is3_transposase", "mobile_element"}:
                signature_parts.append(f"{cat}:{clean(r.get('Strand'))}:{feature_label(r)}")

        summary_rows.append({
            "sample_id": sample_id,
            "assembly_accession": clean(meta.get("assembly_accession")),
            "dataset": clean(meta.get("dataset")),
            "target_st": clean(meta.get("target_st")),
            "country": clean(meta.get("country")),
            "host": clean(meta.get("host")),
            "source": clean(meta.get("source")),
            "year": clean(meta.get("year")),
            "seh_present": "TRUE",
            "seh_contig": contig,
            "seh_start": as_int(seh, "Start"),
            "seh_end": as_int(seh, "Stop"),
            "seh_strand": clean(seh.get("Strand")),
            "seh_near_contig_edge": "TRUE" if seh_near_contig_edge else "FALSE",
            "nearest_is3_locus_tag": is3_locus,
            "nearest_is3_product": is3_product,
            "nearest_is3_strand": is3_strand,
            "nearest_is3_coordinate_gap_bp": is3_gap,
            "nearest_is3_signed_coordinate_gap_bp": is3_distance,
            "mobile_signature": " | ".join(signature_parts),
            "status": "seh_at_contig_edge" if seh_near_contig_edge and not nearest_is3 else "ok",
            "bakta_tsv": str(path.relative_to(PROJECT_DIR)),
        })

    summary_fields = [
        "sample_id", "assembly_accession", "dataset", "target_st", "country", "host", "source", "year",
        "seh_present", "seh_contig", "seh_start", "seh_end", "seh_strand", "seh_near_contig_edge",
        "nearest_is3_locus_tag", "nearest_is3_product", "nearest_is3_strand",
        "nearest_is3_coordinate_gap_bp", "nearest_is3_signed_coordinate_gap_bp",
        "mobile_signature", "status", "bakta_tsv",
    ]
    feature_fields = [
        "sample_id", "dataset", "contig", "region_start", "region_end",
        "feature_start", "feature_end", "relative_start", "relative_end",
        "strand", "type", "locus_tag", "gene", "product", "label", "category",
    ]
    with SUMMARY_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)
    with FEATURES_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=feature_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(feature_rows)
    print(f"Wrote {SUMMARY_TSV}")
    print(f"Wrote {FEATURES_TSV}")


if __name__ == "__main__":
    main()
