#!/usr/bin/env python3
"""Add Australian bovine ST1 genomes to combined seh synteny tables."""

from __future__ import annotations

import csv
import re
import shutil
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FINAL_TABLE = ROOT / "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv"
SYNTENY_DIR = ROOT / "results/seh_st1_bovine/synteny_comparison"
FEATURES_TSV = SYNTENY_DIR / "combined_seh_synteny_features_normalized.tsv"
SUMMARY_TSV = SYNTENY_DIR / "combined_seh_synteny_summary.tsv"
GROUP_TSV = SYNTENY_DIR / "combined_seh_synteny_group_conservation.tsv"

MOBILE_RE = re.compile(r"\b(IS3|transposase|transposon|insertion sequence|integrase|recombinase)\b", re.I)
IS3_RE = re.compile(r"\bIS3\b|IS3 family transposase", re.I)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def clean(value: str | None) -> str:
    return (value or "").strip()


def read_bakta_tsv(path: Path) -> list[dict[str, str]]:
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
            if line.startswith("#") or header is None:
                continue
            vals = line.split("\t")
            vals += [""] * (len(header) - len(vals))
            rows.append(dict(zip(header, vals)))
    return rows


def read_fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                lengths[current] = 0
            elif current is not None:
                lengths[current] += len(line)
    return lengths


def classify_feature(row: dict[str, str], nearest_is3_locus: str) -> tuple[str, str, str]:
    gene = clean(row.get("Gene"))
    product = clean(row.get("Product"))
    label = gene or product or clean(row.get("Locus Tag"))
    locus = clean(row.get("Locus Tag"))
    combined = f"{gene} {product}"
    if gene.lower() == "seh" or "staphylococcal enterotoxin type h" in product.lower():
        return "module_seh", "seh", "seh"
    if locus == nearest_is3_locus:
        return "module_IS3", "IS3", "IS3_transposase"
    if IS3_RE.search(combined):
        return "mobile_element", "mobile", label or "IS3_transposase"
    if MOBILE_RE.search(combined):
        return "mobile_element", "mobile", label
    return "flank", "gene", label


def invert_strand(strand: str) -> str:
    return {"-": "+", "+": "-"}.get(strand, strand)


def labels_for_summary(feature_rows: list[dict[str, str]]) -> tuple[str, str, str, str]:
    ordered = sorted(feature_rows, key=lambda r: int(r["normalized_pos"]))
    is3_i = next(i for i, r in enumerate(ordered) if r["category"] == "IS3")
    seh_i = next(i for i, r in enumerate(ordered) if r["category"] == "seh")
    left = [r["label"] for r in ordered[:is3_i] if r["category"] not in {"IS3", "seh", "mobile"}]
    right = [r["label"] for r in ordered[seh_i + 1:] if r["category"] not in {"IS3", "seh", "mobile"}]
    left_last8 = "|".join(left[-8:])
    right_first8 = "|".join(right[:8])
    signature = "|".join(left[-4:] + ["IS3", "seh"] + right[:4])
    shared_base = set(left + right)
    return left_last8, right_first8, signature, shared_base


def backup_once(path: Path) -> None:
    backup = path.with_suffix(path.suffix + ".pre_australia_backup")
    if path.exists() and not backup.exists():
        shutil.copy2(path, backup)


def main() -> None:
    final_rows = read_tsv(FINAL_TABLE)
    australia = [r for r in final_rows if r["analysis_group"] == "public_bovine_australia" and r["formal_locus_status"] == "ok"]
    if len(australia) != 2:
        raise SystemExit(f"Expected 2 complete Australian loci, found {len(australia)}")

    features = [r for r in read_tsv(FEATURES_TSV) if r["group"] != "public_bovine_australia"]
    summary = [r for r in read_tsv(SUMMARY_TSV) if r["group"] != "public_bovine_australia"]

    # Use current 23EV612 features as the reference flanking-label set.
    ref_features = [r for r in features if r["sample_id"] == "23EV612"]
    _, _, _, ref_flank_set = labels_for_summary(ref_features)

    new_features: list[dict[str, str]] = []
    new_summary: list[dict[str, str]] = []

    for row in australia:
        sample = row["sample_id"]
        bakta_tsv = ROOT / row["bakta_tsv"]
        bakta_fna = bakta_tsv.with_suffix(".fna")
        contig_lengths = read_fasta_lengths(bakta_fna)
        contig = row["seh_contig"]
        contig_len = contig_lengths[contig]
        seh_start = int(row["seh_start"])
        seh_end = int(row["seh_end"])
        is3_start = int(row["nearest_is3_start"])
        is3_end = int(row["nearest_is3_end"])
        reverse = is3_start > seh_start
        normalized = "reverse_complement" if reverse else "as_contig"
        region_start = max(1, seh_start - 20000)
        region_end = min(contig_len, seh_end + 20000)

        bakta_rows = [
            r for r in read_bakta_tsv(bakta_tsv)
            if clean(r.get("Sequence Id")) == contig
            and int(r["Stop"]) >= region_start
            and int(r["Start"]) <= region_end
        ]

        sample_features: list[dict[str, str]] = []
        for feat in bakta_rows:
            start = int(feat["Start"])
            end = int(feat["Stop"])
            side, category, label = classify_feature(feat, row["nearest_is3_locus_tag"])
            if reverse:
                norm_pos = contig_len - end + 1
                strand = invert_strand(clean(feat.get("Strand")))
            else:
                norm_pos = start
                strand = clean(feat.get("Strand"))
            sample_features.append({
                "sample_id": sample,
                "group": "public_bovine_australia",
                "st": "ST1",
                "host": row["host"],
                "source": row["source"],
                "country": row["country"],
                "year": row["year"],
                "seh_contig": contig,
                "normalized_orientation": normalized,
                "feature_order": "0",
                "normalized_pos": str(norm_pos),
                "side": side,
                "category": category,
                "label": label,
                "strand": strand,
                "raw_start": str(start),
                "raw_end": str(end),
                "raw_strand": clean(feat.get("Strand")),
                "locus_tag": clean(feat.get("Locus Tag")),
                "gene": clean(feat.get("Gene")),
                "product": clean(feat.get("Product")),
            })

        sample_features = sorted(sample_features, key=lambda r: int(r["normalized_pos"]))
        for i, feat in enumerate(sample_features, start=1):
            feat["feature_order"] = str(i)

        left_last8, right_first8, signature, flank_set = labels_for_summary(sample_features)
        shared = sorted(ref_flank_set & flank_set)
        union = ref_flank_set | flank_set
        jaccard = len(shared) / len(union) if union else 0

        new_features.extend(sample_features)
        new_summary.append({
            "sample_id": sample,
            "group": "public_bovine_australia",
            "st": "ST1",
            "host": row["host"],
            "source": row["source"],
            "country": row["country"],
            "year": row["year"],
            "bakta_tsv": row["bakta_tsv"],
            "seh_contig": contig,
            "seh_start": row["seh_start"],
            "seh_end": row["seh_end"],
            "seh_strand": row["seh_strand"],
            "is3_start": row["nearest_is3_start"],
            "is3_end": row["nearest_is3_end"],
            "is3_strand": row["nearest_is3_strand"],
            "coordinate_gap_bp": row["is3_seh_coordinate_gap_bp"],
            "signed_coordinate_gap_bp": row["is3_seh_signed_gap_bp"],
            "normalized": normalized,
            "left_flank_last8": left_last8,
            "module_features": "IS3_transposase|seh",
            "right_flank_first8": right_first8,
            "left_right_signature": signature,
            "flanking_gene_jaccard_vs_23EV612": f"{jaccard:.3f}",
            "shared_flanking_labels_vs_23EV612": "|".join(shared),
        })

    all_features = features + new_features
    all_summary = summary + new_summary

    # Recompute group conservation summary from the updated summary table.
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in all_summary:
        grouped[row["group"]].append(row)
    group_rows = []
    for group, items in sorted(grouped.items()):
        vals = [float(r["flanking_gene_jaccard_vs_23EV612"]) for r in items if r.get("flanking_gene_jaccard_vs_23EV612")]
        gaps = sorted(set(r["coordinate_gap_bp"] for r in items if r.get("coordinate_gap_bp")))
        group_rows.append({
            "group": group,
            "n": str(len(items)),
            "mean_jaccard_vs_23EV612": f"{sum(vals) / len(vals):.3f}" if vals else "",
            "min_jaccard_vs_23EV612": f"{min(vals):.3f}" if vals else "",
            "max_jaccard_vs_23EV612": f"{max(vals):.3f}" if vals else "",
            "coordinate_gap_bp_values": "|".join(gaps),
        })

    for path in (FEATURES_TSV, SUMMARY_TSV, GROUP_TSV):
        backup_once(path)
    write_tsv(FEATURES_TSV, all_features, list(all_features[0].keys()))
    write_tsv(SUMMARY_TSV, all_summary, list(all_summary[0].keys()))
    write_tsv(GROUP_TSV, group_rows, list(group_rows[0].keys()))

    print(f"Added {len(new_summary)} Australian loci")
    for row in new_summary:
        print(row["sample_id"], row["coordinate_gap_bp"], row["flanking_gene_jaccard_vs_23EV612"], row["left_right_signature"])
    print(f"Wrote {SUMMARY_TSV}")
    print(f"Wrote {FEATURES_TSV}")
    print(f"Wrote {GROUP_TSV}")


if __name__ == "__main__":
    main()
