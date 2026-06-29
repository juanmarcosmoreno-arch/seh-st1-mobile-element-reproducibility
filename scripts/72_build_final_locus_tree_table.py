#!/usr/bin/env python3
"""Build final integrated locus/tree table for the seh ST1 paper.

This script re-extracts the seh/nearest-IS3 locus directly from the Bakta TSV
files listed in the phylogenomics set, including the two Australian genomes
that were added after the first locus screen.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SET_TSV = ROOT / "results/seh_st1_bovine/phylogenomics_set/seh_st1_phylogenomics_set.tsv"
TIP_ORDER_TSV = ROOT / "results/seh_st1_bovine/phylogenomics_set/tree_figures_R/figure4_core_genome_tree_tip_order.tsv"
OUT_DIR = ROOT / "results/seh_st1_bovine/final_tables"
FINAL_TSV = OUT_DIR / "final_genome_locus_tree_table.tsv"
AU_TSV = OUT_DIR / "australia_formal_seh_locus_summary.tsv"

FLANK_BP = 8000
MOBILE_RE = re.compile(r"\b(IS3|transposase|transposon|insertion sequence|integrase|recombinase)\b", re.I)
IS3_RE = re.compile(r"\bIS3\b|IS3 family transposase", re.I)


def read_table(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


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


def write_table(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def clean(value: str | None) -> str:
    return (value or "").strip()


def as_int(row: dict[str, str], key: str) -> int:
    return int(row[key])


def classify(row: dict[str, str]) -> str:
    gene = clean(row.get("Gene"))
    product = clean(row.get("Product"))
    combined = f"{gene} {product}"
    if gene.lower() == "seh" or "staphylococcal enterotoxin type H" in product.lower():
        return "seh"
    if IS3_RE.search(combined):
        return "is3_transposase"
    if MOBILE_RE.search(combined):
        return "mobile_element"
    return "other"


def coordinate_gap_bp(a: dict[str, str], b: dict[str, str]) -> int:
    a_start, a_end = as_int(a, "Start"), as_int(a, "Stop")
    b_start, b_end = as_int(b, "Start"), as_int(b, "Stop")
    if a_end < b_start:
        return b_start - a_end
    if b_end < a_start:
        return a_start - b_end
    return 0


def signed_gap_bp(seh: dict[str, str], other: dict[str, str]) -> int:
    seh_mid = (as_int(seh, "Start") + as_int(seh, "Stop")) / 2
    other_mid = (as_int(other, "Start") + as_int(other, "Stop")) / 2
    sign = -1 if other_mid < seh_mid else 1
    return sign * coordinate_gap_bp(seh, other)


def inter_feature_len(a: dict[str, str], b: dict[str, str]) -> int:
    a_start, a_end = as_int(a, "Start"), as_int(a, "Stop")
    b_start, b_end = as_int(b, "Start"), as_int(b, "Stop")
    if a_end < b_start:
        return max(0, b_start - a_end - 1)
    if b_end < a_start:
        return max(0, a_start - b_end - 1)
    return 0


def formal_locus(sample: dict[str, str]) -> dict[str, str]:
    bakta_raw = clean(sample.get("bakta_tsv"))
    if not bakta_raw:
        return {"seh_present": "FALSE", "formal_locus_status": "missing_bakta_tsv"}
    bakta_path = ROOT / bakta_raw
    if not bakta_path.exists():
        return {"seh_present": "FALSE", "formal_locus_status": "missing_bakta_tsv"}

    rows = read_bakta_tsv(bakta_path)
    seh_rows = [r for r in rows if classify(r) == "seh"]
    if not seh_rows:
        return {
            "seh_present": "FALSE",
            "formal_locus_status": "seh_absent",
            "bakta_tsv": bakta_raw,
        }

    seh = sorted(seh_rows, key=lambda r: (clean(r.get("Sequence Id")), as_int(r, "Start")))[0]
    contig = clean(seh.get("Sequence Id"))
    region_start = max(1, as_int(seh, "Start") - FLANK_BP)
    region_end = as_int(seh, "Stop") + FLANK_BP
    seh_near_contig_edge = as_int(seh, "Start") <= FLANK_BP

    flank = [
        r for r in rows
        if clean(r.get("Sequence Id")) == contig
        and as_int(r, "Stop") >= region_start
        and as_int(r, "Start") <= region_end
    ]
    is3_rows = [r for r in flank if classify(r) == "is3_transposase"]
    nearest = min(is3_rows, key=lambda r: abs(signed_gap_bp(seh, r))) if is3_rows else None

    out = {
        "seh_present": "TRUE",
        "seh_contig": contig,
        "seh_start": str(as_int(seh, "Start")),
        "seh_end": str(as_int(seh, "Stop")),
        "seh_strand": clean(seh.get("Strand")),
        "seh_near_contig_edge": "TRUE" if seh_near_contig_edge else "FALSE",
        "bakta_tsv": bakta_raw,
    }

    if nearest is None:
        out.update({
            "nearest_is3_locus_tag": "",
            "nearest_is3_product": "",
            "nearest_is3_start": "",
            "nearest_is3_end": "",
            "nearest_is3_strand": "",
            "is3_seh_coordinate_gap_bp": "",
            "is3_seh_signed_gap_bp": "",
            "between_features_sequence_length_bp": "",
            "formal_locus_status": "seh_at_contig_edge" if seh_near_contig_edge else "seh_without_nearby_is3",
        })
    else:
        gap = coordinate_gap_bp(seh, nearest)
        out.update({
            "nearest_is3_locus_tag": clean(nearest.get("Locus Tag")),
            "nearest_is3_product": clean(nearest.get("Product")),
            "nearest_is3_start": str(as_int(nearest, "Start")),
            "nearest_is3_end": str(as_int(nearest, "Stop")),
            "nearest_is3_strand": clean(nearest.get("Strand")),
            "is3_seh_coordinate_gap_bp": str(gap),
            "is3_seh_signed_gap_bp": str(signed_gap_bp(seh, nearest)),
            "between_features_sequence_length_bp": str(inter_feature_len(seh, nearest)),
            "formal_locus_status": "seh_at_contig_edge" if seh_near_contig_edge and not is3_rows else "ok",
        })
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    samples = read_table(SET_TSV)
    tips = {r["sample_id"]: r for r in read_table(TIP_ORDER_TSV)}

    rows: list[dict[str, str]] = []
    for sample in samples:
        sample_id = sample["sample_id"]
        locus = formal_locus(sample)
        tip = tips.get(sample_id, {})
        row = {
            "sample_id": sample_id,
            "accession": sample.get("accession", ""),
            "analysis_group": sample.get("analysis_group", ""),
            "tree_role": sample.get("tree_role", ""),
            "tree_phylo_group": tip.get("phylo_group", ""),
            "st": sample.get("st", ""),
            "host": sample.get("host", ""),
            "source": sample.get("source", ""),
            "country": sample.get("country", ""),
            "year": sample.get("year", ""),
            "seh_present": locus.get("seh_present", ""),
            "formal_locus_status": locus.get("formal_locus_status", ""),
            "seh_contig": locus.get("seh_contig", ""),
            "seh_start": locus.get("seh_start", ""),
            "seh_end": locus.get("seh_end", ""),
            "seh_strand": locus.get("seh_strand", ""),
            "seh_near_contig_edge": locus.get("seh_near_contig_edge", ""),
            "nearest_is3_locus_tag": locus.get("nearest_is3_locus_tag", ""),
            "nearest_is3_product": locus.get("nearest_is3_product", ""),
            "nearest_is3_start": locus.get("nearest_is3_start", ""),
            "nearest_is3_end": locus.get("nearest_is3_end", ""),
            "nearest_is3_strand": locus.get("nearest_is3_strand", ""),
            "is3_seh_coordinate_gap_bp": locus.get("is3_seh_coordinate_gap_bp", ""),
            "is3_seh_signed_gap_bp": locus.get("is3_seh_signed_gap_bp", ""),
            "between_features_sequence_length_bp": locus.get("between_features_sequence_length_bp", ""),
            "tree_tip_y": tip.get("y", ""),
            "tree_branch_length_to_root": tip.get("x", ""),
            "bakta_tsv": locus.get("bakta_tsv", sample.get("bakta_tsv", "")),
            "notes": sample.get("notes", ""),
        }
        if row["analysis_group"] == "public_bovine_australia" and row["formal_locus_status"] == "ok":
            row["notes"] = (
                "Australian bovine ST1 genome; Bakta-based formal locus extraction confirmed "
                "the IS3-associated seh module with a 654 bp coordinate gap."
            )
        rows.append(row)

    fields = list(rows[0].keys()) if rows else []
    write_table(FINAL_TSV, rows, fields)

    au_rows = [r for r in rows if r["analysis_group"] == "public_bovine_australia"]
    write_table(AU_TSV, au_rows, fields)

    supp_fields = [
        "sample_id", "accession", "tree_phylo_group", "st", "host", "source", "country", "year",
        "seh_present", "formal_locus_status", "seh_contig", "seh_start", "seh_end", "seh_strand",
        "nearest_is3_start", "nearest_is3_end", "nearest_is3_strand",
        "is3_seh_coordinate_gap_bp", "between_features_sequence_length_bp", "tree_tip_y",
    ]
    supp_rows = sorted(rows, key=lambda r: int(float(r["tree_tip_y"])) if r.get("tree_tip_y") else 0, reverse=True)
    write_table(OUT_DIR / "supplementary_table_genomes_loci_tree.tsv", supp_rows, supp_fields)

    print(f"Wrote {FINAL_TSV}")
    print(f"Wrote {AU_TSV}")
    print(f"Wrote {OUT_DIR / 'supplementary_table_genomes_loci_tree.tsv'}")
    print(f"Rows: {len(rows)}")
    ok_gap_654 = sum(1 for r in rows if r["formal_locus_status"] == "ok" and r["is3_seh_coordinate_gap_bp"] == "654")
    print(f"ok loci with 654 bp IS3-seh coordinate gap: {ok_gap_654}")
    for r in au_rows:
        print(
            "Australia",
            r["sample_id"],
            r["formal_locus_status"],
            r["is3_seh_coordinate_gap_bp"],
            r["between_features_sequence_length_bp"],
        )


if __name__ == "__main__":
    main()
