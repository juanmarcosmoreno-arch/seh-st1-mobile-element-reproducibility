#!/usr/bin/env python3
"""Build the working genome set for the seh ST1 bovine phylogenomics analysis."""

from __future__ import annotations

import csv
import shutil
from collections import OrderedDict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "results" / "seh_st1_bovine" / "phylogenomics_set"
ASSEMBLY_DIR = OUTDIR / "assemblies"
GFF_DIR = OUTDIR / "gff3"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def existing(path: str) -> str:
    if not path:
        return ""
    p = ROOT / path
    return path if p.exists() else ""


def fasta_from_bakta_tsv(tsv_path: str) -> str:
    if not tsv_path:
        return ""
    p = ROOT / tsv_path
    fna = p.with_suffix(".fna")
    return rel(fna) if fna.exists() else ""


def gff_from_bakta_tsv(tsv_path: str) -> str:
    if not tsv_path:
        return ""
    p = ROOT / tsv_path
    gff = p.with_suffix(".gff3")
    return rel(gff) if gff.exists() else ""


def add_row(rows: OrderedDict[str, dict[str, str]], row: dict[str, str]) -> None:
    sample_id = row["sample_id"]
    if sample_id in rows:
        raise ValueError(f"Duplicate sample_id: {sample_id}")
    rows[sample_id] = row


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    ASSEMBLY_DIR.mkdir(parents=True, exist_ok=True)
    GFF_DIR.mkdir(parents=True, exist_ok=True)

    locus_rows = {
        row["sample_id"]: row
        for row in read_tsv(ROOT / "results" / "seh_st1_bovine" / "seh_locus_summary.tsv")
    }
    combined_rows = {
        row["sample_id"]: row
        for row in read_tsv(
            ROOT
            / "results"
            / "seh_st1_bovine"
            / "synteny_comparison"
            / "combined_seh_synteny_summary.tsv"
        )
    }
    selected_locus_rows = {
        row["sample_id"]: row
        for row in read_tsv(
            ROOT
            / "results"
            / "st1_negative_search"
            / "selected_12_non_bovine_st1_comparators"
            / "seh_locus_context"
            / "selected_12_non_bovine_seh_locus_summary.tsv"
        )
    }

    rows: OrderedDict[str, dict[str, str]] = OrderedDict()

    # Main bovine ST1 set: Uruguay, 23EV612, NZ pilot, China/NZ public.
    for src in read_tsv(ROOT / "metadata" / "seh_st1_bovine_accessions.tsv"):
        sample_id = src["sample_id"]
        bakta_tsv = src["local_bakta_tsv"] or src["public_bakta_tsv"]
        locus = locus_rows.get(sample_id, {})
        add_row(
            rows,
            {
                "sample_id": sample_id,
                "accession": src["assembly_accession"],
                "analysis_group": src["dataset"],
                "tree_role": "bovine_ST1_primary",
                "st": src["target_st"],
                "host": src["host"],
                "source": src["source"],
                "country": src["country"],
                "year": src["year"],
                "seh_status": "present" if locus.get("seh_present") == "TRUE" else "",
                "locus_status": locus.get("status", ""),
                "is3_seh_gap_bp": locus.get("nearest_is3_coordinate_gap_bp", ""),
                "fasta_source": fasta_from_bakta_tsv(bakta_tsv),
                "gff3_source": gff_from_bakta_tsv(bakta_tsv),
                "bakta_tsv": existing(bakta_tsv),
                "notes": src["notes"],
            },
        )

    # ST1 non-bovine comparators selected from the broad public search.
    for src in read_tsv(
        ROOT
        / "results"
        / "st1_negative_search"
        / "selected_12_non_bovine_st1_comparators"
        / "selected_12_non_bovine_st1_comparators.tsv"
    ):
        sample_id = src["sample_id"]
        bakta_tsv = (
            ROOT
            / "results"
            / "st1_negative_search"
            / "selected_12_non_bovine_st1_comparators"
            / "bakta"
            / sample_id
            / f"{sample_id}.tsv"
        )
        locus = selected_locus_rows.get(sample_id, {})
        add_row(
            rows,
            {
                "sample_id": sample_id,
                "accession": src["accession"],
                "analysis_group": "selected_non_bovine_ST1",
                "tree_role": "non_bovine_ST1_comparator",
                "st": "ST1",
                "host": src["host"],
                "source": src["source"],
                "country": src["country"],
                "year": src["year"],
                "seh_status": "present" if locus.get("seh_present") == "TRUE" else "present",
                "locus_status": locus.get("status", ""),
                "is3_seh_gap_bp": locus.get("nearest_is3_coordinate_gap_bp", ""),
                "fasta_source": fasta_from_bakta_tsv(rel(bakta_tsv)),
                "gff3_source": gff_from_bakta_tsv(rel(bakta_tsv)),
                "bakta_tsv": rel(bakta_tsv) if bakta_tsv.exists() else "",
                "notes": src["selection_reason"],
            },
        )

    # Local ST2187 seh-positive comparator.
    sample_id = "cepa_18_barcode02"
    bakta_tsv = f"results/bakta/{sample_id}/{sample_id}.tsv"
    combined = combined_rows.get(sample_id, {})
    add_row(
        rows,
        {
            "sample_id": sample_id,
            "accession": "",
            "analysis_group": "local_ST2187_comparator",
            "tree_role": "non_ST1_local_comparator",
            "st": "ST2187",
            "host": "Bos taurus",
            "source": "milk/subclinical_mastitis",
            "country": "Uruguay",
            "year": "",
            "seh_status": "present",
            "locus_status": "ok",
            "is3_seh_gap_bp": combined.get("coordinate_gap_bp", ""),
            "fasta_source": fasta_from_bakta_tsv(bakta_tsv),
            "gff3_source": gff_from_bakta_tsv(bakta_tsv),
            "bakta_tsv": existing(bakta_tsv),
            "notes": "Local ST2187 seh-positive isolate used as a special comparator for mobile-module versus lineage conservation.",
        },
    )

    # Two Australian bovine ST1 seh-positive genomes already downloaded. These
    # need Bakta annotation before they can enter a Panaroo/Roary GFF workflow.
    for src in read_tsv(
        ROOT
        / "results"
        / "st1_negative_search"
        / "prjna323745_australia_raw_milk"
        / "seh_screen"
        / "australia_st1_seh_status.tsv"
    ):
        accession = src["accession"]
        bakta_tsv = (
            ROOT
            / "results"
            / "st1_negative_search"
            / "prjna323745_australia_raw_milk"
            / "bakta_st1"
            / accession
            / f"{accession}.tsv"
        )
        fasta = (
            ROOT
            / "results"
            / "st1_negative_search"
            / "prjna323745_australia_raw_milk"
            / "fasta_genome_only"
            / f"{accession}.fna"
        )
        add_row(
            rows,
            {
                "sample_id": accession,
                "accession": accession,
                "analysis_group": "public_bovine_australia",
                "tree_role": "bovine_ST1_geographic_comparator",
                "st": "ST1",
                "host": src["host"],
                "source": src["source"],
                "country": src["country_region"],
                "year": src["year"],
                "seh_status": src["seh_status"],
                "locus_status": "module_present_by_blast_not_reannotated",
                "is3_seh_gap_bp": "",
                "fasta_source": fasta_from_bakta_tsv(rel(bakta_tsv))
                or (rel(fasta) if fasta.exists() else ""),
                "gff3_source": gff_from_bakta_tsv(rel(bakta_tsv)),
                "bakta_tsv": rel(bakta_tsv) if bakta_tsv.exists() else "",
                "notes": f"Australian bovine ST1 genome; mobile module {src['mobile_module_status']} by BLAST screen. Bakta annotation pending for GFF-based phylogenomics.",
            },
        )

    final_rows = list(rows.values())
    fields = [
        "sample_id",
        "accession",
        "analysis_group",
        "tree_role",
        "st",
        "host",
        "source",
        "country",
        "year",
        "seh_status",
        "locus_status",
        "is3_seh_gap_bp",
        "fasta_source",
        "gff3_source",
        "bakta_tsv",
        "fasta_for_tree",
        "gff3_for_pangenome",
        "notes",
    ]

    missing_fasta: list[str] = []
    missing_gff: list[str] = []
    for row in final_rows:
        sample_id = row["sample_id"]
        if row["fasta_source"]:
            src = ROOT / row["fasta_source"]
            dest = ASSEMBLY_DIR / f"{sample_id}.fna"
            shutil.copy2(src, dest)
            row["fasta_for_tree"] = rel(dest)
        else:
            row["fasta_for_tree"] = ""
            missing_fasta.append(sample_id)

        if row["gff3_source"]:
            src = ROOT / row["gff3_source"]
            dest = GFF_DIR / f"{sample_id}.gff3"
            shutil.copy2(src, dest)
            row["gff3_for_pangenome"] = rel(dest)
        else:
            row["gff3_for_pangenome"] = ""
            missing_gff.append(sample_id)

    write_tsv(OUTDIR / "seh_st1_phylogenomics_set.tsv", final_rows, fields)

    with (OUTDIR / "README.md").open("w") as handle:
        handle.write("# seh ST1 phylogenomics set\n\n")
        handle.write("Working genome set for the paper on the genomic context of `seh` in bovine-associated ST1.\n\n")
        handle.write(f"- Genomes in table: {len(final_rows)}\n")
        handle.write(f"- FASTA copied: {len(final_rows) - len(missing_fasta)}\n")
        handle.write(f"- GFF3 copied: {len(final_rows) - len(missing_gff)}\n")
        handle.write(f"- Missing FASTA: {', '.join(missing_fasta) if missing_fasta else 'none'}\n")
        handle.write(f"- Missing GFF3: {', '.join(missing_gff) if missing_gff else 'none'}\n\n")
        handle.write("Recommended next step: annotate the two Australian genomes with Bakta, rebuild this set, then run a core-genome tree.\n")

    print(f"Wrote {OUTDIR / 'seh_st1_phylogenomics_set.tsv'}")
    print(f"Copied FASTA: {len(final_rows) - len(missing_fasta)} / {len(final_rows)}")
    print(f"Copied GFF3: {len(final_rows) - len(missing_gff)} / {len(final_rows)}")
    if missing_gff:
        print("Missing GFF3:", ", ".join(missing_gff))


if __name__ == "__main__":
    main()
