#!/usr/bin/env python3
from __future__ import annotations

import csv
import re
from datetime import datetime, timedelta
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT / "metadata" / "seh_st1_bovine_accessions.tsv"
LOCUS = PROJECT / "results" / "seh_st1_bovine" / "seh_locus_summary.tsv"
SPACERS = PROJECT / "results" / "seh_st1_bovine" / "flanks" / "is3_seh_spacer_identity_vs_23EV612.tsv"
MLST = PROJECT / "results" / "mlst" / "mlst_summary.tsv"
MASTER = PROJECT / "results" / "master_table" / "tabla_maestra_staphylococcus.tsv"
VOSS_RUNINFO = PROJECT / "results" / "voss_2025_msphere_st1" / "metadata" / "PRJNA1130542_ena_runinfo_extended.tsv"
PUBLIC_CONTEXT = PROJECT / "metadata" / "public_context_accessions.tsv"
OUT_DIR = PROJECT / "results" / "seh_st1_bovine" / "tables"
OUT_TSV = OUT_DIR / "genomes_used_uruguay_newzealand_china_metadata.tsv"
OUT_MD = OUT_DIR / "genomes_used_uruguay_newzealand_china_metadata.md"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def excel_date(value: str) -> str:
    value = value.strip()
    if not value:
        return ""
    if re.fullmatch(r"\d{1,2}/\d{1,2}/\d{4}", value):
        return value
    if value.isdigit():
        date = datetime(1899, 12, 30) + timedelta(days=int(value))
        return date.strftime("%Y-%m-%d")
    return value


def year_from_date(value: str) -> str:
    match = re.search(r"(20\d{2}|19\d{2})", value)
    return match.group(1) if match else ""


def strain_from_notes(notes: str, fallback: str) -> str:
    match = re.search(r"\bstrain\s+([^;,.]+)", notes, flags=re.I)
    if match:
        return match.group(1).strip()
    if fallback.startswith("cepa_"):
        return fallback.split("_")[1]
    return fallback


def assembly_stats(bakta_tsv: str) -> tuple[str, str, str]:
    if not bakta_tsv:
        return "", "", ""
    fasta = (PROJECT / bakta_tsv).with_suffix(".fna")
    txt = (PROJECT / bakta_tsv).with_suffix(".txt")
    contigs = ""
    n50 = ""
    total_bp = ""
    if fasta.exists():
        contigs = str(sum(1 for line in fasta.open(encoding="utf-8") if line.startswith(">")))
        seq_len = 0
        for line in fasta.open(encoding="utf-8"):
            if not line.startswith(">"):
                seq_len += len(line.strip())
        total_bp = str(seq_len)
    if txt.exists():
        text = txt.read_text(encoding="utf-8", errors="ignore")
        match = re.search(r"N50:\s*(\d+)", text)
        if match:
            n50 = match.group(1)
    return contigs, n50, total_bp


def markdown_table(rows: list[dict[str, str]], fields: list[str]) -> str:
    lines = []
    lines.append("| " + " | ".join(fields) + " |")
    lines.append("| " + " | ".join("---" for _ in fields) + " |")
    for row in rows:
        vals = [row.get(f, "").replace("|", "/") for f in fields]
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines) + "\n"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    manifest = {row["sample_id"]: row for row in read_tsv(MANIFEST)}
    locus = {row["sample_id"]: row for row in read_tsv(LOCUS)}
    spacers = {row["sample_id"]: row for row in read_tsv(SPACERS)}
    mlst = {row["sample"]: row for row in read_tsv(MLST)}
    master = {row["wgs_sample"]: row for row in read_tsv(MASTER)}
    voss_by_run = {row["run_accession"]: row for row in read_tsv(VOSS_RUNINFO)}
    public_context = {row["assembly_accession"]: row for row in read_tsv(PUBLIC_CONTEXT)}

    included_countries = {"Uruguay", "New Zealand", "New Zealand: Te Kuiti", "China: Shanghai"}
    rows: list[dict[str, str]] = []
    for sample_id, loc in locus.items():
        country = loc.get("country", "")
        if country.startswith("New Zealand"):
            country_group = "New Zealand"
        elif country.startswith("China"):
            country_group = "China"
        elif country == "Uruguay":
            country_group = "Uruguay"
        else:
            continue

        meta = manifest.get(sample_id, {})
        notes = meta.get("notes", "")
        if sample_id in public_context and "strain" not in notes.lower():
            notes = public_context[sample_id].get("notes", notes)
        bakta_tsv = loc.get("bakta_tsv", "")
        contigs, n50, total_bp = assembly_stats(bakta_tsv)
        local = master.get(sample_id, {})
        local_date = excel_date(local.get("fecha_entrega", ""))
        runinfo = voss_by_run.get(meta.get("assembly_accession", ""), {})

        accession = meta.get("assembly_accession", "")
        biosample = ""
        bioproject = ""
        if accession.startswith("SRR"):
            biosample = runinfo.get("sample_accession", "")
            bioproject = runinfo.get("study_accession", "")
        else:
            bio_match = re.search(r"(SAMN\d+)", notes)
            biosample = bio_match.group(1) if bio_match else ""
            bioproject = "PRJNA1130542" if meta.get("dataset") in {"voss_2025_reference", "voss_2025_phase1_pilot"} else ""

        year = meta.get("year", "")
        if not year:
            year = year_from_date(local_date)

        source_detail = meta.get("source", "")
        if country_group == "Uruguay" and local:
            bits = []
            if local.get("tipo_mastitis"):
                bits.append(f"mastitis_type={local['tipo_mastitis']}")
            if local.get("cuarto"):
                bits.append(f"quarter={local['cuarto']}")
            if bits:
                source_detail = source_detail + "; " + "; ".join(bits)

        spacer = spacers.get(sample_id, {})
        rows.append({
            "sample_id": sample_id,
            "strain_or_isolate": strain_from_notes(notes, sample_id),
            "dataset": loc.get("dataset", ""),
            "country_group": country_group,
            "country_or_region": country,
            "host": loc.get("host", ""),
            "source": source_detail,
            "collection_year": year,
            "collection_date_or_release": local_date or runinfo.get("first_public", ""),
            "st": loc.get("target_st", "").removeprefix("ST") or mlst.get(sample_id, {}).get("st", ""),
            "species": mlst.get(sample_id, {}).get("species_wgs", "Staphylococcus aureus"),
            "accession_or_run": accession,
            "biosample": biosample,
            "bioproject": bioproject,
            "assembly_contigs": contigs,
            "assembly_n50_bp": n50,
            "assembly_total_bp": total_bp,
            "seh_present": loc.get("seh_present", ""),
            "locus_status": loc.get("status", ""),
            "seh_contig": loc.get("seh_contig", ""),
            "seh_near_contig_edge": loc.get("seh_near_contig_edge", ""),
            "nearest_is3_product": loc.get("nearest_is3_product", ""),
            "is3_seh_coordinate_gap_bp": loc.get("nearest_is3_coordinate_gap_bp", ""),
            "is3_seh_signed_gap_bp": loc.get("nearest_is3_signed_coordinate_gap_bp", ""),
            "spacer_length_bp": spacer.get("between_features_sequence_length_bp", ""),
            "spacer_identity_vs_23EV612_pct": spacer.get("identity_vs_23EV612_pct", ""),
            "spacer_snps_vs_23EV612": spacer.get("snps_vs_23EV612", ""),
            "notes": notes,
        })

    order = {"Uruguay": 0, "New Zealand": 1, "China": 2}
    rows.sort(key=lambda r: (order.get(r["country_group"], 9), r["dataset"], r["sample_id"]))

    fields = [
        "sample_id", "strain_or_isolate", "dataset", "country_group", "country_or_region",
        "host", "source", "collection_year", "collection_date_or_release", "st", "species",
        "accession_or_run", "biosample", "bioproject", "assembly_contigs", "assembly_n50_bp",
        "assembly_total_bp", "seh_present", "locus_status", "seh_contig", "seh_near_contig_edge",
        "nearest_is3_product", "is3_seh_coordinate_gap_bp", "is3_seh_signed_gap_bp",
        "spacer_length_bp", "spacer_identity_vs_23EV612_pct", "spacer_snps_vs_23EV612", "notes",
    ]
    with OUT_TSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    md_fields = [
        "sample_id", "strain_or_isolate", "country_group", "source", "collection_year",
        "st", "accession_or_run", "assembly_contigs", "assembly_n50_bp", "locus_status",
        "is3_seh_coordinate_gap_bp", "spacer_identity_vs_23EV612_pct",
    ]
    OUT_MD.write_text(markdown_table(rows, md_fields), encoding="utf-8")

    print(f"Wrote {OUT_TSV.relative_to(PROJECT)} ({len(rows)} rows)")
    print(f"Wrote {OUT_MD.relative_to(PROJECT)}")


if __name__ == "__main__":
    main()
