#!/usr/bin/env python3
from __future__ import annotations

import csv
import re
import subprocess
import tempfile
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
MLST = PROJECT / "results" / "mlst" / "mlst_summary.tsv"
REF_FLANKS = PROJECT / "results" / "seh_st1_bovine" / "flanks" / "seh_flanks_20kb.fasta"
REF_SPACERS = PROJECT / "results" / "seh_st1_bovine" / "flanks" / "is3_seh_between_features.fasta"
OUT_DIR = PROJECT / "results" / "seh_st1_bovine" / "local_nonst1_aureus_controls"

IS3_RE = re.compile(r"\bIS3\b|IS3 family transposase", re.I)
SEH_RE = re.compile(r"\bseh\b|staphylococcal enterotoxin type H", re.I)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header = line[1:]
                seq = []
            else:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i + 80] + "\n")


def pick_record(path: Path, sample_id: str) -> tuple[str, str]:
    for header, seq in read_fasta(path):
        if header.startswith(sample_id + "|"):
            return header, seq
    raise SystemExit(f"Missing reference record for {sample_id} in {path}")


def bakta_rows(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    header: list[str] | None = None
    with path.open() as handle:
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
            vals.extend([""] * (len(header) - len(vals)))
            rows.append(dict(zip(header, vals)))
    return rows


def as_int(row: dict[str, str], key: str) -> int:
    return int(row[key])


def coord_gap(a: dict[str, str], b: dict[str, str]) -> int:
    a_start, a_end = as_int(a, "Start"), as_int(a, "Stop")
    b_start, b_end = as_int(b, "Start"), as_int(b, "Stop")
    if a_end < b_start:
        return b_start - a_end
    if b_end < a_start:
        return a_start - b_end
    return 0


def signed_gap(seh: dict[str, str], other: dict[str, str]) -> int:
    seh_mid = (as_int(seh, "Start") + as_int(seh, "Stop")) / 2
    other_mid = (as_int(other, "Start") + as_int(other, "Stop")) / 2
    return (-1 if other_mid < seh_mid else 1) * coord_gap(seh, other)


def run_blast(query: Path, subject: Path) -> list[dict[str, str]]:
    fields = [
        "qseqid", "sseqid", "pident", "length", "qlen", "qcovhsp",
        "sstart", "send", "evalue", "bitscore",
    ]
    cmd = [
        "blastn", "-query", str(query), "-subject", str(subject),
        "-task", "blastn", "-dust", "no",
        "-outfmt", "6 " + " ".join(fields),
    ]
    proc = subprocess.run(cmd, check=True, text=True, capture_output=True)
    return [dict(zip(fields, line.split("\t"))) for line in proc.stdout.splitlines()]


def best_hit(rows: list[dict[str, str]]) -> dict[str, str] | None:
    if not rows:
        return None
    return max(rows, key=lambda r: (float(r["bitscore"]), float(r["qcovhsp"]), float(r["pident"])))


def hit_value(hit: dict[str, str] | None, key: str) -> str:
    return "" if hit is None else hit[key]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with MLST.open(newline="") as handle:
        mlst_rows = list(csv.DictReader(handle, delimiter="\t"))

    aureus = [r for r in mlst_rows if r["species_wgs"] == "Staphylococcus aureus"]
    nonst1 = [r for r in aureus if r["st"] != "1"]

    flank_header, flank_seq = pick_record(REF_FLANKS, "23EV612")
    spacer_header, spacer_seq = pick_record(REF_SPACERS, "23EV612")
    query_dir = OUT_DIR / "queries"
    query_dir.mkdir(exist_ok=True)
    flank_query = query_dir / "23EV612_seh_flank_20kb.fasta"
    spacer_query = query_dir / "23EV612_is3_seh_spacer.fasta"
    write_fasta(flank_query, [("23EV612_seh_flank_20kb|" + flank_header, flank_seq)])
    write_fasta(spacer_query, [("23EV612_is3_seh_spacer|" + spacer_header, spacer_seq)])

    rows: list[dict[str, str]] = []
    raw_hits: list[dict[str, str]] = []
    for meta in nonst1:
        sample = meta["sample"]
        bakta = PROJECT / "results" / "bakta" / sample / f"{sample}.tsv"
        features = bakta_rows(bakta)
        seh_rows = [
            f for f in features
            if f.get("Gene", "").lower() == "seh" or SEH_RE.search(f.get("Product", ""))
        ]
        seh = sorted(seh_rows, key=lambda f: (f["Sequence Id"], as_int(f, "Start")))[0] if seh_rows else None
        nearest_is3: dict[str, str] | None = None
        if seh is not None:
            is3_rows = [
                f for f in features
                if f["Sequence Id"] == seh["Sequence Id"]
                and IS3_RE.search(f"{f.get('Gene', '')} {f.get('Product', '')}")
            ]
            if is3_rows:
                nearest_is3 = min(is3_rows, key=lambda f: abs(signed_gap(seh, f)))

        fasta = Path(meta["fasta"])
        for assay, query in [("is3_seh_spacer", spacer_query), ("st1_20kb_flank", flank_query)]:
            hits = run_blast(query, fasta)
            for hit in hits:
                raw_hits.append({"sample_id": sample, "assay": assay, **hit})
            if assay == "is3_seh_spacer":
                spacer = best_hit(hits)
            else:
                flank = best_hit(hits)

        spacer_like = bool(spacer and float(spacer["pident"]) >= 95 and float(spacer["qcovhsp"]) >= 80)
        flank_like = bool(flank and float(flank["pident"]) >= 95 and float(flank["qcovhsp"]) >= 50)
        if seh is None:
            interpretation = "seh_absent"
        elif nearest_is3 and coord_gap(seh, nearest_is3) == 654:
            interpretation = "seh_present_with_654bp_is3_gap"
        elif spacer_like or flank_like:
            interpretation = "seh_present_with_st1_like_blast_context"
        else:
            interpretation = "seh_present_different_or_unresolved_context"

        rows.append({
            "sample_id": sample,
            "strain": meta["strain"],
            "barcode": meta["barcode"],
            "species": meta["species_wgs"],
            "st": meta["st"],
            "mlst_quality": meta["mlst_quality"],
            "seh_present": "TRUE" if seh is not None else "FALSE",
            "seh_contig": "" if seh is None else seh["Sequence Id"],
            "seh_start": "" if seh is None else seh["Start"],
            "seh_end": "" if seh is None else seh["Stop"],
            "seh_strand": "" if seh is None else seh["Strand"],
            "nearest_is3_product": "" if nearest_is3 is None else nearest_is3["Product"],
            "nearest_is3_strand": "" if nearest_is3 is None else nearest_is3["Strand"],
            "nearest_is3_coordinate_gap_bp": "" if nearest_is3 is None or seh is None else str(coord_gap(seh, nearest_is3)),
            "nearest_is3_signed_coordinate_gap_bp": "" if nearest_is3 is None or seh is None else str(signed_gap(seh, nearest_is3)),
            "spacer_like_st1": "TRUE" if spacer_like else "FALSE",
            "spacer_pident": hit_value(spacer, "pident"),
            "spacer_qcovhsp": hit_value(spacer, "qcovhsp"),
            "spacer_length": hit_value(spacer, "length"),
            "flank20kb_like_st1": "TRUE" if flank_like else "FALSE",
            "flank20kb_pident": hit_value(flank, "pident"),
            "flank20kb_qcovhsp": hit_value(flank, "qcovhsp"),
            "flank20kb_length": hit_value(flank, "length"),
            "interpretation": interpretation,
            "bakta_tsv": str(bakta.relative_to(PROJECT)),
            "fasta": str(fasta),
        })

    summary = OUT_DIR / "local_nonst1_aureus_seh_context_summary.tsv"
    raw = OUT_DIR / "local_nonst1_aureus_context_blast_hits.tsv"
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    raw_fields = [
        "sample_id", "assay", "qseqid", "sseqid", "pident", "length", "qlen",
        "qcovhsp", "sstart", "send", "evalue", "bitscore",
    ]
    with raw.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=raw_fields)
        writer.writeheader()
        writer.writerows(raw_hits)

    print(f"Local S. aureus: {len(aureus)}")
    print(f"Local S. aureus non-ST1: {len(nonst1)}")
    print(f"seh-positive non-ST1: {sum(1 for r in rows if r['seh_present'] == 'TRUE')}")
    print(f"non-ST1 with 654 bp IS3-seh gap: {sum(1 for r in rows if r['interpretation'] == 'seh_present_with_654bp_is3_gap')}")
    print(f"Wrote {summary.relative_to(PROJECT)}")
    print(f"Wrote {raw.relative_to(PROJECT)}")


if __name__ == "__main__":
    main()
