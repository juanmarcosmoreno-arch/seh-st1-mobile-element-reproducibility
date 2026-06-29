#!/usr/bin/env python3
from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
OUT_DIR = PROJECT / "results" / "seh_st1_bovine" / "st2187_comparator"

PANEL = [
    {
        "sample_id": "23EV612",
        "group": "ST1_NZ_reference",
        "st": "1",
        "bakta_tsv": "results/voss_2025_msphere_st1/bakta/23EV612/23EV612.tsv",
        "bakta_fna": "results/voss_2025_msphere_st1/bakta/23EV612/23EV612.fna",
    },
    {
        "sample_id": "cepa_17_barcode01",
        "group": "ST1_Uruguay",
        "st": "1",
        "bakta_tsv": "results/bakta/cepa_17_barcode01/cepa_17_barcode01.tsv",
        "bakta_fna": "results/bakta/cepa_17_barcode01/cepa_17_barcode01.fna",
    },
    {
        "sample_id": "cepa_21_barcode03",
        "group": "ST1_Uruguay",
        "st": "1",
        "bakta_tsv": "results/bakta/cepa_21_barcode03/cepa_21_barcode03.tsv",
        "bakta_fna": "results/bakta/cepa_21_barcode03/cepa_21_barcode03.fna",
    },
    {
        "sample_id": "B1822_S7_L001",
        "group": "ST1_NZ_pilot",
        "st": "1",
        "bakta_tsv": "results/voss_2025_msphere_st1/bakta/phase1_pilot/SRR29759017/SRR29759017.tsv",
        "bakta_fna": "results/voss_2025_msphere_st1/bakta/phase1_pilot/SRR29759017/SRR29759017.fna",
    },
    {
        "sample_id": "B916_S394",
        "group": "ST1_NZ_pilot",
        "st": "1",
        "bakta_tsv": "results/voss_2025_msphere_st1/bakta/phase1_pilot/SRR29759131/SRR29759131.tsv",
        "bakta_fna": "results/voss_2025_msphere_st1/bakta/phase1_pilot/SRR29759131/SRR29759131.fna",
    },
    {
        "sample_id": "cepa_18_barcode02",
        "group": "ST2187_Uruguay",
        "st": "2187",
        "bakta_tsv": "results/bakta/cepa_18_barcode02/cepa_18_barcode02.tsv",
        "bakta_fna": "results/bakta/cepa_18_barcode02/cepa_18_barcode02.fna",
    },
]

IS3_RE = re.compile(r"\bIS3\b|IS3 family transposase", re.I)
SEH_RE = re.compile(r"\bseh\b|staphylococcal enterotoxin type H", re.I)


def read_tsv(path: Path) -> list[dict[str, str]]:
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


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                records[current] = []
            elif current:
                records[current].append(line.upper())
    return {k: "".join(v) for k, v in records.items()}


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i + 80] + "\n")


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")
    return seq.translate(table)[::-1]


def as_int(row: dict[str, str], key: str) -> int:
    return int(row[key])


def label(row: dict[str, str]) -> str:
    return row.get("Gene") or row.get("Product") or row.get("Locus Tag") or "feature"


def is_seh(row: dict[str, str]) -> bool:
    return row.get("Gene", "").lower() == "seh" or bool(SEH_RE.search(row.get("Product", "")))


def is_is3(row: dict[str, str]) -> bool:
    return bool(IS3_RE.search(f"{row.get('Gene', '')} {row.get('Product', '')}"))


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


def best_blast(query: Path, subject: Path) -> dict[str, str] | None:
    fields = [
        "qseqid", "sseqid", "pident", "length", "qlen", "slen", "qcovhsp",
        "sstart", "send", "evalue", "bitscore",
    ]
    cmd = [
        "blastn", "-query", str(query), "-subject", str(subject),
        "-task", "blastn", "-dust", "no",
        "-outfmt", "6 " + " ".join(fields),
    ]
    proc = subprocess.run(cmd, check=True, text=True, capture_output=True)
    hits = [dict(zip(fields, line.split("\t"))) for line in proc.stdout.splitlines()]
    if not hits:
        return None
    return max(hits, key=lambda r: (float(r["bitscore"]), float(r["qcovhsp"]), float(r["pident"])))


def feature_window(features: list[dict[str, str]], contig: str, start: int, end: int) -> list[dict[str, str]]:
    return [
        f for f in features
        if f.get("Sequence Id") == contig and as_int(f, "Stop") >= start and as_int(f, "Start") <= end
    ]


def norm_feature_order(features: list[dict[str, str]], start: int, end: int, reverse: bool) -> list[str]:
    items: list[tuple[int, str]] = []
    for f in features:
        f_start, f_end = as_int(f, "Start"), as_int(f, "Stop")
        if reverse:
            pos = end - f_end + 1
            strand = {"+": "-", "-": "+"}.get(f.get("Strand", ""), f.get("Strand", ""))
        else:
            pos = f_start - start + 1
            strand = f.get("Strand", "")
        tag = "seh" if is_seh(f) else "IS3" if is_is3(f) else label(f)
        items.append((pos, f"{tag}({strand})"))
    return [x[1] for x in sorted(items)]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    module_records: list[tuple[str, str]] = []
    module_plus_records: list[tuple[str, str]] = []
    flank20_records: list[tuple[str, str]] = []
    rows: list[dict[str, str]] = []

    for meta in PANEL:
        sample = meta["sample_id"]
        features = read_tsv(PROJECT / meta["bakta_tsv"])
        contigs = read_fasta(PROJECT / meta["bakta_fna"])
        seh_rows = sorted([f for f in features if is_seh(f)], key=lambda f: (f["Sequence Id"], as_int(f, "Start")))
        if not seh_rows:
            raise SystemExit(f"{sample}: seh not found")
        seh = seh_rows[0]
        contig = seh["Sequence Id"]
        is3_rows = [f for f in features if f["Sequence Id"] == contig and is_is3(f)]
        if not is3_rows:
            raise SystemExit(f"{sample}: IS3 not found on seh contig")
        is3 = min(is3_rows, key=lambda f: abs(signed_gap(seh, f)))
        seq = contigs[contig]

        is3_start, is3_end = as_int(is3, "Start"), as_int(is3, "Stop")
        seh_start, seh_end = as_int(seh, "Start"), as_int(seh, "Stop")
        reverse = is3_start > seh_start
        raw_start = min(is3_start, seh_start)
        raw_end = max(is3_end, seh_end)
        if reverse:
            plus_start = max(1, seh_start - 1000)
            plus_end = is3_end
            module_seq = revcomp(seq[raw_start - 1:raw_end])
            module_plus_seq = revcomp(seq[plus_start - 1:plus_end])
        else:
            plus_start = is3_start
            plus_end = min(len(seq), seh_end + 1000)
            module_seq = seq[raw_start - 1:raw_end]
            module_plus_seq = seq[plus_start - 1:plus_end]

        flank_start = max(1, seh_start - 20_000)
        flank_end = min(len(seq), seh_end + 20_000)
        flank_seq = seq[flank_start - 1:flank_end]
        if seh_start < is3_start:
            flank_seq = revcomp(flank_seq)

        context_features = feature_window(features, contig, flank_start, flank_end)
        external = [
            f for f in context_features
            if not is_seh(f) and not is_is3(f)
        ]
        upstream = [f for f in external if as_int(f, "Stop") < raw_start]
        downstream = [f for f in external if as_int(f, "Start") > raw_end]
        if reverse:
            upstream, downstream = downstream, upstream
            upstream = sorted(upstream, key=lambda f: as_int(f, "Start"))
            downstream = sorted(downstream, key=lambda f: as_int(f, "Start"), reverse=True)
        else:
            upstream = sorted(upstream, key=lambda f: as_int(f, "Start"), reverse=True)
            downstream = sorted(downstream, key=lambda f: as_int(f, "Start"))

        module_records.append((f"{sample}|{meta['group']}|ST{meta['st']}|IS3_spacer_seh|len={len(module_seq)}", module_seq))
        module_plus_records.append((f"{sample}|{meta['group']}|ST{meta['st']}|IS3_spacer_seh_plus1kb|len={len(module_plus_seq)}", module_plus_seq))
        flank20_records.append((f"{sample}|{meta['group']}|ST{meta['st']}|seh_flank20kb_normalized|len={len(flank_seq)}", flank_seq))

        rows.append({
            "sample_id": sample,
            "group": meta["group"],
            "st": meta["st"],
            "contig": contig,
            "seh_start": str(seh_start),
            "seh_end": str(seh_end),
            "seh_strand_raw": seh["Strand"],
            "is3_start": str(is3_start),
            "is3_end": str(is3_end),
            "is3_strand_raw": is3["Strand"],
            "coordinate_gap_bp": str(coord_gap(seh, is3)),
            "signed_coordinate_gap_bp": str(signed_gap(seh, is3)),
            "normalized_orientation": "reverse_complement" if reverse else "as_contig",
            "module_length_bp": str(len(module_seq)),
            "module_plus_1kb_length_bp": str(len(module_plus_seq)),
            "flank20kb_length_bp": str(len(flank_seq)),
            "nearest_external_upstream_5": " | ".join(label(f) for f in upstream[:5]),
            "nearest_external_downstream_5": " | ".join(label(f) for f in downstream[:5]),
            "normalized_feature_order_20kb": " | ".join(norm_feature_order(context_features, flank_start, flank_end, seh_start < is3_start)),
            "bakta_tsv": meta["bakta_tsv"],
        })

    module_fasta = OUT_DIR / "panel_IS3_spacer_seh_modules.fasta"
    module_plus_fasta = OUT_DIR / "panel_IS3_spacer_seh_plus1kb_modules.fasta"
    flank_fasta = OUT_DIR / "panel_seh_flanks_20kb_normalized.fasta"
    write_fasta(module_fasta, module_records)
    write_fasta(module_plus_fasta, module_plus_records)
    write_fasta(flank_fasta, flank20_records)

    synteny_tsv = OUT_DIR / "panel_synteny_context.tsv"
    with synteny_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    ref_module = OUT_DIR / "ref_23EV612_module.fasta"
    ref_plus = OUT_DIR / "ref_23EV612_module_plus1kb.fasta"
    ref_flank = OUT_DIR / "ref_23EV612_flank20kb.fasta"
    write_fasta(ref_module, [module_records[0]])
    write_fasta(ref_plus, [module_plus_records[0]])
    write_fasta(ref_flank, [flank20_records[0]])

    identity_rows: list[dict[str, str]] = []
    for sample_row, module_record, plus_record, flank_record in zip(rows, module_records, module_plus_records, flank20_records):
        sample = sample_row["sample_id"]
        sample_module = OUT_DIR / f"{sample}.module.tmp.fasta"
        sample_plus = OUT_DIR / f"{sample}.module_plus.tmp.fasta"
        sample_flank = OUT_DIR / f"{sample}.flank.tmp.fasta"
        write_fasta(sample_module, [module_record])
        write_fasta(sample_plus, [plus_record])
        write_fasta(sample_flank, [flank_record])
        for assay, query, subject in [
            ("IS3_spacer_seh", ref_module, sample_module),
            ("IS3_spacer_seh_plus1kb", ref_plus, sample_plus),
            ("seh_flank20kb", ref_flank, sample_flank),
        ]:
            hit = best_blast(query, subject)
            identity_rows.append({
                "sample_id": sample,
                "group": sample_row["group"],
                "st": sample_row["st"],
                "assay": assay,
                "pident": "" if hit is None else hit["pident"],
                "aligned_length_bp": "" if hit is None else hit["length"],
                "query_length_bp": "" if hit is None else hit["qlen"],
                "subject_length_bp": "" if hit is None else hit["slen"],
                "query_coverage_pct": "" if hit is None else hit["qcovhsp"],
                "bitscore": "" if hit is None else hit["bitscore"],
            })
        sample_module.unlink(missing_ok=True)
        sample_plus.unlink(missing_ok=True)
        sample_flank.unlink(missing_ok=True)

    identity_tsv = OUT_DIR / "identity_vs_23EV612.tsv"
    with identity_tsv.open("w", newline="") as handle:
        fields = [
            "sample_id", "group", "st", "assay", "pident", "aligned_length_bp",
            "query_length_bp", "subject_length_bp", "query_coverage_pct", "bitscore",
        ]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(identity_rows)

    for path in (ref_module, ref_plus, ref_flank):
        path.unlink(missing_ok=True)

    print(f"Wrote {synteny_tsv.relative_to(PROJECT)}")
    print(f"Wrote {identity_tsv.relative_to(PROJECT)}")
    print(f"Wrote {module_fasta.relative_to(PROJECT)}")
    print(f"Wrote {module_plus_fasta.relative_to(PROJECT)}")
    print(f"Wrote {flank_fasta.relative_to(PROJECT)}")


if __name__ == "__main__":
    main()
