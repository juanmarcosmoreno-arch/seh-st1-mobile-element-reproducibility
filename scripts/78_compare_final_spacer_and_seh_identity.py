#!/usr/bin/env python3
"""Compare final complete IS3-seh spacers and seh sequences against 23EV612."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path("/Users/juanmoreno/Documents/R/GridION")
FINAL_TABLE = ROOT / "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv"
OUT_DIR = ROOT / "results/seh_st1_bovine/final_tables"
REF = "23EV612"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    current = ""
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                seqs[current] = []
            elif current:
                seqs[current].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
    return seq.translate(table)[::-1].upper()


def extract(seq: str, start: int, end: int) -> str:
    lo = min(start, end)
    hi = max(start, end)
    return seq[lo - 1:hi].upper()


def spacer_coords(row: dict[str, str]) -> tuple[int, int]:
    seh_start = int(row["seh_start"])
    seh_end = int(row["seh_end"])
    is3_start = int(row["nearest_is3_start"])
    is3_end = int(row["nearest_is3_end"])
    left_end = min(seh_start, seh_end, is3_start, is3_end)
    # Easier and explicit: choose interval strictly between the two features.
    starts_ends = sorted([(min(seh_start, seh_end), max(seh_start, seh_end)), (min(is3_start, is3_end), max(is3_start, is3_end))])
    first = starts_ends[0]
    second = starts_ends[1]
    return first[1] + 1, second[0] - 1


def compare(query: str, reference: str) -> dict[str, object]:
    # The loci compared here are same-length feature/spacer extractions, so a
    # direct ungapped comparison is appropriate and keeps the result auditable.
    candidates = [("same_as_fasta", query.upper()), ("reverse_complement", revcomp(query))]
    best: dict[str, object] | None = None
    for orientation, seq in candidates:
        aln_len = min(len(seq), len(reference))
        matches = sum(1 for i in range(aln_len) if seq[i] == reference[i])
        mismatches = aln_len - matches
        indels = abs(len(seq) - len(reference))
        denom = max(len(seq), len(reference), 1)
        pident = 100 * matches / denom
        qcov = 100 * aln_len / max(len(seq), 1)
        rec: dict[str, object] = {
            "best_orientation_vs_23EV612": orientation,
            "pident_vs_23EV612": f"{pident:.3f}",
            "alignment_length": aln_len,
            "query_length": len(seq),
            "reference_length": len(reference),
            "query_coverage_pct": f"{qcov:.3f}",
            "matches": matches,
            "mismatches": mismatches,
            "indels": indels,
            "identical_to_23EV612": "TRUE" if mismatches == 0 and indels == 0 else "FALSE",
        }
        if best is None or float(rec["pident_vs_23EV612"]) > float(best["pident_vs_23EV612"]):
            best = rec
    assert best is not None
    return best


def main() -> None:
    rows = [r for r in read_tsv(FINAL_TABLE) if r["formal_locus_status"] == "ok"]
    if len(rows) != 46:
        raise SystemExit(f"Expected 46 complete loci, found {len(rows)}")

    seqs_by_sample: dict[str, dict[str, str]] = {}
    spacer_by_sample: dict[str, str] = {}
    seh_by_sample: dict[str, str] = {}

    for row in rows:
        sample = row["sample_id"]
        fasta = ROOT / row["bakta_tsv"]
        fasta = fasta.with_suffix(".fna")
        contig = row["seh_contig"]
        contigs = read_fasta(fasta)
        contig_seq = contigs[contig]

        s_start, s_end = spacer_coords(row)
        spacer = extract(contig_seq, s_start, s_end)
        seh = extract(contig_seq, int(row["seh_start"]), int(row["seh_end"]))
        spacer_by_sample[sample] = spacer
        seh_by_sample[sample] = seh

    ref_spacer = spacer_by_sample[REF]
    ref_seh = seh_by_sample[REF]

    out_rows: list[dict[str, object]] = []
    fasta_rows: list[tuple[str, str, str]] = []
    for row in rows:
        sample = row["sample_id"]
        meta = {
            "sample_id": sample,
            "accession": row["accession"],
            "analysis_group": row["analysis_group"],
            "tree_phylo_group": row["tree_phylo_group"],
            "st": row["st"],
            "country": row["country"],
            "source": row["source"],
            "coordinate_gap_bp": row["is3_seh_coordinate_gap_bp"],
            "between_features_sequence_length_bp": row["between_features_sequence_length_bp"],
        }
        for feature, seq, ref_seq in [
            ("spacer", spacer_by_sample[sample], ref_spacer),
            ("seh", seh_by_sample[sample], ref_seh),
        ]:
            comp = compare(seq, ref_seq)
            out_rows.append({**meta, "feature": feature, **comp})
            fasta_rows.append((sample, feature, seq))

    fields = [
        "sample_id", "accession", "analysis_group", "tree_phylo_group", "st",
        "country", "source", "feature", "coordinate_gap_bp",
        "between_features_sequence_length_bp", "best_orientation_vs_23EV612",
        "pident_vs_23EV612", "alignment_length", "query_length",
        "reference_length", "query_coverage_pct", "matches", "mismatches",
        "indels", "identical_to_23EV612",
    ]
    out_path = OUT_DIR / "final_spacer_seh_identity_vs_23EV612.tsv"
    write_tsv(out_path, out_rows, fields)

    fasta_path = OUT_DIR / "final_spacer_seh_sequences.fasta"
    with fasta_path.open("w", encoding="utf-8") as handle:
        for sample, feature, seq in fasta_rows:
            handle.write(f">{sample}|{feature}|length={len(seq)}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i+80] + "\n")

    # Compact summary for manuscript numbers.
    summary_rows: list[dict[str, object]] = []
    for feature in ["spacer", "seh"]:
        vals = [float(r["pident_vs_23EV612"]) for r in out_rows if r["feature"] == feature]
        identical = sum(1 for r in out_rows if r["feature"] == feature and r["identical_to_23EV612"] == "TRUE")
        lengths = sorted({int(r["query_length"]) for r in out_rows if r["feature"] == feature})
        summary_rows.append({
            "feature": feature,
            "n": len(vals),
            "query_lengths_bp": ",".join(map(str, lengths)),
            "mean_pident_vs_23EV612": f"{sum(vals) / len(vals):.3f}",
            "min_pident_vs_23EV612": f"{min(vals):.3f}",
            "max_pident_vs_23EV612": f"{max(vals):.3f}",
            "n_identical_to_23EV612": identical,
        })
    summary_path = OUT_DIR / "final_spacer_seh_identity_summary_vs_23EV612.tsv"
    write_tsv(summary_path, summary_rows, list(summary_rows[0].keys()))

    print(f"Wrote {out_path}")
    print(f"Wrote {summary_path}")
    print(f"Wrote {fasta_path}")


if __name__ == "__main__":
    main()
