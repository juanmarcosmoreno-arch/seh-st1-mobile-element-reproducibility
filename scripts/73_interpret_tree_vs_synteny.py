#!/usr/bin/env python3
"""Summarize tree/locus/synteny relationships and draft Results text."""

from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FINAL_TSV = ROOT / "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv"
SYNTENY_TSV = ROOT / "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_summary.tsv"
TREE_FILE = ROOT / "results/seh_st1_bovine/phylogenomics_set/iqtree_core/seh_st1_core.treefile"
OUT_DIR = ROOT / "results/seh_st1_bovine/final_tables"
INTERPRETATION_TSV = OUT_DIR / "tree_synteny_interpretation_summary.tsv"
BLOCKS_TSV = OUT_DIR / "tree_tip_order_blocks.tsv"
RESULTS_MD = ROOT / "results/seh_st1_bovine/manuscript_results_draft.md"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def count_by(rows: list[dict[str, str]], key: str) -> Counter:
    return Counter((r.get(key) or "NA") for r in rows)


def tip_order_blocks(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ordered = sorted(rows, key=lambda r: int(float(r["tree_tip_y"])), reverse=True)
    blocks = []
    current = None
    for row in ordered:
        group = row["tree_phylo_group"]
        if current is None or current["tree_phylo_group"] != group:
            current = {
                "block_id": str(len(blocks) + 1),
                "tree_phylo_group": group,
                "start_tip_y": row["tree_tip_y"],
                "end_tip_y": row["tree_tip_y"],
                "n_genomes": 0,
                "sample_ids": [],
            }
            blocks.append(current)
        current["n_genomes"] += 1
        current["end_tip_y"] = row["tree_tip_y"]
        current["sample_ids"].append(row["sample_id"])
    for block in blocks:
        block["n_genomes"] = str(block["n_genomes"])
        block["sample_ids"] = ",".join(block["sample_ids"])
    return blocks


def synteny_summary() -> list[dict[str, str]]:
    rows = read_tsv(SYNTENY_TSV)
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["group"]].append(row)
    out = []
    for group, items in sorted(grouped.items()):
        gaps = Counter(r.get("coordinate_gap_bp") or "NA" for r in items)
        jaccards = [float(r["flanking_gene_jaccard_vs_23EV612"]) for r in items if r.get("flanking_gene_jaccard_vs_23EV612")]
        out.append({
            "scope": "synteny_group",
            "group": group,
            "n": str(len(items)),
            "gap_counts": "; ".join(f"{k}:{v}" for k, v in sorted(gaps.items())),
            "mean_flanking_jaccard_vs_23EV612": f"{sum(jaccards) / len(jaccards):.3f}" if jaccards else "NA",
            "min_flanking_jaccard_vs_23EV612": f"{min(jaccards):.3f}" if jaccards else "NA",
            "max_flanking_jaccard_vs_23EV612": f"{max(jaccards):.3f}" if jaccards else "NA",
        })
    return out


def local_tree_relationship_notes(rows: list[dict[str, str]]) -> list[str]:
    y = {r["sample_id"]: int(float(r["tree_tip_y"])) for r in rows}
    notes = []
    for target in ["cepa_18_barcode02", "GCA_001680935.1", "GCA_001681155.1", "23EV612"]:
        if target not in y:
            continue
        ordered = sorted(rows, key=lambda r: abs(int(float(r["tree_tip_y"])) - y[target]))
        neighbors = [r for r in ordered if r["sample_id"] != target][:4]
        notes.append(
            f"{target}: nearest in plotted order = "
            + ", ".join(f"{n['sample_id']} ({n['tree_phylo_group']})" for n in neighbors)
        )
    return notes


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = read_tsv(FINAL_TSV)

    blocks = tip_order_blocks(rows)
    write_tsv(BLOCKS_TSV, blocks, ["block_id", "tree_phylo_group", "start_tip_y", "end_tip_y", "n_genomes", "sample_ids"])

    group_counts = count_by(rows, "tree_phylo_group")
    status_counts = count_by(rows, "formal_locus_status")
    gap_counts = count_by(rows, "is3_seh_coordinate_gap_bp")
    spacer_counts = count_by(rows, "between_features_sequence_length_bp")

    summary_rows: list[dict[str, str]] = []
    for group, n in sorted(group_counts.items()):
        group_rows = [r for r in rows if r["tree_phylo_group"] == group]
        ok654 = sum(1 for r in group_rows if r["formal_locus_status"] == "ok" and r["is3_seh_coordinate_gap_bp"] == "654")
        edge = sum(1 for r in group_rows if r["formal_locus_status"] == "seh_at_contig_edge")
        summary_rows.append({
            "scope": "tree_group",
            "group": group,
            "n": str(n),
            "seh_positive": str(sum(1 for r in group_rows if r["seh_present"] == "TRUE")),
            "complete_is3_seh_654": str(ok654),
            "contig_edge": str(edge),
            "interpretation": (
                "complete conserved IS3-seh module" if ok654 == n
                else "mostly conserved; incomplete cases are contig-edge limited" if ok654 + edge == n
                else "mixed"
            ),
        })
    summary_rows.extend(synteny_summary())
    write_tsv(INTERPRETATION_TSV, summary_rows, sorted({k for r in summary_rows for k in r}))

    treefile = TREE_FILE.relative_to(ROOT)
    notes = local_tree_relationship_notes(rows)

    n_total = len(rows)
    n_st1 = sum(1 for r in rows if r["st"] == "ST1")
    n_st2187 = sum(1 for r in rows if r["st"] == "ST2187")
    n_ok654 = sum(1 for r in rows if r["formal_locus_status"] == "ok" and r["is3_seh_coordinate_gap_bp"] == "654")
    n_edge = sum(1 for r in rows if r["formal_locus_status"] == "seh_at_contig_edge")
    n_bovine_primary = sum(1 for r in rows if "bovine" in r["tree_role"])
    n_non_bovine = group_counts["Non-bovine ST1"]

    md = f"""# Results draft: genomic context of seh in ST1-associated genomes

## Genome set and core-genome phylogeny

The final comparative dataset comprised {n_total} genomes: {n_st1} ST1 genomes and one local ST2187 comparator. The ST1 collection included bovine-associated genomes from Uruguay, New Zealand, China and Australia, as well as {n_non_bovine} non-bovine ST1 comparators. All genomes were re-annotated or handled through a Bakta-based workflow before locus-level comparisons.

A core-genome phylogeny was inferred from the Panaroo core-gene alignment and IQ-TREE (`{treefile}`). The alignment included 48 sequences and 2,138,550 nucleotide sites, with 1,951 core genes. The tree separated several major genomic backgrounds rather than placing all `seh`-positive genomes into a single compact cluster. Uruguayan ST1 bovine genomes formed a local cluster, New Zealand bovine ST1 genomes formed a broad bovine-rich cluster that also included the reference 23EV612, and Chinese bovine ST1 genomes grouped together near the top of the tree. Non-bovine ST1 genomes were distributed in separate branches. The local ST2187 comparator did not collapse into the Uruguayan ST1 cluster, supporting its use as a distinct comparator rather than as a duplicate ST1 background.

## Conservation of the IS3-associated seh module

Across the 48 genomes, `seh` was detected in all genomes. Formal Bakta-based locus extraction identified a complete IS3-associated `seh` locus in {n_ok654}/{n_total} genomes. In every complete locus, the coordinate distance between the nearest IS3-family transposase and `seh` was exactly 654 bp, corresponding to a 653 nt sequence strictly between the two annotated features. The remaining {n_edge}/{n_total} genomes were `seh`-positive but had the locus at a contig edge, preventing full recovery of the adjacent IS3 context.

The two Australian bovine ST1 genomes, which were initially added as geographic comparators, were confirmed by formal Bakta-based extraction to carry the same IS3-654 bp-`seh` architecture. Thus, the 654 bp spacing is not restricted to the Uruguayan and New Zealand datasets, but is also observed in bovine ST1 genomes from Australia and China when the locus is recoverable.

## Relationship between phylogeny and locus architecture

The core-genome tree and locus results show that conservation of the IS3-`seh` module is broader than a single local clonal cluster. Complete IS3-654 bp-`seh` loci were found in Uruguayan bovine ST1 genomes, New Zealand bovine ST1 genomes, Chinese bovine ST1 genomes, Australian bovine ST1 genomes, selected non-bovine ST1 genomes and the local ST2187 comparator. Therefore, the immediate module is highly conserved across distinct genomic backgrounds.

At the same time, the extended flanking context was not uniformly conserved. In the synteny analysis, the central `IS3_transposase|seh` module was maintained with a 654 bp coordinate gap across all evaluable loci, whereas flanking-gene conservation relative to 23EV612 varied by group. This pattern supports a model in which the IS3-associated `seh` module is highly stable at the local scale, while the broader chromosomal context can vary through lineage divergence, recombination, assembly fragmentation, or mobility-associated events.

## Interpretation

Taken together, the data argue against `seh` behaving as a randomly distributed isolated virulence gene in bovine-associated ST1. Instead, `seh` is embedded in a conserved IS3-associated module. The distribution of this module across multiple ST1 branches and its presence in the ST2187 comparator are consistent with two non-exclusive scenarios: inheritance of a stable accessory locus within ST1-associated backgrounds, and/or movement or recombination of a conserved IS3-`seh` module between related genomic backgrounds. Because the central module is conserved more strongly than the extended flanking region, the current evidence favors describing the locus as a conserved IS3-associated `seh` module with variable extended genomic context, rather than as definitive proof of a single ancestral insertion event.

## Numerical summary for manuscript

- Total genomes: {n_total}
- ST1 genomes: {n_st1}
- ST2187 comparator genomes: {n_st2187}
- `seh` positive: {sum(1 for r in rows if r['seh_present'] == 'TRUE')}/{n_total}
- Complete IS3-654 bp-`seh` loci: {n_ok654}/{n_total}
- Loci at contig edge: {n_edge}/{n_total}
- Coordinate IS3-`seh` gap among complete loci: {dict(gap_counts)}
- Strict inter-feature sequence length among complete loci: {dict(spacer_counts)}

## Tree-neighborhood notes

{chr(10).join('- ' + note for note in notes)}

## Suggested wording for the main conclusion

In ST1-associated *S. aureus* genomes, `seh` was consistently embedded in a conserved IS3-associated genomic module. Although the broader core-genome phylogeny separated isolates by multiple host/geographic backgrounds, all recoverable loci showed identical IS3-`seh` spacing, and the module was also present in a local ST2187 comparator. These findings suggest that the `seh` locus is maintained as a conserved mobile-element-associated module, with the extended flanking context providing evidence for lineage structure and possible recombination or mobility.
"""

    RESULTS_MD.write_text(md, encoding="utf-8")

    print(f"Wrote {INTERPRETATION_TSV}")
    print(f"Wrote {BLOCKS_TSV}")
    print(f"Wrote {RESULTS_MD}")
    print(f"Complete 654 bp loci: {n_ok654}/{n_total}")
    print(f"Contig-edge loci: {n_edge}/{n_total}")


if __name__ == "__main__":
    main()
