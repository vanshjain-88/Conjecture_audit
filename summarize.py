"""Summarize tblastn hits of frog query proteins against TSA transcriptomes.

Each contig is assigned to the single query (gene) with the highest summed
bitscore, so paralog hits (e.g. VAT1L vs VAT1) are not double counted.
A gene is "detected" in a transcriptome if at least one contig is assigned to
it with best e-value <= EVALUE and its own best bitscore >= MIN_BITS.
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

EVALUE = 1e-10
MIN_BITS = 50.0

TSA = {
    "GJVZ01": "Bombina pachypus (outgroup, has BRCA1)",
    "GKIA01": "Spea multiplicata (American spadefoot)",
    "GHBO01": "Scaphiopus couchii (American spadefoot)",
    "GHBH01": "Pelobates cultripes (European spadefoot)",
    "GEGK01": "Leptobrachium boringii (mustache toad)",
    "GEGL01": "Megophrys sangzhiensis (megophryid)",
    "GHWT01": "Scutiger cf. sikimmensis (megophryid)",
}

GENES = [
    "BRCA1", "NBR1", "VAT1", "RND2", "ARL4D", "ETV4", "MEOX1", "SOST",
    "BARD1", "PALB2", "TOPBP1", "BRCA2", "TP53BP1",
    "IFI35", "RPL27", "RUNDC1", "AARSD1", "EZH1", "DHX8",
    "ACTB", "GAPDH", "SHUF_BRCA1", "SHUF_NBR1",
]


def summarize(path: Path) -> dict[str, tuple[int, float, float]]:
    """Return gene -> (n_contigs, best_bits, query_coverage) for one TSA."""
    per_pair: dict[tuple[str, str], list] = defaultdict(list)
    for row in csv.reader(path.open(), delimiter="\t"):
        q = row[0].split("|")[0]
        per_pair[(row[1], q)].append(row)

    contig_best: dict[str, tuple[str, float]] = {}
    for (contig, q), rows in per_pair.items():
        total = sum(float(r[9]) for r in rows)
        if contig not in contig_best or total > contig_best[contig][1]:
            contig_best[contig] = (q, total)

    out: dict[str, list] = defaultdict(lambda: [0, 0.0, set(), 0])
    for (contig, q), rows in per_pair.items():
        if contig_best[contig][0] != q:
            continue
        best_e = min(float(r[8]) for r in rows)
        best_b = max(float(r[9]) for r in rows)
        if best_e > EVALUE or best_b < MIN_BITS:
            continue
        rec = out[q]
        rec[0] += 1
        rec[1] = max(rec[1], best_b)
        rec[3] = int(rows[0][10])
        for r in rows:
            a, b = sorted((int(r[4]), int(r[5])))
            rec[2].update(range(a, b + 1))
    return {g: (r[0], r[1], len(r[2]) / r[3] if r[3] else 0.0) for g, r in out.items()}


def main(results_dir: str = "results") -> None:
    res = {p: summarize(Path(results_dir) / f"tblastn_{p}.tsv") for p in TSA}
    header = ["gene"] + list(TSA)
    lines = ["\t".join(header)]
    for g in GENES:
        cells = []
        for p in TSA:
            n, bits, cov = res[p].get(g, (0, 0.0, 0.0))
            cells.append(f"{n}c/{bits:.0f}b/{cov:.0%}" if n else "-")
        lines.append("\t".join([g] + cells))
    text = "\n".join(lines)
    print("legend: contigs / best bitscore / query coverage;  '-' = not detected")
    for p, name in TSA.items():
        print(f"  {p} = {name}")
    print(text)
    (Path(results_dir) / "detection_table.tsv").write_text(text + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
