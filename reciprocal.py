"""Reciprocal-best-hit check for block genes.

For each TSA, take the top contigs assigned to each gene of interest in the
forward tblastn, blastx them against the full Ascaphus truei RefSeq proteome,
and report the gene named by the contig's best reverse hit. A forward hit only
counts as a true ortholog if the reverse best hit is the same gene.
"""

from __future__ import annotations

import csv
import re
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).parent
BLAST = ROOT / "tools/ncbi-blast-2.17.0+/bin"
CACHE = ROOT / "data/cache"
RESULTS = ROOT / "results"
GENES = ["BRCA1", "NBR1", "VAT1", "RND2", "ARL4D", "ETV4", "MEOX1", "SOST", "BARD1",
         "IFI35", "DHX8", "PALB2"]
TSA = ["GJVZ01", "GKIA01", "GHBO01", "GHBH01", "GEGK01", "GEGL01", "GHWT01"]
TOP_N = 3
ACC = re.compile(r"[A-Z]{4}\d{8}\.\d")


def acc_of(seqid: str) -> str:
    m = ACC.search(seqid)
    return m.group(0) if m else seqid


def protein_names() -> dict[str, str]:
    names = {}
    for line in (CACHE / "ascaphus_protein.faa").open():
        if line.startswith(">"):
            acc, _, desc = line[1:].strip().partition(" ")
            names[acc] = re.sub(r"\s*\[Ascaphus truei\]$", "", desc)
    return names


def top_contigs(tsa: str) -> dict[str, list[str]]:
    per_pair: dict[tuple[str, str], float] = defaultdict(float)
    for row in csv.reader((RESULTS / f"tblastn_{tsa}.tsv").open(), delimiter="\t"):
        if float(row[8]) <= 1e-10:
            per_pair[(row[1], row[0].split("|")[0])] += float(row[9])
    best: dict[str, tuple[str, float]] = {}
    for (contig, q), s in per_pair.items():
        if contig not in best or s > best[contig][1]:
            best[contig] = (q, s)
    by_gene: dict[str, list[tuple[float, str]]] = defaultdict(list)
    for contig, (q, s) in best.items():
        by_gene[q].append((s, contig))
    return {g: [c for _, c in sorted(v, reverse=True)[:TOP_N]] for g, v in by_gene.items()}


def main() -> None:
    names = protein_names()
    rows = [("tsa", "forward_gene", "contig", "reverse_best_hit", "bits", "pident")]
    for tsa in TSA:
        tops = top_contigs(tsa)
        ids = [(g, c) for g in GENES for c in tops.get(g, [])]
        if not ids:
            continue
        fa = RESULTS / f"rbh_{tsa}.fa"
        subprocess.run([BLAST / "blastdbcmd", "-db", CACHE / f"db/{tsa}",
                        "-entry", ",".join(c for _, c in ids), "-out", fa], check=True)
        out = subprocess.run([BLAST / "blastx", "-query", fa, "-db", CACHE / "db/ascaphus_prot",
                              "-evalue", "1e-5", "-max_target_seqs", "1", "-num_threads", "32",
                              "-outfmt", "6 qseqid sseqid pident bitscore"],
                             check=True, capture_output=True, text=True).stdout
        rev: dict[str, tuple[str, float, float]] = {}
        for line in out.splitlines():
            q, s, pid, bits = line.split("\t")
            key = acc_of(q)
            if key not in rev or float(bits) > rev[key][1]:
                rev[key] = (s, float(bits), float(pid))
        for g, c in ids:
            key = acc_of(c)
            s, bits, pid = rev.get(key, ("none", 0.0, 0.0))
            rows.append((tsa, g, c, names.get(s, s)[:70], f"{bits:.0f}", f"{pid:.1f}"))
    with (RESULTS / "reciprocal_best_hits.tsv").open("w") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    for r in rows:
        print("\t".join(r))


if __name__ == "__main__":
    main()
