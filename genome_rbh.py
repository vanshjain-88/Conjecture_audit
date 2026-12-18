"""Locus-level reciprocal-best-hit check of genome tblastn hits.

Forward tblastn HSPs (e <= 1e-10) are clustered into loci (same scaffold,
within 200 kb). For the top loci of each query, the locus DNA is extracted and
blastx-searched against the Ascaphus truei RefSeq proteome. A locus is an
ortholog of the query only if its best reverse hit is the same gene.
"""

from __future__ import annotations

import csv
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).parent
BLAST = ROOT / "tools/ncbi-blast-2.17.0+/bin"
CACHE = ROOT / "data/cache"
RESULTS = ROOT / "results"
GAP = 200_000
TOP_LOCI = 3
GENES = ["BRCA1", "NBR1", "VAT1", "RND2", "ARL4D", "SOST", "MEOX1",
         "IFI35", "DHX8", "RPL27", "EZH1", "PALB2", "TOPBP1", "SHUF_BRCA1", "SHUF_NBR1"]
EXPECT = {"BRCA1": "breast cancer type 1", "NBR1": "next to BRCA1 gene 1",
          "VAT1": "VAT-1 homolog$|VAT-1 homolog ", "RND2": "RhoN|Rho7|RND2",
          "ARL4D": "factor-like protein 4D", "SOST": "^sclerostin$|^sclerostin isoform", "MEOX1": "MOX-1",
          "IFI35": "interferon-induced 35", "DHX8": "helicase DHX8", "RPL27": "eL27",
          "EZH1": "EZH1", "PALB2": "partner and localizer of BRCA2", "TOPBP1": "topoisomerase 2-binding"}


def names() -> dict[str, str]:
    out = {}
    for line in (CACHE / "ascaphus_protein.faa").open():
        if line.startswith(">"):
            acc, _, desc = line[1:].strip().partition(" ")
            out[acc] = desc.replace(" [Ascaphus truei]", "")
    return out


def loci(tsv: Path) -> dict[str, list[tuple[float, str, int, int]]]:
    hsps = defaultdict(list)
    for r in csv.reader(tsv.open(), delimiter="\t"):
        if float(r[8]) <= 1e-10:
            a, b = sorted((int(r[6]), int(r[7])))
            hsps[(r[0].split("|")[0], r[1])].append((a, b, float(r[9])))
    out = defaultdict(list)
    for (q, s), hs in hsps.items():
        hs.sort()
        cur = list(hs[0])
        for a, b, bits in hs[1:]:
            if a - cur[1] <= GAP:
                cur[1] = max(cur[1], b)
                cur[2] += bits
            else:
                out[q].append((cur[2], s, cur[0], cur[1]))
                cur = [a, b, bits]
        out[q].append((cur[2], s, cur[0], cur[1]))
    return {q: sorted(v, reverse=True)[:TOP_LOCI] for q, v in out.items()}


def main(asm: str) -> None:
    nm = names()
    db = CACHE / f"db/{asm}"
    rows = [("query", "scaffold", "start", "end", "fwd_bits", "reverse_best_hit", "rev_bits", "ortholog")]
    for q, lst in loci(RESULTS / f"genome_tblastn_{asm}.tsv").items():
        for fbits, s, a, b in lst:
            lo, hi = max(1, a - 2000), b + 2000
            if hi - lo > 400_000:
                hi = lo + 400_000
            fa = RESULTS / "tmp_locus.fa"
            subprocess.run([BLAST / "blastdbcmd", "-db", db, "-entry", s, "-range", f"{lo}-{hi}",
                            "-out", fa], check=True)
            out = subprocess.run([BLAST / "blastx", "-query", fa, "-db", CACHE / "db/ascaphus_prot",
                                  "-evalue", "1e-5", "-max_target_seqs", "5", "-num_threads", "48",
                                  "-outfmt", "6 sseqid bitscore"], check=True,
                                 capture_output=True, text=True).stdout
            tot = defaultdict(float)
            for line in out.splitlines():
                sid, bits = line.split("\t")
                tot[sid] += float(bits)
            if tot:
                sid = max(tot, key=tot.get)
                rev, rbits = nm.get(sid, sid), tot[sid]
            else:
                rev, rbits = "none", 0.0
            ok = bool(re.search(EXPECT.get(q, "^$"), rev))
            rows.append((q, s, str(a), str(b), f"{fbits:.0f}", rev[:70], f"{rbits:.0f}", "YES" if ok else "no"))
    path = RESULTS / f"genome_rbh_{asm}.tsv"
    with path.open("w") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    order = {g: i for i, g in enumerate(GENES)}
    for r in [rows[0]] + sorted(rows[1:], key=lambda r: (order.get(r[0], 99), -float(r[4]))):
        print("\t".join(r))
    missing = [g for g in GENES if g not in {r[0] for r in rows[1:]}]
    print("no forward hit at e<=1e-10:", ", ".join(missing))


if __name__ == "__main__":
    main(sys.argv[1])
