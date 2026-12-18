# Independent check of Claude Conjecture #229

**Conjecture:** "Spadefoots and mustache toads may have lost BRCA1, a DNA repair gene essential in mice"
(https://conjectures.claude.com/genome-gazing/229, Catalog I: Genome Gazing, published 17 Dec 2026).

**Verdict: supported, with one addition.** Independent methods confirm that BRCA1 is absent.
But BRCA1 is not lost on its own. Its conserved neighbouring genes, including the broadly
expressed autophagy receptor **NBR1**, are missing from the same chromosomal segment. In both
chromosome-level genomes, the genes on either side of that segment are joined directly with no
assembly gap. This points to a deletion of a multi-gene block, which the conjecture page does
not mention. It changes how the BRCA1 loss should be interpreted.

Computational checks only. Not experimental validation.

## What was checked, and how it differs from the conjecture's methods

The conjecture used custom programs: 7-residue peptide matching in RNA contigs, and a custom
Smith-Waterman / profile search of genomes. This check uses different, standard tools:

1. **NCBI's own gene annotation** (RefSeq, Eukaryotic Genome Annotation Pipeline) for
   *Spea bombifrons* (GCF_027358695.1) and *Pelobates fuscus* (GCF_036172605.1).
2. **tblastn + reciprocal best hit** (BLAST+ 2.17.0) against six transcriptome shotgun
   assemblies (TSA) from the claimed lineages, plus an outgroup frog that has BRCA1.
3. **Whole-genome tblastn + locus-level reciprocal best hit** against both genomes, with
   paralogs included as decoys and every hit locus searched back against the full
   *Ascaphus truei* RefSeq proteome (52,103 proteins).
4. **Synteny and assembly-gap inspection** of the region where BRCA1 should sit.

Controls: an outgroup positive control (*Bombina pachypus* TSA GJVZ01); flanking and DNA-repair
genes as positive controls; shuffled BRCA1 and NBR1 proteins (seed 229) as negative controls.

## Results

### 1. NCBI annotation agrees with the conjecture
| Gene | *Spea bombifrons* | *Pelobates fuscus* | *Ascaphus* / *Xenopus* (controls) |
|---|---|---|---|
| BRCA1 | absent | absent | present |
| BARD1 | absent | present | present |
| PALB2, TOPBP1, BRCA2, TP53BP1 (53BP1), RNF168 | present | present | present |

No BRCA1 appears under `LOC` placeholder names either. The BARD1 pattern matches the conjecture
exactly: kept in European spadefoots, missing in American spadefoots.

### 2. The neighbouring genes are missing too (not mentioned on the conjecture page)
In humans (17q21.31), BRCA1 sits in the block
`IFI35 – VAT1 – RND2 – BRCA1 – NBR1 – TMEM106A – ARL4D – DHX8 – ETV4 – MEOX1 – SOST`.
In the outgroup frog *Ascaphus* (NC_134505.1) the same genes share one chromosome, in the
local order `RND2 – VAT1 – IFI35 – NBR1 – BRCA1 – … – ARL4D – DHX8 – ETV4 – MEOX1 – SOST`.
Neither spadefoot annotation contains VAT1, RND2, NBR1, TMEM106A, ARL4D, ETV4, MEOX1 or SOST.
Their paralogs elsewhere in the genome (VAT1L, ETV1/5, MEOX2, SOSTDC1) are present.

**Gap-free junctions** (feature tables in `inputs/spea.ft`, `inputs/pfus22.ft`, `inputs/pfus23.ft`):
- *S. bombifrons* NC_071099.1: IFI35 (6.67–6.77 Mb) sits next to DHX8 (6.47–6.58 Mb) with
  no N-gap between them. In *Ascaphus*, the IFI35–DHX8 interval spans about 3.5 Mb and
  contains NBR1, BRCA1 and ARL4D.
- *P. fuscus* NC_086322.1: IFI35 runs directly into EZH1, a gene that lies beyond the far end
  of the block. The 1 Mb window has zero N bases. DHX8 sits elsewhere (NC_086323.1) as a short
  locus of about 5 kb.

### 3. Whole-genome search: no BRCA1 or NBR1 anywhere
`results/genome_rbh_*.tsv`. For both genomes, no forward hit at e ≤ 1e-10 for **BRCA1** or
**NBR1**, or for the shuffled controls. Hits for VAT1, RND2, ARL4D, MEOX1 and SOST all
reciprocal-map to paralogs (VAT1L/PTGR3, RhoE/RhoB/RhoG, ARL4A/ARL4C, Hox genes, SOSTDC1).
No true ortholog of any block gene was found. Positive controls PALB2 and TOPBP1 are recovered
as reciprocal best hits in both genomes, and DHX8 and IFI35 in at least one locus each.

### 4. RNA: NBR1 is not expressed in any of the six lineages
`results/detection_table.tsv`, `results/reciprocal_best_hits.tsv`. Reciprocal-confirmed detections:

| Gene | *Bombina* (outgroup) | *Spea mult.* | *Scaphiopus* | *Pelobates cult.* | *Leptobrachium* | *Megophrys* | *Scutiger* |
|---|---|---|---|---|---|---|---|
| BRCA1 | yes | – | – | – | – | – | – |
| NBR1 | yes (100% cov.) | – | – | – | – | – | – |
| RND2, ARL4D, SOST | yes | – | – | – | – | – | – |
| VAT1 | yes | yes (partial) | – | – | – | – | – |
| DHX8 (flanking control) | yes | yes | yes | yes | yes (DHX8-like) | yes | yes |
| IFI35 | yes | yes | paralog only (NMI) | yes | yes | yes | yes |
| PALB2 | yes | yes | yes | not confirmed | yes | yes | yes |
| TOPBP1, ACTB, GAPDH (forward search only) | yes | yes | yes | yes | yes | yes | yes |
| shuffled BRCA1 / NBR1 | – | – | – | – | – | – | – |

NBR1 is expressed in almost every tissue in vertebrates, so its absence from six independent
transcriptomes is strong evidence that the gene itself is gone. Absent tissue sampling is not
a sufficient explanation.

## Why this matters for the conjecture
- The core claim (BRCA1 is absent) holds up under independent methods.
- The loss appears to be part of a **segmental deletion** that also removed NBR1, RND2 and
  ARL4D, and probably SOST and MEOX1. That raises points the conjecture should address:
  - BRCA1 loss may be a passive by-product of losing the block, not a loss specific to BRCA1.
  - Loss of NBR1, a conserved selective-autophagy receptor, is itself a notable claim.
  - The conjecture treats the three lineages as independent losses ("all three lineages may
    have lost BRCA1"). The breakpoints differ (IFI35–DHX8 in *Spea*, IFI35–EZH1 in
    *Pelobates*), which is compatible with independent or later-modified deletions. Mapping
    breakpoints in *Leptobrachium* would test this.

## Caveats
- **VAT1 inconsistency:** the *Spea multiplicata* transcriptome has three partial contigs
  (about 183 aa, 75–80% identity) that reciprocal-map to VAT1, but no VAT1 ortholog was found
  in the *S. bombifrons* genome. This could be an assembly omission, a real difference
  between species, or contamination. It does not affect BRCA1 or NBR1.
- The block boundaries are inferred from annotation, homology and synteny. They have not
  been checked against raw long reads spanning the junctions; that is the next test.
- Short or weakly conserved queries (MEOX1 homeobox, SOST, RPL27, IFI35) give weak tests.
- Transcriptome absence only counts alongside the genome evidence, not on its own.
- Literature novelty of the NBR1 / block loss was not searched.

## Reproduce
All inputs are public (NCBI E-utilities, NCBI FTP, sra-download TSA). `./fetch_data.sh`
downloads everything (about 6 GB), rebuilds the BLAST databases and reruns every step. Scripts:
`summarize.py` (TSA detection table), `reciprocal.py` (TSA reciprocal best hit),
`genome_rbh.py <assembly>` (genome locus reciprocal best hit). Raw BLAST outputs are in `results/`.
