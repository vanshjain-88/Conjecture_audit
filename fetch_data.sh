#!/usr/bin/env bash
# Rebuild every input and BLAST result used in FINDINGS.md from public NCBI sources.
# Needs: bash, wget, curl, python3, ~6 GB disk. Query proteins are in inputs/*queries.faa.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tools data/cache/db results

BLAST_VER=2.17.0
if [ ! -x tools/ncbi-blast-${BLAST_VER}+/bin/tblastn ]; then
  wget -q -P tools https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/${BLAST_VER}/ncbi-blast-${BLAST_VER}+-x64-linux.tar.gz
  tar -xzf tools/ncbi-blast-${BLAST_VER}+-x64-linux.tar.gz -C tools
fi
B=tools/ncbi-blast-${BLAST_VER}+/bin
THREADS=${THREADS:-32}

# Transcriptome shotgun assemblies: Bombina outgroup + six spadefoot/megophryid lineages.
for p in GJVZ01 GKIA01 GHBO01 GHBH01 GEGK01 GEGL01 GHWT01; do
  f=data/cache/$p.fsa_nt.gz
  if [ ! -s "$f" ]; then
    for srv in wgs01 wgs02 wgs03 wgs04; do
      wget -q "https://sra-download.ncbi.nlm.nih.gov/traces/$srv/wgs_aux/${p:0:2}/${p:2:2}/$p/$p.1.fsa_nt.gz" -O "$f" && break || rm -f "$f"
    done
  fi
  [ -f data/cache/db/$p.nsq ] || gunzip -c "$f" | $B/makeblastdb -dbtype nucl -parse_seqids -out data/cache/db/$p -title $p >/dev/null
  $B/tblastn -query inputs/queries.faa -db data/cache/db/$p -evalue 1e-5 -num_threads "$THREADS" \
    -max_target_seqs 50 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen" \
    > results/tblastn_$p.tsv
done

# Ascaphus truei RefSeq proteome for reciprocal searches.
A=GCF_040206685.1_aAscTru1.hap1
[ -s data/cache/ascaphus_protein.faa ] || {
  wget -q https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/040/206/685/$A/${A}_protein.faa.gz -O data/cache/ascaphus_protein.faa.gz
  gunzip -kf data/cache/ascaphus_protein.faa.gz
}
[ -f data/cache/db/ascaphus_prot.pin ] || $B/makeblastdb -dbtype prot -in data/cache/ascaphus_protein.faa -out data/cache/db/ascaphus_prot >/dev/null

# Spadefoot genomes: Spea bombifrons and Pelobates fuscus.
declare -A GENOME=(
  [GCF_027358695.1]=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/358/695/GCF_027358695.1_aSpeBom1.2.pri/GCF_027358695.1_aSpeBom1.2.pri_genomic.fna.gz
  [GCF_036172605.1]=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/036/172/605/GCF_036172605.1_aPelFus1.pri/GCF_036172605.1_aPelFus1.pri_genomic.fna.gz
)
for n in "${!GENOME[@]}"; do
  [ -s data/cache/$n.fna.gz ] || wget -q "${GENOME[$n]}" -O data/cache/$n.fna.gz
  [ -f data/cache/db/$n.nal ] || [ -f data/cache/db/$n.nsq ] || gunzip -c data/cache/$n.fna.gz | \
    $B/makeblastdb -dbtype nucl -parse_seqids -out data/cache/db/$n -title $n -max_file_sz 4GB >/dev/null
  $B/tblastn -query inputs/genome_queries.faa -db data/cache/db/$n -evalue 1e-5 -num_threads "$THREADS" \
    -max_target_seqs 20 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen" \
    > results/genome_tblastn_$n.tsv
done

python3 summarize.py
python3 reciprocal.py > /dev/null
for n in GCF_027358695.1 GCF_036172605.1; do python3 genome_rbh.py $n > results/genome_rbh_$n.stdout; done
echo "done: see results/"
