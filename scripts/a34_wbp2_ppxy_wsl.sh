#!/bin/bash
# a34 (WSL). WBP2 en los ensamblajes de Lamini sin anotacion RefSeq (bases blast del OE1, solo lectura).
#   blast:    blastn 2.16.0 (megablast) del locus de WBP2 de la alpaca contra cada ensamblaje
#   miniprot: miniprot 0.18 (--trans) de la isoforma X1 de la alpaca sobre la region que extrae a34 regiones
set -euo pipefail
L=$(cd "$(dirname "$0")/.." && pwd)/auditoria/wbp2_ppxy/lamini
B=$(cd "$(dirname "$0")/../../.." && pwd)/datos_genomicos/bases_blast
BIN=~/micromamba/envs/anotacion/bin
MP=~/micromamba/envs/camelidos/bin/miniprot
cd $L
if [ "$1" = blast ]; then
  for e in V.vicugna L.guanicoe L.glama_Fan2020 L.glama_chrom; do
    [ -s $e.blast.tsv ] || $BIN/blastn -task megablast -query alpaca_locus.fna -db $B/$e -evalue 1e-20 -num_threads 8 \
      -max_target_seqs 5 -outfmt "6 sseqid qstart qend sstart send pident length bitscore" > $e.blast.tsv
    echo "$e $(wc -l < $e.blast.tsv) bloques"
  done
  $BIN/blastn -version | head -1
elif [ "$1" = miniprot ]; then
  while IFS=$'\t' read -r e sid a b hebra resto; do
    $MP -t 2 -N 0 --gff --trans $e.region.fna alpaca_X1.faa > $e.gff 2> $e.log
    echo "$e $sid:$a-$b ($hebra) $(grep -c '^##PAF' $e.gff) alineamientos"
  done < regiones.tsv
  $MP --version
fi
