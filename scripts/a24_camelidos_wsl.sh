#!/bin/bash
# a24 (WSL). miniprot 0.18 de cada proteina de camelido (RefSeq) contra el locus de su gen, y blastn 2.16.0 del
# CDS de cada reconstruccion de Lamini contra su ensamblaje (bases del OE1, solo lectura).
set -euo pipefail
L=${L:-$(cd "$(dirname "$0")/.." && pwd)/locus_camelidos}
MP=~/micromamba/envs/camelidos/bin/miniprot
BN=~/micromamba/envs/anotacion/bin/blastn
B=$(cd "$(dirname "$0")/../../.." && pwd)/datos_genomicos/bases_blast
cd $L/pares
ls *.q.faa | sed 's/.q.faa//' | xargs -P 16 -I{} bash -c "[ -s {}.gff ] || $MP -t 1 -N 3 --gff --trans {}.locus.fna {}.q.faa > {}.gff 2> {}.log"
cd $L/recons
for f in *Vicugna_vicugna.cds.fna; do echo "$f V.vicugna"; done > tareas.txt
for f in *Lama_guanicoe.cds.fna; do echo "$f L.guanicoe"; done >> tareas.txt
for f in *Lama_glama.cds.fna; do echo "$f L.glama_Fan2020"; echo "$f L.glama_chrom"; done >> tareas.txt
# 4 blastn a la vez con 4 hilos cada uno (las bases ocupan ~2 GB y caben en la cache de WSL)
cat tareas.txt | xargs -P 4 -L 1 bash -c 'o=${0%.cds.fna}.$1.blast.tsv; [ -s $o ] || '"$BN"' -query $0 -db '"$B"'/$1 -evalue 1e-10 -num_threads 4 -max_target_seqs 20 -outfmt "6 sseqid qstart qend sstart send pident length bitscore" > $o'
$MP --version; $BN -version | head -1
