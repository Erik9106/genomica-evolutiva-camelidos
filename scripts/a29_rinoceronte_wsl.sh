#!/usr/bin/env bash
# a29 (3). ACTL9 del rinoceronte blanco: copias en el ensamblaje RefSeq (GCF_057802395.1, solo Oxford Nanopore) y
# en un ensamblaje independiente PacBio HiFi + Illumina (GCA_023653735.1, individuo SL21; en genomas/).
# Antes: python a29_rinoceronte.py regiones   (regiones de las 4 copias anotadas y consultas)
# Despues: python a29_rinoceronte.py orf
set -euo pipefail
A=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones/auditoria/actl9_perisodactilos
G=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/genomas/GCA_023653735.1_rino_HiFi/ncbi_dataset/data/GCA_023653735.1/GCA_023653735.1_ASM2365373v1_genomic.fna
B=~/micromamba/envs/anotacion/bin
MP=~/micromamba/envs/camelidos/bin/miniprot
mkdir -p ~/rino_hifi && cd ~/rino_hifi
[ -s db.nsq ] || ls db.*.nsq >/dev/null 2>&1 || $B/makeblastdb -in $G -dbtype nucl -out db -parse_seqids >/dev/null
# 1) las 4 regiones anotadas (Nanopore) en el HiFi: mejor bloque de cada una
$B/blastn -task megablast -query $A/rino_regiones.fna -db db -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen" -max_target_seqs 5 -evalue 1e-50 -num_threads 8 > hits.tsv
sort -k1,1 -k10,10nr hits.tsv | awk '!v[$1]++' > best.tsv
> hifi.fna
while read q s pid len qs qe ss se ev bs ql; do acc=${s#gb|}; acc=${acc%|}; a=$((ss<se?ss:se)); b=$((ss<se?se:ss)); $B/blastdbcmd -db db -entry $acc -range $a-$b | sed "1s/^>.*/>$q.HiFi $acc:$a-$b/" >> hifi.fna; done < best.tsv
cp hifi.fna $A/rino_regiones_HiFi.fna
# 2) todas las copias del CDS en el HiFi (consulta: CDS de la copia ACTL9 en CM043847.1 +-150 nt)
$B/blastdbcmd -db db -entry CM043847.1 -range 16400861-16402571 > cds_q.fna
$B/blastn -task blastn -query cds_q.fna -db db -outfmt "6 sseqid pident length qstart qend sstart send bitscore" -max_target_seqs 500 -max_hsps 20 -evalue 1e-100 -num_threads 8 | awk '$3>=900' > cds_hits.tsv
> todas.fna; n=0
while read s pid len qs qe ss se bs; do acc=${s#gb|}; acc=${acc%|}; a=$(( (ss<se?ss:se) - 400 )); b=$(( (ss<se?se:ss) + 400 )); [ $a -lt 1 ] && a=1; n=$((n+1)); $B/blastdbcmd -db db -entry $acc -range $a-$b | sed "1s/^>.*/>c$n|$acc:$a-$b|pid$pid/" >> todas.fna; done < cds_hits.tsv
cp todas.fna $A/rino_HiFi_todas_copias.fna
# 3) miniprot de ACTL9 de 5 taxones (y del caballo B1) sobre todo lo anterior
cd $A
$MP -N 20 --outs=0.3 --gff -P 0 rino_regiones.fna consultas.faa > rino.gff 2>/dev/null
$MP -N 20 --outs=0.3 --gff -P 0 rino_regiones_HiFi.fna consultas.faa > rino_HiFi.gff 2>/dev/null
$MP -N 100 --outs=0.1 --gff -P 0 rino_HiFi_todas_copias.fna caballo_B1.faa > todas.gff 2>/dev/null
for f in rino_regiones.fna rino_regiones_HiFi.fna; do $MP -N 20 --outs=0.3 -P 0 $f caballo_B1.faa 2>/dev/null; done | awk -F'\t' '$6!~/LOC147911387/ {for(i=13;i<=NF;i++) if($i~/^cs:Z:/) print $6"\t"$i}' > cs_B1.tsv
echo fin
