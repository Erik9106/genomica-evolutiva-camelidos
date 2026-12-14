#!/usr/bin/env bash
# a28. Expresion de las copias de ACTL9 en testiculo de caballo (RNA-seq publico).
# Mapea cada muestra contra la region NC_091690.1:54,900,001-55,400,000 del caballo TB-T2T, que contiene las tres
# copias (B1 LOC100064420, B2 LOC111774307, A LOC100064595), y guarda solo las lecturas mapeadas.
# El recuento por copia lo hace a28_actl9_rnaseq.py.
# Muestras (testiculo adulto, tres caballos):
#   SRR29640975  PRJNA1129498 «Adult testis 4»
#   SRR29640978  PRJNA1129498 «Adult testis 13»
#   SRR25740279  PRJNA1005486 poni Debao, testiculo adulto
# Uso (WSL): bash a28_actl9_rnaseq_wsl.sh   (descarga temporal en ~/sra_tmp, se borra al terminar cada muestra)
set -euo pipefail
B=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones/huecos
O=$B/rnaseq
TMP=~/sra_tmp
SRA=~/micromamba/envs/sra/bin
BWA=~/micromamba/envs/quast/bin/bwa
SAM=~/micromamba/envs/busco/bin/samtools   # 1.25; el de anotacion es antiguo y no lee SAM por stdin
mkdir -p $O $TMP
cp $B/copias/ACTL9__Equus_caballus.region.fna $O/region.fa
[ -s $O/region.fa.bwt ] || $BWA index $O/region.fa 2>/dev/null
for r in SRR29640975 SRR29640978 SRR25740279; do
  [ -s $O/$r.bam ] && { echo "$r ya hecho"; continue; }
  if [ ! -s $TMP/$r.fastq ]; then
    echo "$(date +%T) $r descarga"
    $SRA/prefetch -q -O $TMP --max-size 50G $r
    echo "$(date +%T) $r fasterq-dump"
    $SRA/fasterq-dump -e 8 --split-spot --skip-technical -t $TMP -O $TMP $TMP/$r
  fi
  n=$(( $(wc -l < $TMP/$r.fastq) / 4 ))
  grep -q "^$r	" $O/lecturas_totales.tsv 2>/dev/null || echo "$r	$n" >> $O/lecturas_totales.tsv
  echo "$(date +%T) $r bwa ($n lecturas)"
  $BWA mem -t 20 -v 1 $O/region.fa $TMP/$r.fastq 2>/dev/null | $SAM view -b -F 4 -o $O/$r.tmp.bam -
  $SAM sort -o $O/$r.bam $O/$r.tmp.bam && rm $O/$r.tmp.bam && $SAM index $O/$r.bam
  rm -rf $TMP/$r $TMP/$r.fastq
  echo "$(date +%T) $r listo"
done
echo fin
