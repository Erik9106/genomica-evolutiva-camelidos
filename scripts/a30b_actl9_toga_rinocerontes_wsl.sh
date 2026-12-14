#!/usr/bin/env bash
# a30b. miniprot de ACTL9 B1 del caballo sobre las regiones de las proyecciones de TOGA (rinocerontes y tapires).
# Antes: python a30b_actl9_toga_rinocerontes.py tabla ; despues: python a30b_actl9_toga_rinocerontes.py resumen
set -euo pipefail
A=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones/auditoria/actl9_perisodactilos
O=$A/toga
MP=~/micromamba/envs/camelidos/bin/miniprot
cd $O
# miniprot informa por consulta, no por objetivo: una corrida por region, con su mejor alineamiento
TMP=$(mktemp -d); trap 'rm -rf $TMP' EXIT
awk -v d=$TMP '/^>/{n++; f=sprintf("%s/r%04d.fna",d,n)} {print > f}' regiones.fna
> b1.paf; > b1_aln.txt
for f in $TMP/r*.fna; do
  $MP -N 0 -P 0 $f $A/caballo_B1.faa 2>/dev/null | head -1 >> b1.paf
  $MP -N 0 -P 0 --aln $f $A/caballo_B1.faa 2>/dev/null | awk '!/^##/{n++} n<=1' >> b1_aln.txt
done
echo fin
