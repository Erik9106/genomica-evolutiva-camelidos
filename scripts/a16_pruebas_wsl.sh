#!/bin/bash
# a16 (WSL). Pruebas de topologia sobre las cuatro posiciones candidatas de Myotis (a16_candidatas.py):
#  1. Prueba AU (Shimodaira 2002) y KH/SH/ELW de IQ-TREE 3.1.4 sobre el concatenado con el esquema de
#     particiones y modelos ya ajustados de arboles/concat (concat.best_model.nex: con
#     best_scheme.nex la optimizacion con -n 0 se cortaba en 100 pasos sin converger), 10 000 replicas RELL.
#     Se lanza dos veces: con los 21 genes y sin ITPR1-3 (esquema de concat_sin_ITPR).
#  2. Puntuacion de cuartetos de ASTRAL-IV (-C) de cada topologia frente a los 21 arboles por gen.
set -euo pipefail
BASE=${BASE:-$(cd "$(dirname "$0")/../../.." && pwd)}    # bioinformatica_OE1 (raiz que contiene herramientas/)
IQ=$BASE/herramientas/iqtree-3.1.4-Linux/bin/iqtree3
AS=$HOME/micromamba/envs/aster/bin
T=$BASE/ampliacion_bovidos/ampliacion_taxones/arboles
C=$T/contrastes
cd $T/concat
$IQ -p concat.best_model.nex -te concat.treefile -n 0 -z $C/topologias_candidatas.nwk -zb 10000 -au -zw \
    -T 16 --seed 12345 --prefix $C/au_21genes -quiet -redo >/dev/null
cd $C/concat_sin_ITPR
$IQ -p concat_sin_ITPR.best_model.nex -te concat_sin_ITPR.treefile -n 0 -z $C/topologias_candidatas.nwk -zb 10000 -au -zw \
    -T 16 --seed 12345 --prefix $C/au_sin_ITPR -quiet -redo >/dev/null
cd $C
i=0
while read -r t; do
  i=$((i+1)); echo "$t" > cand_T$i.nwk
  $AS/astral4 -C -u 2 -c cand_T$i.nwk --root Homo_sapiens -i $T/gene_trees.cds.nwk -o astral_puntua_T$i.tre 2> astral_puntua_T$i.log
  echo "T$i $(grep -E '^Score' astral_puntua_T$i.log | tail -1)"
done < topologias_candidatas.nwk
rm -f cand_T?.nwk
