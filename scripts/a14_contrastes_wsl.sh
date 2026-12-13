#!/bin/bash
# a14 (WSL). Contrastes del arbol de especies del concatenado (arboles/concat/concat.treefile):
#  A. ASTRAL-IV sobre los 21 arboles ML por gen, tal cual.
#  B. ASTRAL-IV sobre los mismos arboles con ramas UFBoot <= 10 o sin soporte colapsadas (a14_colapsar.py).
#  C. wASTRAL (ponderacion hibrida por soporte UFBoot y longitud de rama; Zhang y Mirarab 2022).
#  D. Concatenado particionado (-p, MFP por gen, 1000 UFBoot) sin ITPR1, ITPR2 e ITPR3 (46 % de los codones).
# ASTER 1.25 (astral4 v1.25.4.8, wastral v1.25.3.8) en el entorno micromamba "aster"; IQ-TREE 3.1.4.
# -u 2: soporte detallado (frecuencias de cuarteto q1-q3 y probabilidad posterior local pp1-pp3).
set -euo pipefail
BASE=${BASE:-$(cd "$(dirname "$0")/../../.." && pwd)}    # bioinformatica_OE1 (raiz que contiene herramientas/)
IQ=$BASE/herramientas/iqtree-3.1.4-Linux/bin/iqtree3
AS=$HOME/micromamba/envs/aster/bin
A=$BASE/ampliacion_bovidos/ampliacion_taxones/alineamientos
T=$BASE/ampliacion_bovidos/ampliacion_taxones/arboles
C=$T/contrastes
mkdir -p $C/concat_sin_ITPR/parts
cd $C
$AS/astral4 -u 2 --seed 12345 --root Homo_sapiens -t 4 -i $T/gene_trees.cds.nwk -o astral_A_ml.tre 2> astral_A_ml.log
$AS/astral4 -u 2 --seed 12345 --root Homo_sapiens -t 4 -i gene_trees.cds.colapsados10.nwk -o astral_B_colapsados10.tre 2> astral_B_colapsados10.log
$AS/wastral -S -u 2 --seed 12345 --root Homo_sapiens -t 4 -i $T/gene_trees.cds.nwk -o wastral_C_hibrido.tre 2> wastral_C_hibrido.log
# misma topologia del concatenado puntuada con ASTRAL (soporte de cuarteto de cada nodo del concatenado)
$AS/astral4 -C -u 2 -c $T/concat/concat.treefile --root Homo_sapiens -i $T/gene_trees.cds.nwk -o astral_puntua_concat.tre 2> astral_puntua_concat.log
echo "ASTRAL $(date +%T)"
cd concat_sin_ITPR
for f in $A/*.codon.filt.fasta; do case $f in *sin_enmascarar*|*/ITPR*) ;; *) cp $f parts/;; esac; done
[ -s concat_sin_ITPR.treefile ] || $IQ -p parts -m MFP -B 1000 -o Homo_sapiens,Mus_musculus -T 16 --seed 12345 --prefix concat_sin_ITPR -quiet >/dev/null
$IQ -rf $T/concat/concat.treefile concat_sin_ITPR.treefile --prefix rf_vs_concat -quiet >/dev/null || true
echo "concatenado sin ITPR $(date +%T) particiones: $(ls parts | wc -l)"
