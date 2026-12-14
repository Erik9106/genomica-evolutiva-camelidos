#!/usr/bin/env bash
# a29. Anade las proteinas candidatas (todas las copias de cada gen) al alineamiento de proteina de la matriz,
# sin cambiar sus columnas (--keeplength). Entrada: auditoria/candidatas/<GEN>.faa (a29_auditoria_copias.py buscar).
set -euo pipefail
R=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones
MAFFT=~/micromamba/envs/anotacion/bin/mafft
cd $R
ls auditoria/candidatas/*.faa | xargs -P 6 -I{} bash -c 'g=$(basename {} .faa); '$MAFFT' --quiet --thread 2 --add {} --keeplength alineamientos/$g.prot.aln.fasta > auditoria/candidatas/$g.add.aln'
echo fin
