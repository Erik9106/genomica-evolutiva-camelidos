#!/usr/bin/env bash
# a30. miniprot de ACTL9 B1 del caballo sobre las 2 copias codificantes del rinoceronte negro (GCF_020826845.1) y las
# copias del rinoceronte blanco de a29 (RefSeq Nanopore GCF_057802395.1 y HiFi GCA_023653735.1).
# Antes: python a30_actl9_rinoceronte_negro.py regiones ; despues: python a30_actl9_rinoceronte_negro.py resumen
set -euo pipefail
A=/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones/auditoria/actl9_perisodactilos
N=$A/rinoceronte_negro
MP=~/micromamba/envs/camelidos/bin/miniprot
cd $N
# Nombres con prefijo de ensamblaje; LOC147911387 queda fuera (miniprot no la alinea, a29)
{ sed 's/^>\([^ ]*\).*/>Dbic_HiFi|\1/' dicbic_regiones.fna
  sed 's/^>\([^ ]*\).*/>Csim_ONT|\1/' $A/rino_regiones.fna
  sed 's/^>\([^ ]*\).*/>Csim_HiFi|\1/' $A/rino_regiones_HiFi.fna; } \
  | awk '/^>/{keep=($0!~/LOC147911387/)} keep' > objetivos.fna
$MP -N 5 --outs=0.3 -P 0 objetivos.fna $A/caballo_B1.faa > b1.paf 2>/dev/null
$MP -N 5 --outs=0.3 -P 0 --aln objetivos.fna $A/caballo_B1.faa > b1_aln.txt 2>/dev/null
echo fin
