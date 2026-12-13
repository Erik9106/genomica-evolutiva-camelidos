#!/bin/bash
# a11 (WSL). IQ-TREE 3.1.4. Arboles por gen sobre CDS filtrado (ModelFinder + 1000 UFBoot), un hilo por arbol
# (reproducible) y 16 arboles a la vez; raiz en Homo + Mus (Euarchontoglires). Despues, concatenado con
# particion por gen (-p, MFP por particion) y factores de concordancia gCF y sCF (--scfl 100, no --scf).
set -euo pipefail
BASE=${BASE:-$(cd "$(dirname "$0")/../../.." && pwd)}    # bioinformatica_OE1 (raiz que contiene herramientas/)
IQ=$BASE/herramientas/iqtree-3.1.4-Linux/bin/iqtree3
A=$BASE/ampliacion_bovidos/ampliacion_taxones/alineamientos
T=$BASE/ampliacion_bovidos/ampliacion_taxones/arboles
mkdir -p $T/genes $T/concat/parts
cd $T/genes
ls $A/*.codon.filt.fasta | grep -v sin_enmascarar | xargs -P 16 -I{} bash -c 'g=$(basename {} .codon.filt.fasta); [ -s $g.cds.treefile ] || { '"$IQ"' -s {} -m MFP -B 1000 -o Homo_sapiens,Mus_musculus -T 1 --seed 12345 --prefix $g.cds -quiet >/dev/null && echo "$g $(date +%T)"; }'
cat *.cds.treefile > ../gene_trees.cds.nwk
[ "${1:-}" = "genes" ] && exit 0
cd $T/concat
for f in $A/*.codon.filt.fasta; do case $f in *sin_enmascarar*) ;; *) cp $f parts/;; esac; done
[ -s concat.treefile ] || $IQ -p parts -m MFP -B 1000 -o Homo_sapiens,Mus_musculus -T 16 --seed 12345 --prefix concat -quiet >/dev/null
# IQ-TREE 3.1.4 no admite --gcf y --scfl en la misma llamada: se calculan por separado (sCF con el esquema de modelos del concatenado)
[ -s concord_gcf.cf.stat ] || $IQ -te concat.treefile --gcf ../gene_trees.cds.nwk --prefix concord_gcf -quiet >/dev/null
[ -s concord_scfl.cf.stat ] || $IQ -te concat.treefile -p concat.best_scheme.nex --scfl 100 -T 16 --seed 12345 --prefix concord_scfl -quiet >/dev/null
echo "concatenado y concordancia $(date +%T)"
$IQ --version | head -1
