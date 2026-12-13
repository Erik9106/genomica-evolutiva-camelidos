#!/bin/bash
# a09 (WSL). MAFFT 7.526 L-INS-i de los 21 genes, 6 genes a la vez con 4 hilos cada uno (los ITPR primero).
set -euo pipefail
A=${A:-$(cd "$(dirname "$0")/.." && pwd)/alineamientos}
MAFFT=~/micromamba/envs/anotacion/bin/mafft
cd $A/in
ls -S *.faa | sed 's/.faa//' | xargs -P 6 -I{} bash -c "[ -s ../{}.prot.aln.fasta ] || { $MAFFT --localpair --maxiterate 1000 --thread 4 --quiet {}.faa > ../{}.tmp && mv ../{}.tmp ../{}.prot.aln.fasta; echo {} \$(date +%T); }"
