#!/bin/bash
# a04 (WSL). MAFFT --auto de las 19 fijas con todas las candidatas, un gen por proceso, 6 genes a la vez.
set -euo pipefail
B=${B:-$(cd "$(dirname "$0")/.." && pwd)/seleccion}
MAFFT=~/micromamba/envs/anotacion/bin/mafft
mkdir -p $B/msa_out
cd $B/msa_in
ls *.faa | sed 's/.faa//' | xargs -P 6 -I{} bash -c "[ -s $B/msa_out/{}.aln ] || $MAFFT --auto --thread 4 --quiet {}.faa > $B/msa_out/{}.aln"
$MAFFT --version 2>&1 | head -1
