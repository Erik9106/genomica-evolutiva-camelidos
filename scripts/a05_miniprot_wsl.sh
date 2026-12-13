#!/bin/bash
# a05 (WSL). miniprot 0.18-r281 de cada proteina contra el locus de su propio gen (-N 3: hasta 3 alineamientos).
set -euo pipefail
P=${P:-$(cd "$(dirname "$0")/.." && pwd)/locus/pares}
MP=~/micromamba/envs/camelidos/bin/miniprot
cd $P
ls *.q.faa | sed 's/.q.faa//' | xargs -P 16 -I{} bash -c "[ -s {}.gff ] || $MP -t 1 -N 3 --gff --trans {}.locus.fna {}.q.faa > {}.gff 2> {}.log"
$MP --version
