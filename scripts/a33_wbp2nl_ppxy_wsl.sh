#!/usr/bin/env bash
# a33 (WSL). miniprot 0.18 de las consultas de WBP2NL (auditoria/wbp2nl_ppxy/consultas.faa) sobre el locus del gato y
# el del facoquero, por separado (miniprot informa por consulta). --gff con ##PAF (fs = cambios de marco, st = paradas)
# y ##STA (traduccion del alineamiento, con --trans); -N 0: solo el mejor alineamiento de cada consulta en cada locus.
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); O=$R/auditoria/wbp2nl_ppxy
MP=${MP:-$HOME/micromamba/envs/camelidos/bin/miniprot}
cd "$O"
for t in Felis_catus Phacochoerus_africanus; do
  awk -v t=">$t" '/^>/{p=($1==t)} p' loci.fna > locus_$t.fna
  "$MP" --gff --trans -N 0 locus_$t.fna consultas.faa > miniprot_$t.gff 2> miniprot_$t.log
  rm -f locus_$t.fna
done
"$MP" --version
