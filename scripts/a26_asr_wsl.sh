#!/bin/bash
# a26 (WSL). Reconstruccion ancestral marginal de proteina con IQ-TREE 3.1.4 sobre el arbol T1 fijo
# (arboles/concat/concat.treefile; -te fija la topologia y reoptimiza las longitudes de rama).
# Entrada: alineamientos/<GEN>.prot.filt.fasta (tras las correcciones de a24 y a25). ModelFinder restringido a LG, WAG y JTT.
# Un hilo por gen y 16 genes a la vez. Salida: sustituciones/asr/<GEN>.{state,treefile,iqtree,log}
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd)
BASE=${BASE:-$(cd "$R/../.." && pwd)}
IQ=$BASE/herramientas/iqtree-3.1.4-Linux/bin/iqtree3
O=$R/sustituciones/asr
mkdir -p $O
GENES=${GENES:-"ACTL7A ACTL9 ATP2A2 ATP2B1 CALM1 CAMK2G CCNB1 CDC20 CDK1 FBXO43 ITPR1 ITPR2 ITPR3 MARCKS ORAI1 PLCZ1 PLK1 STIM1 STIMATE WBP2NL WEE2"}
for g in $GENES; do echo $g; done | xargs -P 16 -I{} bash -c "[ -s $O/{}.state ] || [ -s $O/{}.state.gz ] || $IQ -s $R/alineamientos/{}.prot.filt.fasta -st AA -te $O/{}.T1.nwk -m MFP -mset LG,WAG,JTT --ancestral -T 1 -seed 12345 --prefix $O/{} -quiet > /dev/null 2>&1 || echo fallo {}"
$IQ --version | head -1
