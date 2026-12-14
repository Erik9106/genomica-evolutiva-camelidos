#!/usr/bin/env bash
# a32 (WSL). Repeticion de codeml y RELAX de ACTL9, CCNB1, PLK1, PLCZ1, WBP2NL y CDK1 (colas de a32_repeticiones.py
# preparar): lanza a17_piloto_wsl.sh con FASE=a32. Mismo registro (piloto_seleccion/registro/); a18 toma la ultima
# fila de cada analisis. Lo terminado se salta (reanudable). Estimacion: unas 3-3.5 h; HORAS es solo un tope.
#   codeml: 84 analisis (14 por gen: M0, ramas_T1 x2, CmC x5, M2a_rel x5, ramas_T4), 8 procesos de 1 hilo
#   RELAX:  6 genes, 4 trabajos de 4 hilos
#   bash scripts/a32_repeticiones_wsl.sh
D=$(cd "$(dirname "$0")" && pwd); P=$(cd "$D/.." && pwd)/piloto_seleccion
FASE=a32 HORAS=${HORAS:-10} NCODEML=${NCODEML:-8} NRELAX=${NRELAX:-4} HILOS=${HILOS:-4} \
TAREAS_CODEML=$P/tareas_codeml_a32.txt TAREAS_RELAX=$P/tareas_relax_a32.txt TOLERAR="" \
  exec bash "$D/a17_piloto_wsl.sh"
