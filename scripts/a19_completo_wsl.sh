#!/usr/bin/env bash
# a19 (WSL). Corrida completa de seleccion tras el piloto: lanza a17_piloto_wsl.sh con las colas que escribe
# a19_preparar_completo.py. Usa el mismo registro (piloto_seleccion/registro/), que queda en orden cronologico;
# entorno.txt marca el comienzo de esta fase con "fase: completa". Lo terminado se salta (es reanudable).
#   codeml: 126 replicas nuevas de CmC y M2a_rel, NCODEML procesos de 1 hilo
#   RELAX:  11 genes pendientes, NRELAX trabajos de HILOS hilos; MARCKS con ENV=TOLERATE_NUMERICAL_ERRORS=1
# HORAS es solo un tope de seguridad: la estimacion es de 11 a 14 h.
#   bash scripts/a19_completo_wsl.sh
D=$(cd "$(dirname "$0")" && pwd); P=$(cd "$D/.." && pwd)/piloto_seleccion
FASE=completa HORAS=${HORAS:-24} NCODEML=${NCODEML:-8} NRELAX=${NRELAX:-4} HILOS=${HILOS:-4} \
TAREAS_CODEML=$P/tareas_codeml_completo.txt TAREAS_RELAX=$P/tareas_relax_completo.txt TOLERAR="MARCKS" \
  exec bash "$D/a17_piloto_wsl.sh"
