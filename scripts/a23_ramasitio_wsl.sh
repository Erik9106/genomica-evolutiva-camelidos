#!/usr/bin/env bash
# a23 (WSL). Lanza el modelo A de rama-sitio de WEE2 (troncal de Bovidae; a23_preparar_ramasitio.py) con el lanzador
# de a21: 6 procesos de codeml de un hilo, sin trabajos de HyPhy. Registro en piloto_seleccion/sensibilidad/registro/.
#   bash scripts/a23_ramasitio_wsl.sh
R=$(cd "$(dirname "$0")/.." && pwd)
export TAREAS_CODEML=$R/piloto_seleccion/sensibilidad/tareas_ramasitio.txt TAREAS_HYPHY=/dev/null
export NCODEML=6 NHYPHY=1 HORAS=4
exec bash "$R/scripts/a21_sensibilidad_wsl.sh"
