#!/usr/bin/env bash
# a21 (WSL). Lanza las pruebas de sensibilidad preparadas por a21_preparar_sensibilidad.py en
# piloto_seleccion/sensibilidad/: codeml (CmC y M2a_rel de STIM1 sin alpaca, NCODEML procesos de un hilo) y HyPhy
# (RELAX de STIM1 sin alpaca, RELAX de WEE2 con Bovidae como prueba y aBSREL de las ramas de Bovidae; NHYPHY trabajos
# de HILOS hilos). Registro en sensibilidad/registro/{codeml,hyphy}.tsv y entorno.txt. Reanudable: lo terminado se
# salta. HORAS es un tope de seguridad. TAREAS_CODEML y TAREAS_HYPHY cambian las colas (a23 las usa).
#   bash scripts/a21_sensibilidad_wsl.sh
set -uo pipefail
R=$(cd "$(dirname "$0")/.." && pwd)
HERR=$(cd "$R/../.." && pwd)/herramientas
export CODEML=${CODEML:-$HERR/paml-4.10.10-linux-x86_64/bin/codeml}
export HYPHY=${HYPHY:-$HERR/env_hyphy/bin/hyphy}
export S=$R/piloto_seleccion/sensibilidad
HORAS=${HORAS:-12}; NCODEML=${NCODEML:-10}; NHYPHY=${NHYPHY:-3}; export HILOS=${HILOS:-4}
export REG=$S/registro
mkdir -p "$REG" "$S/hyphy"
export INICIO=$(date +%s)
export LIMITE=$(( INICIO + HORAS * 3600 ))
[ -x "$CODEML" ] && [ -x "$HYPHY" ] || { echo "no encuentro codeml o hyphy"; exit 1; }
{
  echo "inicio: $(date -d @$INICIO '+%F %T %Z')   tope: $(date -d @$LIMITE '+%F %T %Z')"
  echo "colas: codeml $NCODEML procesos de 1 hilo; HyPhy $NHYPHY trabajos de $HILOS hilos"
  echo "sistema: $(uname -srm); $(nproc) nucleos; $(free -g | awk '/Mem/{print $2" GB de RAM"}')"
  echo "codeml: PAML 4.10.10 (sha256 $(sha256sum "$CODEML" | cut -c1-16))"
  echo "hyphy: $("$HYPHY" --version 2>&1 | head -1)"
} | tee -a "$REG/entorno.txt"
[ -s "$REG/codeml.tsv" ] || printf 'caso\tanalisis\treplica\tinicio\tfin\tsegundos\testado\n' > "$REG/codeml.tsv"
[ -s "$REG/hyphy.tsv" ] || printf 'caso\tanalisis\tinicio\tfin\tsegundos\testado\n' > "$REG/hyphy.tsv"
anotar() { flock "$1" -c "printf '%s\n' \"$2\" >> \"$1\""; }
export -f anotar

uno_codeml() {
  local C=$1 A=$2 K=$3 D="$S/codeml/$1/$2_$3" resto t0 t1 rc est
  grep -q "Time used" "$D/salida.txt" 2>/dev/null && return 0
  resto=$(( LIMITE - $(date +%s) )); t0=$(date +%s)
  ( cd "$D" && timeout --signal=TERM $resto "$CODEML" codeml.ctl > codeml.log 2>&1 < /dev/null ); rc=$?
  t1=$(date +%s)
  if [ $rc -eq 0 ] && grep -q "Time used" "$D/salida.txt"; then est=ok; elif [ $rc -eq 124 ]; then est=cortado_por_tiempo; else est="fallo_rc$rc"; fi
  anotar "$REG/codeml.tsv" "$C	$A	$K	$(date -d @$t0 '+%F %T')	$(date -d @$t1 '+%F %T')	$((t1-t0))	$est"
  echo "[codeml] $C $A $K $((t1-t0)) s $est"
}
uno_hyphy() {
  local C=$1 A=$2 ALN=$3 ARB=$4 J="$S/hyphy/$1.$2.json" resto t0 t1 rc est extra
  [ -s "$J" ] && return 0
  if [ "$A" = relax ]; then
    extra=(--mode "Classic mode" --test Test --reference Reference --models Minimal --starting-points 20)
  else
    extra=(--branches Test)
  fi
  resto=$(( LIMITE - $(date +%s) )); t0=$(date +%s)
  ( cd "$S/hyphy" && timeout --signal=TERM $resto "$HYPHY" CPU=$HILOS "$A" --alignment "$S/entradas/$ALN" --tree "$S/entradas/$ARB" \
      "${extra[@]}" --multiple-hits Double+Triple --srv Yes --output "$J.tmp" > "$S/hyphy/$C.$A.log" 2>&1 < /dev/null ); rc=$?
  t1=$(date +%s)
  if [ $rc -eq 0 ] && [ -s "$J.tmp" ]; then mv "$J.tmp" "$J"; est=ok; elif [ $rc -eq 124 ]; then est=cortado_por_tiempo; rm -f "$J.tmp"; else est="fallo_rc$rc"; fi
  anotar "$REG/hyphy.tsv" "$C	$A	$(date -d @$t0 '+%F %T')	$(date -d @$t1 '+%F %T')	$((t1-t0))	$est"
  echo "[hyphy ] $C $A $((t1-t0)) s $est"
}
export -f uno_codeml uno_hyphy

xargs -r -P "$NCODEML" -L 1 bash -c 'uno_codeml "$0" "$1" "$2"' < "${TAREAS_CODEML:-$S/tareas_codeml.txt}" &
PC=$!
xargs -r -P "$NHYPHY" -L 1 bash -c 'uno_hyphy "$0" "$1" "$2" "$3"' < "${TAREAS_HYPHY:-$S/tareas_hyphy.txt}" &
PH=$!
wait $PC $PH
echo "fin: $(date '+%F %T %Z') ($(( ($(date +%s) - INICIO) / 60 )) min)" | tee -a "$REG/entorno.txt"
