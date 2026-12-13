#!/bin/bash
# a17 (WSL). Piloto de seleccion con limite de tiempo: codeml (PAML 4.10.10) y RELAX (HyPhy 2.5.103) sobre
# piloto_seleccion/ (preparado por a17_preparar_seleccion.py). Dos colas a la vez hasta la hora limite:
#   codeml: tareas_codeml.txt en orden, NCODEML procesos de un hilo (codeml es monohilo)
#   RELAX:  tareas_relax.txt en orden, NRELAX trabajos de HILOS hilos cada uno
# Cada analisis se lanza con `timeout` = segundos que faltan hasta la hora limite; uno que no alcanza a empezar
# (quedan < 120 s) se registra como no_iniciado. Es reanudable: lo terminado ("Time used" en codeml, JSON en
# RELAX) se salta. Registro por analisis en piloto_seleccion/registro/{codeml,relax}.tsv y entorno en entorno.txt.
#
#   bash scripts/a17_piloto_wsl.sh                 # 7 horas, 14 codeml + 2x5 RELAX (24 nucleos)
#   HORAS=1 NCODEML=8 NRELAX=1 HILOS=4 bash scripts/a17_piloto_wsl.sh
# Programas: CODEML y HYPHY se pueden dar por variable de entorno; por defecto, los de bioinformatica_OE1/herramientas.
# Corrida completa (a19): FASE=completa TAREAS_CODEML=... TAREAS_RELAX=... y TOLERAR="GEN ..." (genes de RELAX que
# se corren con ENV=TOLERATE_NUMERICAL_ERRORS=1); ver scripts/a19_completo_wsl.sh.
set -uo pipefail
R=$(cd "$(dirname "$0")/.." && pwd)                       # ampliacion_taxones
HERR=$(cd "$R/../.." && pwd)/herramientas
export CODEML=${CODEML:-$HERR/paml-4.10.10-linux-x86_64/bin/codeml}
export HYPHY=${HYPHY:-$HERR/env_hyphy/bin/hyphy}
export P=$R/piloto_seleccion
HORAS=${HORAS:-7}; NCODEML=${NCODEML:-14}; NRELAX=${NRELAX:-2}; export HILOS=${HILOS:-5}
export REG=$P/registro
TC=${TAREAS_CODEML:-$P/tareas_codeml.txt}; TR=${TAREAS_RELAX:-$P/tareas_relax.txt}; export TOLERAR=${TOLERAR:-}
mkdir -p "$REG" "$P/relax"
export INICIO=$(date +%s)
export LIMITE=$(( INICIO + $(awk "BEGIN{printf \"%d\", $HORAS*3600}") ))

[ -x "$CODEML" ] || { echo "no encuentro codeml en $CODEML"; exit 1; }
[ -x "$HYPHY" ] || { echo "no encuentro hyphy en $HYPHY"; exit 1; }
{
  echo "fase: ${FASE:-piloto}"
  echo "inicio: $(date -d @$INICIO '+%F %T %Z')   limite: $(date -d @$LIMITE '+%F %T %Z')  ($HORAS h)"
  echo "colas: codeml $NCODEML procesos de 1 hilo; RELAX $NRELAX trabajos de $HILOS hilos"
  echo "sistema: $(uname -srm); $(nproc) nucleos; $(free -g | awk '/Mem/{print $2" GB de RAM"}')"
  echo "cpu: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ //')"
  echo "codeml: $CODEML (PAML 4.10.10; sha256 $(sha256sum "$CODEML" | cut -c1-16))"
  echo "hyphy: $("$HYPHY" --version 2>&1 | head -1)"
} | tee -a "$REG/entorno.txt"
[ -s "$REG/codeml.tsv" ] || printf 'gen\tanalisis\treplica\tinicio\tfin\tsegundos\testado\n' > "$REG/codeml.tsv"
[ -s "$REG/relax.tsv" ] || printf 'gen\tinicio\tfin\tsegundos\testado\n' > "$REG/relax.tsv"

anotar() { flock "$1" -c "printf '%s\n' \"$2\" >> \"$1\""; }
export -f anotar

uno_codeml() {
  local G=$1 A=$2 K=$3 D="$P/codeml/$1/$2_$3" ahora resto t0 t1 rc est
  if grep -q "Time used" "$D/salida.txt" 2>/dev/null; then return 0; fi
  ahora=$(date +%s); resto=$(( LIMITE - ahora ))
  if [ $resto -lt 120 ]; then anotar "$REG/codeml.tsv" "$G	$A	$K	-	-	-	no_iniciado"; return 0; fi
  t0=$(date +%s)
  ( cd "$D" && timeout --signal=TERM $resto "$CODEML" codeml.ctl > codeml.log 2>&1 < /dev/null ); rc=$?
  t1=$(date +%s)
  if [ $rc -eq 0 ] && grep -q "Time used" "$D/salida.txt" 2>/dev/null; then est=ok
  elif [ $rc -eq 124 ]; then est=cortado_por_tiempo
  else est="fallo_rc$rc"; fi
  anotar "$REG/codeml.tsv" "$G	$A	$K	$(date -d @$t0 '+%F %T')	$(date -d @$t1 '+%F %T')	$((t1-t0))	$est"
  echo "[codeml] $G $A $K $((t1-t0)) s $est"
}
export -f uno_codeml

uno_relax() {
  local G=$1 J="$P/relax/$1.relax.json" ahora resto t0 t1 rc est extra=()
  case " $TOLERAR " in *" $G "*) extra=("ENV=TOLERATE_NUMERICAL_ERRORS=1;");; esac
  [ -s "$J" ] && return 0
  ahora=$(date +%s); resto=$(( LIMITE - ahora ))
  if [ $resto -lt 120 ]; then anotar "$REG/relax.tsv" "$G	-	-	-	no_iniciado"; return 0; fi
  t0=$(date +%s)
  timeout --signal=TERM $resto "$HYPHY" CPU=$HILOS "${extra[@]}" relax --alignment "$P/entradas/$G.fasta" --tree "$P/entradas/$G.T1.relax.nwk" \
     --mode "Classic mode" --test Test --reference Reference --models Minimal --starting-points 20 \
     --multiple-hits Double+Triple --srv Yes --output "$J.tmp" > "$P/relax/$G.relax.log" 2>&1 < /dev/null; rc=$?
  t1=$(date +%s)
  if [ $rc -eq 0 ] && [ -s "$J.tmp" ]; then mv "$J.tmp" "$J"; est=ok
  elif [ $rc -eq 124 ]; then est=cortado_por_tiempo; rm -f "$J.tmp"
  else est="fallo_rc$rc"; rm -f "$J.tmp"; fi
  anotar "$REG/relax.tsv" "$G	$(date -d @$t0 '+%F %T')	$(date -d @$t1 '+%F %T')	$((t1-t0))	$est"
  echo "[relax ] $G $((t1-t0)) s $est"
}
export -f uno_relax

xargs -P "$NCODEML" -L 1 bash -c 'uno_codeml "$0" "$1" "$2"' < "$TC" &
PC=$!
xargs -P "$NRELAX" -L 1 bash -c 'uno_relax "$0"' < "$TR" &
PR=$!
wait $PC $PR
echo "fin: $(date '+%F %T %Z') ($(( ($(date +%s) - INICIO) / 60 )) min)" | tee -a "$REG/entorno.txt"
