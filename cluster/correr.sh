#!/usr/bin/env bash
# Corridas largas en un servidor sin gestor de colas.
#
# Uso:  bash cluster/correr.sh mecanismos|fases|sobol|barrido|calibrar|signos|ensayos  [hilos]
#
# Todo corre en un solo proceso que reparte el trabajo entre workers, así que no hace falta
# SLURM ni particionar en tareas. Las corridas escriben incrementalmente y se reanudan, de
# modo que se pueden interrumpir sin perder lo hecho.
#
# Para dejarlo corriendo y desconectarse:
#   nohup bash cluster/correr.sh mecanismos 25 > logs/mecanismos.log 2>&1 &
#   tail -f logs/sobol.log

set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs analysis/sensibilidad data

QUE="${1:-fases}"
NUCLEOS="${2:-25}"          # tope acordado para el servidor compartido
if [ "$NUCLEOS" -gt 25 ]; then echo "Pediste $NUCLEOS hilos; el tope acordado es 25."; exit 1; fi

command -v node >/dev/null || { echo "No hay node en el PATH"; exit 1; }

echo "== $QUE · $NUCLEOS núcleos · $(date -Is) =="
node sim/smoke_test.mjs || { echo "Las invariantes del núcleo fallan; no se arranca."; exit 1; }

case "$QUE" in
  mecanismos)
    # Cada mecanismo con su brazo de control, en los tres microambientes.
    python3 analysis/mecanismos.py correr --seeds 10 --generations 30 --jobs "$NUCLEOS"
    python3 analysis/mecanismos.py resumir --last 10
    ;;
  fases)
    # Diagrama de fases de la respuesta a depletar el estroma.
    node analysis/phase.mjs \
      --nx 12 --ny 12 --seeds 12 --generations 25 --last 8 \
      --jobs "$NUCLEOS" --out analysis/fases.csv
    python3 analysis/phase_plot.py analysis/fases.csv --outdir analysis/figs
    ;;
  sobol)
    python3 -c "import SALib" 2>/dev/null || { echo "Falta SALib: pip install --user SALib"; exit 1; }
    # Primero el tamizaje barato, luego Sobol sólo sobre lo que sobreviva.
    python3 analysis/sensitivity.py screen \
      --replicates 20 --generations 18 --seeds 3 --last 6 \
      --jobs "$NUCLEOS" --outdir analysis/sensibilidad
    python3 analysis/sensitivity.py sobol \
      --from-screen analysis/sensibilidad/screen_inercia.csv --inert-threshold 0.10 \
      --samples 256 --generations 20 --seeds 3 --last 6 \
      --jobs "$NUCLEOS" --outdir analysis/sensibilidad
    ;;
  barrido)
    node sim/run.mjs --preset pdac \
      --sweep stroma=0.1,0.3,0.5,0.7,0.9 \
      --sweep antigen=0.2,0.4,0.6,0.8 \
      --sweep treg=0.0,0.4,0.8 \
      --seeds 20 --generations 60 --jobs "$NUCLEOS" \
      --out data/barrido.csv --champions data/campeones.jsonl
    ;;
  signos)
    # Validaciones de signo contra resultados publicados. Sale con código 1 si alguna va en
    # contra, así que es la compuerta antes de dar por buena una corrida.
    node analysis/signos.mjs --seeds 8 --generations 20 --last 6 --jobs "$NUCLEOS" \
      --out analysis/signos.csv
    ;;
  ensayos)
    # Banco de ensayos virtuales. Marcador de desenlaces conocidos reproducidos; sale con
    # código 1 si el modelo contradice alguno.
    node analysis/ensayos.mjs --seeds 8 --generations 20 --last 6 --jobs "$NUCLEOS" \
      --out analysis/ensayos.csv
    ;;
  calibrar)
    # Barrera estromal del preset de PDAC contra imagen humana. Repertorio congelado y tejido
    # continuo con rondas de quema: lo que se compara con la imagen es el estado estacionario.
    node analysis/calibrar.mjs \
      --diseno lhs --n 384 --seeds 3 --quema 10 --conservar 6 \
      --jobs "$NUCLEOS" --out analysis/calibracion.csv --resume
    python3 analysis/calibrar_score.py analysis/calibracion.csv \
      --objetivos analysis/objetivos_pdac.json --outdir analysis/figs
    ;;
  *) echo "Opción desconocida: $QUE (mecanismos|fases|sobol|barrido|calibrar|signos|ensayos)"; exit 1 ;;
esac

echo "== listo · $(date -Is) =="
