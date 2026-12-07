#!/usr/bin/env bash
# Script per eseguire le simulazioni indipendenti in parallelo.
# Interrompo lo script in caso di errori, variabili non definite o errori nella pipeline.
set -euo pipefail
# Mi sposto nella cartella in cui si trova lo script, indipendentemente da dove lo lancio.
cd -- "$(dirname -- "$0")"
# Argomenti: processi, sweep, realizzazioni, seed iniziale (opzionale).
# Se non specificati, uso rispettivamente 1, 5*10^7 e 5.
workers=${1:-1}
sweeps=${2:-50000000}
replicas=${3:-5}
seed=${4:-2000}
[[ $seed =~ ^(0|[1-9][0-9]*)$ ]] || { echo "Seed non valido" >&2; exit 1; }
for value in "$workers" "$sweeps" "$replicas"; do
    [[ $value =~ ^[1-9][0-9]*$ ]] || { echo "Intero positivo richiesto" >&2; exit 1; }
done
(( sweeps >= 10 && sweeps % 10 == 0 )) || { echo "Sweep: usare un multiplo di 10" >&2; exit 1; }
# Compilo direttamente sulla macchina di calcolo, senza Makefile.
gcc -Wall -Wextra -O3 -march=native -flto -Iinclude \
    epsilon_main.c src/ising.c src/geometry.c src/random.c src/pcg32min.c \
    -lm -o epsilon_main
mkdir -p ../results/logs/epsilon
LOG_DIR=$(mktemp -d "../results/logs/epsilon/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
export LOG_DIR
printf 'Log: %s\n' "$LOG_DIR"
# Un file di log per simulazione, con stdout e stderr.
# Eseguo con la priorità normale ereditata dal terminale.

{
  # Ripeto tutte le 8 combinazioni per ciascuna realizzazione indipendente.
  for ((r=1; r<=replicas; r++)); do
    for L in 60 80; do
      for eps in 0.5 0.1 0.01 0.001; do
        # Incremento il seed per ogni simulazione e stampo i quattro argomenti di epsilon_main.
        ((seed+=1))
        printf '%s %s %s %s\n' "$L" "$eps" "$sweeps" "$seed"
      done
    done
  done
# xargs legge quattro argomenti per volta (-n 4) e avvia al massimo workers processi (-P);
# appena un processo termina, viene avviata la simulazione successiva, se presente.
} | xargs -r -n 4 -P "$workers" bash -c '
    L=$1; eps=$2; sweeps=$3; seed=$4
    log="$LOG_DIR/L${L}_epsilon${eps}_seed${seed}.log"
    ./epsilon_main "$L" "$eps" "$sweeps" "$seed" > "$log" 2>&1
    rc=$?
    printf "L=%s epsilon=%s seed=%s exit=%s log=%s\n" "$L" "$eps" "$seed" "$rc" "$log"
    exit "$rc"
' _

