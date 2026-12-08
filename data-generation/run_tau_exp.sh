#!/usr/bin/env bash

# Generazione delle serie temporali per la stima di tau_exp a beta_c.
set -euo pipefail
cd -- "$(dirname -- "$0")"

# ============================================================
# 1. PARAMETRI DELLE SIMULAZIONI
# ============================================================

# Epsilon fissato; una sola realizzazione per ciascun L.
eps=0.01
L_values=(100 80 60 50 45 40 35 30 25 20 15 10)

# Argomenti opzionali: processi contemporanei, sweep, seed iniziale.
if (( $# > 3 )); then
    echo "Uso: bash run_tau_exp.sh [workers=4] [sweeps=10000000] [seed_base=100000]" >&2
    exit 1
fi

workers=${1:-4}
sweeps=${2:-10000000}
seed=${3:-100000}

# ============================================================
# 2. CONTROLLO DEI PARAMETRI
# ============================================================

for value in "$workers" "$sweeps"; do
    [[ $value =~ ^[1-9][0-9]*$ ]] || { echo "Intero positivo richiesto" >&2; exit 1; }
done
[[ $seed =~ ^(0|[1-9][0-9]*)$ ]] || { echo "Seed non valido" >&2; exit 1; }
(( sweeps >= 10 && sweeps % 10 == 0 )) || { echo "Sweep: usare un multiplo positivo di 10" >&2; exit 1; }

# ============================================================
# 3. COMPILAZIONE
# ============================================================

# Compilo direttamente sulla macchina di calcolo, senza Makefile.
gcc -Wall -Wextra -O3 -march=native -flto -Iinclude \
    tau_exp_main.c src/ising.c src/geometry.c src/random.c src/pcg32min.c \
    -lm -o tau_exp_main

# ============================================================
# 4. LOG E RIEPILOGO
# ============================================================

mkdir -p ../results/logs/tau_exp
LOG_DIR=$(mktemp -d "../results/logs/tau_exp/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
export LOG_DIR

printf 'Epsilon: %s\nL: %s\nSweep per simulazione: %s\nProcessi contemporanei: %s\nSimulazioni totali: %s\nLog: %s\n' \
    "$eps" "${L_values[*]}" "$sweeps" "$workers" "${#L_values[@]}" "$LOG_DIR"

# ============================================================
# 5. ESECUZIONE DELLE SIMULAZIONI
# ============================================================

# Assegno un seed distinto a ogni L e avvio prima i reticoli grandi.
# xargs mantiene al massimo workers simulazioni contemporanee.
# Eseguo con la priorita normale ereditata dal terminale.
{
    for L in "${L_values[@]}"; do
        seed=$((seed + 1))
        printf '%s %s %s %s\n' "$L" "$eps" "$sweeps" "$seed"
    done
} | xargs -r -n 4 -P "$workers" bash -c '
    L=$1
    eps=$2
    sweeps=$3
    seed=$4
    log="$LOG_DIR/L${L}_epsilon${eps}_seed${seed}.log"

    ./tau_exp_main "$L" "$eps" "$sweeps" "$seed" > "$log" 2>&1
    rc=$?
    printf "L=%s epsilon=%s seed=%s exit=%s log=%s\n" "$L" "$eps" "$seed" "$rc" "$log"
    exit "$rc"
' _

printf 'Tutte le simulazioni sono terminate correttamente.\nLog: %s\n' "$LOG_DIR"
