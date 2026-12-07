#!/usr/bin/env bash
# Generazione delle serie temporali per la stima di tau_exp a beta_c.
set -euo pipefail
cd -- "$(dirname -- "$0")"
# Argomenti: epsilon scelto, processi paralleli, sweep, realizzazioni, seed iniziale.
if (( $# < 1 || $# > 5 )); then
    echo "Uso: bash run_tau_exp.sh epsilon [workers=1] [sweeps=50000000] [repliche=1] [seed_base=100000]" >&2
    exit 1
fi
eps=$1
workers=${2:-1}
sweeps=${3:-50000000}
replicas=${4:-1}
seed=${5:-100000}
# Controllo degli argomenti interi, senza zeri iniziali.
for value in "$workers" "$sweeps" "$replicas"; do
    [[ $value =~ ^[1-9][0-9]*$ ]] || { echo "Intero positivo richiesto" >&2; exit 1; }
done
[[ $seed =~ ^(0|[1-9][0-9]*)$ ]] || exit 1
(( sweeps >= 10 && sweeps % 10 == 0 )) || { echo "Sweep: usare un multiplo positivo di 10" >&2; exit 1; }
# Compilo direttamente sulla macchina di calcolo, senza Makefile.
gcc -Wall -Wextra -O3 -march=native -flto -Iinclude \
    tau_exp_main.c src/ising.c src/geometry.c src/random.c src/pcg32min.c \
    -lm -o tau_exp_main
mkdir -p ../results/logs/tau_exp
LOG_DIR=$(mktemp -d "../results/logs/tau_exp/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
export LOG_DIR
printf 'Log: %s\n' "$LOG_DIR"
# Un file di log per simulazione, con stdout e stderr.
# Eseguo con la priorità normale ereditata dal terminale.

{
    for ((r=1; r<=replicas; r++)); do
        for L in 50 45 40 35 30 25 20 15 10; do
            ((seed+=1))
            printf '%s %s %s %s\n' "$L" "$eps" "$sweeps" "$seed"
        done
    done
} | xargs -r -n 4 -P "$workers" bash -c '
    L=$1; eps=$2; sweeps=$3; seed=$4
    log="$LOG_DIR/L${L}_epsilon${eps}_seed${seed}.log"
    ./tau_exp_main "$L" "$eps" "$sweeps" "$seed" > "$log" 2>&1
    rc=$?
    printf "L=%s epsilon=%s seed=%s exit=%s log=%s\n" "$L" "$eps" "$seed" "$rc" "$log"
    exit "$rc"
' _

