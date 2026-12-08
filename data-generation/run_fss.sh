#!/usr/bin/env bash
# 1. Impostazioni e controllo degli argomenti
set -euo pipefail
cd -- "$(dirname -- "$0")"
workers=${1:-4}
sweeps=${2:-10000000}
seed=${3:-300000}
for value in "$workers" "$sweeps"; do
    [[ $value =~ ^[1-9][0-9]{0,14}$ ]] || { echo 'Intero positivo richiesto' >&2; exit 1; }
done
[[ $seed =~ ^(0|[1-9][0-9]{0,14})$ ]] || { echo 'Seed non valido' >&2; exit 1; }
(( sweeps > 0 && sweeps % 10 == 0 )) || { echo 'Sweep di produzione: multiplo positivo di 10' >&2; exit 1; }

# 2. Compilazione automatica con gli stessi moduli dello studio preliminare
flags=(-Wall -Wextra -O3 -march=native -flto)
gcc "${flags[@]}" generate_params.c -o generate_params
gcc "${flags[@]}" -Iinclude main.c src/ising.c src/geometry.c src/random.c src/pcg32min.c -lm -o main

# 3. Generazione dei parametri e del manifesto riproducibile
mkdir -p ../results/logs/fss
LOG_DIR=$(mktemp -d "../results/logs/fss/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
export LOG_DIR
./generate_params > "$LOG_DIR/params_fss.txt"
while read -r L beta; do
    ((seed+=1))
    printf '%s\t%s\t%s\t%s\n' "$L" "$beta" "$sweeps" "$seed"
done < "$LOG_DIR/params_fss.txt" > "$LOG_DIR/jobs.txt"
printf 'Simulazioni: %s; processi: %s; sweep di produzione: %s; termalizzazione: 10000\nLog: %s\n' "$(wc -l < "$LOG_DIR/jobs.txt")" "$workers" "$sweeps" "$LOG_DIR"

# 4. Esecuzione parallela: un processo per simulazione, priorità normale
xargs -r -n 4 -P "$workers" bash -c '
    L=$1; beta=$2; sweeps=$3; seed=$4
    log="$LOG_DIR/L${L}_beta${beta}_seed${seed}.log"
    rc=0
    ./main "$L" "$beta" "$sweeps" "$seed" > "$log" 2>&1 || rc=$?
    printf "L=%s beta=%s seed=%s exit=%s log=%s\n" "$L" "$beta" "$seed" "$rc" "$log"
    exit "$rc"
' _ < "$LOG_DIR/jobs.txt"
echo 'Tutte le simulazioni sono terminate correttamente.'
