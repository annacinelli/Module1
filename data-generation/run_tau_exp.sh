#!/usr/bin/env bash

# Generazione delle serie temporali per la stima di tau_exp a beta_c.
# Uso: bash run_tau_exp.sh [workers] [sweeps] [L ...]
set -euo pipefail
cd -- "$(dirname -- "$0")"

# ============================================================
# 1. PARAMETRI DELLE SIMULAZIONI
# ============================================================

usage() {
    cat <<'EOF'
Uso: bash run_tau_exp.sh [workers=4] [sweeps=10000000] [L ...]
     bash run_tau_exp.sh --list
Senza L espliciti, seleziono tutti i 14 casi originali.
Esempio: bash run_tau_exp.sh 4 10000000 90 70 30
Seed e intervalli di salvataggio sono quelli delle simulazioni analizzate.
EOF
}

# Tabella dei 14 casi effettivamente utilizzati nell'analisi Python.
# Formato: L seed intervallo di salvataggio (in sweep).
original_cases=(
    '100 100001 10'
    '90 200001 10'
    '80 100002 10'
    '70 200002 10'
    '60 100003 10'
    '50 100004 10'
    '45 100005 10'
    '40 100006 10'
    '35 100007 10'
    '30 200003 5'
    '25 200004 5'
    '20 200005 3'
    '15 200006 2'
    '10 200007 1'
)

if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    usage
    exit 0
fi
if [[ ${1:-} == --list ]]; then
    printf '# L seed save_every\n'
    printf '%s\n' "${original_cases[@]}"
    exit 0
fi

eps=0.01
workers=${1:-4}
sweeps=${2:-10000000}
if (( $# >= 2 )); then shift 2; else shift "$#"; fi

# ============================================================
# 2. CONTROLLO DEI PARAMETRI E SELEZIONE DEI CASI
# ============================================================

fail() { echo "Errore: $*" >&2; exit 1; }
[[ $workers =~ ^[1-9][0-9]{0,8}$ ]] || fail "workers non valido"
[[ $sweeps =~ ^[1-9][0-9]{0,17}$ ]] || fail "sweeps non valido"

declare -A requested=() known=() strides=()
declare -a cases=()
for row in "${original_cases[@]}"; do
    read -r L seed stride <<< "$row"
    known[$L]=1
done
for L in "$@"; do
    [[ $L =~ ^[1-9][0-9]{0,4}$ ]] || fail "L non valido: $L"
    [[ ${known[$L]+x} ]] || fail "L=$L non presente nella tabella"
    [[ ! ${requested[$L]+x} ]] || fail "L=$L ripetuto"
    requested[$L]=1
done
for row in "${original_cases[@]}"; do
    read -r L seed stride <<< "$row"
    if (( $# > 0 )) && [[ ! ${requested[$L]+x} ]]; then continue; fi
    (( sweeps >= stride )) || fail "Sweep insufficienti per L=$L"
    path="../results/results-tau-exp-sweeps/L${L}_epsilon${eps}/L${L}_epsilon${eps}_seed${seed}.txt"
    # Non sovrascrivo risultati gia esistenti: controllo prima di compilare.
    [[ ! -e $path ]] || fail "File gia esistente: $path. Spostarlo prima di ripetere il caso."
    cases+=("$L $eps $sweeps $seed $stride")
    strides[$stride]=1
done

# ============================================================
# 3. COMPILAZIONE E LOG
# ============================================================

mkdir -p ../results/logs/tau_exp
LOG_DIR=$(mktemp -d "../results/logs/tau_exp/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
LOG_DIR=$(realpath "$LOG_DIR")
export LOG_DIR

# Compilo soltanto gli intervalli effettivamente richiesti.
# Binari separati per run: non interferiscono con altri batch.
for stride in "${!strides[@]}"; do
    gcc -Wall -Wextra -O3 -march=native -flto -Iinclude \
        -DSAVE_EVERY="$stride" \
        tau_exp_main.c src/ising.c src/geometry.c src/random.c src/pcg32min.c \
        -lm -o "$LOG_DIR/tau_exp_main_stride${stride}"
done

# Registro la corrispondenza esatta fra L, seed e intervallo di salvataggio.
printf '# L epsilon sweeps seed save_every\n' > "$LOG_DIR/params.txt"
printf '%s\n' "${cases[@]}" >> "$LOG_DIR/params.txt"

printf 'Processi contemporanei: %s\nSimulazioni: %s\nLog: %s\n' \
    "$workers" "${#cases[@]}" "$LOG_DIR"
cat "$LOG_DIR/params.txt"

# ============================================================
# 4. ESECUZIONE PARALLELA
# ============================================================

# Una simulazione per processo, con priorità normale.
# Ogni processo salva il proprio log di avanzamento.
if printf '%s\n' "${cases[@]}" | xargs -r -n 5 -P "$workers" bash -c '
    L=$1
    eps=$2
    sweeps=$3
    seed=$4
    stride=$5
    log="$LOG_DIR/L${L}_epsilon${eps}_seed${seed}.log"

    "$LOG_DIR/tau_exp_main_stride${stride}" "$L" "$eps" "$sweeps" "$seed" > "$log" 2>&1
    rc=$?
    printf "L=%s stride=%s seed=%s exit=%s log=%s\n" "$L" "$stride" "$seed" "$rc" "$log"
    exit "$rc"
' _; then
    printf 'Tutte le simulazioni sono terminate correttamente.\nLog: %s\n' "$LOG_DIR"
else
    echo "Una o più simulazioni non sono terminate correttamente. Controllare $LOG_DIR" >&2
    exit 1
fi
